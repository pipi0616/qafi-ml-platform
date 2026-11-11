"""Stage 1 -- which of these proteins is worth attacking with a drug. **Real, as of chapter 03.**

In: ``proteins`` (uniprot_id, sequence, structure_path).  Out: ``targets``, the same proteins with a
0-1 score and a rank.

The question a real stage 1 answers is not "is this protein important" but "does removing it kill the
diseased cell while the healthy cell survives" -- dependency and *selectivity*. That is read off
public CRISPR knockout screens, not invented.

What this module now does, in two halves:

*Training time* (chapter 03, ``notebooks/H_target_to_design/03_targets.ipynb``)

  1. ``depmap_gene_stats`` reduces DepMap's two big matrices (1178 cell lines x 17916 genes) to one
     row per gene, reading 100 cell lines at a time so neither matrix is ever held in memory;
  2. ``label_genes`` turns those rows into three classes -- *pan-essential* (every cell line needs
     it: a poison, not a target, so it is **dropped**), *selectively essential* (the positives) and
     *non-essential* (the negatives);
  3. ``gene_to_uniprot`` carries the labels from gene symbols to the pipeline's only identifier;
  4. ``esm2_embeddings`` / ``composition_features`` turn sequences into features and ``fit_model``
     fits a logistic regression on them, scored under a homology-grouped split;
  5. ``score_proteome`` writes one probability per protein to ``data/targets/target_scores.parquet``.

*Inference time* (this stage, inside the pipeline)

  ``score_targets`` looks each protein up in that table, falls back to the cheap-feature model for a
  protein the table has never seen, drops the pan-essential proteins, and ranks. No model is loaded
  for a cached protein, so the stage stays cheap enough to run on the whole proteome.

The score is ``P(selectively essential | sequence)``, and it is **not** safe on its own: the model
never trained on pan-essential proteins and scores them higher than the real positives (chapter 03,
median 0.772 vs 0.688). So the score is left exactly as the model reports it and the ranking is
guarded instead -- ``score_targets`` removes every protein on DepMap's pan-essential list before it
ranks (``pan_essential_proteins``, 1,788 proteins). The model's weakness is therefore still visible
in the score column, and no longer reachable through the output table.
"""

from __future__ import annotations

import gzip
import re
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .contracts import PROTEINS, TARGETS

STATUS = "REAL（DepMap 标签 + ESM-2 35M，见 03）"

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
DEPMAP = DATA / "depmap"
OUT = DATA / "targets"

PROTEOME_FASTA = DATA / "uniprot-human/2026_03/UP000005640_9606.fasta.gz"
GENE_NAMES = DATA / "uniprot-human/2026_03/gene_names_reviewed.tsv.gz"
HGNC = DEPMAP / "hgnc/hgnc_complete_set.tsv"

AA = "ACDEFGHIKLMNPQRSTVWY"
"""The 20 standard amino acids, in a fixed order: the composition feature's column order."""

# --- the label definition, in one place ---------------------------------------------------------

PAN_ESSENTIAL_LISTS = ("CRISPRInferredCommonEssentials.csv", "AchillesCommonEssentialControls.csv")
"""DepMap's own two pan-essential calls. Their union is dropped from the training set."""

POS_FRAC = 0.05
"""Positive (*selectively* essential): dependent in >= 5% of the screened cell lines."""

NEG_FRAC = 0.005
"""Negative (non-essential): dependent in < 0.5% of them. In between is a grey zone, also dropped."""

DEP_PROB = 0.5
"""DepMap's own cut-off for calling one cell line dependent on one gene."""

CLASSES = ("泛必需", "选择性必需", "灰区", "不必需")

MAX_LEN = 1022
"""ESM-2's position limit is 1026 tokens, so 1022 residues plus <cls> and <eos> is the longest input.
Longer proteins are truncated to their first 1022 residues (11.2% of the human proteome)."""

ESM_MODEL = "facebook/esm2_t12_35M_UR50D"
ESM_DIR = OUT / "esm2_35m"
SCORES = OUT / "target_scores.parquet"
MODEL_ESM = OUT / "model_esm2_35m.joblib"
MODEL_COMP = OUT / "model_composition.joblib"
PAN_ESSENTIAL = OUT / "pan_essential_proteins.parquet"


# --- training time: DepMap ----------------------------------------------------------------------


def depmap_gene_stats(*, cache: Path | None = None, chunk: int = 100, verbose: bool = False) -> pd.DataFrame:
    """One row per gene from DepMap's two matrices. Cached; recomputed in ~10 s if the cache is gone.

    The matrices are cell lines (rows) x genes (columns), 420 MB each. We never read one whole: 100
    cell lines at a time, accumulating per-gene counts and sums.

    Columns: ``mean_dep_prob``, ``frac_dependent`` (the share of cell lines whose dependency
    probability clears ``DEP_PROB``), ``mean_gene_effect`` (Chronos; 0 = knocking it out does
    nothing, -1 = as lethal as a known essential gene) and the counts behind them.
    """
    cache = cache or (OUT / "depmap_gene_stats.parquet")
    if cache.exists():
        return pd.read_parquet(cache)

    def reduce(path: Path, hit) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray, int]:
        cols = n_valid = total = n_hit = None
        rows = 0
        for part in pd.read_csv(path, chunksize=chunk, index_col=0):
            v = part.to_numpy(dtype="float32")
            ok = ~np.isnan(v)
            if cols is None:
                cols, n_valid, total, n_hit = list(part.columns), 0, 0.0, 0
            n_valid = n_valid + ok.sum(axis=0).astype("int64")
            total = total + np.where(ok, v, 0.0).sum(axis=0, dtype="float64")
            n_hit = n_hit + (hit(v) & ok).sum(axis=0).astype("int64")
            rows += len(part)
            if verbose:
                print(f"  {path.name}: {rows} cell lines", flush=True)
        return cols, n_valid, total, n_hit, rows

    cols_p, nv_p, tot_p, n_dep, n_lines = reduce(DEPMAP / "CRISPRGeneDependency.csv", lambda v: v >= DEP_PROB)
    cols_e, nv_e, tot_e, n_strong, _ = reduce(DEPMAP / "CRISPRGeneEffect.csv", lambda v: v <= -0.5)
    if cols_p != cols_e:
        raise ValueError("CRISPRGeneDependency and CRISPRGeneEffect do not share their gene columns")

    df = pd.DataFrame(
        {
            "depmap_col": cols_p,
            "n_lines": nv_p,
            "mean_dep_prob": tot_p / np.maximum(nv_p, 1),
            "n_dependent_lines": n_dep,
            "mean_gene_effect": tot_e / np.maximum(nv_e, 1),
            "n_strong_effect_lines": n_strong,
        }
    )
    df["frac_dependent"] = df["n_dependent_lines"] / df["n_lines"].clip(lower=1)
    parts = df["depmap_col"].str.extract(r"^(?P<symbol>.+?)\s+\((?P<entrez_id>\d+)\)$")
    df["symbol"] = parts["symbol"]
    df["entrez_id"] = pd.to_numeric(parts["entrez_id"], errors="coerce").astype("Int64")
    df.attrs["n_cell_lines"] = n_lines
    cache.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(cache, index=False)
    return df


def pan_essential_genes() -> set[str]:
    """DepMap's own pan-essential genes: the union of its two lists, as ``SYMBOL (entrez)`` strings."""
    out: set[str] = set()
    for name in PAN_ESSENTIAL_LISTS:
        df = pd.read_csv(DEPMAP / name)
        out |= set(df[df.columns[0]].dropna())
    return out


def label_genes(stats: pd.DataFrame | None = None, *, pos_frac: float = POS_FRAC, neg_frac: float = NEG_FRAC):
    """Add ``label_class`` to the gene table: the three classes plus the grey zone in between.

    Pan-essential wins over everything: a gene on DepMap's list is never a positive, however
    selective its numbers look, because killing every cell line is toxicity, not a drug.
    """
    g = (stats if stats is not None else depmap_gene_stats()).copy()
    pan = pan_essential_genes()
    g["label_class"] = "灰区"
    g.loc[g["frac_dependent"] < neg_frac, "label_class"] = "不必需"
    g.loc[g["frac_dependent"] >= pos_frac, "label_class"] = "选择性必需"
    g.loc[g["depmap_col"].isin(pan), "label_class"] = "泛必需"
    return g


def pan_essential_proteins(*, cache: Path | None = None) -> pd.DataFrame:
    """DepMap's pan-essential genes carried onto uniprot_ids: the proteins stage 1 must never rank.

    One row per protein, with the gene it came from, so a dropped target can be traced back to the
    screen that disqualified it. The same ``gene_to_uniprot`` mapping that builds the labels is used
    here, for the obvious reason that a filter keyed on a different mapping than the labels would drop
    a different set of proteins than the training set excluded.
    """
    cache = cache or PAN_ESSENTIAL
    if cache.exists():
        return pd.read_parquet(cache)
    genes = label_genes()
    pan = genes[genes["label_class"] == "泛必需"]
    hit = gene_to_uniprot(pan).dropna(subset=["uniprot_id"])
    out = (
        hit.merge(pan[["depmap_col", "symbol", "mean_gene_effect", "frac_dependent"]], on="depmap_col")
        .sort_values(["uniprot_id", "mean_gene_effect"], kind="stable")
        .drop_duplicates("uniprot_id")
        .reset_index(drop=True)[["uniprot_id", "symbol", "depmap_col", "mean_gene_effect", "frac_dependent"]]
    )
    cache.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(cache, index=False)
    return out


# --- training time: gene symbol -> UniProt -------------------------------------------------------


def proteome_ids() -> list[str]:
    """The pipeline's protein universe: the uniprot_ids in ``data/proteome/proteins``."""
    import pyarrow.dataset as pads

    t = pads.dataset(DATA / "proteome/proteins").to_table(columns=["uniprot_id"])
    return sorted(t.to_pandas()["uniprot_id"])


def read_proteome_fasta(*, truncate: int | None = None) -> dict[str, str]:
    """``uniprot_id -> sequence`` from the UniProt human reference proteome, streamed from the .gz."""
    seqs: dict[str, list[str]] = {}
    cur = None
    with gzip.open(PROTEOME_FASTA, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                m = re.match(r">\w+\|([^|]+)\|", line)
                cur = m.group(1) if m else line[1:].split()[0]
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip())
    out = {k: "".join(v) for k, v in seqs.items()}
    return {k: v[:truncate] for k, v in out.items()} if truncate else out


def gene_to_uniprot(genes: pd.DataFrame, *, universe: list[str] | None = None) -> pd.DataFrame:
    """Map DepMap's ``SYMBOL (entrez)`` genes to uniprot_ids, by four keys in a fixed order.

    The order is by how specific the key is -- an Entrez gene id is a stable number, a symbol is a
    name that gets reused -- and the first key that hits wins, so ``mapped_by`` says for every gene
    which one did it:

      1. Entrez id, via UniProt's own GeneID cross-reference;
      2. primary gene symbol, via UniProt;
      3. Entrez id, via HGNC's uniprot_ids column;
      4. gene symbol as a UniProt *synonym* -- last, because synonyms collide.

    Returns one row per (gene, uniprot_id): a gene can hit more than one protein.
    """
    keep = set(universe if universe is not None else proteome_ids())
    gn = pd.read_csv(GENE_NAMES, sep="\t", dtype=str)
    gn = gn[gn["Entry"].isin(keep)]

    by_entrez: dict[int, list[str]] = {}
    by_primary: dict[str, list[str]] = {}
    by_syn: dict[str, list[str]] = {}
    cols = (
        gn["Entry"],
        gn["GeneID"].fillna(""),
        gn["Gene Names (primary)"].fillna(""),
        gn["Gene Names (synonym)"].fillna(""),
    )
    for entry, gid, primary, syn in zip(*cols, strict=True):
        for g in (x.strip() for x in gid.split(";")):
            if g:
                by_entrez.setdefault(int(g), []).append(entry)
        if primary:
            by_primary.setdefault(primary, []).append(entry)
        for t in syn.split():
            by_syn.setdefault(t, []).append(entry)

    hgnc = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["entrez_id", "uniprot_ids"])
    by_hgnc: dict[int, list[str]] = {}
    for ent, ups in zip(hgnc["entrez_id"].fillna(""), hgnc["uniprot_ids"].fillna(""), strict=True):
        hits = [u for u in ups.split("|") if u in keep]
        if ent and hits:
            by_hgnc.setdefault(int(ent), []).extend(hits)

    rows = []
    for col, symbol, entrez in zip(genes["depmap_col"], genes["symbol"], genes["entrez_id"], strict=True):
        key = None if pd.isna(entrez) else int(entrez)
        for how, table, k in [
            ("entrez→UniProt", by_entrez, key),
            ("主symbol→UniProt", by_primary, symbol),
            ("entrez→HGNC", by_hgnc, key),
            ("别名symbol→UniProt", by_syn, symbol),
        ]:
            hit = table.get(k) if k is not None else None
            if hit:
                for u in sorted(set(hit)):
                    rows.append({"depmap_col": col, "uniprot_id": u, "mapped_by": how})
                break
        else:
            rows.append({"depmap_col": col, "uniprot_id": None, "mapped_by": "未映射"})
    return pd.DataFrame(rows)


def homology_clusters(*, min_seq_id: float = 0.3, cov: float = 0.5, threads: int = 4, force: bool = False):
    """Cluster the proteome at ``min_seq_id`` identity with mmseqs2 and return ``uniprot_id -> cluster``.

    This is what a grouped split needs: two proteins of the same family have near-identical sequences,
    so a random split would train on one and test on the other and call that generalisation.
    """
    work = OUT / "homology"
    work.mkdir(parents=True, exist_ok=True)
    fasta = work / "proteome.fasta"
    tsv = work / f"clust{int(min_seq_id * 100)}_cluster.tsv"
    if force or not tsv.exists():
        if not fasta.exists():
            with open(fasta, "w") as fh:
                for u, s in read_proteome_fasta().items():
                    fh.write(f">{u}\n{s}\n")
        import subprocess

        cmd = [
            "mmseqs", "easy-cluster", str(fasta), str(work / f"clust{int(min_seq_id * 100)}"),
            str(work / "tmp"), "--min-seq-id", str(min_seq_id), "-c", str(cov), "--cov-mode", "1",
            "--threads", str(threads), "-v", "1",
        ]  # fmt: skip
        subprocess.run(cmd, check=True)
    cl = pd.read_csv(tsv, sep="\t", names=["cluster", "uniprot_id"])
    return cl.set_index("uniprot_id")["cluster"]


def build_labels(*, cache: Path | None = None) -> pd.DataFrame:
    """The chapter's label table: one row per labelled protein, saved to ``data/targets/labels.parquet``.

    A protein inherits its gene's class. Rows are dropped when a protein inherits two different
    classes from two genes (the mapping is not injective) -- a conflict is not a label.
    """
    cache = cache or (OUT / "labels.parquet")
    if cache.exists():
        return pd.read_parquet(cache)
    genes = label_genes()
    mapping = gene_to_uniprot(genes)
    lab = genes.merge(mapping, on="depmap_col", how="left")
    lab = lab[lab["uniprot_id"].notna() & lab["label_class"].isin(["选择性必需", "不必需"])]
    n_class = lab.groupby("uniprot_id")["label_class"].nunique()
    lab = lab[lab["uniprot_id"].isin(n_class[n_class == 1].index)].drop_duplicates("uniprot_id")
    lab["y"] = (lab["label_class"] == "选择性必需").astype("int64")
    lab["cluster"] = lab["uniprot_id"].map(homology_clusters())
    out = lab[
        [
            "uniprot_id", "symbol", "entrez_id", "label_class", "y", "cluster",
            "frac_dependent", "mean_dep_prob", "mean_gene_effect", "mapped_by",
        ]
    ].reset_index(drop=True)  # fmt: skip
    cache.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(cache, index=False)
    return out


# --- features -----------------------------------------------------------------------------------


def composition_features(seqs: dict[str, str] | pd.Series) -> pd.DataFrame:
    """The cheap baseline: log length + the 20 amino-acid frequencies. 21 numbers, no model."""
    items = list(seqs.items())
    idx = [k for k, _ in items]
    x = np.zeros((len(items), 21), dtype="float32")
    for i, (_, s) in enumerate(items):
        n = max(len(s), 1)
        x[i, 0] = np.log10(n)
        counts = np.frombuffer(s.encode(), dtype="uint8")
        for j, a in enumerate(AA):
            x[i, 1 + j] = np.count_nonzero(counts == ord(a)) / n
    return pd.DataFrame(x, index=idx, columns=["log10_length", *[f"freq_{a}" for a in AA]])


def esm2_embeddings(
    *, model_name: str = ESM_MODEL, out_dir: Path = ESM_DIR, token_budget: int = 8192, shard: int = 2000
) -> Path:
    """Mean-pooled ESM-2 embeddings for the whole proteome, written as parquet shards.

    Memory discipline: 33.5M parameters (~140 MB of weights, not the 650M model's 2.5 GB); sequences
    are sorted by length and batched to a fixed token budget; every ``shard`` proteins are written out
    and dropped. ``<cls>``, ``<eos>`` and padding are excluded from the mean.

    Resumable, and it has to be: a 25-minute job that is interrupted leaves complete shards behind,
    and "some shards exist" is not "the proteome is embedded". Proteins already in a shard are
    skipped, the rest are embedded into new shards, and only a full proteome returns immediately.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    seqs = read_proteome_fasta(truncate=MAX_LEN)
    have: set[str] = set()
    first_shard = 0
    for part in sorted(out_dir.glob("part-*.parquet")):
        have |= set(pd.read_parquet(part, columns=["uniprot_id"])["uniprot_id"])
        first_shard = int(part.stem.rsplit("-", 1)[1]) + 1
    items = sorted(((u, s) for u, s in seqs.items() if u not in have), key=lambda kv: len(kv[1]))
    if not items:
        return out_dir
    import torch
    from transformers import AutoModel, AutoTokenizer

    tok = AutoTokenizer.from_pretrained(model_name)
    mdl = AutoModel.from_pretrained(model_name, add_pooling_layer=False)
    mdl.eval()
    torch.set_num_threads(4)

    t0, done, shard_no = time.time(), 0, first_shard
    ids: list[str] = []
    vecs: list[np.ndarray] = []
    i = 0
    while i < len(items):
        bs = max(1, min(token_budget // max(len(items[i][1]), 1), 64, len(items) - i))
        while bs > 1 and bs * len(items[i + bs - 1][1]) > token_budget:
            bs -= 1
        batch, i = items[i : i + bs], i + bs
        with torch.no_grad():
            enc = tok(
                [s for _, s in batch],
                return_tensors="pt",
                padding=True,
                truncation=True,
                max_length=MAX_LEN + 2,
            )
            h = mdl(**enc).last_hidden_state
            m = enc["attention_mask"].clone()
            m[:, 0] = 0
            m[torch.arange(len(batch)), m.sum(1)] = 0
            w = m.unsqueeze(-1).to(h.dtype)
            pooled = ((h * w).sum(1) / w.sum(1).clamp(min=1)).numpy().astype("float32")
        ids.extend(u for u, _ in batch)
        vecs.append(pooled)
        done += len(batch)
        if len(ids) >= shard or i >= len(items):
            pd.DataFrame({"uniprot_id": ids, "emb": list(np.concatenate(vecs))}).to_parquet(
                out_dir / f"part-{shard_no:05d}.parquet", index=False
            )
            shard_no, ids, vecs = shard_no + 1, [], []
            print(f"{done}/{len(items)}  {time.time() - t0:.0f}s", flush=True)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    (OUT / "esm2_35m_runinfo.txt").write_text(
        f"model={model_name}\nproteins_total={len(seqs)}\nproteins_this_run={len(items)}\n"
        f"dim={pooled.shape[1]}\nmax_len={MAX_LEN}\ntoken_budget={token_budget}\n"
        f"device=cpu\nthreads=4\nseconds={time.time() - t0:.0f}\npeak_rss_gb={rss:.2f}\n"
    )
    return out_dir


def load_esm2(ids: list[str] | None = None, *, out_dir: Path = ESM_DIR) -> pd.DataFrame:
    """Read the embedding shards back as a (proteins x 480) frame, optionally only ``ids``."""
    want = set(ids) if ids is not None else None
    frames = []
    for part in sorted(out_dir.glob("part-*.parquet")):
        df = pd.read_parquet(part)
        if want is not None:
            df = df[df["uniprot_id"].isin(want)]
        if len(df):
            frames.append(pd.DataFrame(np.stack(df["emb"].to_numpy()), index=df["uniprot_id"].to_numpy()))
    out = pd.concat(frames) if frames else pd.DataFrame()
    out.columns = [f"esm_{i}" for i in range(out.shape[1])]
    return out


# --- model --------------------------------------------------------------------------------------


def fit_model(x: pd.DataFrame | np.ndarray, y: np.ndarray):
    """Standardise, then logistic regression. No tuning: one stated configuration, used everywhere."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    model = make_pipeline(
        StandardScaler(),
        LogisticRegression(max_iter=2000, class_weight="balanced", random_state=0),
    )
    return model.fit(np.asarray(x, dtype="float64"), y)


def score_proteome(*, cache: Path = SCORES) -> pd.DataFrame:
    """Score every protein with the ESM-2 model and write ``uniprot_id, target_score`` to parquet."""
    import joblib

    model = joblib.load(MODEL_ESM)
    frames = []
    for part in sorted(ESM_DIR.glob("part-*.parquet")):
        df = pd.read_parquet(part)
        x = np.stack(df["emb"].to_numpy()).astype("float64")
        p1 = model.predict_proba(x)[:, 1]
        frames.append(pd.DataFrame({"uniprot_id": df["uniprot_id"], "target_score": p1}))
    out = pd.concat(frames, ignore_index=True).sort_values("uniprot_id").reset_index(drop=True)
    out["source"] = "esm2_35m"
    cache.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(cache, index=False)
    return out


# --- inference time: the stage -------------------------------------------------------------------


def score_targets(
    proteins_df: pd.DataFrame,
    *,
    seed: int = 0,
    verbose: bool = True,
    drop_pan_essential: bool = True,
) -> pd.DataFrame:
    """Score and rank every protein as a drug target: ``P(selectively essential | sequence)``.

    Two paths, in this order:

      1. the cached proteome scores (``data/targets/target_scores.parquet``, from the ESM-2 model) --
         no model is loaded, so scoring 20,000 proteins is a join;
      2. for a protein that table has never seen, the cheap-feature model (log length + amino-acid
         composition, ``model_composition.joblib``), computed from the sequence on the spot.

    Then a **hard filter**, and this is the one place the stage does not trust its own model: every
    protein on DepMap's pan-essential list is removed before the ranking. The model never saw those
    proteins (chapter 03 drops them from the training set) and gives them its *highest* scores --
    median 0.772, above the 0.688 of the real positives. A protein every cell line needs is toxicity,
    not a target, so the fix does not belong in the score; it belongs in front of the ranking.

    It **removes rows** rather than flagging them. A flag would need a sixth column, which the
    ``targets`` contract does not have and which stage 2 would reject at its own entrance -- and a
    flag is only as good as the next person remembering to filter on it. ``drop_pan_essential=False``
    reproduces the unfiltered ranking, which is how chapter 03 shows the before and after.

    ``seed`` is accepted and unused: the score is a fixed function of the sequence, so this stage is
    deterministic. What it keeps from the stub is the property that matters for caching -- a
    protein's score does not depend on which other proteins were scored with it.
    """
    import joblib

    proteins = PROTEINS.validate(proteins_df)
    out = proteins.copy()

    if SCORES.exists():
        cached = pd.read_parquet(SCORES).set_index("uniprot_id")["target_score"]
    else:
        cached = pd.Series(dtype="float64")
    out["target_score"] = out["uniprot_id"].map(cached)

    missing = out["target_score"].isna()
    if missing.any():
        if not MODEL_COMP.exists():
            raise FileNotFoundError(
                f"{int(missing.sum())} protein(s) are not in {SCORES} and the fallback model "
                f"{MODEL_COMP} is missing -- run notebooks/H_target_to_design/03_targets.ipynb"
            )
        model = joblib.load(MODEL_COMP)
        sub = out.loc[missing]
        x = composition_features(pd.Series(sub["sequence"].to_numpy(), index=sub["uniprot_id"].to_numpy()))
        out.loc[missing, "target_score"] = model.predict_proba(x.to_numpy(dtype="float64"))[:, 1]
        if verbose:
            print(f"① 缓存里没有 {int(missing.sum())} 个蛋白，用氨基酸组成模型当场打分（兜底路径）")

    if drop_pan_essential:
        pan = set(pan_essential_proteins()["uniprot_id"])
        hit = out["uniprot_id"].isin(pan)
        if hit.any():
            if verbose:
                top = out.loc[hit].nlargest(3, "target_score")["uniprot_id"].tolist()
                print(
                    f"① 泛必需硬过滤：{int(hit.sum())}/{len(out)} 个蛋白在 DepMap 泛必需名单里，"
                    f"打分后直接剔除（分最高的几个：{', '.join(top)}）"
                )
            out = out.loc[~hit]

    order = out.sort_values(["target_score", "uniprot_id"], ascending=[False, True], kind="stable")
    out = order.reset_index(drop=True)
    out["rank"] = range(1, len(out) + 1)
    return TARGETS.validate(out)


def select_targets(targets_df: pd.DataFrame, *, top_k: int = 3, min_score: float = 0.0) -> pd.DataFrame:
    """The gate between stage 1 and stage 2: keep the top ``top_k`` targets. Not a stub -- real logic.

    Stage 2 and 3 are expensive (a structure per target, a docking run per molecule), so the pipeline
    narrows here. The gate is explicit and in the contract's terms, rather than hidden inside stage 2,
    because the cut-off is a decision someone has to defend.
    """
    targets = TARGETS.validate(targets_df)
    kept = targets[(targets["rank"] <= top_k) & (targets["target_score"] >= min_score)]
    return TARGETS.validate(kept.reset_index(drop=True))
