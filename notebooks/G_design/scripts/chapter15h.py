"""15h: the design benchmark -- of the variants we pick, how many are better by measurement?

Everything before this chapter validated the scorer or built the loop. Nothing validated a design, because
the sequences 15d and 15g produced change 20 to 250 positions at once and nobody has ever measured such a
sequence. There is no answer to compare them with.

This chapter changes the task so an answer exists. Instead of rewriting a whole domain, the design job is:

    pick the k single substitutions most likely to make this protein more stable.

Every candidate is then a variant somebody has measured. The held-out side of the mega-scale set has 28
domains, 28,172 measured single mutants, and 1,178 of them are measured as stabilising above
+0.5 kcal/mol, spread over 25 domains. So precision-at-k can be computed, and it has the power that
chapter 15 found the double-mutant pool lacked -- that pool held 79 such singles, this one holds 16,383,
of which these are the held-out share.

What is honest about the comparison:

  * the model never saw these domains: the mega-scale split is locked and 52 domains homologous to the
    locked test proteins are dropped from training as well;
  * the thresholds and k values are fixed here, before the numbers are read, and all of them are reported;
  * random is the domain's own base rate, computed rather than sampled, so it cannot be lucky;
  * the baselines are the published zero-parameter one (conservation weighted by burial, Tsishyn 2025) and
    ESM-2 zero-shot, not strawmen.

Writes: data/models/design_benchmark.parquet -- every held-out variant with each ranking's score
"""

import numpy as np
import pandas as pd
from scipy import stats

from qafi_core import energy, stability

WORK = "data/stability/"
MODELS = "data/models/"
CACHE = MODELS + "energy_models_15f.pt"
SEEDS = (0, 1, 2)

# Fixed before any number is read.
STABILISING = 0.5  # kcal/mol; chapter 15 used the same threshold
BUDGETS = (5, 10, 20, 50)  # how many designs a campaign would order
MIN_POSITIVES = 10  # a domain needs this many measured stabilising variants to be a fair exam

# --- the measurements, with features, split exactly as 14c has it ---------------------------------
splits = stability.load_splits(WORK + "mega_splits.pkl")
mega = stability.add_features(
    stability.megascale(WORK + "Tsuboyama2023_Dataset2_Dataset3_20230416.csv", splits),
    pd.read_parquet(WORK + "structure.parquet"),
    pd.read_parquet(WORK + "residue_index.parquet"),
    np.load(WORK + "logprobs.npy"),
)
vectors = np.load(WORK + "vectors.npy", mmap_mode="r")
related = set(
    pd.read_parquet(WORK + "related_to_locked.parquet").query("domain_split in ['train', 'val']").domain
)
train = mega[mega.split.isin(["train", "val"]) & ~mega.domain.isin(related)]
test = mega[mega.split == "test"].copy()
print(f"training domains {train.domain.nunique()} ({len(train):,} rows, {len(related)} homologous dropped)")
print(f"held-out domains {test.domain.nunique()} ({len(test):,} measured single mutants)")


# --- the two energies, from the cache 15f wrote ----------------------------------------------------
def fit_models():
    labels = pd.read_parquet(MODELS + "train_variants.parquet")
    titles = pd.read_parquet(MODELS + "dataset_titles.parquet").set_index("dataset_id").title.to_dict()
    rows, stacked = energy.stack(
        train,
        vectors,
        labels,
        pd.read_parquet(MODELS + "train_embeddings.parquet"),
        np.asarray(np.load(MODELS + "train_embeddings.npy", mmap_mode="r")),
        titles,
    )
    print(
        f"training rows {len(rows):,}: "
        + ", ".join(f"{k} {v:,}" for k, v in rows.kind.value_counts().items())
    )
    return [energy.fit(rows, stacked, energy.FEATURES, seed=s) for s in SEEDS]


models = energy.load(CACHE)
if models is None:
    print("no usable cache; training")
    models = fit_models()
    energy.save(CACHE, models)
print(f"{len(models)} models")

fold, func = zip(
    *(energy.energies(m, s, test, np.asarray(vectors), energy.FEATURES) for m, s, _ in models), strict=True
)
test["ours_fold"] = np.mean(fold, axis=0)
test["ours_func"] = np.mean(func, axis=0)
test["ours_both"] = test.ours_fold + test.ours_func

# A sanity check before any claim: our folding energy and the measurement must agree in direction.
rho = stats.spearmanr(test.ddg, test.ours_fold).statistic
print(f"\nsanity: our folding energy against the measured ddG on held-out variants, Spearman {rho:+.3f}")
if rho < 0.3:
    raise SystemExit("the folding energy does not track the measurement; the sign or the join is wrong")

# --- the rankings being compared -------------------------------------------------------------------
# All are "higher is better" for the job of picking a stabilising substitution.
RANKINGS = {
    "我们的折叠能": "ours_fold",
    "我们两个能量相加": "ours_both",
    "ESM-2 零样本": "esm_delta",
    "保守性×埋藏（已发表的零参数基线）": "rsalor",
}

test["is_stabilising"] = test.ddg > STABILISING
counts = test.groupby("domain").is_stabilising.sum()
exam = sorted(counts[counts >= MIN_POSITIVES].index)
print(
    f"\nexam: {len(exam)} of {test.domain.nunique()} domains have at least {MIN_POSITIVES} measured "
    f"stabilising variants ({int(counts[exam].sum()):,} of {int(counts.sum()):,} positives)"
)

test.to_parquet(MODELS + "design_benchmark.parquet", index=False)

# --- precision at k, with the base rate as the random arm ------------------------------------------
rows = []
for domain, group in test[test.domain.isin(exam)].groupby("domain"):
    base = group.is_stabilising.mean()
    for k in BUDGETS:
        if len(group) < k:
            continue
        row = {"domain": domain, "k": k, "n": len(group), "随机（本域基础率）": base}
        for name, column in RANKINGS.items():
            picked = group.nlargest(k, column)
            row[name] = picked.is_stabilising.mean()
            row[f"{name}·实测均值"] = picked.ddg.mean()
        rows.append(row)
per_domain = pd.DataFrame(rows)

print(f"\n=== precision@k：挑出来的 k 个里，实测 ddG > +{STABILISING} 的比例（{len(exam)} 个域的中位数）===")
table = []
for k in BUDGETS:
    part = per_domain[per_domain.k == k]
    if part.empty:
        continue
    line = {"k": k}
    for name in ["随机（本域基础率）", *RANKINGS]:
        line[name] = round(float(part[name].median()), 3)
    table.append(line)
print(pd.DataFrame(table).to_string(index=False))

print("\n=== 挑出来的 k 个的实测 ddG 均值（kcal/mol，越大越稳）===")
table = []
for k in BUDGETS:
    part = per_domain[per_domain.k == k]
    if part.empty:
        continue
    line = {"k": k, "全域平均（对照）": round(float(test[test.domain.isin(exam)].ddg.mean()), 3)}
    for name in RANKINGS:
        line[name] = round(float(part[f"{name}·实测均值"].median()), 3)
    table.append(line)
print(pd.DataFrame(table).to_string(index=False))

# --- paired tests, per domain ----------------------------------------------------------------------
print(f"\n=== 配对检验（每个域一次，{len(exam)} 个域）===")
for k in BUDGETS:
    part = per_domain[per_domain.k == k]
    if part.empty:
        continue
    print(f"\nk = {k}")
    ours = part["我们的折叠能"].to_numpy()
    for name in [
        "随机（本域基础率）",
        "ESM-2 零样本",
        "保守性×埋藏（已发表的零参数基线）",
        "我们两个能量相加",
    ]:
        other = part[name].to_numpy()
        better, worse = int((ours > other).sum()), int((ours < other).sum())
        if better + worse == 0:
            print(f"  对 {name}: 每个域都相同")
            continue
        p = stats.wilcoxon(ours, other, zero_method="zsplit").pvalue
        print(
            f"  对 {name:<34} 我们 {np.median(ours):.3f} vs {np.median(other):.3f}  "
            f"更好 {better}/{len(ours)}（更差 {worse}）  p = {p:.1e}"
        )

print(f"\nwrote {MODELS}design_benchmark.parquet")
