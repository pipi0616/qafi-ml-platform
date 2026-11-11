"""The data contracts of the target-to-design pipeline: one table spec per stage boundary.

The pipeline has three stages, and the only thing they share is a table:

    proteins  --[1 targets]-->  targets  --[2 pockets]-->  pockets  --[3 molecules]-->  molecules
                                                                                            |
                                                                              designs <-----+

A stage may be a stub today and a trained model next month; what may not change is the table it
hands over. Every spec below is therefore the real interface, and ``TableSpec.validate`` is run on
the way out of each stage, so an implementation that drifts from the contract fails at the boundary
instead of three stages later.

Nothing here does science. A spec fixes column names, dtypes, the primary key, units and the
direction of every score (higher better or lower better) -- the things that silently break a
pipeline when two people fill two stages.

Conventions that hold everywhere:

  * ``uniprot_id`` is the only protein identifier. No gene symbols: they are ambiguous and change.
  * positions are 1-based positions in the UniProt sequence, never residue numbers read off a PDB
    file. A stage that works on a structure maps them back before it returns.
  * ``target_score``, ``qed`` are higher-is-better; ``dock_score``, ``sa_score`` are
    lower-is-better. Both kinds exist on purpose, because that is how the fields report them, so the
    direction is part of every column's meaning.
  * the protein block (``uniprot_id``, ``sequence``, ``structure_path``) travels with the tables that
    need it, so each stage can be re-run from its own input table alone, in another process, without
    re-reading the proteome.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd

MODALITIES = ("inhibitor", "degrader", "unknown")
"""The three answers stage 2 is allowed to give. ``unknown`` is a real answer, not a failure: it is
what an honest modality call returns when the evidence does not separate the two."""

AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass(frozen=True)
class Column:
    """One column of a stage boundary: its name, dtype, what it means, and what makes it valid."""

    name: str
    dtype: str  # the pandas dtype the column is coerced to: str, float64, int64, bool, object
    meaning: str
    rule: str = ""  # what validate() enforces beyond the dtype, in words
    nullable: bool = False
    check: Callable[[pd.Series], pd.Series] | None = None  # returns a boolean mask of valid rows


@dataclass(frozen=True)
class TableSpec:
    """One stage boundary. ``validate`` is the gate; ``describe`` prints the contract."""

    name: str
    produced_by: str
    key: tuple[str, ...]
    columns: tuple[Column, ...]

    @property
    def names(self) -> list[str]:
        return [c.name for c in self.columns]

    def empty(self) -> pd.DataFrame:
        """An empty frame with the right columns and dtypes, so an empty stage still type-checks."""
        return pd.DataFrame({c.name: pd.Series([], dtype=c.dtype) for c in self.columns})

    def describe(self) -> pd.DataFrame:
        """The contract as a table, for the notebook."""
        return pd.DataFrame(
            [
                {
                    "表": self.name,
                    "列": c.name,
                    "类型": c.dtype,
                    "键": "✓" if c.name in self.key else "",
                    "可空": "✓" if c.nullable else "",
                    "含义": c.meaning,
                    "校验": c.rule,
                }
                for c in self.columns
            ]
        )

    def validate(self, df: pd.DataFrame, *, allow_extra: bool = False) -> pd.DataFrame:
        """Check ``df`` against this spec and return it with the contract's columns, in order.

        Raises ``ValueError`` on a missing or unexpected column, a dtype that will not coerce, a null
        in a non-nullable column, a duplicated key, or a row that fails a column's own check.
        """
        if not isinstance(df, pd.DataFrame):
            raise ValueError(f"{self.name}: expected a DataFrame, got {type(df).__name__}")
        missing = [n for n in self.names if n not in df.columns]
        if missing:
            raise ValueError(f"{self.name}: missing column(s) {missing}")
        extra = [n for n in df.columns if n not in self.names]
        if extra and not allow_extra:
            raise ValueError(f"{self.name}: unexpected column(s) {extra} (pass allow_extra=True to keep)")

        out = df[self.names + extra].copy() if allow_extra else df[self.names].copy()
        for c in self.columns:
            if c.dtype != "object":
                try:
                    out[c.name] = out[c.name].astype(c.dtype)
                except (TypeError, ValueError) as exc:
                    raise ValueError(f"{self.name}.{c.name}: will not coerce to {c.dtype} -- {exc}") from exc
            if not c.nullable and out[c.name].isna().any():
                n = int(out[c.name].isna().sum())
                raise ValueError(f"{self.name}.{c.name}: {n} null value(s) in a non-nullable column")
            if c.check is not None and len(out):
                ok = c.check(out[c.name]).fillna(False) if c.nullable else c.check(out[c.name])
                if not bool(np.asarray(ok).all()):
                    bad = out.loc[~np.asarray(ok, dtype=bool), c.name].head(3).tolist()
                    raise ValueError(f"{self.name}.{c.name}: {c.rule or 'failed check'}; e.g. {bad}")
        if self.key and out.duplicated(list(self.key)).any():
            raise ValueError(f"{self.name}: duplicated key {list(self.key)}")
        return out


def _between(lo: float, hi: float) -> Callable[[pd.Series], pd.Series]:
    return lambda s: s.between(lo, hi)


def _is_sequence(s: pd.Series) -> pd.Series:
    """A protein sequence: non-empty, only the 20 standard one-letter codes."""
    return s.map(lambda v: bool(v) and set(str(v)).issubset(AMINO_ACIDS))


def _is_positions(s: pd.Series) -> pd.Series:
    """A non-empty list of 1-based positions. Accepts list, tuple and numpy array: a list column
    comes back from parquet as a numpy array, so the contract cannot insist on ``list``."""
    return s.map(
        lambda v: (
            isinstance(v, Sequence | np.ndarray)
            and not isinstance(v, str)
            and len(v) > 0
            and all(int(x) >= 1 for x in v)
        )
    )


# --- stage 1: which proteins are worth attacking ------------------------------------------------

PROTEINS = TableSpec(
    name="proteins",
    produced_by="入口（蛋白组）",
    key=("uniprot_id",),
    columns=(
        Column("uniprot_id", "str", "UniProt accession，全管线唯一的蛋白标识", "非空、唯一"),
        Column("sequence", "str", "氨基酸序列（单字母）", "只含 20 种标准氨基酸", check=_is_sequence),
        Column(
            "structure_path",
            "str",
            "该蛋白的结构文件路径（AlphaFold PDB）；没有就是空",
            "空值允许，缺结构的蛋白后面两块会降级处理",
            nullable=True,
        ),
    ),
)

TARGETS = TableSpec(
    name="targets",
    produced_by="① score_targets",
    key=("uniprot_id",),
    columns=(
        Column("uniprot_id", "str", "同上", "非空、唯一"),
        Column("sequence", "str", "原样透传，② 要用", "只含 20 种标准氨基酸", check=_is_sequence),
        Column("structure_path", "str", "原样透传，②③ 要用", "空值允许", nullable=True),
        Column(
            "target_score",
            "float64",
            "这个蛋白值得当靶点的程度，0–1，越大越值得",
            "落在 [0,1]",
            check=_between(0.0, 1.0),
        ),
        Column(
            "rank",
            "int64",
            "按 target_score 从大到小排名，1 最优",
            "≥ 1（① 的出口是 1..N 连续，过闸门后只剩前几名）",
            check=lambda s: s >= 1,
        ),
    ),
)

# --- stage 2: where to bind, and with what kind of drug -----------------------------------------

POCKETS = TableSpec(
    name="pockets",
    produced_by="② find_pockets",
    key=("uniprot_id", "pocket_id"),
    columns=(
        Column("uniprot_id", "str", "同上", "非空"),
        Column("structure_path", "str", "③ 对接要用的结构", "空值允许", nullable=True),
        Column("pocket_id", "str", "同一蛋白内口袋编号，如 P1", "蛋白内唯一"),
        Column(
            "pocket_residues",
            "object",
            "口袋由哪些残基围成：UniProt 序列位置（1-based）的列表",
            "非空列表，元素 ≥ 1；不是 PDB 残基号",
            check=_is_positions,
        ),
        Column(
            "modality",
            "str",
            "建议的药物类型：占位抑制剂 / 降解剂 / 判不了",
            f"取值必须属于 {MODALITIES}",
            check=lambda s: s.isin(MODALITIES),
        ),
        Column("modality_evidence", "str", "这个 modality 是凭什么判的（一句话，可追溯）", "非空"),
    ),
)

# --- stage 3: which molecule to try -------------------------------------------------------------

MOLECULES = TableSpec(
    name="molecules",
    produced_by="③ design_molecules",
    key=("molecule_id",),
    columns=(
        Column("uniprot_id", "str", "这个分子打的靶点", "非空"),
        Column("pocket_id", "str", "打的是哪个口袋", "非空"),
        Column("molecule_id", "str", "候选分子标识", "全表唯一"),
        Column("smiles", "str", "分子结构（SMILES 字符串）", "非空"),
        Column("dock_score", "float64", "对接打分，kcal/mol，**越负越好**", "≤ 0", check=lambda s: s <= 0),
        Column("qed", "float64", "药物相似性 QED，0–1，越大越像药", "落在 [0,1]", check=_between(0.0, 1.0)),
        Column(
            "sa_score",
            "float64",
            "合成难度 SA score，1–10，**越小越容易合成**",
            "落在 [1,10]",
            check=_between(1.0, 10.0),
        ),
        Column(
            "logp",
            "float64",
            "亲脂性 logP（油水分配），经验上 1–3 合适",
            "落在 [-10,10]",
            check=_between(-10.0, 10.0),
        ),
        Column("lipinski_pass", "bool", "是否满足 Lipinski 五规则（口服小分子的经验门槛）", "布尔"),
    ),
)

# --- the product: one row per (target, candidate molecule) --------------------------------------

DESIGNS = TableSpec(
    name="designs",
    produced_by="final_table（①②③ 的连接）",
    key=("molecule_id",),
    columns=(
        Column("uniprot_id", "str", "靶点", "非空"),
        Column("target_score", "float64", "来自 ①", "落在 [0,1]", check=_between(0.0, 1.0)),
        Column("rank", "int64", "来自 ①", "≥ 1", check=lambda s: s >= 1),
        Column("pocket_id", "str", "来自 ②", "非空"),
        Column("modality", "str", "来自 ②", f"属于 {MODALITIES}", check=lambda s: s.isin(MODALITIES)),
        Column("molecule_id", "str", "来自 ③", "唯一"),
        Column("smiles", "str", "来自 ③", "非空"),
        Column("dock_score", "float64", "来自 ③，越负越好", "≤ 0", check=lambda s: s <= 0),
        Column("qed", "float64", "来自 ③，越大越好", "落在 [0,1]", check=_between(0.0, 1.0)),
        Column("sa_score", "float64", "来自 ③，越小越好", "落在 [1,10]", check=_between(1.0, 10.0)),
        Column("logp", "float64", "来自 ③", "落在 [-10,10]", check=_between(-10.0, 10.0)),
        Column("lipinski_pass", "bool", "来自 ③", "布尔"),
    ),
)

ALL_SPECS = (PROTEINS, TARGETS, POCKETS, MOLECULES, DESIGNS)


def contracts_table() -> pd.DataFrame:
    """Every spec's columns in one frame -- the chapter's first output."""
    return pd.concat([s.describe() for s in ALL_SPECS], ignore_index=True)
