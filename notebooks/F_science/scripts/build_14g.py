"""Builds notebooks/F_science/14g_paired_data_ceiling.ipynb.

The computation lives in the scripts beside this one; the notebook explains the chapter and reads their
output, so re-running it costs seconds rather than an afternoon of fitting.
"""

from __future__ import annotations

import json
from pathlib import Path

NOTEBOOK = Path("notebooks/F_science/14g_paired_data_ceiling.ipynb")


def md(text: str) -> dict:
    return {"cell_type": "markdown", "metadata": {}, "source": text.strip().splitlines(keepends=True)}


def code(text: str) -> dict:
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": text.strip().splitlines(keepends=True),
    }


CELLS = [
    md(
        """
# 14g · 双测数据的天花板

## 这一章回答的问题

第 14c 章把两个能量分开,靠的是**同一个蛋白既测过蛋白含量、又测过活性**。只测活性的实验分不开
"没折叠好"和"折叠好了但不干活",所以读数层只在这类蛋白上拟合。当时训练集里有 9 个,那一章的
结论也写得很直白:九个蛋白是这个方法的瓶颈,补上更多配对数据是最该做的事。

这一章去把那句话量出来。问题有三层:

公开数据里到底还有多少个这样的蛋白;补进来之后分解有没有变好;以及如果没变好,是数据不够还是
方法已经到顶。

## 为什么它值得单独一章

"补更多数据就会更好"是论文里最常见的一句没人验的话。它便宜、听起来合理,而且一旦写进"未来工作"
就没人回头查。这一章把它当成一个可以失败的预测来做。
"""
    ),
    md(
        """
## 做法和顺序

计算在 `scripts/` 里,按下面的顺序跑过一遍,这个笔记本只读结果:

| 脚本 | 做什么 |
|---|---|
| `paired_census.py` | 把 MaveDB 全库的元数据读出来,找出两种读出都有的人类蛋白 |
| `paired_extract.py` | 取这些蛋白的分数文件,变体映射到 UniProt 编号 |
| `paired_prepare.py` | 按表型语义筛实验,定每个实验的方向 |
| `paired_features.py` | 给新蛋白算特征和残基向量,并和训练表对账 |
| `paired_cv.py` | 留一配对蛋白交叉验证,选配置 |
| `paired_train.py` | 训练并对考试集打分 |
| `paired_train_pg.py` | 加入 ProteinGym 活性实验的那一版 |
| `galpern_headtohead.py` | 和另一种双能量方法的对照 |
"""
    ),
    code(
        """
import os
from pathlib import Path

import pandas as pd

ROOT = next(p for p in [Path.cwd(), *Path.cwd().parents] if (p / "pyproject.toml").exists())
os.chdir(ROOT)
import sys

sys.path.insert(0, "notebooks/F_science/scripts")
import paired_figures as figures  # noqa: E402

OUT = Path("data/mavedb_paired")
pd.set_option("display.width", 200)
pd.set_option("display.max_colwidth", 60)
"""
    ),
    md(
        """
## 一 · 全库普查

MaveDB 的官方整库下载钉在 `config/sources.toml` 里。库里有 2,777 个分数集,留下人类、现行(没有被
新版本取代)、编码蛋白、而且能映射到 UniProt 的,得到 748 个,落在 455 个蛋白上。

每个分数集算丰度型还是活性型,用的是第 14c 章那条规则:标题里出现 VAMP-seq、abundance、surface
expression 这类词的,读的是细胞里还剩多少蛋白,也就是只看折叠;其余的读的是蛋白干不干活。
"""
    ),
    code(
        """
sets = pd.read_parquet(OUT / "score_sets.parquet")
candidates = pd.read_parquet(OUT / "candidates.parquet")
census = (
    sets.groupby(["data_kind", "kind"])
    .agg(分数集=("urn", "size"), 蛋白=("uniprot_id", "nunique"))
    .reset_index()
    .rename(columns={"data_kind": "来源", "kind": "读出"})
)
census
"""
    ),
    code(
        """
per_protein = candidates.groupby(["uniprot_id", "kind"]).size().unstack(fill_value=0)
print(f"两种读出都有的人类蛋白: {len(per_protein)} 个")
per_protein.sort_values("activity", ascending=False).head(23)
"""
    ),
    md(
        """
## 二 · 什么才算一次"活性"测量

23 个蛋白是元数据给的上限,不是能用的数量。把每个实验实际测的表型看一遍之后,有几类必须去掉,
理由和模型表现无关,是表型本身不对:

有一个分数集是**别人训练的预测器输出**,和真实验一起存在库里(F9 的 "predictor scores",描述写明
"Predictor trained on MultiSTEP assays")。把它当测量会让模型去拟合另一个模型。

有两个分数集把**丰度和活性合并成一列**(NUDT15 和 TSC2 的 combined scores),合并之后哪个能量该看
它都说不清。

TDP-43 的两个分数集测的是**毒性**:分数越高越毒,是增益型表型,不是"功能还在"。G6PD 有一个是
**无选择的对照臂**。胰岛素受体有两个是**抗体表位结合**,原文里当表面展示的对照用。

还有一处是库里的词表不全:**"trafficking" 和 "membrane proximity" 不在丰度词表里**,所以 rhodopsin
那两个"表面免疫染色"和"膜邻近"实验被当成了活性。它们问的是蛋白有没有折叠好并到位,和同一个蛋白
第三个叫 "surface expression" 的实验是同一种读出。这条已经改进 `qafi_core.energy` 的词表,并加了
单元测试;现有 79 个训练用分数集里没有标题带这些词的,所以已发表的数字不受影响。
"""
    ),
    code(
        """
stats = pd.read_parquet(OUT / "set_stats.parquet")
orientation = pd.read_parquet(OUT / "orientation.parquet")
excluded = orientation[orientation.excluded_because.notna()]
excluded[["urn", "uniprot_id", "title", "excluded_because"]].reset_index(drop=True)
"""
    ),
    md(
        """
## 三 · 方向

一个分数集的分数越高是"功能还在"还是"功能坏了",库里不写。有终止密码子变体的实验自己就能定:
终止变体应该落在坏的那一端。没有的,拿**同一个蛋白另一个已经定好方向的实验**在共享变体上求相关,
看符号。两样都没有的直接丢——胰岛素受体那五个实验因此全部出局,它们是本次调查里最肥的一个配对
蛋白(每个实验一万四千个变体),这就是不猜方向的代价。

顺手量了一条看起来免费的捷径:损失型实验应该是"一大堆接近中性的变体加一条受损的尾巴",所以分布
的偏度就该给出方向。拿所有有锚点的分数集去检验它,**错 1/8**,而且错得有规律:在大多数变体都有害
的实验里,主峰本来就在受损端,尾巴指向反面。这条规则因此没有用在任何一个分数集上。
"""
    ),
    code(
        """
anchored = orientation[orientation.sign.notna() & orientation.skew_sign.notna()]
agree = (anchored.sign == anchored.skew_sign)
print(f"偏度规则和锚点一致: {int(agree.sum())}/{len(anchored)} = {agree.mean():.1%}")
anchored.loc[~agree, ["uniprot_id", "title", "sign", "skew_sign"]].reset_index(drop=True)
"""
    ),
    md(
        """
## 四 · 什么才算"配对"

这一步改了判据,而且是整章最要紧的一处。

可识别性来自**同一个变体被两种方式测过**:丰度实验把它的折叠代价钉住,活性实验再显示功能在此之上
还花了多少。"这个蛋白有两种实验"不等于这件事成立——两个实验可以覆盖完全不同的区段。SRC 正是
这样:丰度实验测的是一个小结构域,活性实验测的是催化域和 SH4,**共享变体为零**。

所以一个蛋白算配对,要求至少 500 个变体同时带两种读出。这是把论证本身写成判据,不是对着结果调
出来的阈值。按这条看,新找到的蛋白里真正配对的只有 MLH1 和 PSD95 的 PDZ3 结构域;RAF1 只有 234 个
共享变体,KCNH2 只有 75 个(它的 patch clamp 实验总共才 89 个变体)。

**公开数据的天花板因此是:9 个变成 11 个。**
"""
    ),
    code(
        """
shared = pd.read_parquet(OUT / "cv_folds.parquet").drop_duplicates("protein")[["protein", "variants"]]
new_rows = pd.read_parquet(OUT / "new_features.parquet")
shared["新找到的"] = shared.protein.isin(new_rows.uniprot_id.unique())
shared.sort_values("variants", ascending=False).rename(
    columns={"protein": "蛋白", "variants": "两种读出都有的变体数"}
).reset_index(drop=True)
"""
    ),
    md(
        """
## 五 · 配置怎么选,以及为什么不能看考试

第一次做这个实验时,我把所有"两种读出都有"的蛋白都加进去,分解反而**略微变差**。这时有一个很容易
犯的错:回头去看 KRAS 的结果,挑一个表现好的配置。那样做会把锁定的考试集变成选择集,整章的验证
就废了。

所以选择只在训练侧做:**留一配对蛋白交叉验证**。每一折把一个配对蛋白整个拿出训练集,在它的共享
变体上问两件事——折叠能是不是比功能能更贴近丰度测量,功能能是不是比折叠能更贴近"活性扣掉丰度
之后剩下的那部分"。两个差值相加作为这一折的分离度。每折一个种子,因为这里要选的是配置而不是
报告数字。
"""
    ),
    code(
        """
configurations = pd.read_parquet(OUT / "cv_configurations.parquet")
configurations.round(3)
"""
    ),
    code(
        """
from scipy import stats as st

folds = pd.read_parquet(OUT / "cv_folds.parquet")
wide = folds.pivot(index="protein", columns="configuration", values="separation")
base = "published 9"
rows = []
for name in wide.columns:
    if name == base:
        continue
    diff = (wide[name] - wide[base]).dropna()
    rows.append(
        {
            "配置": name,
            "比已发表的九个好多少": diff.mean(),
            "在几个蛋白上更好": f"{int((diff > 0).sum())}/{len(diff)}",
            "Wilcoxon p": st.wilcoxon(diff).pvalue,
        }
    )
comparison = pd.DataFrame(rows).sort_values("比已发表的九个好多少", ascending=False)
print(
    f"蛋白之间的分离度本身就差很多: 标准差 {wide[base].std():.3f}, "
    f"范围 {wide[base].min():.3f} 到 {wide[base].max():.3f}"
)
comparison.round(3)
"""
    ),
    md(
        """
五个配置的平均分离度落在 0.13 到 0.18 之间,**没有一个显著好于已发表的九个**(最好的那个 Wilcoxon
p = 0.12)。而同一个配置在不同蛋白之间的波动是 ±0.12,比配置之间的差距大一个量级。

把这件事说清楚:不是"加数据有害",而是**在这个数据量下,读出层学哪些蛋白,对分解好坏的影响量不
出来**。
"""
    ),
    code(
        """
figures.configuration_comparison()
"""
    ),
    md(
        """
## 六 · 考试,只打一次

交叉验证选出来的配置是"所有两种读出都有的蛋白(14 个)"。按先定的规矩,拿它和已发表的九个一起对
考试集打一次分,然后照实报。

考题是四个锁定在考试侧、而且两种方式都测过的蛋白。KRAS 有 Weng 等人 2024 年按 kcal/mol 报的七个
自由能(折叠,加上和六个伙伴的结合);CYP2C9、G6PD 和 CRX 用的是丰度实验与活性实验,功能那一侧
取活性扣掉丰度之后的残差。CRX 是这次调查新找出来的,已发表的模型没有在它上面测过。

表里一共三个模型:已发表的九个蛋白;交叉验证选出来的十四个;以及在十四个之上再加
ProteinGym 十四个只测活性的蛋白的那一版(下面记作加了活性数据的那个)。第三个不是用来选的,
它针对的是另一件事——功能那一侧的绝对准确度,而不是两个能量分不分得开。
"""
    ),
    code(
        """
kras = pd.concat(
    [pd.read_parquet(OUT / "kras_comparison.parquet"), pd.read_parquet(OUT / "kras_comparison_pg.parquet")]
)
kras.round(3)
"""
    ),
    code(
        """
summary = pd.concat(
    [pd.read_parquet(OUT / "model_comparison.parquet"), pd.read_parquet(OUT / "model_comparison_pg.parquet")]
)
summary.round(3)
"""
    ),
    code(
        """
paired_test = pd.concat(
    [
        pd.read_parquet(OUT / "paired_test_comparison.parquet"),
        pd.read_parquet(OUT / "paired_test_comparison_pg.parquet"),
    ]
)
paired_test.round(3)
"""
    ),
    code(
        """
figures.held_out_proteins("9")
"""
    ),
    md(
        """
考试的结果有两面,都要说。

**已发表的九个仍然是最好的那个配置。** 在 KRAS 上它七个方向全对、六个在按位置重抽后显著;
加到 14 个之后只剩四个显著,两个能量之间的相关从 0.651 升到 0.673(越低越说明分得开)。交叉验证
选出来的配置,在考试上并没有赢——这正是为什么选择不能在考试上做。

**CRX 是一个干净的新证据。** 丰度那一侧折叠能 0.613 对功能能 0.405,功能那一侧
**0.435 对 0.112**,两项按位置重抽都是 100%、p < 0.001。它是四个留出蛋白里功能轴分得最开的一个。
加上它,留出配对蛋白的成绩是折叠轴 4/4 显著、功能轴 3/4(CYP2C9 那一侧 0.253 对 0.237,差距不显著,
和已发表的记录一致)。

**加了活性数据的那一版,功能那一侧确实好一点。** 它在 KRAS 上同样是七个方向全对、六个显著,
结合的中位数从 0.312 升到 0.323,CRX 的功能侧从 0.435 升到 0.458,G6PD 从 0.563 升到 0.583。
升幅不大,而且仍然低于 ESM-2 单分数在结合上的 0.362——第 14c 章那条"我们不声称在单个测量上更准"
的限制没有被推翻。值得记的一点是,这一版在交叉验证里是五个配置里最差的,在考试上却是最好的之一:
训练侧的分离度指标预测不了考试,这本身说明可选择的信号有多弱。
"""
    ),
    md(
        """
## 七 · 和另一种双能量方法的对照

Galpern 等人也把突变代价拆成折叠和一项"dark"能量,并公开了 80 个癌症基因的预计算结果。之前的对照
只在 KRAS 上做过:他们的折叠轴更好(0.416 对 0.368),他们的 dark 能量完全没抓到结合。

他们覆盖的基因里还有四个是我们锁定考试侧、而且有测量数据的蛋白:EP300 和 PBRM1 有丰度实验,
TP53 和 SPOP 有活性实验。把 KRAS 那一次扩成五个蛋白。

要带的限制:没有同一个蛋白的丰度数据时,活性测量看到的是折叠和功能的乘积,所以 TP53 和 SPOP 比的
是准确度,不是分离度。
"""
    ),
    code(
        """
galpern = pd.read_parquet(OUT / "galpern_comparison_9.parquet")
galpern.round(3)
"""
    ),
    code(
        """
figures.galpern("9")
"""
    ),
    md(
        """
结果比单个蛋白那次清楚得多,而且两个方向都要说。

**功能那一侧,10 个活性/结合实验我们全赢**:我们的功能能中位数 0.349,他们的 dark 能量 0.051,
而且在五个蛋白上它都在噪声附近甚至反号(−0.18 到 +0.13)。他们的分解是无监督的——用进化代价减去
物理折叠能,没有任何实验数据去钉那个差值是不是"功能";我们的功能能是被实测活性直接监督出来的。

**折叠那一侧,之前那句让步只是单蛋白的偶然。** KRAS 上他们确实更好(0.416 对 0.368),但在
EP300(0.354 对 0.330)和 PBRM1(0.626 对 0.604)上我们更好,三场里二比一。所以"他们的折叠轴更准"
这句话不能照搬,正确的说法是两边折叠轴相当,差别在蛋白之间翻来翻去。

要带的限制仍然在:TP53 和 SPOP 没有同一个蛋白的丰度数据,所以那几行比的是准确度不是分离度;而且
p53 上我们自己的折叠能(0.646)比功能能(0.619)还高,这正是活性实验同时看到折叠的表现。
"""
    ),
    md(
        """
## 八 · 这一章确立了什么

**公开数据的天花板是可以数出来的,而且很低。** MaveDB 全库 2,777 个分数集里,人类、现行、两种读出
都有、且同一批变体两种都测过的蛋白,一共 11 个。已发表的模型用了 9 个。所以"补更多配对数据"这条
路,在公开数据里只剩两个蛋白的余量——这不是一句谦辞,是一个数字。

**补上那两个蛋白,分解没有变好。** 五种配置在留一交叉验证下没有显著差别(最好 p = 0.12),蛋白之间
的波动比配置之间的差距大一个量级。把 ProteinGym 的活性实验也加进来(多 14 个只测活性的蛋白)同样
不改善分离,但它让功能那一侧的准确度小幅上升(结合中位数 0.312 → 0.323),而且在考试上保住了
七个方向全对、六个显著。

**多了一个留出验证蛋白,而且是功能轴最干净的一个。** CRX 两侧都显著,功能侧 0.435 对 0.112。

**和另一种双能量方法的对照从 1 个蛋白扩到 5 个,结论反而更强。** 功能那一侧 10 比 0 全赢;折叠
那一侧原本"他们更好"的让步,在三个折叠测量上变成二比一在我们这边,应当改写成"两边相当"。

**顺带修了四处数据问题**:库里的丰度词表漏了 trafficking 和 membrane proximity;三个增益型表型实验
(Aβ42 聚集、两个 MPL 致癌转化)一直按损失型在用;一个分数集其实是别人模型的输出;模型缓存读回来
之后不能打分(设备不一致),以及缓存按模块默认尺寸重建网络的 bug。这四处都有单元测试钉住。

## 没有确立什么

这一章不能说"方法已经到顶"。它只能说在现有公开数据的量级上,读出层的训练蛋白集合不是可测的
瓶颈。真正能回答这个问题的是新的双轴实验:同一个库同时测丰度和活性,像 ddPCA 那样。那是湿实验,
不是数据工程。

也不能说 14 个蛋白的配置更差。它在考试上更差,但差距同样在噪声范围内;正确的说法是两者分不出来,
而已发表的那个配置更简单,所以留着它。
"""
    ),
]


def main() -> None:
    notebook = {
        "cells": CELLS,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.12"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    NOTEBOOK.write_text(json.dumps(notebook, ensure_ascii=False, indent=1))
    print(f"wrote {NOTEBOOK} with {len(CELLS)} cells")


if __name__ == "__main__":
    main()
