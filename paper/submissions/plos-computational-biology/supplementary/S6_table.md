### S6 Table · The numbers parsed from a notebook's output rather than re-derived by the tests

| Number                             | What it is                                               | Notebook                 |     Value | Line of output it is read from                                               |
|:-----------------------------------|:---------------------------------------------------------|:-------------------------|----------:|:-----------------------------------------------------------------------------|
| pockets_beating_esm2               | drug pockets our functional energy ranks ahead of ESM-2  | 14d_site_map.ipynb       |    19     | 功能代价比 ESM-2 单分数把口袋排得更靠前的：19 / 21，符号检验 p = 0.0001      |
| pockets_compared_with_esm2         | pockets compared against ESM-2 in that test              | 14d_site_map.ipynb       |    21     | 功能代价比 ESM-2 单分数把口袋排得更靠前的：19 / 21，符号检验 p = 0.0001      |
| mega_test_mutations                | mutations in the published mega-scale test set           | 14a_stability_kcal.ipynb | 28172     | 考试集: 28,172 个突变 / 28 个结构域 · 符号用 Tsuboyama 约定                  |
| mega_test_domains                  | domains in that test set                                 | 14a_stability_kcal.ipynb |    28     | 考试集: 28,172 个突变 / 28 个结构域 · 符号用 Tsuboyama 约定                  |
| stability_baseline_median          | zero-parameter baseline, median Spearman per domain      | 14a_stability_kcal.ipynb |     0.582 | 0    埋藏 × 保守性（零参数基线）     0.442    0.515            0.582    NaN  |
| stability_baseline_spearman        | zero-parameter baseline, pooled Spearman                 | 14a_stability_kcal.ipynb |     0.442 | 0    埋藏 × 保守性（零参数基线）     0.442    0.515            0.582    NaN  |
| stability_ours_median              | our decontaminated model, median Spearman per domain     | 14a_stability_kcal.ipynb |     0.759 | 2  我们的（干净版，218 个结构域）     0.681    0.711            0.759  0.744 |
| stability_ours_spearman            | our decontaminated model, pooled Spearman                | 14a_stability_kcal.ipynb |     0.681 | 2  我们的（干净版，218 个结构域）     0.681    0.711            0.759  0.744 |
| stability_ours_rmse                | our decontaminated model, RMSE in kcal/mol               | 14a_stability_kcal.ipynb |     0.744 | 2  我们的（干净版，218 个结构域）     0.681    0.711            0.759  0.744 |
| stability_ours_comparable_rmse     | our comparably trained model, RMSE in kcal/mol           | 14a_stability_kcal.ipynb |     0.736 | 1  我们的（可比版，270 个结构域）     0.691    0.723            0.764  0.736 |
| stability_ours_comparable_median   | our comparably trained model, median Spearman per domain | 14a_stability_kcal.ipynb |     0.764 | 1  我们的（可比版，270 个结构域）     0.691    0.723            0.764  0.736 |
| stability_ours_comparable_spearman | our comparably trained model, pooled Spearman            | 14a_stability_kcal.ipynb |     0.691 | 1  我们的（可比版，270 个结构域）     0.691    0.723            0.764  0.736 |

Every other number in the paper is recomputed from a stored artefact whenever the registry is rebuilt, or quoted from a named published table. These are reproducible by re-running the notebook named, which takes hours, and are the softest numbers in the paper. The notebooks print in Chinese, and each line is quoted exactly as recorded so that it can be found there.
