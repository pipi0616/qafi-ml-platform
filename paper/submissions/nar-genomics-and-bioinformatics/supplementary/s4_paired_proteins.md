### Table S4 · Held-out proteins measured both ways

| Protein   | Test                                          |   Variants |   Positions |   Matching energy |   The other energy |   ESM-2 log-odds |   p, matching energy vs ESM-2 |   Resamples won | p        |
|:----------|:----------------------------------------------|-----------:|------------:|------------------:|-------------------:|-----------------:|------------------------------:|----------------:|:---------|
| CYP2C9    | abundance ~ folding energy                    |       4421 |         464 |             0.617 |              0.455 |            0.613 |                         0.413 |           1     | < 0.0005 |
| CYP2C9    | activity beyond abundance ~ functional energy |       4421 |         464 |             0.255 |              0.237 |            0.339 |                         1     |           0.742 | 0.258    |
| G6PD      | abundance ~ folding energy                    |       8217 |         505 |             0.491 |              0.342 |            0.388 |                         0     |           1     | < 0.0005 |
| G6PD      | activity beyond abundance ~ functional energy |       8217 |         505 |             0.554 |              0.385 |            0.61  |                         1     |           1     | < 0.0005 |
| CRX       | abundance ~ folding energy                    |        974 |          55 |             0.614 |              0.399 |            0.497 |                         0.009 |           1     | < 0.0005 |
| CRX       | activity beyond abundance ~ functional energy |        974 |          55 |             0.438 |              0.108 |            0.45  |                         0.658 |           1     | < 0.0005 |

The last column tests the matching energy against the other energy, which is a question about coherence. The ESM-2 columns answer the separate question of accuracy: on the folding axis our energy is ahead on all three but significantly on two, and on the functional axis ESM-2 is ahead on all three. Both p-values resample whole positions.
