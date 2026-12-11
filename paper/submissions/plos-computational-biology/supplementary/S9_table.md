### S9 Table · Recovering two energies that are known, on proteins the fit never saw

| Regime        |   Proteins measured both ways |   Training loss |   Folding energy recovered |   Functional energy recovered |   Correlation between the two |   Correlation in the truth |   Training proteins |
|:--------------|------------------------------:|----------------:|---------------------------:|------------------------------:|------------------------------:|---------------------------:|--------------------:|
| sparse        |                             0 |           0.002 |                      0.964 |                         0.848 |                         0.37  |                      0.651 |                  12 |
| sparse        |                            12 |           0.005 |                      0.986 |                         0.842 |                         0.326 |                      0.651 |                  12 |
| well supplied |                             0 |           0.007 |                      0.973 |                         0.86  |                         0.033 |                      0.313 |                  60 |
| well supplied |                            30 |           0.008 |                      0.978 |                         0.863 |                         0.022 |                      0.313 |                  60 |

One network with two heads maps features to both energies; each protein's assay type decides which readout its rows pass through; recovery is Spearman against the energies that generated the data, on twenty proteins the fit never saw. Three seeds averaged. The well-supplied regime is 60 training proteins of 300 variants, the sparse one 12 of 150. The truth's own collinearity differs between the regimes, so the two are not comparable with one another -- each is read against its own zero-paired row.
