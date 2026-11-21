### Table S2 · Leave-one-protein-out comparison of readout configurations

| What the readout may learn from       |   Proteins |   Held-out proteins |   Folding gap |   Functional gap |   Separation |   Both axes right |
|:--------------------------------------|-----------:|--------------------:|--------------:|-----------------:|-------------:|------------------:|
| every protein with both readouts (14) |         14 |                  11 |         0.143 |            0.036 |        0.179 |                 7 |
| paired 11, equal weight per protein   |         11 |                  11 |         0.142 |            0.026 |        0.168 |                 8 |
| paired on shared variants (11)        |         11 |                  11 |         0.122 |            0.03  |        0.152 |                 8 |
| published 9                           |          9 |                  11 |         0.128 |            0.024 |        0.151 |                 7 |
| paired 11 + ProteinGym activity       |         25 |                  11 |         0.095 |            0.038 |        0.133 |                 7 |

Chosen on training proteins only; the locked test set is never used to select a configuration.
