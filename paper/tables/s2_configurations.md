### Table S2 · Leave-one-protein-out comparison of readout configurations

| What the readout may learn from                |   Proteins |   Held-out proteins |   Folding gap |   Functional gap |   Separation |   Both axes right |
|:-----------------------------------------------|-----------:|--------------------:|--------------:|-----------------:|-------------:|------------------:|
| published readout (9 proteins)                 |          9 |                  13 |         0.123 |            0.022 |        0.145 |                 8 |
| every protein with both readouts (16)          |         16 |                  13 |         0.119 |            0.024 |        0.143 |                 7 |
| shared variants (13), equal weight per protein |         13 |                  13 |         0.113 |            0.013 |        0.125 |                 7 |
| paired on shared variants (13)                 |         13 |                  13 |         0.101 |            0.015 |        0.116 |                 7 |
| shared variants (13) + ProteinGym activity     |         27 |                  13 |         0.087 |            0.022 |        0.109 |                 6 |

Chosen on training proteins only; the locked test set is never used to select a configuration.
