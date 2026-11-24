### Table S9 · Recovering two energies that are known, by how many proteins are measured both ways

|   Proteins measured both ways |   training loss |   Folding energy recovered |   Functional energy recovered |   Correlation between the two |   true correlation |   training proteins |
|------------------------------:|----------------:|---------------------------:|------------------------------:|------------------------------:|-------------------:|--------------------:|
|                             0 |           0.005 |                      0.968 |                         0.854 |                         0.201 |              0.482 |                  36 |
|                            12 |           0.005 |                      0.986 |                         0.842 |                         0.326 |              0.651 |                  12 |
|                            30 |           0.008 |                      0.978 |                         0.863 |                         0.022 |              0.313 |                  60 |

Sixty proteins of four hundred variants each, two energies drawn per variant and read out through the model's own folded and folded-and-functional functions, three seeds averaged. Recovery is Spearman against the energies that generated the data.
