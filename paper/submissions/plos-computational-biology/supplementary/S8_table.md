### S8 Table · Drug pockets against a spatially matched null

| Pocket                | Kind        |   Residues |   Pocket percentile |   Median patch percentile |   Patches compared |   p, against patches |   p, residue-level test |
|:----------------------|:------------|-----------:|--------------------:|--------------------------:|-------------------:|---------------------:|------------------------:|
| PARP1 · olaparib      | active site |         12 |               0.038 |                     0.464 |               1014 |                0.005 |                   0     |
| DPP4 · sitagliptin    | active site |         12 |               0.064 |                     0.473 |                766 |                0.029 |                   0.003 |
| PDE5A · sildenafil    | active site |          4 |               0.065 |                     0.474 |                875 |                0.027 |                   0.001 |
| BRAF · vemurafenib    | active site |         11 |               0.072 |                     0.446 |                766 |                0.02  |                   0     |
| HMGCR · atorvastatin  | active site |         16 |               0.074 |                     0.457 |                888 |                0.03  |                   0     |
| ESR1 · raloxifene     | active site |         13 |               0.097 |                     0.467 |                595 |                0.044 |                   0     |
| BTK · ibrutinib       | active site |         13 |               0.109 |                     0.452 |                659 |                0.041 |                   0     |
| EGFR · erlotinib      | active site |         10 |               0.119 |                     0.43  |               1210 |                0.039 |                   0     |
| TTR · tafamidis       | active site |          5 |               0.156 |                     0.449 |                147 |                0.082 |                   0.004 |
| DHFR · methotrexate   | active site |         10 |               0.16  |                     0.441 |                187 |                0.064 |                   0.001 |
| CDK6 · palbociclib    | active site |          8 |               0.216 |                     0.465 |                326 |                0.129 |                   0.002 |
| F10 · rivaroxaban     | active site |         13 |               0.242 |                     0.424 |                488 |                0.178 |                   0.002 |
| PPARG · rosiglitazone | active site |          7 |               0.295 |                     0.469 |                505 |                0.307 |                   0.047 |
| DHODH · teriflunomide | active site |         10 |               0.319 |                     0.485 |                395 |                0.299 |                   0.025 |
| CA2 · acetazolamide   | active site |         15 |               0.373 |                     0.483 |                260 |                0.354 |                   0.018 |
| MAOB · safinamide     | active site |          7 |               0.429 |                     0.49  |                520 |                0.425 |                   0.196 |
| MEK1 · cobimetinib    | allosteric  |         11 |               0.043 |                     0.453 |                393 |                0.01  |                   0     |
| CASR · cinacalcet     | allosteric  |         10 |               0.238 |                     0.439 |               1078 |                0.188 |                   0.001 |
| CFTR · ivacaftor      | allosteric  |          5 |               0.277 |                     0.482 |               1480 |                0.226 |                   0.228 |
| IDH2 · enasidenib     | allosteric  |          8 |               0.357 |                     0.486 |                452 |                0.321 |                   0.066 |
| IDH1 · ivosidenib     | allosteric  |         11 |               0.386 |                     0.49  |                414 |                0.353 |                   0.202 |

Zero is the functionally costliest end of a protein's own ranking. Every residue of the protein seeds one patch, so the null is enumerated rather than sampled and the smallest p it can return is one patch in the protein's length.
