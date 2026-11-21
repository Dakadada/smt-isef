# H2b results (exploratory, post-negative; frozen H2B_FREEZE.md)

rows 256; abstained {'missing_dG': 4, 'hamming_gt8': 34}; Hamming vs S4 diagnostic {'hamming_ne_S4': 168, 'hamming_eq_S4': 88}; SBOs 48; strand flips 1

| analysis | n | SBOs | delta rho (F - B') | 95% CI |
|---|---|---|---|---|
| primary | 256 | 48 | +0.0759 | [-0.1021, +0.2377] |
| no-DG992 | 255 | 47 | +0.0749 | [-0.1173, +0.2378] |
| cap-10 | 215 | 48 | +0.0702 | [-0.1156, +0.2340] |

Descriptive weighted Spearman with |dPSI|: A (edit distance) -0.1283; B' -0.1534; F -0.0775. Unweighted: B' -0.0678, F -0.0305.
Leave-one-SBO-out: max |change in delta| 0.0666 (SBO DG974).

Within-responder, range-restricted |dPSI|; rho attenuated. Not specificity or risk.
