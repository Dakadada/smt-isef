# Independent adversarial check of M1/M5 fixed-register numbers

Model: Claude Opus 4.8 (independent of the Codex reviewers). Fixed-register energies
reproduced via the RNAeval binary (ViennaRNA 'RNA' module absent); structure geometry
reimplemented from the m1m5 README, not copied from run_m1m5.py's evaluator.
RNAeval: `/home/dashii/orcd/pool/feng-env/bin/RNAeval` at T=37.0C (salt 1.021 = ViennaRNA default).

## (a) Sequence verification + perfect-match fixed-register dG

| ASO | my ASO 5'->3' | seqver ASO | match | my target | seqver target | match | RC(aso)==target | perfect dG (mine) | results.json | diff |
|---|---|---|---|---|---|---|---|---|---|---|
| F18 | UCACUUUCAUAAUGCUGG | UCACUUUCAUAAUGCUGG | True | CCAGCAUUAUGAAAGUGA | CCAGCAUUAUGAAAGUGA | True | True | -27.9000 | -27.9000 | -0.0000 |
| F14 | UUUCAUAAUGCUGG | UUUCAUAAUGCUGG | True | CCAGCAUUAUGAAA | CCAGCAUUAUGAAA | True | True | -19.1000 | -19.1000 | +0.0000 |
| F10 | AUAAUGCUGG | AUAAUGCUGG | True | CCAGCAUUAU | CCAGCAUUAU | True | True | -12.8000 | -12.8000 | +0.0000 |

## (b) All single-mismatch fixed-register ddG vs mismatch_variants.tsv

- single rows (mine / reference): 126 / 126
- rows compared: 126  (missing in reference: 0)
- **max abs ddG diff: 0.000001 kcal/mol**
- mean abs ddG diff: 0.000000; rows with |diff|>0.01: 0
- edit-mode class disagreements: 0
- largest-diff rows:
    - F10 GCAGCAUUAU C>G (terminal_unpaired): mine=1.9000 ref=1.9000 |diff|=0.000001
    - F10 CCAGCAUUUU A>U (internal_1x1): mine=3.9000 ref=3.9000 |diff|=0.000001
    - F10 CCAGCAGUAU U>G (internal_1x1): mine=3.9000 ref=3.9000 |diff|=0.000001
    - F10 CCAGCACUAU U>C (internal_1x1): mine=3.9000 ref=3.9000 |diff|=0.000001
    - F10 CCAGCAAUAU U>A (internal_1x1): mine=3.9000 ref=3.9000 |diff|=0.000001

## (c) F10/F18 ratios by exact enumeration

relative_single_penalty = median(single-edit ddG) / |perfect-match dG| (README rule).

| subset | ASO | n | median ddG | |perfect dG| | rel penalty | results.json rel | diff |
|---|---|---|---|---|---|---|---|
| all_edits | F18 | 54 | 4.100000 | 27.9000 | 0.14695341 | 0.14695341 | -0.000000 |
| all_edits | F14 | 42 | 4.050000 | 19.1000 | 0.21204188 | - | - |
| all_edits | F10 | 30 | 3.950000 | 12.8000 | 0.30859375 | 0.30859378 | -0.000000 |
| internal_only | F18 | 48 | 4.350000 | 27.9000 | 0.15591398 | 0.15591396 | +0.000000 |
| internal_only | F14 | 36 | 4.100000 | 19.1000 | 0.21465969 | - | - |
| internal_only | F10 | 24 | 4.100000 | 12.8000 | 0.32031250 | 0.32031250 | +0.000000 |

| subset | my F10/F18 rel-penalty ratio | results.json | diff | abs-ddG ratio (medF10/medF18) | perfect-dG norm (|dgF18|/|dgF10|) |
|---|---|---|---|---|---|
| all_edits | 2.09994284 | 2.09994304 | -0.000000 | 0.963415 | 2.179687 |
| internal_only | 2.05441810 | 2.05441828 | -0.000000 | 0.942529 | 2.179687 |

### Position-matched comparison (equal distance from nearest end)

Median ddG at each shared end-distance d (F10 has d=0..4, F18 d=0..8).

| d (from nearest end) | F10 n | F10 median ddG | F18 n | F18 median ddG | F10/F18 |
|---|---|---|---|---|---|
| 0 | 6 | 1.1000 | 6 | 1.5500 | 0.7097 |
| 1 | 6 | 3.9500 | 6 | 6.4000 | 0.6172 |
| 2 | 6 | 4.1000 | 6 | 4.6500 | 0.8817 |
| 3 | 6 | 5.3000 | 6 | 6.4500 | 0.8217 |
| 4 | 6 | 4.0500 | 6 | 3.9500 | 1.0253 |

Mean position-matched F10/F18 ddG ratio = 0.8111 (median 0.8217). Compare to normalized rel-penalty ratio ~2.10: position-matching removes the length/normalization effect.

## (d) Fraction of the ratio explained by perfect-match-dG normalization alone

- **all_edits**: ratio 2.0999 = abs-ddG ratio 0.9634 x normalization 2.1797.
    - normalization factor alone = 2.1797 (27.9/12.8).
    - raw (unnormalized) median single-edit ddG is actually SMALLER for F10 by factor 0.9634.
    - log-share of ratio from normalization = 105.0%  (remainder -5.0% from the raw ddG difference).
- **internal_only**: ratio 2.0544 = abs-ddG ratio 0.9425 x normalization 2.1797.
    - normalization factor alone = 2.1797 (27.9/12.8).
    - raw (unnormalized) median single-edit ddG is actually SMALLER for F10 by factor 0.9425.
    - log-share of ratio from normalization = 108.2%  (remainder -8.2% from the raw ddG difference).

Interpretation: perfect-match-dG normalization (F18 duplex 27.9 vs F10 12.8 kcal/mol, factor 2.18) supplies the MAJORITY of the ~2.1x ratio. The raw median single-edit penalty differs between F10 and F18 by only a small factor; most of the headline 'F10 disproportion' is the shorter duplex's weaker denominator, confirming the README/SALT_AUDIT caveat that the ratio is primarily a perfect-match/length normalization effect.

## Comparison with Codex validation outputs (read after our numbers were computed)

Codex `v3_normalization.tsv`, fixed_register, all_single_substitutions:

| quantity | Codex v3 | mine | agree |
|---|---|---|---|
| median_abs_ddg F10/F18 | 0.963415 | 0.963415 | True |
| denominator_only_amplification | 2.179687 | 2.179687 | True |

No disagreements. Codex's `mean_abs_ddg_over_abs_perfect_dg` F10/F18 = 1.892 uses the MEAN; the headline results.json 2.0999 and my check use the MEDIAN. Both methods put the ratio >1 solely through the denominator: the raw (unnormalized) F10 median single-edit ddG is ~0.96x F18's, and position-matched it is ~0.81x. Independent model family (Claude vs Codex), independent evaluator path (RNAeval binary vs the original eval_structure), same conclusion.
