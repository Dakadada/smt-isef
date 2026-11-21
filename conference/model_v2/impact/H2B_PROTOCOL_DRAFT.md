# H2b protocol DRAFT (not frozen, not run, needs explicit user approval)

Status: DRAFT written 2026-11-21 AFTER the H2 negative (plan sec 16-17). Nothing here has been computed. It is a second look at the
same 724 S4 events, so every result would be exploratory, post-negative, with forking-paths risk disclosed. It is not independent of H2.

## Question
Do site-level accessibility features at the located binding site add AUROC over B' for the E1 miss label, or Spearman for E2
magnitude, among responders? E1 "miss" rows (430 "background") have no located site, so accessibility is undefined for them.
Therefore H2b CANNOT use E1 as is. Pre-decision needed:
- Option 1 (recommended): E2 only, numeric-site rows (n=294, A1-verified placement). Outcome: |dPSI| within responders (range-restricted).
  Contrast: B' + accessibility vs B'. Primary metric: SBO-equal-weight Spearman, cluster bootstrap 2000, seed 1.
- Option 2: drop H2b. Accessibility cannot speak to E1.

## Fixed design if approved (to be frozen with a dated tag before any association is computed)
- Features: RNAplfold unpaired probability over the located site (mean, min) for window 80/span 40, from GRCh38 sequence already used in A1.
  Only if ViennaRNA is importable; no installs. Anything unavailable is dropped and reported.
- Model, folds, weights, sensitivities (no-DG992, cap-10, leave-one-SBO-out): identical to H2_FREEZE.md.
- Criteria: supportable positive = delta CI lower bound > 0 in primary AND no-DG992, >=40 SBOs. Else negative. Abandon if <40 SBOs among the 294 rows.
- Power note: 294 rows from fewer SBOs than H2; CI will be wider than H2's. State this before running.
- Disclosure: H2 results (incl. no feature association for D) were seen. One new feature family only; no additions after viewing.

## Out of scope
H1, 3UP8, lab data, Pangolin/N-mask, genome-scale compute, pushing.

## Approval needed
Reply "approve H2b option 1" to freeze and run, or "drop H2b".
