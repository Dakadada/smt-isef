# H2 freeze file (exploratory, retrospective)

Frozen 2026-11-21, BEFORE any feature-outcome association was computed. Nothing in this file is prospective or blinded.

## Disclosure of prior exposure
- The Holgersen S4 responder table was parsed in earlier Arm-C feasibility work, and its marginal distributions were seen in
  H2 Step 0 (`h2/STEP0_INVENTORY.md`), including the proportion of events with "background" edit distance (430/724 exon-body).
  That means the prevalence of the primary label was known when freezing. No feature-label association has been seen.
- A1 checks (`h2/A1_REPORT.md`) passed on 2026-11-21; they used no feature-outcome association.
- Analysis status: exploratory and retrospective. Not independent validation.

## Estimand
Conditional on observed large-effect responders (|dPSI| > 0.5), among 724 S4 events, is complementarity-baseline miss status
associated with exon-level context features beyond interaction-energy proxies? Principal independent unit: the ASO (SBO), 63 clusters.
Not a false-positive rate, specificity, precision or risk. The tested-exon universe is not available (H1 blocked).

## Label (E1, primary)
miss = 1 if S4 exon-body edit distance is `background` (no match within 4 edits for 16-17 nt, 5 edits for 18 nt and longer),
else 0 (numeric, at most 5). The exon-body column only. The padded column is a sensitivity. The label describes the computational
complementarity screen, not an experimental negative. Prevalence 430/724.

## Eligible rows
All 724 events with a unique GRCh38 lift under the A1-adopted reading (1-based inclusive). Strand-flipped events (4) are kept and
flagged. Unmapped is zero. Rows with a missing feature are abstained from that model and counted.

## Features (fixed list; availability reported; no substitutions)
- B' (published baseline): S4 RNA-plex dG and RNA-cofold dG (7 rows missing; abstained).
- D (exon-level, cheap, computed from the GRCh38 reference with existing tools only; no installs):
  1. log10 exon length; 2. exon GC fraction; 3. GC fraction of the 50 nt upstream and 50 nt downstream flanks;
  4. RNAfold MFE of 100-nt windows centered on the 3' and 5' splice-site boundaries, if ViennaRNA is already importable;
  5. MaxEntScan 3' and 5' splice-site scores, if already available.
  Any item not available without new installs is dropped and reported as unavailable. Nothing else is added.
- Excluded: edit distance and mismatch columns (they define the label), Pangolin/N-mask (not used in this first pass), and site-level accessibility
  (undefined for "background" rows with no real binding site, reported separately as a numeric-only secondary).
- E = B' + D. Primary contrast: E versus B'.

## Model and evaluation
- L2-regularized logistic regression, C = 1, features standardized within training folds.
- Leave-ASO-out style grouped cross-validation: GroupKFold, 10 folds grouped by SBO, repeated over 20 group-shuffles (seeds 1..20).
  Out-of-fold predictions averaged across repeats.
- Primary metric: SBO-weighted AUROC (each SBO has total weight 1, to limit the dominant ASO), computed on out-of-fold predictions.
  Primary statistic: delta = AUROC(E) - AUROC(B'). Uncertainty: cluster bootstrap over SBOs, 2000 resamples, percentile 95% CI.
- Secondary: unweighted AUROC; average precision; E2 magnitude (Spearman of out-of-fold prediction vs |dPSI| within responders, range-restricted;
  A and B' baselines allowed); padded-edit-distance label; numeric-only accessibility secondary if a tool exists.
- Sensitivity (all pre-specified): exclude DG992 (157 events); leave-one-SBO-out influence table of delta; cap each SBO at 10 events (seeded 1).
- All AUROC/AP statements are within-responder and labeled so. Prevalence reported.

## Evidence-status flags
- Instability flag: per-row SD of out-of-fold predicted probability across the 20 repeats. Flagged = top tertile.
  Test: absolute error |label - predicted probability| in flagged versus the rest; cluster bootstrap CI for the difference.
- Sparse flags (missing dG: 7 rows; strand flip: 4 rows; recurrence of the same exon in more than one SBO: 91 intervals):
  descriptive counts only, no tests unless at least 10 independent SBOs support the category; otherwise reported as "too sparse".
- OOD: no defined column. Not analyzed. Reported as unavailable.

## Success, negative and abandonment criteria
- Supportable positive: delta CI lower bound > 0 in the primary AND in the no-DG992 sensitivity, with at least 40 SBOs contributing.
  Even then the statement is exploratory, conditional on responders.
- Negative result: primary CI includes 0, or sensitivity disagrees in sign. Report it as such.
- Flag finding is positive only if its difference CI excludes 0 with at least 20 independent SBOs in each group. Otherwise negative or too sparse.
- Abandon (unidentified): fewer than 40 SBOs contribute eligible rows, or required D features all unavailable.
- No threshold, feature, model, seed or sensitivity is changed after the first association is viewed. Deviations get a new dated amendment.

## Amendment A2 (post-hoc, 2026-11-21; written AFTER the v1 results were seen)

v1 results (`h2/H2_RESULTS_v1_UNWEIGHTED_SUPERSEDED.md`) were produced by `h2_eval.py` with defects found in adversarial review
(Codex sol, read-only): (1) primary "SBO-weighted" AUROC was unweighted (weights default count/count=1); (2) the bootstrap CI used equal-SBO
weights while the point estimate did not, so the CI did not contain it; (3) E2 baseline A was computed on the B'+D complete-case set (n=290) instead
of all 294 numeric rows. Because the v1 numbers were seen, every corrected number is POST-HOC and labeled so.

Changes allowed, and only these:
- Primary and all sensitivities use equal-SBO weights (weight 1/n_events_of_SBO per row), the SAME estimand for point estimate, bootstrap and influence table.
- Report standalone A at n=294 and the common-set A as a labeled sensitivity.
- Add one post-hoc secondary control for the instability flag: repeat the flagged-vs-rest error difference within tertile bins of |mean OOF p - 0.5| (bins declared here), cluster bootstrap by SBO, to test whether the flag effect is a mechanical artifact of probabilities near 0.5. The flag finding counts as positive only if the within-bin difference CI excludes 0.
Unchanged: features, label, model, C, folds (shuffled-group `array_split`, 10 folds, seeds 1..20, which balances group counts, not sample counts; this reading of "GroupKFold" is disclosed),
bootstrap count 2000 and seed 1, sensitivities, success/negative/abandon rules.
Disclosures that stay: leave-one-SBO-out reuses primary OOF predictions without refitting; 91 recurrent exons can cross folds via different SBOs (dependence/possible exon-context leakage); B' (S4 RNAplex/RNAcofold) is a proximal same-pipeline complementarity baseline, not independent biology.
