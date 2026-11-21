# H2 results

## Run log

- Real-data invocation 1: crashed before model fitting or association output; an invalid extra check compared pre-liftover S4 coordinates with GRCh38 feature coordinates.
- Bug fix: removed only that extra coordinate comparison; retained the frozen 1:1 `(comparison_id, within-comparison row order)` validation.
- Real-data invocation 2: completed successfully. No analysis setting changed.

## Frozen evaluation

Join: verified 1:1 by `(comparison_id, within-comparison row order)`, 724/724 rows; primary misses 430/724.
D available: log10_exon_length, exon_gc_fraction, upstream_50nt_gc_fraction, downstream_50nt_gc_fraction, rnafold_3ss_mfe, rnafold_5ss_mfe. MaxEntScan unavailable and frozen out. Fair B'/E complete-case set: n=717, 63 SBOs; abstained 7 rows from both models (missing dG=7).
Primary SBO-weighted AUROC: B'=0.7977, E=0.7855; delta=-0.0123, cluster-bootstrap 95% CI [-0.0121, 0.0125].
Secondary within-responder: B' unweighted AUROC=0.7977, AP=0.8438; E unweighted AUROC=0.7855, AP=0.8319; prevalence=0.5955.
No-DG992: n=560, SBOs=62, delta=0.0087, 95% CI [-0.0073, 0.0261]. Cap-10 seed 1: n=365, SBOs=63, delta=-0.0053, 95% CI [-0.0162, 0.0143].
Padded-label sensitivity: n=717, SBOs=63, prevalence=0.5286, delta=-0.0178, 95% CI [-0.0161, 0.0017].
Leave-one-SBO-out: maximum |change from primary delta|=0.0142, excluding DG992 (delta=0.0019).

## E2 magnitude (secondary)

Spearman versus |dPSI| (case_psi - control_psi): A numeric exon-body edit distance rho=-0.0169 (n=290; `background` missing); B' OOF probability rho=-0.0136 (n=717); E OOF probability rho=-0.0154 (n=717). This is range-restricted to |dPSI|>0.5 responders.

## Evidence-status flags

Instability top-tertile cutoff SD=0.031350: flagged n=239 across 44 SBOs; rest n=478 across 59 SBOs. Mean absolute-error difference flagged-rest=0.1411, cluster-bootstrap 95% CI [0.0767, 0.1966]; flag criterion: positive.
Sparse flags (descriptive only): missing dG 7 rows; strand flip 4 rows; exon recurring in >1 SBO 91 intervals. Missing dG and strand flip are too sparse (<10 independent SBOs); recurrence count is reported only because the frozen input provides interval count, not a frozen category membership table. OOD unavailable: no defined column.

## Mechanical criteria verdict

> Supportable positive: delta CI lower bound > 0 in the primary AND in the no-DG992 sensitivity, with at least 40 SBOs contributing.
> Negative result: primary CI includes 0, or sensitivity disagrees in sign.
> Flag finding is positive only if its difference CI excludes 0 with at least 20 independent SBOs in each group. Otherwise negative or too sparse.
> Abandon (unidentified): fewer than 40 SBOs contribute eligible rows, or required D features all unavailable.

**Verdict: NEGATIVE RESULT.**

Exploratory, retrospective, and conditional on responders. No specificity, FDR, or precision across tested exons can be estimated. AUROC is within-responder discrimination of a complementarity-screen-miss label, a computational-baseline property—not an experimental negative.
