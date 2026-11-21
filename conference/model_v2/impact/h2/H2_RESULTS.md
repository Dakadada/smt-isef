# H2 results — Amendment A2

**Every number below is POST-HOC (corrected after v1 results were seen).**

## Run log

- Synthetic self-check passed, including unequal-cluster weighted-vs-unweighted AUROC and point/bootstrap estimand assertions.
- Real-data invocation 1: completed successfully. No rerun was made and no result-driven change was made.

## POST-HOC corrected evaluation

Join: verified 1:1 by `(comparison_id, within-comparison row order)`, 724/724 rows; primary misses 430/724.
D available: log10_exon_length, exon_gc_fraction, upstream_50nt_gc_fraction, downstream_50nt_gc_fraction, rnafold_3ss_mfe, rnafold_5ss_mfe. MaxEntScan unavailable and frozen out. Fair B'/E complete-case set: n=717, 63 SBOs; abstained 7 rows from both models (missing dG=7).
Primary comparison (all values POST-HOC):
- v1 unweighted/superseded: B'=0.7977, E=0.7855, delta=-0.0123; mismatched equal-SBO bootstrap 95% CI [-0.0121, 0.0125].
- v2 equal-SBO corrected: B'=0.8188, E=0.8196; delta=0.0007, equal-SBO cluster-bootstrap 95% CI [-0.0121, 0.0125].
Secondary within-responder: B' unweighted AUROC=0.7977, AP=0.8438; E unweighted AUROC=0.7855, AP=0.8319; prevalence=0.5955.
No-DG992: n=560, SBOs=62, delta=0.0086, 95% CI [-0.0073, 0.0261]. Cap-10 seed 1: n=365, SBOs=63, delta=-0.0016, 95% CI [-0.0162, 0.0143].
Padded-label sensitivity: n=717, SBOs=63, prevalence=0.5286, delta=-0.0065, 95% CI [-0.0161, 0.0017].
Leave-one-SBO-out: maximum |change from primary delta|=0.0019, excluding DG768 (delta=-0.0012).

## E2 magnitude (secondary)

Spearman versus |dPSI| (case_psi - control_psi): standalone A numeric exon-body edit distance rho=-0.0054 (all numeric rows n=294; `background` missing). Common-set A sensitivity rho=-0.0169 (n=290). B' OOF probability rho=-0.0136 (n=717); E OOF probability rho=-0.0154 (n=717). This is range-restricted to |dPSI|>0.5 responders.

## Evidence-status flags

Instability top-tertile cutoff SD=0.031350: flagged n=239 across 44 SBOs; rest n=478 across 59 SBOs. Mean absolute-error difference flagged-rest=0.1596, cluster-bootstrap 95% CI [0.0805, 0.2368]; flag criterion: negative or too sparse.
Within-bin control: tertiles of |mean OOF p - 0.5| use edges 0.172693, 0.316880; equal-SBO flagged-rest differences by bin=0.0602, 0.0090, 0.0475; pooled as the mean of the three bin differences=0.0389, SBO-cluster-bootstrap 95% CI [-0.0245, 0.1111] (2000 resamples, seed 1). The A2 flag finding is negative or too sparse based on this control.
Sparse flags (descriptive only): missing dG 7 rows; strand flip 4 rows; exon recurring in >1 SBO 91 intervals. Missing dG and strand flip are too sparse (<10 independent SBOs); recurrence count is reported only because the frozen input provides interval count, not a frozen category membership table. OOD unavailable: no defined column.

## Mechanical criteria verdict

> Supportable positive: delta CI lower bound > 0 in the primary AND in the no-DG992 sensitivity, with at least 40 SBOs contributing.
> Negative result: primary CI includes 0, or sensitivity disagrees in sign.
> Flag finding is positive only if its difference CI excludes 0 with at least 20 independent SBOs in each group. Otherwise negative or too sparse.
> Abandon (unidentified): fewer than 40 SBOs contribute eligible rows, or required D features all unavailable.

**Verdict: NEGATIVE RESULT.**

Exploratory, retrospective, and conditional on responders. No specificity, FDR, or precision across tested exons can be estimated. AUROC is within-responder discrimination of a complementarity-screen-miss label, a computational-baseline property—not an experimental negative.

## A2 disclosures

All corrected results are POST-HOC because v1 was seen. Equal-SBO row weights are 1/n_events_of_SBO for the primary point estimate, cluster bootstrap, no-DG992, cap-10, padded-label sensitivity, and leave-one-SBO-out influence. Unweighted AUROC remains secondary. Leave-one-SBO-out reuses primary OOF predictions without refitting. Shuffled-group array_split uses 10 folds and seeds 1..20 and balances group counts, not sample counts. The 91 recurrent exons can cross folds through different SBOs (dependence/possible exon-context leakage). B' (S4 RNAplex/RNAcofold) is a proximal same-pipeline complementarity baseline, not independent biology.
