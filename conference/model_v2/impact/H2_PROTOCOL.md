# H2 protocol: responder-conditional evidence-status analysis

Status: PROTOCOL DRAFT, pre-specified, pending a dated freeze commit. Nothing below has been run. No result is claimed.
Scoping source: Codex scoping report on S1/S4 and model_v2 J2-J11 schemas (read-only; coordinate and assembly details
UNKNOWN where stated). `pdftotext` is not installed, so S1/S4 extraction needs `pdfplumber` or equivalent.

## 1. What the data are (verified in scoping)
- S4: 724 events, all observed responders with |case PSI - control PSI| > 0.5 (min 0.50007958). 11 columns: comparison ID,
  exon interval, case PSI, control PSI, exon-body edit distance and mismatches, 200-bp-padded edit distance, flanking-intron
  mismatches, longest exact match, RNA-plex dG, RNA-cofold dG.
- Event key: (comparison ID, chr:start-end:strand). No gene or exon ID. Coordinate base convention UNKNOWN. Paper transcriptome:
  Gencode v27lift37 (GRCh37/hg19).
- 75 comparisons and 63 SBOs have at least one event. Events per SBO is heavily skewed (many with 1-3 events; one SBO with 157; next 46, 38).
- S1: comparison ID, SBO ID, cell type (HEK293T, HepG2, PXB), samples, SBO sequence, design class, event counts. No target locus,
  target gene or chemistry.
- model_v2 J2-J11 are keyed to GRCh38 / GENCODE v50 and to the F18/F14/F10 SMN universe. None has predictions for Holgersen SBOs.
  Overlap with S4 intervals is UNKNOWN. A new bounded feature pass is required.

## 2. Estimand (conditional on observed responders only)
Among observed large-effect events (|dPSI| > 0.5), is the **complementarity-baseline miss** status, and separately the
event magnitude, associated with context features and evidence-status flags?

This is NOT specificity, precision, FDR, calibrated risk, or retrieval across all tested exons. None of those is identifiable
without the tested-exon universe (H1).

## 3. Eligible rows
All 724 S4 events that (a) parse with a valid comparison ID joined to an S1 SBO sequence, (b) map from hg19 to GRCh38 with a unique
interval and matching strand (liftover QC reported; failures kept as an explicit "unmapped" class, not dropped silently), and
(c) pass the reproduction check in section 6. Ineligible rows are counted and reported by reason.

## 4. Endpoints (fixed before any association is inspected)
- **E1 (primary): complementarity-baseline miss.** Binary label computed from S4's own edit-distance column: miss = exon-body
  edit distance (or the padded variant, one chosen in the freeze file) greater than a frozen threshold k. k is chosen from the
  published screening convention, not from the data. This label describes the computational baseline, not an experimental
  negative. Its meaning is: "this observed event would not have been flagged by the complementarity screen at k".
- **E2 (secondary): magnitude.** |dPSI| among responders. Range-restricted to (0.5, 1.0], so correlations are attenuated.
  Report that restriction. Don't compare it to unrestricted correlations.
- Rows with missing features are an abstention class (section 7), not predicted-error cases.

## 5. Predictors and baselines
Baselines for E1 are nested and cumulative as in the plan: A (edit distance, mismatches) cannot be a predictor of E1 because it defines
E1 (leakage by construction). For E1 the predictors are therefore: B' = interaction-energy proxies (RNA-plex, RNA-cofold dG from S4, a
published baseline), C = accessibility, D = splice-site geometry and regulatory context, E = B' + C + D. Primary contrast: E versus
B' for E1. For E2, A and B' are allowed as baselines. The pre-specified primary contrast is pending the freeze file.
Evidence-status flags: feature missingness, ranking instability (J9/J10-style stability across the feature-set orderings), channel
status/reason, and any out-of-assay-coverage descriptor. OOD has no column today. If it cannot be defined without outcomes it is
dropped and reported as unavailable.

## 6. Leakage controls and verification gates
- Group by SBO (63 clusters). Also report grouping by comparison, cell type and overlapping exon. The same exon in several SBOs counts once per cluster.
- Sensitivity runs excluding the 157-event SBO, and with per-SBO event caps or weights. Heavy skew means a few SBOs dominate.
- Feature-pass reproduction gate: to place each SBO relative to each exon (needed for geometry and accessibility features) the best-match site
  is located by search against the exon and padded flanks. The recomputed edit distances must reproduce S4's reported values on at least a
  frozen fraction of rows (threshold set in the freeze file). Failure blocks all placement-dependent features.
- No use of sealed feng data, the excluded exon-7 workbook, psi25, or any Singh lab outcome in H2.
- Predictors cannot use S4 outcome columns (case/control PSI) except for E2 labels.
- Train/test splits are leave-SBO-out. No random row splits.
- Pre-register the metrics, k, the abstention rule and sensitivity definitions in a dated commit before any association is viewed.

## 7. Abstention rule (outcome-independent)
A row has a prediction only if the required features are present and the placement gate passed. Otherwise it is abstained. Coverage
(fraction predicted) is reported separately. Error and miss analyses use predicted rows only.

## 8. Metrics and uncertainty
- E1: discrimination of miss vs not-miss among responders (AUROC and average precision, labeled as within-responder, with prevalence
  reported), plus calibration descriptors only if justified. These do not describe performance across all tested exons.
- E2: MAE and Spearman, with the range restriction stated.
- Evidence-status test: rate of miss (E1) within each pre-defined flag category versus the complement.
- Uncertainty: cluster bootstrap over SBOs (63 clusters, skewed). If few clusters carry most events, report intervals with that
  caveat and a leave-one-SBO-out influence table. If a category has too few independent SBOs, report "too sparse" and no interval or p-value.
- Selection-bias statement is mandatory in every report: all rows passed a large-effect, significance and coverage selection, and the
  denominator is unobserved.

## 9. Success, negative-result and abandonment criteria (to be finalized in the freeze file)
- Supportable positive: E outperforms B' for E1 with the SBO-clustered interval excluding zero, repeated in the leave-one-SBO-out
  and no-dominant-SBO sensitivity runs.
- Negative result (reported as such): the interval includes zero, or B' matches E. Also negative: flags do not associate with miss status.
- Abandon: the reproduction gate fails, liftover maps too few events, or fewer than the minimum number of independent SBOs remain
  (minimum derived from a precision analysis before outcomes are inspected).
- Do not force a positive conclusion.

## 10. Smallest valid H2 experiment
- **Runnable now from existing outputs: none beyond Step 0.** No existing artifact has predictions for Holgersen events.
- **Step 0 (no new feature compute): responder inventory.** Parse S1 and S4. Report the 724 events by SBO, comparison and cell type,
  the distribution of S4's own edit distance and dG columns, the fraction of responders above a range of k values, and the counts
  of rows that would map to hg19 intervals. Descriptive only. It estimates how many responders a complementarity screen would miss,
  which is consistent with, not a new finding relative to, the published observations (Holgersen 2021; HMG 2025 summary: owner-supplied).
- **Step 1 (gated, bounded; needs your go-ahead): context feature pass on 724 events.** Verify the coordinate convention, liftover to GRCh38
  with QC, the best-match site search with the section 6 reproduction gate, then a per-event extraction using existing J3/J7/J8 logic.
  724 intervals is small. It is not a genome-scale run. Cost estimate before launch: UNKNOWN until the extractors' per-interval cost is measured
  on a handful of events.
- **Step 2: freeze, then evaluate** E1 and E2 per sections 4-8.

## 11. Limitations that cannot be fixed with this data
No tested universe (H1 blocked). One study. Cell types HEK293T, HepG2, PXB only. S1 gives no chemistry or target locus. The E1 label is a
property of one baseline, not a biological class. Association is not causation, and N-mask/Pangolin features are sequence-ablation sensitivity,
not physical binding.

## 12. Amendment A1 (2026-11-21, written BEFORE the checks below were run)

Gate Step 2 found no documented hg19 FASTA (`h2/GATE_REPORT.md`). Liftover hg19 to GRCh38 works for all 724 events
(0 unmapped, 0 multi-mapped, 4 strand flips; unaffected by the 0/1-based reading). Amendment: run the coordinate-convention
and edit-distance reproduction checks on the lifted GRCh38 intervals, using the GRCh38 reference already documented in the repo
(J9/J3 configs). No download and no new reference is added. This is not a relaxation of intent: the checks still must pass fixed thresholds.
Caveat disclosed: S4 was computed on Gencode v27lift37 sequence; the lift and any annotation differences can cause small mismatches.

Fixed thresholds (not tunable after viewing results):
- Convention test: for each event, strand-aware, test the canonical 3' splice-site AG ending at the intron immediately upstream of
  the exon and the canonical 5' splice-site GT starting at the intron immediately downstream, under (a) 0-based half-open and
  (b) 1-based inclusive readings of the lifted interval. Adopt a reading only if it gives both AG and GT in at least 90% of
  non-strand-flipped events AND the other reading gives both in under 50%. Otherwise the convention stays UNKNOWN and H2's
  placement-dependent features stay blocked.
- Edit-distance reproduction: sample 100 numeric-distance events and 100 "background" events with seed 20261121 (stratified
  proportionally by SBO, capped at 5 per SBO). Recompute with the S4 definition (best match of the SBO's reverse complement within the
  exon body; "background" means no match within 4 edits for 16-17 nt or 5 edits for 18 nt and longer). Pass if exact agreement is at least 80% on the numeric
  sample and "background" agreement is at least 80% on the background sample.
- If either test fails: H2 is declared unidentified at the placement step. Report it and stop. Do not adjust thresholds or search for an
  interpretation that passes.
