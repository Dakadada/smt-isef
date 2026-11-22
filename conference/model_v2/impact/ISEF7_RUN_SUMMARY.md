# ISEF Items 1–7 autonomous-run summary

Date: 2026-11-22. Evidence state: retrospective/exploratory computational audit; no excluded workbook or sealed outcome was used.

## Module status

| Module | Final status | Honest boundary |
|---|---|---|
| M1 | **DONE—EXPLORATORY proxy** | F18/F14/F10 sequence/register verified; ViennaRNA/RNAduplex unmodified RNA:RNA only; Mg2+ unsupported; no MOE calibration. |
| M2 | **AUDIT COMPLETE; regression BLOCKED** | No experimental rank/regression without lane map, amplicon anchor, replicate structure, and authorization. |
| M3 | **REUSABLE** | Computational match landscape only; not biological specificity, FPR, or safety. |
| M4 | **COMPLETE conceptual schematic** | Terra **ADVANCE**; one primary ISTL1/TIA1-site paper plus secondary sources; TSL3 unverified; no new contact mechanism. |
| M5 | **DONE—EXPLORATORY proxy** | Fixed-register internal/all-edit F10/F18 ddG ratios 2.0544 [1.5598, 2.4455] / 2.0999 [1.0770, 2.2977]; perfect-match-dG normalization caveat; re-optimized CI [0.9536, 2.2635] not robust; unmodified RNA only. |
| M6 | **REUSABLE** | Seeded pipeline null, not zero-FPR evidence. |
| M7 | **BLOCKED** | Needs Adult GTEx v10 gene-median TPM and per-ASO site/locus tables with versioned Ensembl gene IDs, assembly/annotation, transcript compatibility, qualifying class, provenance, and gene-deduplication rule. |

## Artifact and review pointers

| Scope | Artifacts | Review outcome and log |
|---|---|---|
| Phase 1 / tradeoff | `isef7/{README.md,audit_tradeoff.py,provenance.json,tradeoff_summary.tsv,mismatch_energy_summary.tsv}` | `FIX-FIRST` → fixed → **ADVANCE**: `ISEF7_review1_sol.out`, `ISEF7_rereview1_terra.out`. |
| M1/M5 | `isef7/m1m5/{README.md,run_m1m5.py,test_run_m1m5.py,provenance.json,SHA256SUMS,results.json,sequence_verification.tsv,mismatch_variants.tsv,model_summary.tsv,position_summary.tsv,sensitivity_grid.tsv,designed_mutant_ensemble_proxy.tsv}`; preserved `prior_v1/`, `prior_v2/` bundles | Review/fix chain remained `FIX-FIRST` while geometry, provenance, and robustness language were repaired: `ISEF7_m1m5_review_sol.out`, `ISEF7_m1m5_review_sol2.out`, `ISEF7_m1m5_rereview_terra.out`, `ISEF7_m1m5_rereview2_terra.out`; work logs `ISEF7_m1m5_sol.out`, `ISEF7_m1m5_fix_sol.out`, `ISEF7_m1m5_fix2_sol.out`. Final evidence supports only the exploratory status above. |
| M2/M4 | `isef7/m2/{M2_EVIDENCE_AUDIT.md,m2_source_inventory.tsv}`; `isef7/m4/{M4_MECHANISM.md,mechanism_schematic.svg}` | `FIX-FIRST` → fixed → **ADVANCE—no launch-gate findings**: `ISEF7_m4m2_review_sol.out`, `ISEF7_m4m2_rereview_terra.out`; work logs `ISEF7_m4_sol.out`, `ISEF7_m4m2_fix_luna.out`. |
| M7 / integration | `isef7/m7/M7_BLOCKED.md`; `isef7/{MASTER_COMPARISON_TABLE.md,TRANSLATIONAL_CLASSIFICATION.md}` | `FIX-FIRST` on exact input/schema and documentation, then fixed: `ISEF7_m7table_review_sol.out`; work logs `ISEF7_m7_sol.out`, `ISEF7_m7_fix_luna.out`, `ISEF7_final_fix_luna.out`. |
| Cross-document package | `ISEF_1_TO_7_INTEGRATION_PLAN.md`, `ISEF_1_TO_7_CLAIM_AUDIT.md`, `ISEF_PAPER_POSTER_OUTLINE.md`, `POST_H2_RESEARCH_DECISION.md`, this summary | Final rereview `FIX-FIRST` solely for stale M1/M2/M4/M5 statuses; reconciled 2026-11-22: `ISEF7_final_rereview_terra.out`. Other run logs: `ISEF7_phase1_sol.out`, `ISEF7_fix1_sol.out`, `ISEF7_docs_sol.out`. |

## Open items requiring user authorization or new data

Lane→ASO map; one amplicon-size/sequence anchor; authenticated 3′UP8 sequence and placement; Adult GTEx v10 plus per-site versioned gene IDs; explicit permission to use the excluded workbook; modified-chemistry/MOE calibration; and a frozen, chemistry-matched, denominator-complete prospective test.

## One honest headline

Across this bounded audit, shorter F10 has far more computational match opportunities and a fixed-register mismatch-penalty signal that is normalization-sensitive and not robust to RNAduplex re-optimization; the work exposes a model-dependent tradeoff, not F10 superiority or a biological discovery.
