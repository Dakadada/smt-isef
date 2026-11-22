# ISEF Items 1–7 integration plan

Date: 2026-11-21. Phase: audit/decision only. Evidence state: retrospective, exploratory, and computational `[candidate]` unless explicitly identified as published background. No sealed or excluded data were opened.

## Integration rule

The seven items do not form a validated predictor. They form an auditable evidence chain: authenticated inputs → unmodified-RNA thermodynamic proxies → descriptive experimental evidence → genomic match landscape → mechanism hypotheses → mismatch sensitivity → null calibration → expression context. Every table must keep `observed`, `derived`, `proxy`, `model_assumption`, `unlabeled`, and `not_available` distinct.

| Module | Status | Existing implementation/evidence | Integration decision |
|---|---|---|---|
| M1 binding thermodynamics | **DONE—EXPLORATORY proxy** | `isef7/m1m5/`; `artifacts/item1_*`; J3 | Repository sequence/orientation/register checks are complete for F18/F14/F10. ViennaRNA/RNAduplex supplies an unmodified RNA:RNA proxy, not calibrated 2′-MOE/phosphorothioate binding. Temperature works; `RNAduplex --salt` has no numeric effect in this build, so the sensitivity grid is temperature-only. Mg2+ is **NOT_SUPPORTED**. Keep 3′UP8 excluded until authenticated. |
| M2 ΔG versus experimental PSI | **AUDIT COMPLETE; BLOCKED** for regression | `isef7/m2/M2_EVIDENCE_AUDIT.md`; `m2_source_inventory.tsv` | The bounded source audit is complete without opening excluded or sealed outcomes. Exon-3 remains exploratory, n=1 per ASO, and not comparable to the exon-7 F18/F14/F10 proxy. Exon-7 product identity, lane→ASO identity, replicate structure, and authorization remain unresolved. No regression or experimental ordering is reported. |
| M3 transcriptome match landscape | **REUSABLE** — reproduces source artifacts; sources still `[candidate]`, Item-3 adversarial gate open; **UNSUPPORTED** as biological specificity/safety | Item 3 Bowtie/IntaRNA/RNAplfold tables; J6/J7/J8/J10 | GRCh38 primary assembly + GENCODE v50 gene spans, transcript-compatible strand, end-to-end Hamming ≤3. Report sites, loci, genes, and transcripts separately. Shorter sequences have more exact/near-exact matches: 10× energy-filtered genes F18/F14/F10 = 2/421/12,532; raw Bowtie-v3 genes = 1,518/37,713/71,148. “445” is a published differential-expression result, not a predicted-hit benchmark. POLR2H exon 2 is a published case study, not a model validation set. |
| M4 mechanism | **COMPLETE** conceptual schematic; **UNSUPPORTED** as new molecular discovery | `isef7/m4/M4_MECHANISM.md`; `mechanism_schematic.svg` | Terra re-review: **ADVANCE**. The schematic is conceptual, not molecular/atomic. Support is limited to one reached primary ISTL1/TIA1-site paper plus secondary reviews/protocol; TSL3 remains `UNVERIFIED-FROM-REPO`. Computation does not measure protein displacement, U1 recruitment, or spliceosome assembly. |
| M5 mismatch sensitivity | **DONE—EXPLORATORY proxy; prior headline superseded** | `isef7/m1m5/`; `isef7/M1_M5_ADVERSARIAL_VALIDATION.md`; J3/J10 | Historical normalized ratios were internal-only 2.0544 and all-edit 2.0999. Validation shows the direction is created by the weaker perfect-match denominator: absolute F10/F18 ratios are <1 (~0.80–0.96), so F10 does not have a larger absolute mismatch penalty. Unmodified RNA only; no MOE, indel, biological-selectivity, or universal-threshold claim. |
| M6 dinucleotide-shuffle null | **REUSABLE** — reproduces source artifacts; sources still `[candidate]`; **UNSUPPORTED** as zero-FPR evidence | `item6_*`, seed 20260926 | Report empirical percentiles and tails. F18/F14/F10 Bowtie gene-count percentiles are 79/100/56; the null support is small for F10. The null tests sequence specificity under this pipeline, not biological specificity, FPR, or safety. |
| M7 GTEx expression context | **DONE—DESCRIPTIVE** | `isef7/m7/{M7_RESULTS.md,m7_gene_expression_summary.tsv,provenance.json}` | GTEx v10 joined to J3 site genes; expression != exposure != toxicity; no safety claim. F18/F14/F10: 1× matched 2/16/2,279, CNS >=1 TPM 2/9/1,323; 10× matched 2/352/9,805, CNS >=1 TPM 2/217/5,978. The 10× matched total is below 12,532 transcript-compatible genes because "Source versioned IDs are retained; only separate base IDs are joined. Unmatched IDs retain null expression." |

## Extensions

**A. Selectivity index.** `SI = exp[(ΔG_off − ΔG_on)/(RT)]` is a single-site equilibrium association-constant ratio only when both energies share temperature, standard state, chemistry, and model. It omits concentration, accessibility, abundance, kinetics, competition, uptake, and multiple sites. An ASO-level claim needs a defined ensemble aggregation; selecting one favorable off-site is not sufficient.

**B. Master comparison table.** Build from source cells only. Required columns: authenticated ASO sequence and orientation; chemistry/backbone; intended target/placement; RNA-model ΔG and model settings; mismatch universe; exact/near-exact sites, loci, transcripts, and genes; accessibility availability; null percentile; observed experimental unit/replicate status; evidence class. Unknown cells remain `not_available`.

**C. Translation labels.** Every sentence must be tagged: `established` (source-backed literature), `supported-inference` (directly derived from authenticated artifacts), `speculation` (mechanistic or translational hypothesis), or `unsupported`. “F10 is a superior precision candidate” is a hypothesis contradicted by the current match-abundance proxies and unsupported by outcomes.

## Execution order and gates

1. Authenticate F18/F14/F10 sequences, 5′→3′ orientation, chemistry, ISS-N1 placement, and the exact source record. Keep 3′UP8 excluded.
2. Publish the master table with unknowns rather than guessed cells.
3. Use `isef7/audit_tradeoff.py` for the bounded M3/M5 comparison; it performs no genome scan or new scoring.
4. M2's source audit is complete. Add an experimental panel only after lane maps, product-size anchors, replicate identities, authorization, and a source-hashed adversarially reviewed artifact are supplied; regression remains blocked.
5. Add expression only through a versioned, tissue-defined join. No toxicity inference.
6. Stop at computational prediction. Independent prospective outcomes are required for efficacy, specificity, FPR, or safety claims.

## Smallest decisive follow-up

The existing bounded aggregation retrospectively describes two opposing quantities: genomic abundance of perfect/near-perfect matches and energetic rejection of mismatches. It is not a hypothesis test. For any next test, freeze before computation the quantitative offset rule in `POST_H2_RESEARCH_DECISION.md`: discrimination gain must be at least match-abundance increase at both fixed 10× and 1× filters; otherwise STOP. The present bounded run passes the artifact-completeness gate but remains descriptive and chemistry-limited.
