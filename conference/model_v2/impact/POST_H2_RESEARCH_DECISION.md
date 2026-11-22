# Post-H2 research decision

Date: 2026-11-21. Decision: close H2/H2b without favorable post-hoc searching; report one bounded match-abundance versus mismatch-discrimination aggregation from existing artifacts as **RETROSPECTIVE/EXPLORATORY**.

## Part I — recorded findings

H1 BLOCKED (complete Holgersen experimentally tested-exon universe unavailable). H2: 724 responder events/63 ASOs; exon-context features dAUROC +0.0007 CI~[-0.012,+0.013] beyond published energy features; no meaningful improvement. H2b: 256 events/48 ASOs; accessibility dSpearman +0.076 CI [-0.103,+0.242]; inconclusive, not proof of no effect; only 88/256 reconstructed placements matched published edit distances. Both retrospective/exploratory; corrections after review documented. Interpretation: H2 doesn't support further optimizing same exon-context features; H2b doesn't show accessibility useless; neither establishes cross-transcriptome specificity/FPR/safety/prospective validation; J2-J11 infra is not itself a discovery. Close without favorable post-hoc searching.

## Part II — candidate-question ranking

Scale: 5 is best except cost, where 5 is cheapest. “Identifiability” means the question can be answered with the available denominator and independent units.

| Rank | Question | Novelty | Significance | Real outcomes | Identifiability | Input quality | J2–J11 feasibility | Cost | Replicability | Decision |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | Tradeoff: exact/near-exact match abundance versus mismatch-energy discrimination across F18/F14/F10 | 4 | 4 | 1 | 5 | 4 | 5 | 5 | 5 | **SELECT** as descriptive computational result |
| 2 | Mismatch position/identity versus count | 4 | 4 | 1 | 4 | 4 | 5 | 4 | 5 | Next only after preregistering one contrast; current bounded output is count-stratified |
| 3 | Distinguish chemistry artifacts from model artifacts | 5 | 5 | 3 | 1 | 1 | 2 | 1 | 2 | BLOCKED by modified-duplex parameters and matched experimental data |
| 4 | Why experimental responders defeat energy-only models | 3 | 5 | 5 | 2 | 2 | 3 | 3 | 3 | BLOCKED/weak: responder-only and noisy placement |
| 5 | Can another H2 feature set improve the same outcome? | 2 | 3 | 5 | 3 | 3 | 4 | 3 | 3 | STOP: high forking-path risk after two negative looks |
| 6 | Is the result distinguishable from published length/register biology? | 2 | 4 | 3 | 2 | 2 | 2 | 2 | 2 | Needs full-source audit; current novelty remains bounded |

## Part III — selected bounded analysis

**RETROSPECTIVE/EXPLORATORY question.** Across the nested F18/F14/F10 sequences, does shortening reduce the fraction of energetically viable mismatches enough to offset the increased genomic abundance of sequences passing the same energy filter? This question was selected after the September Item-3 direction was known. The aggregation is descriptive and is not a hypothesis test.

**Smallest bounded aggregation.** Aggregate the existing complete ≤3-substitution IntaRNA table by ASO and mismatch count; report median ΔΔG, no-duplex count, and fraction passing the existing 10× weakening cutoff. Join the existing 1× and 10× exact-alignment and transcript-compatible-gene summaries. No rescoring, genome scan, threshold search, or outcome fitting.

**Integrity criteria for this descriptive aggregation.** Input hashes match; all 23,464/10,690/3,676 enumerated variants are present with unique IDs and expected mismatch strata; definitions are identical across lengths; direction is reported at both 1× and 10×; interpretation remains computational/descriptive. **Stop conditions.** Missing/inconsistent artifacts, a conclusion dependent on selecting a favorable threshold, or any need to infer biological response, FPR, safety, or modified-chemistry binding.

**PRE-DECLARED stop/go criterion for any next offset test (must be frozen before new computation).** At each fixed filter separately, define mismatch-discrimination gain for shortening F18→F10 as `viable_fraction_F18 / viable_fraction_F10` and match-abundance increase as `compatible_gene_count_F10 / compatible_gene_count_F18`. GO for an offset claim only if the discrimination-gain ratio is at least the match-abundance ratio at the primary 10× filter and independently at the 1× sensitivity filter, with complete denominators and no threshold substitution; STOP otherwise. A chemistry-matched prospective analysis must freeze these endpoints, filters, and handling of zero denominators before reading results.

**Descriptive result.** The integrity criteria for the bounded aggregation pass. At the 10× filter, viable-variant fractions are F18 0.00124, F14 0.00599, F10 0.00598; 10× transcript-compatible gene counts are 2, 421, and 12,532. The 1× energy-filtered gene counts are 2, 19, and 2,785. Mismatch penalties increase with mismatch count, but are smaller for F10 (median ΔΔG for one/two/three mismatches: 1.90/2.96/4.60 kcal/mol) than F18 (4.00/7.59/10.41). Thus the current unmodified-RNA model does not show enhanced mismatch discrimination for F10 that offsets its match abundance. This is not a hypothesis-test result, observed off-target result, or chemistry-aware conclusion.

**Why stronger than more H2 engineering.** It transparently describes complete existing computational universes and exposes a design tension without pretending the post-result question was prespecified. More H2 feature engineering would reuse the same responder-conditioned outcome after two negative analyses, with missing negatives and noisy placement, creating a larger post-hoc search space without fixing identifiability.

## Part IV — prior art and novelty decision

The 2026 F18MOE/nusinersen study already establishes that F18/F14/F10MOE outcomes can depend on length/register and includes POLR2H exon 2; it does not make the current genome-match counts experimentally validated. The 2026 nusinersen review supplies background, while Holgersen 2021 and Scharner 2020 establish limitations of complementarity-only screening. ASO design literature already considers sequence, thermodynamics, mismatch, structure, and chemistry. Claims beyond repository summaries are `UNVERIFIED-FROM-REPO`.

The selected comparison is potentially useful as a transparent reconciliation of two competing computational tendencies, not as a first demonstration that length or mismatches matter. “F10 is superior precision candidate” remains a hypothesis and is disfavored by the present proxy results. A genuinely biological advance requires a tested-site denominator and chemistry-matched, preferably prospective, outcomes.

## Final decision

**ADVANCE** the bounded artifact-only analysis and negative-aware poster framing. **DO-NOT-ADVANCE** further H2 feature searching or any efficacy/specificity/FPR/safety claim. Reopen biological prediction only with new identifying data: the Holgersen tested-exon universe, authenticated ASO chemistry/placement, or a prospectively frozen experiment.

## ISEF 1–7 completion update (2026-11-22)

M1 and M5 are **DONE—EXPLORATORY proxies**: sequences/registers were verified, but the energies are unmodified RNA:RNA only, Mg2+ is unsupported, and no MOE calibration exists. The historical normalized fixed-register ratios (2.0544 internal; 2.0999 all-edit) are retained as history but superseded as a result: validation shows they are a denominator artifact, while absolute F10/F18 mismatch-penalty ratios are <1 (~0.80–0.96). `RNAduplex --salt` has no numeric effect in this build, so the sensitivity grid is temperature-only. M2's evidence audit is complete but regression remains **BLOCKED**. M4 is a **COMPLETE conceptual schematic** (Terra **ADVANCE**); M3 and M6 are **REUSABLE**. M7 is **DONE—DESCRIPTIVE**: GTEx v10 joined to J3 site genes; 1× matched/CNS>=1 TPM = 2/16/2,279 and 2/9/1,323, and 10× = 2/352/9,805 and 2/217/5,978 for F18/F14/F10. Expression != exposure != toxicity; no safety claim. These updates do not change the final decision or support F10 superiority, efficacy, specificity, FPR, safety, or biological discovery.
