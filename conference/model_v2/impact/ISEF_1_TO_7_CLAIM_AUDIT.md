# ISEF Items 1–7 claim audit

Date: 2026-11-21. Scope: repository sources only. Literature statements lacking a repository source are marked `UNVERIFIED-FROM-REPO`.

## Claim matrix

| Proposed claim | Status | Defensible wording |
|---|---|---|
| F18/F14/F10 bind ISS-N1 with calibrated MOE ΔG | **UNSUPPORTED** | M1 is complete only as a sequence-verified ViennaRNA/RNAduplex unmodified-RNA proxy. Mg2+ is unsupported, and no 2′-MOE/phosphorothioate calibration exists. |
| Binding energy predicts PSI | **BLOCKED** | July data are exploratory; exon-3 has n=1/ASO and exon-7 lane/product identities remain unresolved. Describe, do not regress. |
| Shortening improves transcriptome specificity | **UNSUPPORTED; current proxies point opposite** | Under fixed computational definitions, shorter F14/F10 sequences have more genomic matches and larger predicted off-target burdens. Whether register-dependent shorter MOE ASOs reduce observed effects is published biology, not established by these predictions. |
| Item 3 predicts 445 off-target genes | **FALSE** | 445 refers to differentially expressed genes in the 2026 F18MOE study, not predicted hits. Keep measured DE genes separate from sites/loci/transcripts/genes predicted by sequence search. |
| POLR2H exon 2 validates this pipeline | **UNSUPPORTED** | It is a published case study. A preregistered prediction and independent outcome comparison would be needed for validation. |
| Accessibility is irrelevant | **UNSUPPORTED** | H2b is inconclusive: +0.076 ΔSpearman, CI [−0.103,+0.242], with only 88/256 placement edit distances reproduced. |
| Exon context improves energy-only prediction | **NOT SUPPORTED in H2** | On 724 responder events/63 ASOs, six cheap exon-context features added +0.0007 AUROC, CI about [−0.012,+0.013]. This does not exclude other contexts or a tested-denominator task. |
| Dinucleotide null demonstrates zero FPR | **UNSUPPORTED** | It supplies empirical pipeline percentiles only. No verified experimental negatives or tested universe exists. |
| GTEx expression establishes toxicity risk | **UNSUPPORTED** | M7 joined GTEx v10 to J3 site genes descriptively, but expression is neither exposure nor splice response nor toxicity; no safety claim follows. |
| J2–J11 constitute a discovery | **UNSUPPORTED** | They are reusable infrastructure and descriptive proxies without a supervised endpoint or prospective validation. |
| F10 is the superior precision candidate | **HYPOTHESIS; presently disfavored by match-abundance proxies** | Test experimental outcome and chemistry under a frozen design; do not select it from current predictions. |

## Module-by-module prior-art ledger

| Module | Established by others | Our prior result | Genuinely new / new-insight comparison | Testable now | Missing |
|---|---|---|---|---|---|
| M1 | ISS-N1/nusinersen and chemistry/length effects; detailed source claims beyond `PRIOR_ART.md` are `UNVERIFIED-FROM-REPO` | Completed sequence/register verification and ViennaRNA/RNAduplex RNA:RNA proxy | Transparent comparison of model assumptions, not new biology | Done—exploratory proxy | Modified-duplex calibration; Mg2+ support; 3′UP8 authentication |
| M2 | Length/position effects are prior art | Completed source/evidence audit; no excluded values opened | Audit identifies why regression is not presently identifiable | Audit complete; regression blocked | Lane map, amplicon-size/sequence anchor, replicate structure, authorization |
| M3 | 2026 F18MOE/F14/F10MOE study reports register-dependent outcomes and POLR2H exon 2 | Item-3/J6–J10 predicted match landscapes | Directly comparing match abundance against mismatch-energy discrimination across the nested lengths is a useful computational comparison | Yes, bounded existing-artifact aggregation | Outcome-linked tested universe; chemistry-aware binding; expression/exposure |
| M4 | ISS-N1 regulatory mechanism broadly established | Completed conceptual schematic, Terra **ADVANCE** | No new contact mechanism demonstrated | Complete conceptual schematic | More primary sources; TSL3 remains unverified |
| M5 | Mismatch position/count and chemistry matter in ASO design literature | Completed fixed-register and re-optimized RNA:RNA proxy comparisons | Fixed-register F10/F18 ratio is model-only and normalization-sensitive; re-optimized result is not robust | Done—exploratory proxy | Indel/MOE outcome data and exhaustive prior-art audit |
| M6 | Sequence-preserving nulls are standard methodology | Seeded dinucleotide-shuffle results | Dataset-specific calibration only | Yes | Experimental negative universe |
| M7 | Tissue expression annotation is standard | GTEx v10 joined to J3 site genes | Descriptive tissue context only; no new biological or safety claim | Done—descriptive | Exposure, isoform membership, splice response, activity, and toxicity data |

## Prior art boundaries

- The 2026 F18MOE study, 2026 nusinersen review, Holgersen 2021, Scharner 2020, and ASO design literature establish that complementarity alone is insufficient and that length, register, chemistry, and context can matter. Detailed claims not present in `PRIOR_ART.md` or `docs/prior-art-defense.md` remain `UNVERIFIED-FROM-REPO`.
- Holgersen's local S4 is responder-only. It cannot yield specificity, FPR, precision, or safety.
- Scharner's 17/108 is one ASO's tested predicted sites, not a general rate.
- Combining thermodynamics, sequence, structure, and splice features is not novel by itself.
- If most modules are used only to illustrate published ISS-N1 biology, the project is an educational synthesis, not a discovery. The defensible original component is the reproducible audit of where computational proxies agree, conflict, and become unidentifiable.

## Translation language

| Class | Allowed example |
|---|---|
| Established | “ISS-N1 is an established SMN2 exon-7 splicing target.” |
| Supported inference | “Under this fixed GRCh38/v50 search, the shorter sequences have more predicted matching genes.” |
| Speculation | “Mismatch-energy discrimination may offset some abundance-driven risk in a chemistry- and register-dependent manner.” |
| Unsupported | “F10 is safer,” “zero off-target risk,” “clinically superior,” or “validated transcriptome specificity.” |

## Audit verdict

**ADVANCE only as a bounded, negative-aware computational audit. DO-NOT-ADVANCE as an efficacy, specificity, FPR, safety, or prospective-validation claim.**
