# Prior art: initial substantive review

Status: initial review, not a systematic one. The nine references below were supplied and
verified externally by the project owner (bibliographic identifiers and published findings).
Only the published summaries were inspected. No paper's full supplements were audited.
Anything not stated in the supplied summaries is UNKNOWN and is not inferred.

## 1. References

**Evidence level for every number below:** owner-supplied summary; full text and supplements not
audited. Do not use any figure (Holgersen sensitivity and FDR, the 5.72-fold screening reduction,
Scharner 17/108) for threshold or budget selection until its denominator and validation design
are extracted from the source.

| # | Citation | DOI |
|---|---|---|
| 1 | A therapeutic ASO encompassing 2'-O-methoxyethyl modification triggers unique perturbation of the transcriptome. NAR Molecular Medicine (2026) | 10.1093/narmme/ugag002 |
| 2 | Determining off-target effects of splice-switching ASOs using short-read RNAseq in neuronally differentiated human iPSCs. Human Molecular Genetics (2025) | 10.1093/hmg/ddaf153 |
| 3 | Holgersen et al. Transcriptome-wide off-target effects of steric-blocking oligonucleotides. Nucleic Acid Therapeutics (2021) | 10.1089/nat.2020.0921 |
| 4 | Kimi et al. ASOG: AntiSense Oligonucleotide Generator. Comput Struct Biotechnol J (2025) | 10.1016/j.csbj.2025.09.022 |
| 5 | Andersson et al. Assessing hybridization-dependent off-target risk for therapeutic oligonucleotides: updated industry recommendations. Nucleic Acid Therapeutics (2025) | 10.1089/nat.2024.0072 |
| 6 | Hill et al. Accurately modeling RNase H-mediated ASO efficacy. Mol Ther Nucleic Acids (2026) | 10.1016/j.omtn.2026.103004 |
| 7 | Chiba et al. eSkip-Finder. Nucleic Acids Research (2021) | 10.1093/nar/gkab442 |
| 8 | Scharner et al. Hybridization-mediated off-target effects of splice-switching ASOs. Nucleic Acids Research (2020) | 10.1093/nar/gkz1132 |
| 9 | Kang et al. ASOptimizer. Nucleic Acids Research (2025) | 10.1093/nar/gkaf392 |

Unverified linkage: this repo's evidence files reference accession GSE307431 (PRJNA1321660) and
a "validated off-targets" positives memo (`feng/artifacts/bench/positives_v50_README.md`). Whether
that accession belongs to reference 1, reference 2 or neither is UNKNOWN until checked against
the papers' data-availability statements.

## 2. Comparison matrix

"Our pipeline already duplicates" refers to model-v2 J-modules as documented in
`BASELINE_INVENTORY.md`. Those are descriptive and proxy features, not validated performance.

### 1. F18MOE / SMN2 ISS-N1 (NAR Mol Med 2026, 10.1093/narmme/ugag002)
- **Modality and context:** Splice-switching ASO with 2'-MOE chemistry (F18MOE) at SMN2 ISS-N1. Cell system: UNKNOWN.
- **Inputs and features:** Not a predictive model per the supplied summary. Examines sequence, chemistry and regulatory-sequence context.
- **Ground truth:** Observed transcriptome-wide splicing effects. Assay details UNKNOWN.
- **Scale and independent units:** UNKNOWN.
- **Validation scheme:** Experimental comparison across chemistry and ASO length. Reduced off-target splicing on shortening is reported.
- **Reported performance:** None applicable. No prediction metric.
- **Limitations for us:** Single ASO family. It is a descriptive experimental result, not a benchmark of predictors.
- **Our pipeline duplicates:** Context and length sensitivity features exist (J3/J5/J10), but nothing validated.
- **Distinct question remaining:** Whether context features predict which observed events occur, and when they fail. The shortening and chemistry effect itself is prior art.

### 2. Three SSOs in iPSC-derived neurons (Hum Mol Genet 2025, 10.1093/hmg/ddaf153)
- **Modality and context:** Three splice-switching ASOs against three transcripts, neuronally differentiated human iPSCs, short-read RNA-seq.
- **Inputs and features:** Hybridization-based explanation of events. Other features UNKNOWN.
- **Ground truth:** Differential splicing events from RNA-seq, with experimental validation of some.
- **Scale and independent units:** 3 ASOs. Replicates UNKNOWN.
- **Validation scheme:** Partial experimental validation. Independent held-out evaluation UNKNOWN.
- **Reported performance:** Only a minority of detected differential splicing events could be explained by hybridization (per the supplied summary; denominator UNKNOWN).
- **Limitations for us:** Very few ASOs. It establishes that most observed events are not hybridization-explained, so complementarity alone cannot be the whole story.
- **Our pipeline duplicates:** Complementarity and mismatch baselines (J10).
- **Distinct question remaining:** What distinguishes the explained minority from the unexplained majority, and whether context features recover them under a defined denominator.

### 3. Holgersen et al. 2021 (Nucleic Acid Ther, 10.1089/nat.2020.0921)
- **Modality and context:** Steric-blocking oligonucleotides, 81 SBOs. Cell system: UNKNOWN beyond the paper.
- **Inputs and features:** Complementarity (edit distance) plus splicing-model features in a machine-learning approach.
- **Ground truth:** Observed differential splicing. Responder-only supplementary tables (S4) exist in this repo.
- **Scale and independent units:** 81 SBOs. Event-level units are not independent of ASO.
- **Validation scheme:** Evaluation at fixed FDR. Grouping details UNKNOWN. Preserve the authors' definitions.
- **Reported performance (original denominators required):**
  - Edit-distance-3 screen: sensitivity 14%, FDR 99%.
  - ML approach: sensitivity 4% to 26% at fixed FDR 90%.
  - Any quoted figure must carry the authors' own denominator and constraints.
- **Limitations for us:** Responder-only supplements. Absence from S4 is not a negative label. Raw FASTQ is proprietary or conditional (per inventory).
- **Our pipeline duplicates:** Complementarity plus splice-model features is established prior art, not our contribution.
- **Distinct question remaining:** Independent cross-study evaluation, failure analysis and reliability categories, where the denominator permits.

### 4. ASOG (CSBJ 2025, 10.1016/j.csbj.2025.09.022)
- **Modality and context:** Candidate-generation and annotation system.
- **Inputs and features:** Structure, splice-site prediction, hybridization thermodynamics, modification information, off-target search.
- **Ground truth:** UNKNOWN. May be a tool rather than a benchmarked predictor.
- **Scale, validation, performance:** UNKNOWN.
- **Limitations for us:** Not audited beyond the summary.
- **Our pipeline duplicates:** Substantial feature overlap. Feature combination is not novel.
- **Distinct question remaining:** Whether such annotations predict observed effects, and when not. Not a tool-building contribution.

### 5. Industry recommendations (Nucleic Acid Ther 2025, 10.1089/nat.2024.0072)
- **Modality and context:** Guidance for hybridization-dependent off-target risk assessment.
- **Inputs and features:** Computational identification, transcriptomics, cell-context relevance, experimental verification, risk management.
- **Ground truth, scale, validation, performance:** Not applicable. This is guidance, not a benchmark.
- **Limitations for us:** Supplies a workflow framing and no quantitative baseline.
- **Our pipeline duplicates:** Computational identification step only.
- **Distinct question remaining:** Quantifying when the computational step has predictive value. Do not cite it as evidence of model performance.

### 6. OligoAI / ASO Atlas (Mol Ther Nucleic Acids 2026, 10.1016/j.omtn.2026.103004)
- **Modality and context:** RNase H-mediated knockdown. A different mechanism from steric-blocking splice switching.
- **Inputs and features:** Sequence, RNA context, chemistry, dose.
- **Ground truth:** Large-scale efficacy measurements. Size UNKNOWN.
- **Reported performance:** 5.72-fold reduction in screening effort versus random selection in one experimental application (KCNT2). Denominator UNKNOWN.
- **Limitations for us:** Different modality. Do not transfer accuracy or screening-efficiency claims. Do not mix its labels with splicing outcomes.
- **Our pipeline duplicates:** Context and chemistry as feature classes only.
- **Distinct question remaining:** A budget-style metric (recall at fixed follow-up) is borrowed as a design idea only. It needs its own splicing-specific evaluation.

### 7. eSkip-Finder (NAR 2021, 10.1093/nar/gkab442)
- **Modality and context:** Exon-skipping ASO efficacy predictor, with a web application and database.
- **Inputs and features:** Sequence, binding and structural features.
- **Ground truth:** Exon-skipping efficacy. Chemistry and assay specifics UNKNOWN.
- **Scale, validation, performance:** UNKNOWN.
- **Limitations for us:** Targets on-target exon skipping, not off-target assessment.
- **Our pipeline duplicates:** Predicting splice-related ASO outcomes from combined features is established prior art.
- **Distinct question remaining:** Off-target and context-dependent failure, with explicit reliability separation.

### 8. Scharner et al. 2020 (NAR, 10.1093/nar/gkz1132)
- **Modality and context:** Splice-switching ASO hybridization off-targets.
- **Inputs and features:** Predicted off-target sites from sequence matching.
- **Ground truth:** Experimental mis-splicing.
- **Scale:** 108 predicted off-target sites assessed for one ASO, 17 mis-splicing events identified.
- **Validation scheme and performance:** UNKNOWN beyond counts. The 17/108 is a count of tested predicted sites for one ASO, not a general rate.
- **Limitations for us:** One ASO. It shows sequence matching alone is insufficient and chemistry matters.
- **Our pipeline duplicates:** Mismatch and complementarity baselines.
- **Distinct question remaining:** Does adding context explain which of the matched sites mis-splice, across ASOs and studies?

### 9. ASOptimizer (NAR 2025, 10.1093/nar/gkaf392)
- **Modality and context:** Chemical-modification optimization by deep learning.
- **Inputs, ground truth, scale, validation, performance:** UNKNOWN.
- **Limitations for us:** Different task. Do not conflate with splice-switching off-target prediction.
- **Our pipeline duplicates:** Nothing identified.
- **Distinct question remaining:** None directly. Cited as competing computational work only.

## 3. Novelty exclusions

Cannot be claimed as original:
- Combining ASO binding with splice-model information (reference 3).
- Using RNA structure, sequence, thermodynamics and splice-site annotations together (reference 4).
- Shorter ASOs may reduce off-target splicing (reference 1).
- Chemistry matters for off-target effects (references 1 and 8).
- Complementarity-only screening has substantial false-positive limitations (references 3 and 8).
- A general ASO candidate-ranking tool (references 4, 6 and 7).

## 4. Validation boundaries

- July exon-7 and exon-3 outcomes are already seen and exploratory. They cannot become prospective validation.
- Reference 1 has already influenced project planning. It is not an independent hypothesis source for ISS-N1 shortening.
- Holgersen S4 is responder-only. Its absences are not negatives.
- RNase H efficacy labels are not mixed with steric-blocking splicing outcomes.
- The sealed feng benchmark and preregistration boundaries are untouched.

## 5. Outstanding uncertainties

- Full supplements and data-availability statements for references 1 to 9 are unaudited.
- The accession-to-paper mapping for GSE307431 and PRJNA1321660 is unverified.
- Independent units, replicate structure and validation schemes for references 1, 2, 4, 7 and 9 are UNKNOWN.
- Whether any prior study already stratifies off-target prediction failure by RNA accessibility or splice-site geometry is UNKNOWN. This is not an exhaustive search, so absence of a known study is not evidence of novelty.

## 6. Proposed falsifiable gap (hypothesis, not a verified contribution)

**Hypothesis G.** In externally grouped, retrospective reanalysis of public steric-blocking splicing data with
measured outcomes over a defined denominator, RNA-context features (accessibility, splice-site
geometry, sequence-ablation sensitivity) explain variation in observed splicing change beyond
complementarity and interaction-energy baselines in some identifiable regimes. They fail in others,
and those failures are partly predictable from evidence-status descriptors (missing features, instability,
out-of-assay-coverage, out-of-distribution).

Falsified if:
- Grouped, leakage-safe evaluation shows no improvement over baselines in any stratum.
- Failure categories do not associate with observed errors.
- The data lack enough independent units (see `IMPACT_RESEARCH_PLAN.md`).

A negative or underpowered result is a valid outcome. No result is claimed here.
