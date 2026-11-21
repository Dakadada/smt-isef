# Optional prospective-validation proposal (DRAFT for Singh lab discussion)

Status: DRAFT. The Singh lab has not agreed. No experimental work is authorized or started. This is not a
prerequisite for the rest of the research. If no lab experiments are possible, the public-data program
continues and is not called prospective. The July experiments remain retrospective and exploratory.

## 1. Biological hypothesis (falsifiable)
Among a small set of new SMN2 exon-7-targeting ASO conditions, the pre-registered ranking of measured exon-7
inclusion change, produced from sequence, hybridization-energy and RNA-context features, agrees with the
measured ranking better than a complementarity-plus-energy baseline (baseline B). Falsified if the framework's
rank agreement does not exceed baseline B's by the pre-specified margin, or if measured effects cannot be ordered
reliably (replicate noise exceeds between-ASO differences).

## 2. Evaluation set
- About 5 to 10 independently evaluated ASO conditions. Each is one distinct ASO sequence (chemistry and length
  recorded). Not 5 to 10 lanes of one ASO.
- Candidates fixed from the model before measurement, from verified positions only. 3UP8 is excluded. F18, F14 and
  F10 are eligible only where their own inputs are verified (see `3UP8_AND_PLACEMENT_VERIFICATION.md`).
- Must include inert and positive reference conditions chosen by the lab (e.g. a non-targeting control and a known active ASO)
  so the assay's dynamic range is visible.

## 3. Outcomes, controls, replicates
- Primary outcome: exon-7 inclusion fraction by RT-PCR, with the product-identity anchor (size or sequence) and
  band identities defined by the lab before the gels are run. Quantification linearity and detection limits must be
  checked independently of arithmetic correctness. Same method for every condition.
- Controls: untreated, non-targeting ASO of matched chemistry, positive-control ASO, no-RT.
- Replicates: at least 3 independent biological replicates per condition (separate transfections and RNA isolations).
  Technical replicates do not count toward n.
- Randomized lane layout and blinding of the quantifier to the predictions where practical.

## 4. Verifying identities and assignments
Before measurement the lab supplies a signed lane map (condition per lane, per gel), oligo sequences with vendor
lot or synthesis record, chemistry, concentration and transfection protocol. The map is committed unchanged. Band
identities are resolved from size or sequencing evidence only, never from the model's predictions or desired trends.

## 5. Freezing predictions
1. Write the candidate list, features, model version and the prediction (rank, and effect if available) for every condition.
2. Commit it to git with its SHA-256 and a timestamp, and tag it before the first measurement.
3. Record the hash of the lane map and evaluation protocol in the same commit. Do not edit afterwards. Deviations are logged
   in a new file, never by editing the frozen record.
4. Outcomes are revealed to the analysis only after the tag. The analysis script is also committed before outcomes arrive.

## 6. Pre-determined comparison and reporting
- Primary metric: Spearman correlation between predicted and measured ranking across independent conditions, and
  top-k agreement for a fixed k. Report all conditions, including failures.
- Primary contrast: framework (E) versus baseline B (complementarity plus energy). Others secondary.
- Uncertainty: bootstrap over biological replicates and conditions, reported with the caveat that intervals from 5 to 10
  conditions are wide. No p-value claim if the cluster count is too small.
- Success, failure and equivalence margin set in the frozen record before outcomes.

## 7. What it could and could not show
Could show: whether predictions made before measurement rank new SMN2 exon-7 conditions better than the baseline
in this assay, or show a clear failure. Could not show: generalization across genes, cell types or chemistries; off-target
splicing; efficacy or safety; statistical significance of a small ranking difference. With 5 to 10 conditions it is an exploratory
prospective assessment, not strong evidence of generalized performance.

## 8. Dependencies and approvals needed from the user and lab
Lab agreement and capacity, who funds and performs the work, ethics or safety sign-off if required by the institution,
and written permission for any use of the resulting data. Nothing here may be presented as authorized by the lab.
