# H1 feasibility determination and author-data request

Date: 2026-11-21. Status: **H1 BLOCKED pending data.** Nothing here is sent. The user sends any request.

## 1. Determination

H1 (context-aided retrieval within a tested candidate universe) needs a complete, per-comparison list of
coverage-qualified tested exons with outcomes. That list is not in any verified local material.

Endpoints and universes that must not be confused:

| Item | Definition (source) | Status |
|---|---|---|
| S4 events | 724 large-effect events, absolute dPSI > 0.5 | Local (S4 PDF). Responders only. |
| Splicing-prediction positives | In-frame exons with significant PSI change and absolute dPSI >= 0.5 (Methods) | Definition only |
| Combined-model positives | Exon-SBO pairs with significant dPSI > 0.2 (Methods) | Not local |
| Combined-model negatives | Other exons with at least 15 reads in both treated and control (Methods) | Not local |
| Splicing filter | Exons with coverage under 15 in cases or controls removed "owing to low power" | Definition only |

The uploaded file `conference/model_v2/data/holgerson/Supp_TableS4.pdf` is byte-identical (SHA-256
`e64e1b7b5e554b6b...`) to `feng/sj-pdf-4-nat-10.1089_nat.2020.0921.pdf`. It adds no evidence.
(The file's real name is `Supp_TableS4.pdf`, not `Supp_Tables4.pdf`.)

No fabricated negatives, no inferred denominators, no FDR, precision or AUROC computed from S4.

## 2. Sources checked (stop here; no open-ended searching)

| Source | Outcome |
|---|---|
| Local S1-S6 PDFs (E0 audit) | S1 design (105 comparison rows), S4 responders (724), S5 differential expression (30,572 rows). No per-comparison tested-exon table. |
| PMC article PMC8713556 (fetched 2026-11-21; first ~40k characters verbatim, remainder a model summary) | Raw RNA-seq "proprietary and will only be made available to not-for-profit groups"; "Processed data are provided in Supplementary Tables." No GEO/SRA/ENA/dbGaP accession found. Summary-level only for these two sentences; verify against the publisher PDF. |
| Web search, two queries (title, data-availability) | No accession or processed exon table found. Data availability statement not returned by search. |
| bioRxiv preprint 10.1101/2020.09.03.281667 | Located; supplements not inspected. UNKNOWN. |

Unchecked, one more bounded step if the user wishes: the publisher page (doi.org/10.1089/nat.2020.0921) and bioRxiv
supplementary files, for any table not duplicated in S1-S6. Outcome UNKNOWN.

Implication: raw data may be requestable by "not-for-profit groups". Whether a student research project
qualifies is for the user and the authors to settle. Raw reads would require our own re-quantification, which is a
large compute step. Not authorized under the no-new-genome-scale-compute rule.

## 3. Draft request (for the user to edit and send)

To: Dr. Amit G. Deshwar (corresponding author, Deep Genomics), address as printed in the article.

Subject: Request for processed exon-level results, Holgersen et al. 2021, Nucleic Acid Ther 31(6):392-403

Dear Dr. Deshwar,

I am a student researcher [institution, supervisor, and contact details to be filled in by the sender]
studying how well sequence- and RNA-context-based predictions anticipate experimentally observed
splicing changes after steric-blocking oligonucleotide treatment. Your 2021 study is the most complete
transcriptome-wide benchmark we have found. The supplementary tables contain the responder events (S4), but
we cannot construct a valid retrieval evaluation without the set of exons that were assayed. We would
be grateful if you could share, or advise on the possibility of sharing, any of the following processed,
non-sequence-level results:

1. Comparison and SBO identifiers, linked to Supplementary Table S1.
2. For every coverage-qualified exon in each comparison: exon identifier, coordinates, strand and reference assembly.
3. Treated and control read coverage, and per-comparison PSI and delta-PSI.
4. Significance values and testing status, including exons filtered out and the reason.
5. Replicate and experimental metadata.
6. The labels, thresholds and inclusion criteria used for the benchmark model (delta-PSI above 0.2 and 0.5 analyses).

We are not asking for raw reads. We will cite the study, respect any terms you set, and will not redistribute
the data. We are glad to share our analysis plan and results with you. If a data-use agreement is required, please let us know.

Thank you for your time.
[Sender name, affiliation, contact]

## 4. If data arrive

Before reopening H1, audit: source and license, schema, assay identity, label definitions, split feasibility
(ASO family, window, study). Only then define the candidate universe and metrics, and freeze them in a dated commit.
A coverage-only table establishes which exons were assayed but may not reproduce the original labels or define
scientifically meaningful negatives. Treat that as a limitation.

## 5. What would unlock stronger claims
- Per-comparison tested-exon table with PSI, dPSI, significance: unlocks H1 retrieval metrics.
- The same for at least three studies: unlocks leave-study-out.
- New prospectively frozen experimental outcomes: unlocks independent validation.
