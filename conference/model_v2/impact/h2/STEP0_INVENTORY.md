# H2 Step 0 — descriptive responder inventory

Descriptive inventory only. No feature–outcome association, AUROC, precision, FDR, or inferential test was computed.

## Sources and parse QC

- S4 source: `/home/dashii/smt-isef/feng/sj-pdf-4-nat-10.1089_nat.2020.0921.pdf`; identified by its 11-column event table header; 724 events parsed (expected 724).
- S1 source: `/home/dashii/smt-isef/feng/sj-pdf-1-nat-10.1089_nat.2020.0921-2.pdf`; verified by its `ID / SBO / Cell type / Cases / Controls / Sequence / Category` header; 105 source comparisons parsed, of which 75 join to S4 (expected 75).
- Distinct SBOs among S4-linked comparisons: 63 (expected 63).
- Duplicate S4 event keys `(comparison_id, raw_interval_string)`: 0.
- Unparsable S4 rows: 0; S4 rows without an S1 join: 0.
- dPSI (`case_psi - control_psi`) min/max: -0.92806604 / 0.78333333; absolute min/max: 0.50007958 / 0.92806604.
- All events have `|dpsi| > 0.5`: YES.
- Missing RNA-plex / RNA-cofold dG: 7 / 7 rows.
- S4 distance fields preserve the source literal `background`; it is not converted to a fabricated numeric score.

## Distributions

- Exon-body edit distance: n numeric=294; missing=0; background=430; min/Q1/median/Q3/max = 0, 3, 4, 5, 5.
- Padded edit distance: n numeric=342; missing=0; background=382; min/Q1/median/Q3/max = 0, 3, 4, 5, 5.
- RNA-plex dG: n numeric=717; missing=7; background=0; min/Q1/median/Q3/max = -40.2, -22.6, -18.8, -15.8, -1.
- RNA-cofold dG: n numeric=717; missing=7; background=0; min/Q1/median/Q3/max = -27.7969, -11.3672, -8.65625, -6.21094, -0.109985.

## Fraction above exon-body edit-distance threshold

`background` is only a categorical source value. For each k, the table therefore reports an exact fraction among numeric rows and bounds over all events; a single all-event fraction is UNKNOWN without the category's numeric definition.

| k | numeric n | numeric fraction > k | all-event lower bound | all-event upper bound |
|---:|---:|---:|---:|---:|
| 0 | 294 | 0.959184 | 0.389503 | 0.983425 |
| 1 | 294 | 0.911565 | 0.370166 | 0.964088 |
| 2 | 294 | 0.843537 | 0.342541 | 0.936464 |
| 3 | 294 | 0.659864 | 0.267956 | 0.861878 |
| 4 | 294 | 0.418367 | 0.169890 | 0.763812 |
| 5 | 294 | 0.000000 | 0.000000 | 0.593923 |
| 6 | 294 | 0.000000 | 0.000000 | 0.593923 |

## Interval reuse

- Distinct raw exon intervals: 486.
- Distinct exon intervals appearing in more than one SBO: 91.

## Coordinate convention evidence

- `start <= end`: YES for all 724 rows.
- 0-based versus 1-based: UNKNOWN. S1/S4 provide no explicit coordinate convention, and Step 0 performs no external genome/transcript join.

## Effective-sample-size descriptors (SBO cluster unit)

- Clusters: 63 SBOs; events per SBO min/Q1/median/Q3/max = 1, 2, 6, 12.5, 157; mean = 11.4921.
- Maximum cluster share: 157/724 = 0.216851.
- Top-5 cluster shares: DG992 157/724=0.216851; DG745 46/724=0.063536; DG38 38/724=0.052486; DG1063 32/724=0.044199; DG952 32/724=0.044199.
- DEFF / scalar ESS: UNKNOWN and not claimed. Events are nested within unequal SBO clusters, some SBOs occur in multiple comparisons/cell types, and no intracluster correlation or analysis model is specified; cluster-size descriptors are the supportable Step-0 summary.

### Events per SBO

| value | events |
|---|---:|
| DG1061 | 22 |
| DG1063 | 32 |
| DG1064 | 1 |
| DG131 | 4 |
| DG132 | 3 |
| DG1693 | 26 |
| DG189 | 3 |
| DG199 | 1 |
| DG2382 | 1 |
| DG2388 | 1 |
| DG2398 | 13 |
| DG2399 | 2 |
| DG2402 | 23 |
| DG31 | 4 |
| DG38 | 38 |
| DG553 | 1 |
| DG604 | 7 |
| DG624 | 7 |
| DG664 | 1 |
| DG740 | 6 |
| DG744 | 2 |
| DG745 | 46 |
| DG752 | 6 |
| DG755 | 9 |
| DG759 | 10 |
| DG767 | 15 |
| DG768 | 12 |
| DG769 | 4 |
| DG783 | 28 |
| DG936 | 6 |
| DG948 | 2 |
| DG950 | 8 |
| DG952 | 32 |
| DG958 | 15 |
| DG959 | 9 |
| DG960 | 22 |
| DG962 | 1 |
| DG964 | 2 |
| DG965 | 2 |
| DG966 | 12 |
| DG967 | 1 |
| DG968 | 8 |
| DG969 | 2 |
| DG970 | 3 |
| DG971 | 3 |
| DG973 | 8 |
| DG974 | 3 |
| DG975 | 4 |
| DG976 | 6 |
| DG977 | 16 |
| DG978 | 9 |
| DG979 | 6 |
| DG981 | 13 |
| DG982 | 3 |
| DG983 | 2 |
| DG984 | 1 |
| DG985 | 6 |
| DG986 | 1 |
| DG987 | 10 |
| DG988 | 15 |
| DG989 | 3 |
| DG990 | 5 |
| DG992 | 157 |

### Events per comparison

| value | events |
|---|---:|
| 114 | 26 |
| 116 | 7 |
| 117 | 24 |
| 12 | 4 |
| 120 | 6 |
| 121 | 2 |
| 122 | 32 |
| 123 | 8 |
| 124 | 1 |
| 125 | 3 |
| 13 | 3 |
| 134 | 10 |
| 135 | 1 |
| 136 | 4 |
| 14 | 10 |
| 15 | 15 |
| 16 | 4 |
| 17 | 15 |
| 170 | 1 |
| 18 | 9 |
| 180 | 1 |
| 181 | 1 |
| 19 | 22 |
| 191 | 13 |
| 193 | 2 |
| 194 | 23 |
| 195 | 1 |
| 196 | 1 |
| 197 | 65 |
| 198 | 64 |
| 206 | 4 |
| 21 | 1 |
| 227 | 5 |
| 228 | 6 |
| 23 | 2 |
| 24 | 2 |
| 25 | 12 |
| 26 | 1 |
| 27 | 8 |
| 28 | 2 |
| 29 | 3 |
| 3 | 2 |
| 30 | 3 |
| 32 | 8 |
| 33 | 3 |
| 34 | 4 |
| 35 | 6 |
| 36 | 16 |
| 37 | 9 |
| 38 | 6 |
| 4 | 6 |
| 40 | 13 |
| 41 | 3 |
| 42 | 2 |
| 43 | 1 |
| 44 | 6 |
| 45 | 1 |
| 46 | 10 |
| 47 | 15 |
| 48 | 3 |
| 49 | 5 |
| 5 | 9 |
| 6 | 9 |
| 61 | 12 |
| 62 | 1 |
| 63 | 22 |
| 65 | 32 |
| 7 | 1 |
| 75 | 1 |
| 79 | 27 |
| 8 | 7 |
| 81 | 22 |
| 86 | 1 |
| 87 | 27 |
| 9 | 7 |

### Events per cell type

| value | events |
|---|---:|
| HEK293T | 336 |
| HepG2 | 257 |
| PXB | 131 |
