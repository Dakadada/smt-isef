# E0 identifiability and independence COUNT audit

Scope: count-only audit of the four allowed candidate-source groups. No model was fit; no outcome–feature association or performance metric was computed; no sealed/excluded source was opened. “Independent unit” below means the highest defensible intervention unit in the supplied source, not a claim that repeated experiments, related target windows, or events within an ASO are independent. Feature joins are **not computed** because the allowed inputs do not include a paired model_v2 J-feature table; this audit does not infer joinability from coordinates alone. Per instruction, no G0 pass/fail is assigned.

## 1. Holgersen et al. 2021 and Supplementary Tables S1–S6

| Field | Count/audit result | Evidence |
|---|---|---|
| Independent ASO-family units | **81 unique SBO sequences** (82 DG identifiers because DG111 and DG2386 share one sequence); one retrospective paper | Main paper p.1 states 81 SBOs; S1 pp.1–3 supplies sequence and DG ID |
| Studies / experiments | **1 study; 105 RNA-seq comparisons** | Main paper p.2: 105 experiments, each SBO versus mock, 2–6 biological replicates (median 3); S1 pp.1–3 has 105 comparison rows |
| Events per ASO | Differential-splicing event counts across the 105 comparison rows: **sum 1,480; median 5; range 0–140** | S1 pp.1–3, columns `Differential splicing events`; main paper p.5 independently states median 5, range 0–140 |
| Outcome type | Transcriptome-wide exon PSI/dPSI differential splicing; differential expression for a 46-SBO subset | Main paper pp.3–4 (PSI definition and tests), p.5 (subset) |
| Complete tested-event denominator documented? | **NO.** The eligible universe is defined (78,541 in-frame exons before per-comparison coverage filtering; 34,004–47,427 filtered), but no row-complete tested-event universe is supplied locally. S4 contains the **724 responder events** only; raw RNA-seq is proprietary. S5 exists and contains **30,572 differential-expression rows**, not the splicing denominator. | Main paper p.4 (universe/filter), p.8 (724 large changes), p.10 (raw proprietary; processed supplements); S4 pp.1–17; S5 pp.1–744 |
| Valid negatives possible? | **YES in the original analysis, but not reconstructible from the local supplements alone.** Covered, tested, non-significant exons were treated as negatives; their complete row set is absent. | Main paper pp.4–5: all other exons with ≥15 reads in cases and controls used as negatives |
| Join coverage to model_v2 J tables | **not computed** | No paired J-feature table is among the permitted sources |
| Cluster-size distribution | Experiments per unique sequence: **63×1, 15×2, 1×3, 1×4, 1×5** (81 clusters, 105 rows). Biological replicates per condition: **2–6, median 3**. | S1 pp.1–3 (sequence/case/control columns); main paper p.2 |
| Requested structure check | **S1 design: YES** (cases, controls, sequence, category, event counts); **S4 responders: YES** (724 exon–SBO rows); **S5: YES** (30,572 rows); **full tested-event universe stated: NO** (defined/aggregated, not enumerated). | S1 p.1 header; S4 p.1 header; S5 p.1 header; main paper pp.4, 8, 10 |

## 2. Stage-A deposited evidence

| Field | Count/audit result | Evidence |
|---|---|---|
| Independent ASO-family units | **2 positional ASO families represented by 4 treated ASO arms**: ASO1 and the F18/F20 target family (F18MOE, F18OMe, F20PMO); plus **1 non-ASO dCas13d guide arm** | `artifacts/judge-demo/stageA-complete-20260831/evidence.json:28-35,112-119,242-301` |
| Studies | **3 deposited study families**: GSE167762/PRJNA705187, PRJNA1052769, GSE307431/PRJNA1321660 | `evidence.json:34,112,216` |
| Events per ASO | **1 event per arm**: SMN2 exon-7 inclusion | `evidence.json:41,119,249-301` |
| Outcome type | Targeted fragment-level inclusion/skipping junction-marker PSI observations | `evidence.json:31-45` |
| Complete tested-event denominator documented? | **NO.** This is a one-event evidence snapshot, not a transcriptome-wide tested-event universe. | `evidence.json:29-41,527-529` |
| Valid negatives possible? | **YES for within-study null interventions**, not as negative exons: scramble-MOE (3 observations) and non-targeting guide (2); scramble-PMO has one missing/excluded row. | `evidence.json:2-25,164-223,320-327,476-483` |
| Join coverage to model_v2 J tables | **not computed** | No paired J-feature table is among the permitted sources |
| Cluster-size distribution | Treated intervention observations: **ASO1 3, F18MOE 3, F18OMe 3, F20PMO 3, dCas13d 2**. Nulls: **scramble-MOE 3, non-targeting guide 2**; one excluded scramble-PMO row. | `evidence.json:29-197,216-523`; excluded row `:2-25` |

## 3. Harmonized positional ASO literature set

| Field | Count/audit result | Evidence |
|---|---|---|
| Independent ASO-family units | **125 ASO target windows** across three publications: Hua 2007 **48**, Hua 2008 **58**, Singh 2010 **19** | `feng/artifacts/phase0_arm_a_overlap/harmonized_aso_positions.csv:1-126`; source transitions at `:2,50,108` |
| Studies | **3** | Same source column/line ranges |
| Events per ASO | **1 assayed SMN2 exon-7 inclusion event per ASO row** | CSV `region`, `effect_direction`, and `effect_magnitude` columns, `:1-126` |
| Outcome type | Positional intervention outcome: exon-7 inclusion direction/magnitude, with some values only figure-reported or discordant | CSV header and examples `:1-4,50-52,108-110` |
| Complete tested-event denominator documented? | **YES for the represented positional screens:** all 125 table/figure ASO rows are enumerated; **UNKNOWN** whether these exhaust every ASO ever tested outside the cited tables/figures. | CSV `source_locator` and complete row list `:1-126` |
| Valid negatives possible? | **YES as tested neutral/no-effect ASOs within the enumerated screens**, but they are same-event intervention negatives rather than independent negative events. | CSV `effect_direction` column, `:1-126` |
| Join coverage to model_v2 J tables | **not computed** | No paired J-feature table is among the permitted sources |
| Cluster-size distribution | By source-qualified ASO window: **125 clusters of size 1**. Study sizes: **48, 58, 19**. These are not 125 independent studies. | CSV `source`, `aso_id`, `distinct_window_key`, `:1-126` |

## 4. F18MOE/nusinersen validated-positive list

| Field | Count/audit result | Evidence |
|---|---|---|
| Independent ASO-family units | **1** (F18MOE/nusinersen) | `feng/artifacts/bench/positives_v50_README.md:10-17` |
| Studies | **1** (Ottesen et al. 2026; GSE307431) | `positives_v50_README.md:10-12` |
| Events per ASO | **8 selected validated skipped-exon positives** | `positives_v50_README.md:14-20` |
| Outcome type | Alternative-splicing validation of enhanced exon skipping | `positives_v50_README.md:14-20` |
| Complete tested-event denominator documented? | **NO.** Eight randomly selected enhanced-skipping exons are listed; the full tested/eligible event universe is not in this source. | `positives_v50_README.md:14-20,74-79` |
| Valid negatives possible? | **NO from this positive-only list.** A future control-only detectable universe is specified but not present here. | `positives_v50_README.md:74-79` |
| Join coverage to model_v2 J tables | **not computed**; the source does contain candidate v50 coordinates/keys for 8/8 | Candidate mapping evidence `positives_v50_README.md:26-29,41-58`; coordinate-frame warning `:81-87` |
| Cluster-size distribution | **1 ASO cluster of size 8 events** | `positives_v50_README.md:14-20` |

## Count-only identifiability summary

Holgersen is the only allowed source with many ASO sequences and a transcriptome-wide tested-universe definition, but its local supplements omit the row-complete negative universe. Stage-A has replication and null interventions but only one event. The harmonized set has many positional ASOs but one shared biological event and only three study clusters. The F18MOE list has eight events but one ASO and is positive-selected. These are independence/denominator facts only; **G0 is not adjudicated** because thresholds have not been derived.
