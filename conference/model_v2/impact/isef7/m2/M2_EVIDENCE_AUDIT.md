# M2 evidence audit: thermodynamics vs experimental PSI

Date: 2026-11-22. Scope: repository documentation plus `ls`/header-level file metadata only.
No lab quantification values were opened, parsed or reproduced here. The following were **not opened**:
the excluded exon-7 workbook (`conference/model_v2/data/wetlab/SMN2_Exon7_7_27+28_Complete_Data.xlsx`),
`psi25/SMN2_all_sources_PSI_band_assignment_audit.xlsx`, `psi25/Singh Lab Quantified Data.pdf`, and
anything sealed under `feng/`. No model was fit. No R², slope, correlation or p-value was computed.
Inventory table: `m2_source_inventory.tsv` (same directory).

## 0. Constraints applied (with sources)

- The lab files are unpublished Singh-lab records and permission is UNKNOWN. They must not be used as a
  prospective validation set (`impact/LAB_FILES_REMEDIATION.md:3-5,9-18,65-69`). The finding that
  they are already in public history is recorded at `LAB_FILES_REMEDIATION.md:71-78`. They are now
  untracked and git-ignored locally (commit `ec6cb9e`, unpushed, `:74`). This audit does not
  reproduce any of their values.
- The exon-7 workbook is excluded from fitting, selection, joins and analysis. Only its existence,
  hash and status may be listed (`impact/BASELINE_INVENTORY.md:82-83`;
  `ops/WETLAB_MANIFEST.json:95-98,111`).
- The exon-3 workbook is authorized only for separate exploratory positional work. It must never be
  treated as exon-7 validation (`BASELINE_INVENTORY.md:84-85`; `WETLAB_MANIFEST.json:9`).
- The July gels were already seen, so they cannot become prospective (`BASELINE_INVENTORY.md:36,86-87`).
- 3′UP8 is excluded. Its placement and sequence are unauthenticated (`impact/3UP8_AND_PLACEMENT_VERIFICATION.md:3-5`;
  `impact/ISEF_1_TO_7_INTEGRATION_PLAN.md:11`).
- `impact/E0_AUDIT.md` covers only Holgersen, Stage-A, the harmonized literature set and the
  F18MOE list (`E0_AUDIT.md:3,5-56`). **It does not audit the July Singh gels.** No E0 count exists for M2.

## 1. Source group A: endogenous SMN2 exon-7 ASO size series (Jul 27–28)

| Item | Documented in repo | Status |
|---|---|---|
| Files (ls only) | Root CSVs `Singh Lab Quantified Data - 7-27 truncated ASOs endogenous (including RT PCR) samples 1-9.csv` and `... - 7-28 ASO size comparison w samples 1-9 on endogenous gene (+RT PCR).csv`; `exon 3_7 /Raw Exports/7-27-…`, `7-28-unlabeled export - Sheet1.csv`; `exon 3_7 /Raw Gel Images/raw 7-27 …tif`, `raw 7-28 …tif`; `exon 3_7 /Gel Analyzer Work/7-27-26 gel work/`, `7-28-26 gel work/` (band, image and mw-curve JPGs, not opened) | present on disk, untracked/ignored |
| CSV schema | `Lane #, Band #, Label, Peak Value, Peak Rf, MW, Raw Volume, Vol Ratio, Cal. Volume`. `Label` and `MW` are unset. Lane 1 is likely the ladder (`conference/PLAN.md:62-65`) | header confirmed. Contents not read |
| Construct/system | endogenous SMN. Cell system is not documented (`impact/evidence_inventory.json:50,72`) | **missing** |
| Treatments | "truncated ASO size series and controls; exact lane map unverified" (`evidence_inventory.json:52,74`). Historical scope: four ASOs plus a no-ASO control (`feng/HANDOFF.md:256-257`) | identities **not verified** |
| Lane→treatment map | `lane_to_treatment_resolved = n` (`evidence_inventory.json:58,80`). "MISSING — need from user" (`conference/PLAN.md:53,165-166`). Not repository-verified (`BASELINE_INVENTORY.md:52-53`) | **missing** |
| Band sizes / product identity | MW is unset in the CSVs (`PLAN.md:62-66`). The expected RT-PCR product sizes are requested and not supplied (`PLAN.md:167-168`). Identity "requires an external anchor" (`evidence_inventory.json:54,76`) | **missing** |
| Included/skipped band identity | **Disputed and UNRESOLVED.** The historical workbook photo call was later challenged, and there is no definitive anchor (`evidence_inventory.json:261-273`; `BASELINE_INVENTORY.md:94-96`) | **unresolved** |
| Replicate structure | 7-27 and 7-28 were "historically treated as a replicate pair". Their biological versus technical status is **unknown** (`evidence_inventory.json:55,77`). The two dates must not be counted as independent n (`PLAN.md:66-67,169-170`) | **missing** |
| Use status | Excluded from model-v2 fitting, selection and joins. The outcome was exposed historically (`BASELINE_INVENTORY.md:94-97`). Continuous regression is "not" identifiable, and ordinal comparison is "unknown" (`evidence_inventory.json:61-66,83-88`) | blocked |

**Pointer only, not a result.** `feng/HANDOFF.md:18-50` records a 2026-10-28 blind band-pair reanalysis of
these two gels. It is explicitly "NOT yet adversarially reviewed" (`:19,49`), no artifact was written (`:50`),
its scripts were session-scoped scratch (`:46-48`), and its lane labels rest on an *assumed* loading order (`:39-41`).
The plan of record classifies it as UNREVIEWED/UNARTIFACTED and excludes it from experimental-observation
claims (`ISEF_1_TO_7_INTEGRATION_PLAN.md:12,32`; `ISEF_PAPER_POSTER_OUTLINE.md:7`). The earlier Gel-7 notes
(`HANDOFF.md:124-131,151-157`) derive from the excluded `psi25` workbook and are not used here. None of its
numbers are carried into this audit.

## 2. Source group B: exon-3 SMN2Sup super-minigene microwalk (Jul 7 / Jul 9)

| Item | Documented in repo | Status |
|---|---|---|
| Files (ls only) | Root CSVs `Singh Lab Quantified Data - 7-7-26 ASO 5nM super minigene.csv`, `... - 7-9-26 ASO 5nm super minigene.csv`; `exon 3_7 /Raw Exports/7-7-26_…`, `7-9-26-…csv`; raw TIFs plus a `.gap` file; Gel Analyzer Work dirs; workbook `conference/model_v2/data/wetlab/SMN2_Exon3_Complete_Data.xlsx` (manifested at `ops/WETLAB_MANIFEST.json:6-9`) | present, untracked/ignored |
| Assay | The workbook states exon-3 alternative splicing on human SMN2Sup, using an 18-mer ASO microwalk at 5 nM (`WETLAB_MANIFEST.json:32`; `wetlab/README.md:8-10`) | workbook statement, unverified |
| Treatments / layout | Gel 7-7 holds the ladder, Super Minigene Only, ScrMOE and ASOs A–E. Gel 7-9 holds the ladder and ASOs F–K (`WETLAB_MANIFEST.json:34`). In total there are 13 sample lanes: 2 controls and 11 ASOs (`wetlab/outputs/positional.tsv:2-14`). Gel 7-7 lane 2 is absent from the export (`WETLAB_MANIFEST.json:68`) | workbook-supplied |
| Lane map | `y (workbook-supplied annotations, not independently verified)` (`evidence_inventory.json:14,36`) | supplied, unverified |
| Band roles / sizes | The experimenter supplied the roles Band 1 (upper) = included and Band 2 (lower) = skipped, and they are used as given (`WETLAB_MANIFEST.json:40,49-50`). The ladder sizes are reference-only proxies that shift between gels. Primer-derived expected sizes are null (`wetlab/README.md:77-88`) | identity **unverified** |
| Controls | Two control lanes lack a Band 2 row (`wetlab/README.md:48-51`). Gel 7-9 has no on-gel control (`WETLAB_MANIFEST.json:62`) | limits normalization |
| Replicates | n=1 per ASO. Biological and technical replicate IDs are null (`WETLAB_MANIFEST.json:42,83`; `wetlab/README.md:90-97`) | **no replication** |
| ASO sequences/chemistry | Not present. Only labeled nt intervals exist (`WETLAB_MANIFEST.json:76-77`) | **missing** |
| Computational comparability | "not comparable" because no verified coordinate mapping exists (`wetlab/README.md:99-101`) | blocked |

## 3. Cross-cutting findings

1. **Exon 3 is not exon 7.** Group B measures exon-3 splicing on a super-minigene (`WETLAB_MANIFEST.json:32`). The F18/F14/F10 proxies target ISS-N1 for exon 7 (`ISEF_1_TO_7_INTEGRATION_PLAN.md:11`).
   `conference/PLAN.md:15,21-24,52,58-60,158` describes 7-7/7-9 as a super-minigene *size* series and pairs it with 7-27/7-28 for context transfer. That description is **superseded** by the workbook statement that 7-7/7-9 is an exon-3 *positional* microwalk (`WETLAB_MANIFEST.json:24,32`). No super-minigene exon-7 size series is documented, so the PLAN.md transfer matrix does not exist as described.
2. **No energy proxies exist for the exon-3 ASOs A-K.** Item-1 covers only F18, F14, F10 and 3UP8 (`conference/artifacts/item1_dg_raw.tsv`, aso_id column). The A-K sequences are absent (`WETLAB_MANIFEST.json:76`).
3. **Exon-7 band identity remains UNRESOLVED.** The workbook photo call and the unreviewed HANDOFF reanalysis disagree, and there is no size or sequence anchor to settle it (`evidence_inventory.json:273`; `BASELINE_INVENTORY.md:52-53`).
4. **13 lanes are not 13 independent observations.** The exon-3 lanes come from 2 gels and include 2 controls. Each ASO has n=1 with no replicate IDs, and gel 7-9 has no control, so lanes are measurements, not units (`wetlab/README.md:94-97`). The 7-27/7-28 lanes may be technical reruns of the same samples (`PLAN.md:66-67`).
5. **The comparison cannot be prospective.** All July gels were already seen (`BASELINE_INVENTORY.md:36,94-98`).

## 4. Decision: is regression valid?

**NO, it is BLOCKED.** This agrees with `ISEF_1_TO_7_CLAIM_AUDIT.md:10,26` and `ISEF_1_TO_7_INTEGRATION_PLAN.md:12`. The anchors required before any quantitative test are listed below.

1. **Lane-to-ASO map** for 7-27 and 7-28 (which lane holds which ASO or control, and which is the ladder), signed by the lab (`PLAN.md:165-166`). For 7-7/7-9, lab confirmation of the workbook annotations.
2. **Amplicon-size anchor.** Expected inclusion/skipping product sizes from the primer and construct design, plus ladder calibration or junction sequencing (`PLAN.md:167-168`; `WETLAB_MANIFEST.json:78-80`).
3. **Replicate structure.** Biological versus technical status for each date pair, sample lineage, and independent biological repeats with on-gel controls (`PLAN.md:169-170`; `WETLAB_MANIFEST.json:83-84`).
4. **Authorization.** Written Singh-lab permission for use (`LAB_FILES_REMEDIATION.md:35-37`) and an explicit user instruction lifting the exon-7 workbook exclusion, if it is to be used (`BASELINE_INVENTORY.md:82-83`).
5. **Sequence authentication** of each ASO (sequence, orientation, chemistry). 3UP8 stays out until placement is verified (`3UP8_AND_PLACEMENT_VERIFICATION.md:3-5`).

## 5. Descriptive-comparison plan (NOT prospective validation)

Label: retrospective, exploratory, descriptive. It uses no excluded or sealed data and makes no efficacy claim.

- **Exon 7, now:** list the Item-1 energy rank of F18/F14/F10 (3UP8 excluded) beside an experimental column filled with `not_available (lane map + size anchor missing)`. No experimental rank is shown.
- **Exon 3, now:** show the within-gel order only, as labeled position versus the conditional signal fraction already in `wetlab/README.md`. Keep the two gels separate and do not compute statistics. This is positional description, not thermodynamics vs PSI, because the A-K sequences are absent.
- **After the anchors arrive:** compare ranks only, per gel, with every lane shown individually and no pooling across gels or dates. Freeze the rule before looking. Even then the result is retrospective, because the data were already seen.
- **Forbidden in all phases:** R², slopes, correlations, p-values, any guessed lane assignment, any use of 3UP8, the excluded workbook, the `psi25` bundle or sealed feng data, and any claim that energy "predicts" PSI.
