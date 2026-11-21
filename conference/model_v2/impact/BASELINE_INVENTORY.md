# Model-v2 baseline evidence inventory

Inventory date: 2026-11-20. Repository state inspected: branch `model-v2-explore`, HEAD
`fe792b4`. This is a metadata/provenance inventory, not a reanalysis. No sealed outcome,
`feng/terminal/`, Phase-9 result, or excluded exon-7 workbook content was opened.

## 1. What the previous campaign supports

Supported, descriptively:

- J2/J3/J5/J6/J7/J8/J10 provide sequence-, geometry-, accessibility-, mismatch-, and
  off-target-derived features or proxies, subject to their model cards and audit limits.
- J4 provides reference splice-model outputs and an N-mask sequence-ablation proxy; its
  tissue channels are model channels, not biological replicates.
- J9 provides authenticated descriptive M0–M5 feature orderings for three placed ASOs
  (233 feature rows; 132 rank/stability rows). It does not provide efficacy estimates.
- The exon-3 workbook audit independently recomputed conditional gel-signal fractions for
  11 ASOs and checked workbook arithmetic. It is exploratory, n=1 per ASO, lacks matched
  controls on the second gel, and is not a validated transcript-molecule PSI dataset.
- Public RNA-seq evidence in `artifacts/judge-demo/stageA-complete-20260831/evidence.json`
  contains measured/derived targeted splice-junction PSI observations across ASO, PMO,
  and dCas13d studies. Modality, chemistry, assay, and study boundaries must remain explicit.
- Published positional-effect records in
  `feng/artifacts/phase0_arm_a_overlap/harmonized_aso_positions.csv` support qualitative or
  source-reported positional comparisons. The Phase-0 audit found only about 11 independent
  spatial units, below its frozen 25-unit gate; this is descriptive, not a powered transfer test.

Unsupported:

- No supervised efficacy model, M6 endpoint, prospective validation, campaign-wide scientific
  certification, calibrated potency, measured occupancy, safety/risk claim, or verified
  genome-wide negative class.
- No AUROC/AUPRC/FDR/accuracy may use matched controls, unobserved events, or absence from a
  responder-only table as negatives. Holgersen S4 is responder-only.
- No modified-ASO potency inference follows from unmodified-RNA energy/occupancy proxies.
- No claim that the July gels prospectively validate model-v2: they were already seen.

Known defects and limitations:

- J7 retains a reader/writer time-of-check/time-of-use merge race: a shard can be replaced
  between verification and consumption. Production no-writer overlap was not independently
  proven; the merged large parquet hash remains producer-recorded.
- J7 v2 was DO-NOT-ADVANCE; v3 ADVANCE does not erase that history. The production merge also
  required an OOM retry, and three transient missing-shard tasks were rerun.
- J9 authenticates FASTA by path, size, mtime, and FAI SHA, not by full FASTA-byte hash.
- J5 embeddings and the RBP join are unavailable/blocked. J8 exact-footprint joins do not
  manufacture missing 10/14-nt accessibility. J2 Phase-2 total is unavailable.
- SMN coordinates are derived rather than GTF-confirmed, paralogs must remain separate, and
  3UP8 placement requires human confirmation.
- Exon-3 band roles, product identity, construct coordinates, chemistry, assay linearity,
  detection limits, and biological/technical replicate structure remain unverified.
- Exon-7 lane-to-treatment assignments and amplicon identities are not repository-verified.
  Historical blind replicate analysis does not replace a supplied lane map or size/sequence anchor.

## 2. Datasets, provenance, and permission status

- Ten Singh-lab-named densitometry CSVs, four corresponding raw exports, gel images, and the
  `psi25/` audit materials are tracked by git at this HEAD and therefore are included in the
  repository content destined for its GitHub remote. This inventory does not independently
  certify current anonymous public download access.
- No explicit Singh-lab redistribution/publication permission or data license statement was
  found in the inspected repository documentation. Tracked status is not permission. Resolve
  consent and licensing before public release or reuse.
- The two normalized wet-lab workbooks under `conference/model_v2/data/wetlab/` are user-supplied,
  git-ignored, hash-manifested originals. Their provenance statement records receipt, not a license.
- Holgersen 2021 main/supplement PDFs are tracked. Processed supplementary tables are public with
  the article, but the paper-reported raw FASTQ is proprietary/conditional. S4 supplies responders,
  not verified negatives; S1 sequence/design mapping is required for per-ASO modeling.
- Public RNA-seq sources represented in the Stage-A evidence include accessions such as
  GSE307431/PRJNA1321660 and PRJNA1052769. Dataset-specific repository terms and article licenses
  still govern redistribution; the derived evidence JSON has no standalone license declaration.
- The published Hua/Singh/SpliceRUSH positional inventory derives from open-access publications,
  but its row-level effects mix numeric, qualitative, figure-reported, and coordinate-derived data.

## 3. Sealed and preregistered boundaries

- Pre-FREEZE: no `feng-freeze*` tag exists; Phase 9 is one-shot and locked. Never set
  `FENG_PHASE9_UNLOCK`, inspect sealed Delta-PSI/rank/permutation results, or read `feng/terminal/`
  before explicit human authorization in that session.
- `feng/PREREG_ARM_E_AXIS_H_GPU_PHASE1.md` is DRAFT/NOT SEALED; all seal fields remain placeholders.
  Its earlier H-off outputs are superseded and ranking inspection is deferred to Phase 9/FREEZE.
- `SMN2_Exon7_7_27+28_Complete_Data.xlsx` remains excluded from fitting, selection, joins, and
  analysis absent a later explicit instruction. Its existence/hash/status may be listed only.
- `SMN2_Exon3_Complete_Data.xlsx` is authorized solely for separate exploratory positional work;
  never train/tune/select with it and never treat it as exon-7 validation.
- The model-v2 report snapshot is a comparison boundary for future independent wet-lab work, but
  already-seen July data cannot become prospective by comparing it later.

## 4. Outcome exposure to modeling

- Model-v2 J2–J11: no wet-lab outcome labels entered fitting, selection, or joins; outputs are
  unlabeled/derived/proxy/model-assumption artifacts. `evaluation_core.py` blocks July exon-7 and
  `psi25` sources and requires explicit powered evidence for any verified negative.
- July 7-27/7-28 exon-7 gels: exposed to humans and historical analysis, including a provisional
  blind replicate band-pair selection and assumed loading order recorded in `feng/HANDOFF.md`.
  They were not used to fit model-v2, but are not blind or prospective.
- July 7-7/7-9 exon-3 gels: exposed and parsed in an exploratory audit; not used for model-v2
  fitting/tuning/selection. Their root CSVs/raw images were also part of earlier campaign planning.
- dCas13d and fusion-protein Singh files: present and historically excluded from the ASO model-v2
  scope; whether their lane identities have been independently resolved is unknown.
- Stage-A public RNA-seq outcomes and published positional effects were used in earlier program
  feasibility/benchmark work and are exposed to project development. They are not a blind final test.
- Holgersen S4/S5 were parsed in earlier Arm-C feasibility work; their outcomes are exposed. S4
  absence cannot create negatives, and no candidate-inactive class is identified from it alone.

Machine-readable source-by-source judgments are in `evidence_inventory.json`. Unknown means the
inspected repository evidence did not justify a stronger statement; no lane identities or negative
labels were inferred from predictions or from unobserved events.
