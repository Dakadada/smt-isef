# Corrections addendum — Wang 2018 in-cell DMSO SHAPE vs RNAfold/RNAplfold comparison

Dated 2026-11-29. Does NOT modify any original file. Original record = `original_recovered/` (see RECORD STATUS).
Authoring model of THIS addendum: Claude Sonnet 5.5 (orchestrator), transcribing findings from the independent
`claude-opus-4-8` review and from numbers that review read directly from `results.json`. It was NOT written by Opus 5 and
has had no separate review (see §Review status). No Codex model was used anywhere in this study.

## Roles and provenance (do not blur)
| Step | Model | Notes |
|---|---|---|
| Frozen design + execution + report | `claude-opus-5` | Single worker. Wrote FREEZE.md, run.py, results, report. |
| Earlier S1 inspection (superseded in part) | `claude-opus-4-8` | Contained errors (TSL3, TSL2, "native transcript"), corrected by the Opus 5 worker. |
| Independent adversarial review | `claude-opus-4-8` | Separate session; read-only; did not re-fold. Verdict: "Yes, with edits". |
| This addendum + HANDOFF | Sonnet 5.5 (me) | Mechanical consolidation; unreviewed. |
The review is a second look by a different model, not a replication: nobody recomputed the folds or the correlations.

## RECORD STATUS (important)
The scratchpad copies were deleted by routine cleanup on 2026-11-29 ~11:36 EST, after the review and before this archive was made.
| File | Status | SHA-256 |
|---|---|---|
| `FREEZE.md` | recovered byte-exact from transcript; hash **matches** original | `efa403ac78df32122ad6f99e326b402a5420fea6df5d8c5e1f23d57d1dfefca1` |
| `run.py` | recovered byte-exact (from the reviewer's Read result); hash **matches** original | `10be2edf26f5f383cf8926e84d9d1bcfebcb8cadc6ec6753dbff9451f3b4a47b` |
| `out/provenance.json` | recovered byte-exact; hash **matches** original | `8e16da60769e0a7ba7790d8d63f06d228be02e56147288562ffbdbc824e8451f` |
| `wang3_opus5_report.md` | text recovered; byte length matches original (29666) but the original hash was never recorded, so identity is **length-matched only** | recovered copy `10905ee77d59a044337b13beaaf8cb84157e2d0a40edd3c643477ab557393e35` |
| `wang3_review_opus48_report.md` | same: length-matched only (12573 bytes) | recovered copy `2d13aa3625e64b86fd4f2833d2c80ef4c8bf0a2bf9b1a4fe4d32e7c16d875158` |
| `out/results.json` (64,405 B) | **LOST, not recoverable.** Only partial values survive as printed by the reviewer's reads. | original `f84af0d370fef524922f5de255bc04d773f4f5c3cd6c630c6ec52a63fe3d372f` |
| `work/dmso_profile.tsv` | **LOST**; derivable from Dataset S1 but derivation script not preserved | original `bdb307758420b57cc9d9cec41dbb5cf9343b05bb7af3306d53bf7ece3f29463e` |
| Wang 2018 Dataset S1 `sd01_final.xlsx` | **NOT in archive.** Re-download from PMC returned a bot-challenge HTML page (1816 B); not circumvented. Public source: `https://pmc.ncbi.nlm.nih.gov/articles/instance/5960314/bin/pnas.1800260115.sd01.xlsx` (Wang, Schultz, Johnson, PNAS 2018;115:E4604) | original `9998e5a2e201e070fce63072f19387aa50895a678ea7f7df8c19b4b569dd3422` (79,445 B) |
| `win798.txt` | not archived; re-derivable from the pinned GenBank slice ref 31799–32596 | `b7ab0f72c0a3d8a8abb1faf5f0dc4ab80c902e03b63cfa3eebea9284d20d4f89` |
| Literature full texts (Singh 2007/2013, Wang) | deliberately NOT archived (third-party copyrighted text) | n/a |
Consequence: the numerical results are **no longer re-readable from the original output file**. They survive as (a) the report tables,
(b) the reviewer's direct 4-decimal reads of results.json captured in its session transcript. Regeneration requires re-running
`run.py` (deterministic seed 20261129; ViennaRNA 2.7.2) and comparing to hash `f84af0d3…`. That re-run is NOT done and NOT authorized here.

## The six corrections
1. **Primer-footprint negatives.** Original: "7 of those 19 reported reactivities are negative" (amplicon 4–22; also FREEZE §2 "7/19").
   Correct: **10 of 19** (amplicon 7, 8, 14, 15, 17, 18, 19, 20, 21, 22). Independently re-counted from `dmso_profile.tsv` before it was lost.
   The 256–274 footprint has 6 negatives (amp 256–274, n=19). FREEZE is frozen; this is a transcription error in it.
2. **CORE reactivity minimum.** FREEZE §2 states CORE range "−0.114 to 5.796". Correct CORE (amp 24–253) range is **−0.062 to 5.796**.
   −0.114 (amp 15) is a primer-footprint nucleotide outside CORE. Re-counted from `dmso_profile.tsv`: CORE min −0.062067, max 5.795627;
   all-data min −0.114331.
3. **ISS-N1 inversion is descriptive only.** ρ ≈ −0.31 to −0.47 on n=15 nucleotides (<1 autocorrelation block, no CI by rule) is an
   observation about how the models rank 15 nucleotides vs in-cell reactivity. It does NOT show the model "fails", and the report's
   sentence "Thermodynamic folding of naked sequence is the wrong instrument for that, and it fails there" is withdrawn. SHAPE reactivity is
   not an equilibrium unpaired probability; a within-region rank inversion over 15 mixed A/C/G/U nucleotides can also reflect nucleotide
   composition rather than structure, which was not tested.
4. **No ISTL1 causal explanation — and the span-150 contrast is not ISTL1-specific.** `max_bp_span=150` forbids ALL base pairs spanning
   more than 150 nt in C798, not only ISTL1 (+3..+10 with +290..+297). FREEZE §4's stated purpose ("isolates the contribution of ISTL1-class
   long-range pairing") over-claims; it measures the effect of removing any pair >150 nt, of which ISTL1 is one candidate. The contrast
   therefore cannot identify an ISTL1-specific effect either way. What it does show: global vs span-150 ISS-N1 ρ are nearly identical
   (−0.468 vs −0.446) and FULL ρ barely moves (+0.128 vs +0.110; Δρ −0.018, CI [−0.067, +0.033]). So nothing in this analysis supports
   the report's ISTL1/TSL3/protein-occupancy narrative for ISS-N1; it is an untested hypothesis from the literature. The 4.8 review's wording
   ("forbids ISTL1-class pairing … contradicted") shares the same imprecision and is superseded by this item.
5. **Follow-up ranking.** The report's §7 ordering put the ISS-N1 inversion first. Withdrawn. It is an observation to compare against
   ≥2 independent reactivity datasets (different experiments, ideally endogenous and in vitro) before any interpretation, and is not a
   priority research direction on its own.
6. **Confidence intervals (report error).** The report and its relay stated that full-region bootstrap CIs "touch or cross zero".
   That is wrong for two models. Values read directly from `results.json` by the 4.8 reviewer (C798, CORE, FULL, n=230, 13 blocks, 4 dp):
   | Model | ρ | 95% block-bootstrap CI | excludes 0? |
   |---|---|---|---|
   | plfold_W80_L40 | 0.1006 | [−0.0352, +0.2371] | no |
   | plfold_W120_L60 | 0.1472 | [+0.0117, +0.2710] | **yes (lower bound +0.012)** |
   | plfold_W200_L100 | 0.1324 | [+0.0014, +0.2503] | **yes, barely (lower bound +0.0014)** |
   | rnafold_global | 0.1276 | [−0.0174, +0.2584] | no |
   | rnafold_span150 | 0.1099 | [−0.0047, +0.2114] | no |
   The report's 3-decimal table (+0.147 [+0.012, +0.271]; +0.132 [+0.001, +0.250]) is consistent with these. In other contexts (report table):
   W120 A276 [+0.020, +0.265], C1798 [+0.012, +0.269]; W200 C1798 [+0.005, +0.248]; W200 A276 [−0.018, +0.241] includes zero.
   I could not re-read results.json myself (lost); the 4-dp values come from the reviewer's captured session output.
   **Do not exaggerate:** two of five primary-context models exclude zero, one of them by 0.0014; this is a percentile bootstrap on ~13 blocks
   with no multiplicity adjustment across 13 correlated model×context cells (model–model ρ 0.73–0.98); one experiment, no biological
   replicate; and the SD column is not replicate-derived. Read it as "weakly positive, ρ≈0.10–0.15", not as significance. It also does not
   change the pre-registered pattern outcome: FREEZE §9 "Agreement" requires CIs excluding zero for ALL three local windows AND the global
   model; W80 and global include zero, so Agreement is not met, and the sign is stable, so "Disagreement" (ρ near zero or negative) is not
   met either. Closest label unchanged: weak, stable, low-magnitude association.

## Items from the review kept as caveats (not corrections)
- Reviewer could not confirm the lower end of the ALL-set range (+0.040); its checked cells bottom out at +0.050. Treat "+0.040 to +0.148" as unconfirmed.
- Autocorrelation length (assumed <18 nt) was never measured. Block size was frozen, not estimated.
- Primer-masking reasoning depends on RT priming and read-trimming details Wang does not state; the terminal 23-nt footprints are unusable regardless.
- The "code bug fixed between a crashed and completed run" cannot be diffed (crashed version not preserved); reviewer judged risk low.
- All literature quotes/coordinates (Singh, Wang, Addgene) were not independently re-derived by the reviewer (no network).
- 1598 vs 1798 length label: cosmetic, confirmed (provenance.json records 1598; offset 892 follows from the ref interval).

## Review status of this addendum
Unreviewed beyond the user's own read. The numeric content in §6 and corrections 1–2 was verified from primary data/outputs that existed
at the time (profile re-count by me; CI values from the reviewer's direct reads). Corrections 3–5 are wording/interpretation changes.

## Final verdict (reconciled)
Limited, non-circular internal sanity check of predicted per-nucleotide unpaired probability against one published in-cell SHAPE profile
(one experiment, one RNA population, one overexpressed minigene in 293T). Local and global models agree similarly weakly with it
(ρ ≈ 0.10–0.15, n_eff ≈ 13 blocks). The ISS-N1 pattern is descriptive. It does not validate ASO efficacy, show F10 superiority, identify an
ISTL1 mechanism, or establish a novel biological finding. Not a principal ISEF result.
