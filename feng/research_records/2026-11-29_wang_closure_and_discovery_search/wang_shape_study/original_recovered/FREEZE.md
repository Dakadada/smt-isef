# FREEZE.md — prespecified design, local vs global RNA folding vs Wang 2018 in-cell DMSO SHAPE

Written BEFORE any folding computation and BEFORE any correlation with SHAPE data.
Nothing in this file may be changed after the first result file is written.

- Author model: `claude-opus-5` (Opus 5)
- Date written: 2026-11-29
- Scratch dir: `/tmp/claude-264670/-home-dashii-smt-isef/edca15d6-eebe-42dc-b876-04b06c36bb2d/scratchpad/wang3`

## 0. Inputs, fixed by hash

| Item | Path | sha256 |
|---|---|---|
| Wang 2018 Dataset S1 | `../wang2/dl/sd01_final.xlsx` | `9998e5a2e201e070fce63072f19387aa50895a678ea7f7df8c19b4b569dd3422` (verified) |
| 798-nt construct DNA (ref NG_008728 31799–32596) | `../wang2/win798.txt` | `b7ab0f72c0a3d8a8abb1faf5f0dc4ab80c902e03b63cfa3eebea9284d20d4f89` (verified) |
| Extracted DMSO profile (amp#, base, reactivity, SD, mutrate, depth, NAI(−) mutrate) | `work/dmso_profile.tsv` | `bdb307758420b57cc9d9cec41dbb5cf9343b05bb7af3306d53bf7ece3f29463e` |
| Pinned reference GenBank | `/home/dashii/orcd/pool/smt-isef-data/sequences/SMN2_NG_008728.gb` | read-only, 35073 nt parsed |

Coordinate identities verified in Stage 1 (all independently re-derived this session):
- GenBank features: exon 7 = ref 31999–32052 (54 nt); exon 8 starts 32497 ⇒ **intron 7 = ref 32053–32496 = 444 nt**, matching Singh 2013's stated 444 nt. Therefore **intron 7 +1 = ref 32053**.
- Amplicon = construct 93–368 = ref 31891–32166 = 276 nt. The Dataset S1 base column (276 chars, A/C/G/U) is an **exact match, 0/276 mismatches**, to `win798[92:368]` with T→U.
- Wang's own PCR primers bracket exactly this interval: forward `AATGTCTTGTGAAACAAAATGCT` = amplicon 1–23; reverse primer reverse-complement `AGATGTTAGAAAGTTGAAAGGTT` = amplicon 254–276.
- Dataset S1 column B ("140nt # for in vitro") is populated for amplicon 65–204 with a constant offset of exactly **64** (amplicon# = 140nt# + 64).

## 1. Predicted observable (i)

**Single-nucleotide unpaired probability `P(unpaired_i)`**, compared against the **in-cell DMSO normalized SHAPE reactivity**, Dataset S1 sheet `"SHAPE reactivity"`, **column H** (SD in column I, used only for description, never as a weight).

Explicitly NOT the predicted observable: footprint-opening free energy, ΔG_unpair of any u-mer with u>1, accessibility of an ASO-length window, MFE dot-bracket pairedness, or any SHAPE-constrained quantity.

- For global models (`RNAfold` partition function): `P(unpaired_i) = 1 − Σ_j p_ij` from the base-pair probability matrix.
- For local models (`RNAplfold`): `P(unpaired_i) = pfl_fold_up(seq, u=1, W, L)[i][1]`, i.e. the u=1 unpaired probability at position i. **u = 1 only.**

Comparison statistic is rank-based (Spearman) throughout, so no scaling of either axis is implied or fitted.

## 2. Exact scorable set (ii)

Scoring is always on amplicon positions, mapped to each folding context by the verified offsets below.

- **Primary scorable set `CORE` = amplicon 24–253, n = 230 nt.**
  Rationale, established in Stage 1 before any folding: (a) amplicon 1–3 and 275–276 carry the `-999` missing sentinel; (b) amplicon 1–23 and 254–276 are the **PCR primer footprints** verified above. In a mutational-profiling amplicon the PCR primer sequence overwrites any RT-introduced mutation within its own footprint, so those nucleotides cannot carry in-cell reactivity information. Observationally, DMSO mutation rate in amplicon 4–22 is flat at 2–12 × 10⁻⁴ (vs median 5.0 × 10⁻³ over 24–253) and 7/19 of their reported reactivities are **negative**; the same holds for 256–274. Wang 2018 does **not** state that primer-binding nucleotides were excluded, and Dataset S1 masks only 5 nt, so this trimming is ours and is declared here, in advance.
- **Sensitivity scorable set `ALL` = all amplicon positions with reactivity ≠ −999 = amplicon 4–274, n = 271 nt.** Reported alongside CORE for every model so the effect of the trimming decision is visible.

No other masking. No depth filter (DMSO depth min 450 292, median 3 094 562, max 3 985 576 — no position is depth-limited). No outlier removal; the reactivity range on CORE is −0.114 to 5.796 and all of it is used.

## 3. Models (iii)

ViennaRNA Python bindings at `/home/dashii/orcd/pool/smt-isef-env/bin/python`, `RNA.__version__ == 2.7.2`.

**Local models** — reproduce the repo's existing J2 settings, read from `conference/model_v2/jobs/j2_fold.py` (read-only; that file uses `RNA.pfl_fold_up(rna, u, W, L)` with `windows=((80,40),(120,60),(200,100))`):
- `plfold_W80_L40`
- `plfold_W120_L60`
- `plfold_W200_L100`
all with **u = 1** (J2 itself uses u ∈ {8,12,18}; u=1 is the single-nucleotide observable fixed in §1 and is the only deviation from J2's parameterisation).

**Global models** — `RNA.fold_compound(seq)` + `pf()` + `bpp()`:
- `rnafold_global` : unrestricted pairing span (`max_bp_span` left at ViennaRNA default = sequence length).
- `rnafold_span150` : the single prespecified span-sensitivity model, see §4.

## 4. The ONE prespecified structural-span sensitivity comparison (iv)

**`max_bp_span = 150`**, applied to the global model on the **primary context only** (798-nt construct).

Justification, fixed in advance: the only long-range helix in this locus that is verified from primary literature *and* by sequence is **ISTL1**, intron 7 +3..+10 paired with +290..+297 (Singh 2013; the two arms are an exact 8/8 reverse complement, see element table). Its span is ~295 nt. `max_bp_span = 150` is the largest round value that still **forbids ISTL1** while remaining well above the repo's largest local window (W = 200, L = 100). Contrasting `rnafold_global` (span unrestricted, ISTL1 allowed) against `rnafold_span150` (ISTL1 forbidden) therefore isolates the contribution of ISTL1-class long-range pairing to the predicted profile. One value, one contrast, chosen before seeing any correlation.

## 5. Folding-context sensitivity (v)

All contexts are unconstrained folds of plain sequence. **No SHAPE data enters any fold.**

| Context id | Ref coords (NG_008728) | Length | Amplicon offset (0-based start of amplicon inside context) | Role |
|---|---|---|---|---|
| `C798` | 31799–32596 | 798 nt | 92 | **PRIMARY.** The pinned repo construct `SMN2_compact_i6t200_e8h100` = 200 nt intron-6 tail + exon 7 + full intron 7 + 100 nt exon-8 head. Only available context that contains both arms of ISTL1/ISTL2. |
| `A276` | 31891–32166 | 276 nt | 0 | Deliberate mis-specification control: the *sequenced* window treated as if it were the folding unit. It is NOT the experimental transcript. |
| `C1798` | 30999–32596 | 1798 nt | 892 | Extra context justified by Stage 1b: the experiment used pCI-SMN2 (Addgene #72287), insert 6840 bp, "exons 6-7-8 including introns", CMV promoter — i.e. the probed pre-mRNA carries ~5.8 kb of intron 6 upstream of exon 7, not 200 nt. `C1798` extends the intron-6 tail from 200 to 1000 nt to test whether upstream-context extension moves the result. |

`C1798` is derived from the same pinned GenBank file by the same slicing rule; its sha256 will be recorded in Stage 3.

Not attempted and stated as a known gap: the full ~6.9 kb exon6→exon8 transcript, the real plasmid sequence (Addgene notes "multiple SNPs compared to NG_008728.1" — note the probed 276 nt themselves match the reference exactly, so the SNPs lie outside the measured window), CMV 5′ leader, vector 3′ sequence, co-transcriptional folding, bound proteins, and the nuclear environment.

Model × context matrix to be run (and nothing else):
- `plfold_W80_L40`, `plfold_W120_L60`, `plfold_W200_L100`, `rnafold_global` on `C798`, `A276`, `C1798`
- `rnafold_span150` on `C798` only

## 6. ViennaRNA settings (vi)

- ViennaRNA **2.7.2** (python bindings, `smt-isef-env`).
- Energy parameters: **Turner 2004, ViennaRNA default** (`RNA.md()` defaults; no parameter file loaded, no dangles/special-hairpin overrides).
- `dangles = 2` (ViennaRNA default). `noLP = 0`, `noGU = 0` (defaults).
- **Temperature = 37.0 °C**, matching the in-cell NAI probing temperature stated in Wang 2018 Methods ("at 37 °C for 15 min").
- Partition-function scaling: for each global fold, compute MFE first with `fold_compound.mfe()`, then `fold_compound.exp_params_rescale(mfe)` before `pf()`. This is ViennaRNA's standard overflow-avoidance rescaling and is applied identically to every context, including the 1798-nt one.
- `RNAplfold` via `RNA.pfl_fold_up`, which carries ViennaRNA's own internal scaling; no extra rescale.
- Sequences are uppercase RNA (T→U). No N characters present.

## 7. Regions to report separately (vii)

Overlap is allowed. Amplicon# = ref − 31890. Intron 7 +p = ref 32052 + p.
"Verified" = coordinate directly derivable from a primary-source quote plus the pinned sequence. Boundaries marked **UNVERIFIED** are figure-only in the source and are operational definitions made here, in advance.

| Region id | Definition | Amplicon# | Ref | Status |
|---|---|---|---|---|
| `FULL` | whole scorable region | 24–253 (CORE) / 4–274 (ALL) | 31913–32142 / 31893–32163 | n/a |
| `EXON7` | exon 7, GenBank feature | 109–162 | 31999–32052 | verified |
| `ISS_N1` | intron 7 +10..+24, 15 nt | 172–186 | 32062–32076 | verified |
| `TSL2` | 8-bp stem + AAU triloop at the exon7/intron7 junction, Singh 2007 numbering 38–56 (exon 7 pos 38 → intron 7 +2) | 146–164 | 32036–32054 | verified (stem/loop residues re-derived from sequence, see report) |
| `TSL3` | hairpin between the 5′ arm of ISTL1 (ends +10) and the 5′ arm of ISTL2 (starts ~+50); taken as intron 7 +11..+49 | 173–211 | 32063–32101 | **UNVERIFIED boundaries** (Singh 2013 Fig. 6A only) |
| `TSL3_CORE` | the only TSL3 residues given numerically in Singh 2013: intron 7 +33..+41 | 195–203 | 32085–32093 | verified as TSL3-associated residues |
| `TSL1_W` | Wang 2018's TSL1, "at the junction of intron 6 and exon 7"; operational window spanning both numerically quoted positions (140nt# 34 and 41 → amplicon 98 and 105) and the exon-7 3′ss | 95–115 | 31985–32005 | **UNVERIFIED boundaries** |
| `TSL1_S` | Singh 2007's TSL1, the 5′-terminal stem-loop of exon 7 whose loop contains exon-7 position 8 (`8G`); operational window = exon 7 pos 1–22 | 109–130 | 31999–32020 | **UNVERIFIED boundaries**; note Wang and Singh place "TSL1" differently |
| `ISTL1_5P` | 5′ arm of ISTL1, intron 7 +3..+10 | 165–172 | 32055–32062 | verified (exact 8/8 reverse complement of +290..+297) |
| `ISTL2_5P` | 5′ arm of ISTL2, intron 7 +50..+58 | 212–220 | 32102–32110 | **UNVERIFIED boundaries** (from quoted reactive positions 50–58, 51, 56) |
| `SS5` | 5′ splice site, exon 7 last 3 nt + intron 7 +1..+6 (`GGAGTAAGT`) | 160–168 | 32050–32058 | verified by sequence |
| `GC_CORE` | repo-defined GC core, intron 7 +7..+14 (`CTGCCAGC`) | 169–176 | 32059–32066 | **UNVERIFIED**: Singh 2013 states only "a GC-rich sequence that partially overlaps with ISS-N1", with no coordinates |

Regions smaller than ~15 nt (`ISS_N1`, `TSL2`, `TSL3_CORE`, `ISTL1_5P`, `ISTL2_5P`, `SS5`, `GC_CORE`) are **below one autocorrelation block** (§8). Their ρ is reported as descriptive only, with **no** confidence interval and **no** claim of significance. This is fixed here so it cannot be relaxed later.

## 8. Statistics (viii)

- **Spearman ρ** between `P(unpaired_i)` and DMSO reactivity, per (model × context × span × region × scorable-set). Ties by midrank.
- **Block bootstrap CI**: contiguous non-overlapping blocks of **18 nt** (within the prescribed 15–20 nt), tiled from the 5′ end of the scorable set; resample blocks with replacement to the original length; 10 000 resamples; report the **2.5/97.5 percentile** interval of ρ. Fixed seed 20261129.
- **Effective-sample caveat, stated in advance**: CORE spans 230 nt ⇒ ~13 blocks. Thirteen is a small number of effective units; the CI will be wide and is an estimate of sampling variability *within one experiment on one RNA*, nothing more. The 230 adjacent nucleotides are **one measurement of one molecule population**, not 230 independent observations and **not biological replicates**. Reactivity is spatially autocorrelated by construction (helices are contiguous), so any nominal n-based standard error would be badly anticonservative.
- **No p-values.** No test statistic will be reported as evidence of biological replication or of truth. Permutation testing is **omitted** entirely rather than done in a form that destroys autocorrelation.
- **Local-vs-global difference**: Δρ = ρ(local) − ρ(global) computed on the *same* positions and the *same* bootstrap block resamples (paired), with a 2.5/97.5 percentile CI on Δρ. Reported per local window and per context.
- **Spatial distribution of residuals**: within each (model × context), convert both vectors to within-set ranks scaled to [0,1]; residual rᵢ = rank(P_unpaired)ᵢ − rank(reactivity)ᵢ. Report the mean residual in consecutive non-overlapping 20-nt windows along the amplicon, plus which annotated regions fall in the most positive and most negative windows. Purely descriptive.
- **Robustness**: (a) ρ across the three contexts for each model; (b) ρ global-unrestricted vs span-150 on C798; (c) Spearman ρ between the model predictions themselves (model–model agreement), to separate "models agree with each other but not the data" from "models disagree with each other".

## 9. No validation threshold (ix)

There is **no** numeric pass/fail criterion. No ρ ≥ 0.4 rule, no cutoff of any kind. The following verbal patterns are defined now, and whichever occurs will be reported as such:

- **Agreement**: ρ is positive with a CI excluding zero *for the primary context and all three local windows and the global model*, the sign is stable across all three contexts and across the span restriction, and the residual map shows no single annotated region carrying the whole association.
- **Disagreement**: ρ near zero or negative under the primary context, stably across models and contexts.
- **Unstable**: sign or magnitude flips between local and global, between contexts, or between span settings; or the association is carried by a small subset of positions in the residual map; or CIs are so wide that agreement and disagreement are both inside them.

Any of the three is an outcome about *this comparison under these assumptions*, not a verdict on RNAfold, on SHAPE, or on the repo's accessibility proxy in general.

## 10. Forbidden (x)

The following will not be done, and if any is attempted the result is void:

1. SHAPE-constrained, SHAPE-restrained or SHAPE-directed folding of any kind (Deigan/Zarringhalam pseudo-energies, `RNA.sc_add_SHAPE_*`, SuperFold, RNAstructure with a `.shape` file).
2. Comparing opening free energies (ΔG_unpair, footprint energies, u>1 accessibilities) to reactivities.
3. Tuning, adding, removing or reselecting any model setting — window, span, temperature, parameter set, context, region, block size, scorable set — after seeing any correlation value.
4. Fitting any transform (linear, logistic, Box-Cox, quantile) of reactivity onto prediction or vice versa.
5. Adding models or contexts beyond the matrix in §5.
6. Using the SD column as a weight, or treating it as replicate-derived (Stage 1 found it is not: SD tracks |reactivity| with ρ = 0.81 but shows ρ = −0.10 against a two-channel Poisson-propagated error prediction, and Wang 2018 does not state a replicate count for in-cell SHAPE-MaP).
7. Re-running with a different seed and reporting the better CI.
8. Any framing of the outcome as ASO-efficacy validation, as novel, or as a superiority claim.
