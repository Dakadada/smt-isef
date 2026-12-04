All stages complete. FREEZE.md hash unchanged after execution.

---

# Local vs Global RNA Folding vs Wang 2018 In-Cell DMSO SHAPE — Audit Report

## 1. Models & provenance

| Item | Value |
|---|---|
| Reviewer model id | **`claude-opus-5`** (Opus 5) |
| Date | 2026-11-29 |
| ViennaRNA | **2.7.2**, python bindings, `/home/dashii/orcd/pool/smt-isef-env/bin/python` |
| Energy params | Turner 2004, ViennaRNA defaults; `dangles=2`, `noLP=0`, `noGU=0`; **T = 37.0 °C** |
| PF scaling | `mfe()` → `exp_params_rescale(mfe)` → `pf()`, identical for every context |
| Dataset S1 | sha256 `9998e5a2…dd3422` — **verified, matches expected** |
| win798.txt (DNA) | sha256 `b7ab0f72…0d4f89` — **verified, matches expected** |
| Pinned reference | `SMN2_NG_008728.gb`, re-parsed to 35073 nt (single known-path read) |
| `work/dmso_profile.tsv` | `bdb30775…f29463e` |
| `run.py` | `10be2edf…1f3b4a47b` |
| `out/provenance.json` | `8e16da60…e8451f` |
| `out/results.json` | `f84af0d3…fe3d372f` |
| Literature sources | Europe PMC REST `fullTextXML` (PMC3783185, PMC1802598, PMC8373063, PMC11077090); PMC HTML for PMC5960314; Addgene 72287 page |

PMC HTML for PMC3783185 returned a reCAPTCHA interstitial; **recorded as an obstacle**, routed around via Europe PMC's open REST full-text endpoint (ordinary request, no challenge circumvented). Wang 2018 SI Appendix PDF (1.6 MB) and Dataset S1 legend were **not retrieved** — the PMC article page exposes only filenames, no legend text.

Repo touched read-only: `pre/env/environment.yml`, `pre/src/smt/seq/` listing, `conference/model_v2/jobs/j2_fold.py`. No writes, commits, or checkouts. All outputs under `scratchpad/wang3/`.

## 2. Corrected element coverage table

**Coordinate convention, established not assumed.** GenBank `NG_008728` features give exon 7 = 31999–32052 (54 nt) and exon 8 starting 32497, so **intron 7 = ref 32053–32496 = 444 nt**. Singh 2013 states: *"human SMN intron 7 is only 444 nt long"* (Discussion). The lengths agree exactly, which fixes **intron 7 +1 = ref 32053** — the first intronic nucleotide after the exon-7 donor, as the user asserted.

Singh 2007's separate numbering (used for TSL2) is anchored independently: *"Numbering starts from the first position of exon 7"* and *"Capital and small-case letters indicate nucleotides of exon 7 and intron 7"* (Fig. 6A legend). Six quoted base identities confirm it against the pinned sequence — `52G,53G,55G` ✓ G,G,G; `50A,51A,54A` ✓ A,A,A; `60U` ✓ T; `8G` ✓ G. So position 55 = intron 7 +1.

Amplicon# = ref − 31890. Intron 7 +p = ref 32052 + p.

| Element | Coordinates stated in source | Intron-7 / exon-7 coords | Ref (NG_008728) | Amplicon # | In amplicon? | Status & source |
|---|---|---|---|---|---|---|
| Exon 7 | GenBank feature | — | 31999–32052 | 109–162 | **YES, full** | verified |
| TSL1 (Wang) | *"forms a stem-loop structure, TSL1, at the junction of intron 6 and exon 7"*; quoted positions 34, 41 (140-nt numbering) → amplicon 98, 105 | intron 6 / 3′ss | ~31985–32005 (operational) | 95–115 | **YES** | Wang 2018 Results; **boundaries UNVERIFIED** (Fig. 4B image) |
| TSL1 (Singh) | *"8G, which falls within the predicted loop of TSL1"*; exon 7 "composed of two terminal stem–loops… IS1… IL1, IL2, IL3" | exon 7 5′ half | ~31999–32020 (operational) | 109–130 | **YES** | Singh 2007 Results; **boundaries UNVERIFIED.** Note Wang and Singh place "TSL1" in different places |
| **TSL2** | *"TSL2 is comprised of an 8 bp-long stem and a triloop AAU"*; stem residues 52G,53G,55G; 50A,51A,54A; *"triloop closing base pair 45A–49U"* | exon 7 pos 38–54 + intron 7 **+1..+2** | **32036–32054** | **146–164** | **YES, full** | **verified.** Re-derived from sequence: 38–45 `AUUCCUUA` pairs 49–56 `UAAGGAGU` as 8 bp with one G·U wobble (39U·55G); loop 46–48 = **AAU** ✓ |
| 5′ss (SS5) | exon 7 last 3 + intron 7 +1..+6 = `GGAGUAAGU` | −3..+6 | 32050–32058 | 160–168 | **YES, full** | verified by sequence |
| GC core | *"a GC-rich sequence that partially overlaps with ISS-N1"* — **no coordinates given** | repo: +7..+14 `CUGCCAGC` | 32059–32066 | 169–176 | **YES** | **UNVERIFIED** — repo-defined only; no primary source gives coordinates |
| **ISTL1 5′ arm** | *"10C is locked in ISTL1 and base pairs with the 290th position"*; *"3A… located at the terminal position… of ISTL1"*; *"14 of 16 residues of ISTL1"* | **+3..+10** | **32055–32062** | **165–172** | **YES** | **verified.** `AAGUCUGC` is an **exact 8/8 reverse complement** of +290..+297 |
| **ISTL1 3′ arm** | same; LS-1 = `GCAGAC` at *"290th–295th positions"* ✓ sequence match; identical upstream `GCAGAC` at *"282nd to 287th"* ✓ | **+290..+297** | **32342–32349** | 452–459 | **NO** — amplicon ends +114 | **verified.** Only the *partner* is outside, exactly as the user asserted |
| **ISS-N1** | *"15 nt long ISS-N1"*; F14 = *"first 14 residues (including 10C)"*, L14 = *"last 14 residues (excluding 10C)"* | **+10..+24** `CCAGCAUUAUGAAAG` | 32062–32076 | **172–186** | **YES, full** | verified |
| **TSL3** | *"The sequence stretch connecting the 5′ strand of ISTL1 with the 5′ strand of ISTL2 folds into a hairpin structure (TSL3)"*; *"target sites of both F14 and L14 overlap the 5′ strand of the stem in TSL3"*; disruption raises reactivity *"from the 33rd to 41st positions of intron 7"* | **~+11..+49**; core +33..+41 | ~32063–32101; core 32085–32093 | **173–211**; core **195–203** | **YES — INSIDE the measured region** | **boundaries UNVERIFIED** (Fig. 6A image). But its *containment* is verified: it lies strictly between ISTL1's 5′ arm (ends +10) and ISTL2's 5′ arm (starts ~+50), and the only numerically quoted TSL3 residues are +33..+41 |
| ISTL2 5′ arm | *"residues in its 5′ strand, particularly at positions 51 and 56"*; *"increased 1M7 reactivity of residues between the 50th and 58th positions"* | ~+50..+58 | 32102–32110 | 212–220 | **YES** | boundaries **UNVERIFIED** |
| ISTL2 3′ arm | *"particularly at positions 284 and 285"*; ASO 283–297 sequesters 3′ strands of ISTL1 **and** ISTL2 | ~+277..+285 | ~32329–32337 | ~439–447 | **NO** | boundaries UNVERIFIED |
| ISS-N2 | *"we designate sequences from the 275th to 297th position of intron 7 as ISS-N2"* | +275..+297 | 32327–32349 | 437–459 | **NO** | verified |
| SMN2 c.840 T | ref 32004 = exon 7 pos 6 | — | 32004 | 114 | **YES** = `U` | verified → SMN2, not SMN1 |

**Corrections to the prior single-reviewer report (`wang_opus48_report.md`):**

1. **"TSL3 / anything intron7 > +114: NO" — WRONG.** TSL3 is entirely within intron 7 ~+11..+49, i.e. **inside** the amplicon. The user's correction is upheld.
2. **"TSL1/TSL2 (near 5′ss, intron7 +1..~+60) ~32053–32112" — WRONG.** TSL2 is at the exon7/intron7 *junction*, ref 32036–32054, i.e. 17 of its 19 nt are **exonic**. TSL1 is not in intron 7 at all.
3. **"ISTL1 upstream arm (intron7 +10) ~32062" — incomplete.** The arm is 8 nt, +3..+10 = ref 32055–32062, and it overlaps the 5′ss intronic positions +3..+6, not ISS-N1's body. This independently reproduces Singh 2013's statement that *"The 5′ strand of ISTL1 sequesters four of the six residues involved in base pairing with U1 snRNA"* — exactly +3,+4,+5,+6.
4. The report's ISS-N1, exon 7, 5′ss, c.840 and amplicon-alignment coordinates all **replicate correctly**.

## 3. Experimental context verification (Stage 1b)

**Paper identity.** Not the title the task implied. It is **Wang J, Schultz PG, Johnson KA, "Mechanistic studies of a small-molecule modulator of SMN2 splicing", PNAS 2018;115(20):E4604–E4612**, doi 10.1073/pnas.1800260115.

**Transcript probed — this is the single most important correction.** Methods, *In-Cell SHAPE-MaP*: *"a 10-cm dish of 293T cells (70% confluency) was transfected with SMN2 minigene (10 μg; pCI-SMN2)"*; Results: *"293T cells were transfected with an SMN2 minigene to enrich the target RNA."* The probed RNA is an **exogenous, CMV-driven, over-expressed plasmid minigene transcript**, not an endogenous SMN2 transcript. The prior report's framing ("NAI modifies the full native transcript… reactivities reflect real context") is wrong on the "native" part.

pCI-SMN2 = **Addgene #72287**, deposited by Elliot Androphy, cited to Lorson et al. PNAS 1999;96:6307–11 (acknowledged as the plasmid source by the same author's later work, PMC8373063). Addgene metadata: purpose *"SMN2 exon 7 splicing cassette"*, **insert 6840 bp**, *"contains exons 6-7-8 including introns, multiple SNPs compared to NG_008728.1"*, promoter **CMV**. Consequence: the probed pre-mRNA carries essentially **full intron 6 (~5.8 kb from GenBank: 26230–31998)** upstream of exon 7 and full exon 8 downstream — not the 200 nt of intron 6 in the repo's 798-nt construct. The SNP warning is bounded: the Dataset S1 base string matches the reference window **exactly, 0/276 mismatches**, so any SNPs lie outside the measured region.

**Amplicon, verified independently and more tightly than before.** Wang's own primers, quoted from Methods, were located in the construct:

- forward `AATGTCTTGTGAAACAAAATGCT` → construct 93–115 = **amplicon 1–23**
- reverse primer reverse-complement `AGATGTTAGAAAGTTGAAAGGTT` → construct 346–368 = **amplicon 254–276**

So **amplicon = construct 93–368 = ref 31891–32166 = 276 nt**, confirmed by the experimental primers themselves, not merely by substring search. Composition: intron-6 tail 108 nt + exon 7 54 nt + intron 7 **+1..+114**. No exon 8. Results text agrees: *"a region of 276 nt containing exon 7 was amplified by PCR"*.

**Masking — understated in the prior report.** Dataset S1 masks only 5 positions (amplicon 1,2,3,275,276 = `-999`), leaving 271. But **46 nt (amplicon 1–23, 254–276) are PCR primer footprints**, where primer sequence overwrites RT-introduced mutations and no in-cell reactivity can survive. Wang 2018 **does not state** that primer-binding nucleotides were excluded. The data bear the problem out: DMSO mutation rate across amplicon 4–22 is flat at 2–12 × 10⁻⁴ against a median of 5.0 × 10⁻³ over 24–253, and **7 of those 19 reported reactivities are negative**; same at 256–274. This drove the frozen primary scorable set (§4).

**Replication and the SD columns — the prior report's "replicate-derived uncertainty is usable" is wrong.** Wang states no replicate count for in-cell SHAPE-MaP; the only `(n = 2)` statements on the page are for FP, pull-down, CETSA and EMSA. Fig. 4C legend: *"SHAPE reactivity in single-nucleotide resolution and its SD were calculated by ShapeMapper software"* — it does not say across what. Diagnostics on 230 CORE nucleotides:

- median `SD/|reactivity|` = **0.0195** (≈2% relative error) — far too small for across-replicate SD of in-cell SHAPE
- Spearman(SD, |reactivity|) = **+0.81** — SD is essentially multiplicative in signal
- Spearman(SD, two-channel Poisson-propagated error `sqrt(mr/depth + bg/depth)`) = **−0.10**; Spearman(SD, depth) = **−0.16**

So the SD is a within-experiment propagated uncertainty, not biological replication, and not plain counting error from the two channels in this file. **There is no biological replication available in Dataset S1.**

**Normalization — not verifiable.** Wang states only *"The analysis pipeline was performed using the software packages developed by Weeks and coworkers"*, citing Smola et al. 2015 (ShapeMapper). **Version NOT STATED; 2-8%/box-plot normalization NOT STATED; pooling NOT STATED.** A direct check shows reactivity is **not** a constant-factor transform of the two mutation-rate channels present: `reactivity / (mr_DMSO − mr_NAI(−))` has median 149.6 with IQR 99.7–225.5, a ~2.3× spread. An additional per-nucleotide term therefore exists that is absent from Dataset S1 (a denatured-control channel, as in ShapeMapper's three-sample mode, would produce exactly this, and would also explain the multiplicative SD) — **mechanism UNVERIFIED.** Distribution on CORE: median 0.319, mean 0.611, 17.4% above 1.0, 5.2% negative, max 5.80 — broadly consistent with a standard SHAPE normalization but not provably one.

**Conditions.** In-cell: NAI (2 M stock in DMSO), *"at 37 °C for 15 min with gentle vortexing every 5 min"*, ~10⁶ cells/sample; final NAI concentration NOT STATED. RT with Mn²⁺/SuperScript II. **Unresolved discrepancy in the paper**: Methods give compound *"final concentration at 2 μM"*, while Results and the Fig. 4C legend and the Dataset S1 column header all say **10 μM**. This does not affect the DMSO column used here, but it is an internal inconsistency the paper does not reconcile. In-vitro SHAPE used a separate 140-nt transcript with stabilization cassettes, NAI at 37 °C/30 min — its reactivities are **not** in Dataset S1 (column B is a cross-reference only, offset exactly **+64**: amplicon# = 140nt# + 64).

That offset is independently corroborated: Wang's only numerically quoted in-cell/in-vitro positions, 34 and 41, map to amplicon 98 and 105 = ref 31988 and 31995, i.e. 11 and 4 nt upstream of exon 7 — matching *"the junction of intron 6 and exon 7"* and *"a conformational change in two to three unpaired nucleotides at the junction of intron 6 and exon 7"*. Read as amplicon numbering they would land 75 nt deep in intron 6, which the text would not support.

**Folding-context decision (1c).** Best available match is the **798-nt pinned construct** (`C798`, ref 31799–32596 = 200 nt intron-6 tail + exon 7 + full intron 7 + 100 nt exon-8 head). It is the only available context containing **both arms of ISTL1 and ISTL2**, so it is the only one where the one verified long-range helix at this locus can form at all. Known and unmodelled: the real transcript's ~5.8 kb of upstream intron 6, full exon 8, CMV leader and vector 3′ sequence; co-transcriptional folding; bound proteins (U1 snRNP, U2AF, hnRNP A1/A2B1, TIA1 — Singh 2013 explicitly maps TIA1 sites into TSL3/ISTL2 helices); nuclear ionic conditions; plasmid over-expression; the Addgene SNPs outside the amplicon. Added as a frozen third context: `C1798` (ref 30999–32596), extending the intron-6 tail from 200 to 1000 nt, specifically to test the mis-specification 1b identified.

## 4. Frozen design

`FREEZE.md` — **sha256 `efa403ac78df32122ad6f99e326b402a5420fea6df5d8c5e1f23d57d1dfefca1`**, mtime **2026-11-29 00:52:11 −0500**, 15723 bytes. First result file `out/provenance.json` mtime **00:54:19 −0500** — **2 min 8 s after the freeze**. Re-hashed after all computation: **identical**, and `run.py` recorded the same hash at runtime inside `results.json`.

Summary: observable = per-nucleotide `P(unpaired_i)` vs DMSO reactivity (sheet 2 col H), Spearman only. Primary scorable set **CORE = amplicon 24–253 (n=230)**, primer-trimmed with the justification above; sensitivity set **ALL = amplicon 4–274 (n=271)**. Models: `plfold_W80_L40`, `plfold_W120_L60`, `plfold_W200_L100` (repo J2 windows, **u=1**), `rnafold_global`; contexts `C798`/`A276`/`C1798`; plus `rnafold_span150` on `C798` only. Block bootstrap, 18-nt blocks, 10 000 resamples, seed 20261129, 2.5/97.5 percentiles. No p-values, no permutation test, no threshold. Regions <15 nt reported with **no CI** by rule.

**Deviations from FREEZE.md — one, cosmetic:**

- `FREEZE.md` §5 labels the third context *"C1798 … 30999–32596 … 1798 nt"*. The ref interval 30999–32596 is **1598 nt**, not 1798 — an arithmetic slip in the length label. The frozen interval, its stated rationale ("extends the intron-6 tail from 200 to 1000 nt": 30999–31998 is exactly 1000 nt) and the frozen amplicon offset (892) were all used **exactly as written**. `FREEZE.md` was **not edited**; the id `C1798` is retained in all outputs and its true length 1598 nt is reported here. Nothing about the design, the models, or any number changed.

No other deviation. One code bug (a missing default on an unused argument) was fixed between a crashed and a completed run; it is in the bootstrap helper's signature and touches no design choice.

## 5. Results

MFE: `C798` −172.0, `C1798` −445.8, `A276` −59.8, `C798 span150` −147.3 kcal/mol.

### 5.1 Full scorable region, ρ ± block-bootstrap 95% CI (13 blocks)

| Model | `C798` (primary) | `A276` | `C1798` |
|---|---|---|---|
| `plfold_W80_L40` | +0.101 [−0.035, +0.237] | +0.106 [−0.032, +0.240] | +0.101 [−0.035, +0.237] |
| `plfold_W120_L60` | **+0.147 [+0.012, +0.271]** | +0.149 [+0.020, +0.265] | +0.147 [+0.012, +0.269] |
| `plfold_W200_L100` | +0.132 [+0.001, +0.250] | +0.119 [−0.018, +0.241] | +0.132 [+0.005, +0.248] |
| `rnafold_global` | +0.128 [−0.017, +0.258] | +0.122 [−0.018, +0.245] | +0.113 [−0.028, +0.242] |
| `rnafold_span150` | +0.110 [−0.005, +0.211] | — | — |

CORE set, n = 230 throughout. On the **ALL** set (primer footprints included) the same cells run +0.040 to +0.148, and the three `A276` local models **flip negative** (−0.035 to −0.049).

Every value is a **weak positive** in the 0.10–0.15 band, with CIs that touch or cross zero.

### 5.2 By region, CORE set, context `C798`

| Region | n | W80/40 | W120/60 | W200/100 | global | span150 |
|---|---|---|---|---|---|---|
| `FULL` | 230 | +0.101 | +0.147 | +0.132 | +0.128 | +0.110 |
| `EXON7` | 54 | +0.166 | +0.205 | +0.189 | +0.251 | +0.234 |
| `TSL1_W` | 21 | +0.449 | +0.530 | +0.373 | +0.348 | +0.348 |
| `TSL1_S` | 22 | +0.020 | +0.075 | −0.027 | +0.182 | +0.138 |
| **`TSL2`** | 19 | **+0.716** | **+0.621** | **+0.667** | **+0.714** | **+0.649** |
| `SS5` | 9 | −0.267 | −0.300 | −0.300 | −0.300 | −0.300 |
| `ISTL1_5P` | 8 | +0.286 | +0.429 | +0.238 | +0.238 | +0.262 |
| `GC_CORE` | 8 | +0.548 | +0.500 | +0.500 | +0.167 | +0.238 |
| **`ISS_N1`** | 15 | **−0.311** | **−0.371** | **−0.343** | **−0.468** | **−0.446** |
| `TSL3` | 39 | +0.068 | +0.083 | +0.130 | +0.082 | +0.070 |
| `TSL3_CORE` | 9 | −0.033 | +0.083 | +0.033 | +0.167 | +0.300 |
| `ISTL2_5P` | 9 | +0.167 | −0.133 | −0.267 | −0.150 | +0.083 |

Per the freeze, **no CI is reported for any region <15 nt**. `EXON7` (3 blocks) and `TSL3` (3 blocks) do carry CIs from the frozen rule, but at 3 blocks the bootstrap has only 27 distinct resamples and is **degenerate** — in one cell the point estimate even falls at the CI edge (`EXON7`, W120/60: Δρ = −0.046, CI [−0.105, −0.044]). Treat all sub-region CIs as uninformative; the `FULL` 13-block CIs are the only ones worth reading, and 13 is itself small.

### 5.3 Local vs global

Paired differences on identical positions and identical block resamples, `C798`/CORE/`FULL`: W80/40 Δρ = −0.027 [−0.116, +0.049]; W120/60 Δρ = +0.020 [−0.039, +0.081]; W200/100 Δρ = +0.005 [−0.043, +0.055]. Same pattern in both other contexts. **Local and global are indistinguishable at this resolution.** Prediction-level agreement is high: ρ(local, global) = 0.73–0.89, ρ(W120/60, W200/100) = 0.98.

### 5.4 Span sensitivity (the one prespecified contrast)

`rnafold_span150` vs `rnafold_global` on `C798`/CORE/`FULL`: ρ = +0.110 vs +0.128, **Δρ = −0.018 [−0.067, +0.033]**; ρ(prediction, prediction) = **+0.881**. Forbidding ISTL1-class long-range pairing changes essentially nothing measurable.

### 5.5 Spatial residuals (rank-residual = rank P(unpaired) − rank reactivity, 20-nt windows, `C798`)

| amplicon window | W120/60 | global | span150 | content |
|---|---|---|---|---|
| 24–43 | +0.16 | −0.06 | +0.13 | intron 6 |
| 64–83 | **+0.21** | **+0.21** | **+0.23** | intron 6, 26–45 nt before exon 7 (3′ss region) |
| 104–123 | +0.05 | +0.17 | +0.13 | exon 7 5′ |
| **144–163** | **−0.25** | **−0.25** | **−0.27** | **TSL2 + 5′ss** |
| **184–203** | **−0.30** | **−0.30** | **−0.31** | **ISS-N1 3′ end + TSL3 5′ half** |
| 244–253 | +0.25 | +0.24 | +0.29 | intron 7 +82..+91 |

The residual map is **nearly identical across all three models** — the disagreement is a property of the thermodynamic prediction, not of the local/global choice. Two systematic failures, both in the regions that matter most:

- **Negative residual at TSL2/5′ss and at ISS-N1/TSL3-5′:** the models call these well paired, while in-cell reactivity is comparatively **high** (median reactivity 0.511 in `TSL2`, 0.494 in `SS5`, 0.365 in `ISS_N1`, 0.400 in `TSL3`, vs 0.319 CORE-wide). Note the nuance: within `TSL2` the *relative* ranking is reproduced well (ρ ≈ +0.7) while the whole region is offset; at `ISS_N1` the ranking is **inverted** (ρ ≈ −0.3 to −0.47).
- **Positive residual at amplicon 64–83** (ref 31954–31973): predicted single-stranded, measured relatively unreactive (median 0.125). This sits in the intron-6 3′ splice-site region. A protein-occupancy explanation (U2AF/SF1/branch-point machinery protecting an otherwise unstructured tract in cells) is **plausible and untested here** — flagged as a hypothesis, not a finding.

### 5.6 Robustness — does the conclusion depend on span or context?

**No, on both counts.** Prediction-level cross-context ρ ≥ 0.91 everywhere (`C798`↔`C1798` = 0.97–1.00; `C798`↔`A276` = 0.97–0.99). `FULL`/CORE ρ ranges only 0.101–0.149 across all 13 model×context cells. Span restriction: Δρ = −0.018, CI containing zero.

**It does depend on the primer-footprint masking decision**, more than on anything else modelled: moving from CORE to ALL drops every `plfold` ρ by ~0.07 and flips `A276` local models negative. That decision was frozen on mechanistic grounds before any folding, which is the only reason it can be reported as a result rather than as a choice.

Extending upstream context 200 → 1000 nt of intron 6 changed nothing — but the real transcript has ~5.8 kb, so this tests only a small fraction of the actual mis-specification.

## 6. Interpretation (conservative)

SHAPE reactivity is **local 2′-OH chemical flexibility of a nucleotide in cells at one instant**, measured on a population of molecules that are protein-bound, co-transcriptional, and spliceosome-engaged. It is **not** an equilibrium unpaired probability of a naked RNA. Correlating the two is a **sanity check on a model**, nothing more, and a weak correlation is the expected outcome of that mismatch rather than evidence about either quantity.

What the numbers support: a **weak, positive, highly stable** rank association, ρ ≈ 0.10–0.15 over 230 nt, invariant to local vs global folding, to pairing span, and to upstream context. Under the patterns defined in advance in FREEZE.md §9 this is **not "agreement"** — the sign is stable and the residual map is not dominated by one region, but the CIs touch zero, several of the specifically interesting regions go the wrong way, and the magnitude leaves most of the variance unexplained. It is closest to a **weak, stable, low-magnitude association with regionally inverted structure**.

Two things make the regional picture more informative than the global ρ. The models reproduce the **TSL2** stem's internal pattern well (ρ ≈ +0.7, n=19, no CI) — the one element here that is a short, local, sequence-encoded hairpin verified by two independent experimental papers. The models **invert** at **ISS-N1** (ρ ≈ −0.31 to −0.47, n=15) — the single most therapeutically relevant 15 nt in the locus, and precisely the region where Singh 2013's in-vitro SHAPE shows the residues are sequestered by the long-range **ISTL1** helix and by **TSL3**, whose 3′ partner is 290 nt away and whose folding in cells is additionally shaped by hnRNP A1/A2B1 and TIA1 occupancy. Thermodynamic folding of naked sequence is the wrong instrument for that, and it fails there. Both observations rest on <20 nucleotides with no confidence interval and must not be reported as effects.

Explicitly **not** supported by anything here: ASO efficacy, ASO ranking, exon-7 inclusion, any claim about SMN-C2 (the compound arm was never used; only the DMSO vehicle channel), any novelty claim (comparing partition-function unpaired probability to SHAPE is long-standing prior art), and any verdict on RNAfold or RNAplfold in general. A weak or regionally wrong result here is a **limitation of the context and assumptions** — a 798-nt or 1598-nt naked-sequence equilibrium fold standing in for a 6840-bp CMV-driven over-expressed minigene pre-mRNA in a 293T nucleus — not a refutation of the tools.

## 7. Explicit verdict

**Yes, further investigation is justified — but narrowly, and not as a validation exercise.**

Justified, in order of value:

1. **The ISS-N1 sign inversion.** It is the only region where the model and the measurement point in opposite directions, it is the region the repo's downstream work cares about, and there is a specific published mechanism (ISTL1 long-range sequestration + TSL3 + protein occupancy) that predicts exactly this failure. Worth pursuing as a *characterised limitation of the accessibility proxy at ISS-N1*, with ≥2 independent reactivity datasets, because n=15 with no CI cannot carry it.
2. **The primer-footprint masking issue.** 46 of 276 reported nucleotides cannot carry in-cell signal, and the published dataset masks only 5. Anyone reusing Dataset S1 — including this repo — should trim amplicon 1–23 and 254–276. This is reportable as a data-handling note on its own.
3. **Protein-occupancy confounding at the intron-6 3′ss** (amplicon 64–83), as a hypothesis generator only.

**Not justified:** rerunning this comparison with more windows, spans, or contexts. §5.6 shows the result is insensitive to all three; more of them buys nothing. Also not justified: treating ρ ≈ 0.13 as either a pass or a failure of the J2/J3 proxy — the design cannot support that, by construction.

## 8. Limitations

- **No biological replication exists in the data.** Dataset S1's SD is a ~2% relative within-experiment uncertainty, not replicate SD; Wang states no replicate count for in-cell SHAPE-MaP. Every number here comes from **one experiment on one RNA population**.
- **Effective sample size is ~13, not 230.** Adjacent nucleotides are not independent; the block bootstrap accounts for autocorrelation but cannot manufacture units. Sub-region CIs (3 blocks or fewer) are degenerate and were reported only because the freeze required it.
- **Context is mis-specified by construction.** The modelled folding unit is 798–1598 nt of naked reference sequence at thermodynamic equilibrium. The measured molecule is a 6840-bp CMV-driven over-expressed plasmid pre-mRNA in a human nucleus, co-transcriptional, protein-bound, with ~5.8 kb of intron 6 and full exon 8 that were never in any fold.
- **Observable mismatch.** `P(unpaired)` ≠ 2′-OH flexibility. Stacked-but-unpaired, protein-protected, and metal-coordinated nucleotides all break the correspondence in known, non-random ways.
- **Normalization is not reproducible from the published data.** Reactivity is not a constant-factor transform of the two mutation-rate channels in Dataset S1 (~2.3× spread); the missing term, the ShapeMapper version, and the normalization convention are all unstated.
- **Three key element boundaries are figure-only**: TSL3, TSL1 (both definitions), ISTL2 arms, GC core. Their containment in the amplicon is verified; their exact extents are not, and the regional ρ for those rows inherits that uncertainty.
- The SI Appendix PDF and the Dataset S1 legend were not read; PMC HTML served a bot challenge for one of the two literature sources, which was routed around via Europe PMC's open REST endpoint rather than defeated.
- Only the DMSO channel was analysed, by design. Nothing here speaks to SMN-C2.

## 9. Open uncertainties

1. **TSL3 exact boundaries.** Constrained to ~+11..+49 by ISTL1/ISTL2 arm positions, with +33..+41 the only numerically quoted residues. The user's "+17..+41" is consistent with every quoted constraint but is **not directly stated** in Singh 2013's text — it would need Fig. 6A read as an image.
2. **TSL1 is two different things.** Wang 2018 places it at the intron6/exon7 junction; Singh 2007 places it inside exon 7 (loop at exon-7 position 8). Both were reported separately rather than reconciled. Neither has text coordinates.
3. **GC core has no primary coordinates anywhere I could read.** Singh 2013 says only *"a GC-rich sequence that partially overlaps with ISS-N1"*. The repo's +7..+14 is an assumption.
4. **What the missing normalization term is.** A denatured-control channel in ShapeMapper's three-sample mode would explain both the ~2.3× per-nucleotide spread and the multiplicative SD, but the channel is not in Dataset S1 and the paper does not say.
5. **The 2 μM vs 10 μM compound-concentration contradiction** inside Wang 2018 (Methods vs Results/Fig. 4C/Dataset S1 header) is unresolved in the paper. Irrelevant to the DMSO channel; relevant to anyone using the SMN-C2 columns.
6. **The pCI-SMN2 insert sequence was never obtained.** Addgene reports "multiple SNPs compared to NG_008728.1" without listing them. The probed 276 nt match the reference exactly, so the SNPs are outside the measured window — but they are inside the folding context, and could alter the real transcript's structure in ways no fold here captures.
7. **Whether in-cell protein occupancy explains the intron-6 3′ss residual.** Untested; would need an orthogonal footprinting dataset.

Stopping here. No further studies.

<!-- buddy: *runs a thumb along the primer footprint* forty-six dead nucleotides shipped as data and only five of them labelled -->
