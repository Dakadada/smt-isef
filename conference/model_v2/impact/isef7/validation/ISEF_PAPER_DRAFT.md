# When shorter splice-switching ASOs create a specificity tradeoff: a reproducible, negative-aware computational audit

**ISEF paper / poster skeleton — DRAFT, 2026-11-22.**

> **Framing (read first).** This is a methods-and-negative-results / computational-audit project, **not** a biological discovery. It does not claim F10 superiority, efficacy, specificity, false-positive rate (FPR), 2′-MOE calibration, exposure, or safety. "F10 is the superior precision candidate" is stated throughout as a **hypothesis that is presently disfavored** by the proxy results, never as a result. Every quantitative claim below carries its source file. Three evidence classes are kept strictly separate: (a) **established literature** (needs external citation; details not in repo are marked `UNVERIFIED-FROM-REPO`); (b) **our original computational work** (unmodified-RNA proxies, labeled as such); (c) **experimental observations** — **none are used to rank F18/F14/F10**; the exon-7 regression is **BLOCKED** and cited only by audit status.

---

## Abstract (draft, 228 words)

Splice-switching antisense oligonucleotides (ASOs) that block the SMN2 intron-7 silencer ISS-N1 are an established therapeutic strategy (nusinersen). A recurring design question is whether shortening an ASO improves transcriptome specificity. We did **not** answer that biological question. Instead we built a reproducible audit of computational proxies for a nested F18/F14/F10 series. All energetics are **unmodified RNA:RNA proxies**, not calibrated 2′-MOE measurements. Shortening increases predicted genomic match abundance (10× transcript-compatible genes: 2/421/12,532). The historical normalized F10/F18 mismatch ratio of 2.10 is a denominator artifact: absolute ratios are <1 (~0.80–0.96), so F10 has smaller absolute penalties; `RNAduplex --salt` has no numeric effect and its grid tests temperature only. GTEx v10 was joined descriptively to J3 site genes (10× matched: 2/352/9,805; CNS>=1 TPM: 2/217/5,978), but expression is not exposure or toxicity. Two retrospective analyses were negative: exon-context ΔAUROC +0.0007 (CI [−0.012,+0.013]) and accessibility ΔSpearman +0.076 (CI [−0.103,+0.242]). The contribution is a negative-aware methods audit, not a discovery or safety claim.

*(Word count target ≤250; trim/expand as needed.)*

---

## 1. Background (established literature — EXTERNAL CITATIONS REQUIRED)

- ISS-N1 is an established 15-nt intronic splicing silencer in SMN2 intron 7 (reported as `5'-CCAGCAUUAUGAAAG-3'`, positions +10..+24), with two weak cooperating hnRNP A1/A2 motifs. *Repo support (secondary-sourced): `isef7/m4/M4_MECHANISM.md:6`. Primary Singh et al. (2006) paper was **not reached** — `M4_MECHANISM.md:3`.*
- Nusinersen is a 2′-MOE ASO that hybridizes ISS-N1. *`M4_MECHANISM.md:8`.*
- Complementarity alone is insufficient for ASO specificity; length, register, chemistry, and context matter. *Repo pointer: `ISEF_1_TO_7_CLAIM_AUDIT.md:35`; details beyond repo = `UNVERIFIED-FROM-REPO`.*
- Holgersen (2021) local S4 is **responder-only** and cannot yield specificity/FPR/precision. Scharner (2020) "17/108" is **one ASO's** tested predicted sites, not a general rate. *`ISEF_1_TO_7_CLAIM_AUDIT.md:36-37`.*
- A 2026 F18MOE/nusinersen study reports length/register-dependent F18/F14/F10MOE outcomes and includes a POLR2H exon-2 case; it does **not** make our genome-match counts experimentally validated. *`POST_H2_RESEARCH_DECISION.md:38`; `ISEF_1_TO_7_CLAIM_AUDIT.md:12-13`.*

> **Boundary:** POLR2H exon 2 is a published case study, not validation of this pipeline (`ISEF_1_TO_7_CLAIM_AUDIT.md:13`). The "445" figure is differentially expressed genes from the 2026 study, **not** predicted off-target hits (`ISEF_1_TO_7_CLAIM_AUDIT.md:12`).

## 2. Aims

1. Integrate the Items 1–7 evidence state into a single reproducible, source-hashed audit with explicit honest boundaries. *(`ISEF7_RUN_SUMMARY.md`.)*
2. Complete the M2 source/evidence audit and decide, transparently, whether an experimental thermodynamics-vs-PSI regression is identifiable. *(`isef7/m2/M2_EVIDENCE_AUDIT.md`.)*
3. Describe one bounded computational tradeoff — match abundance vs mismatch-energy discrimination — across the nested F18/F14/F10 series, without threshold tuning or outcome fitting. *(`POST_H2_RESEARCH_DECISION.md:22-34`.)*
4. Report negative/blocked findings honestly, keeping literature, our proxies, and (blocked) experimental data separate.

**Explicitly NOT an aim:** demonstrating F10 superiority, efficacy, specificity, FPR, or safety.

## 3. Methods

### 3.1 Sequence/register verification (our work)
Cross-record agreement establishes the nested antiparallel reverse-complement pairs: F18 `UCACUUUCAUAAUGCUGG` (18 nt, +10..+27), F14 `UUUCAUAAUGCUGG` (14 nt, +10..+23), F10 `AUAAUGCUGG` (10 nt, +10..+19). *`m1m5/sequence_verification.tsv`; `MASTER_COMPARISON_TABLE.md:11-14`; `m1m5/README.md:30-36`.* No 3′UP8 placement was inferred (`m1m5/README.md:40`).

### 3.2 Thermodynamic proxies (our work — labeled EXPLORATORY)
ViennaRNA 2.7.2; RNAduplex-reoptimized scoring and fixed-register scoring (`fold_compound.eval_structure`, every intended pair forced). Each uses its own perfect-match baseline. **All energies are unmodified RNA:RNA proxies.** Temperature changes RNAduplex output; `--salt` does not in this build, so `sensitivity_grid.tsv` is temperature-only, not salt sensitivity. **Mg²⁺ is not supported** and indels are uncomputed (`SALT_PARAMETER_AUDIT.md`; `M1_M5_ADVERSARIAL_VALIDATION.md`).

### 3.3 Match-abundance / tradeoff aggregation (our work)
Deterministic aggregation of the existing complete ≤3-substitution IntaRNA variant universe by ASO and mismatch count; joined to existing 1×/10× energy-filtered exact-alignment and transcript-compatible-gene summaries. **No** genome scan, rescoring, threshold search, or outcome fitting (`isef7/README.md:3-16`; `POST_H2_RESEARCH_DECISION.md:26`). Inputs/script/outputs SHA-256 hashed (`isef7/provenance.json`, `m1m5/SHA256SUMS`).

### 3.4 Decision-rule-timing honesty
The mismatch threshold rule was written in the **same session** as the computation; it has no independent timestamp, so it is **not** described as predeclared or prospective — its use is explicitly **exploratory** (`m1m5/README.md:14-22`). A pre-declared GO/STOP offset criterion is recorded for any *future* chemistry-matched test, frozen before new computation (`POST_H2_RESEARCH_DECISION.md:30`).

### 3.5 Experimental M2 audit (NO lab values opened)
Documentation + `ls`/header-level metadata only. The excluded exon-7 workbook, the `psi25` bundle, Singh-lab raw CSVs/xlsx, and sealed `feng/` data were **not opened**; no model fit, no R²/slope/correlation/p-value computed (`M2_EVIDENCE_AUDIT.md:4-8`).

### 3.6 Supervised retrospective analyses (H2/H2b — our work, negative)
H2 added six cheap exon-context features to a complementarity-screen baseline; equal-SBO cluster bootstrap, seed-controlled (`h2/H2_RESULTS.md`). H2b added an accessibility feature (`h2/H2B_RESULTS.md`). Both are **POST-HOC** (v1 results were seen) and **conditional on responders** — not experimental negatives.

## 4. Results

### 4.1 Verified, non-controversial facts
Sequences, lengths, and intron-7 registers verified (§3.1). Predicted perfect-match proxy energies (RNAduplex/fixed, kcal/mol): F18 −27.9/−27.9; F14 −19.2/−19.1; F10 −12.8/−12.8 (`m1m5/README.md:51`; `MASTER_COMPARISON_TABLE.md:16`). Item-1 ranks F18 > F14 > F10 by more-negative energy: IntaRNA −27.0/−18.89/−12.8; buffer-adjusted NN −24.71/−16.95/−11.11 (`MASTER_COMPARISON_TABLE.md:15`).

### 4.2 Match abundance rises steeply as length shortens (supported computational comparison)
| Metric (F18 / F14 / F10) | Values | Source |
|---|---|---|
| Raw matched genes | 1,518 / 37,713 / 71,148 | `tradeoff_summary.tsv`; `MASTER_COMPARISON_TABLE.md:17` |
| 10× energy-filtered transcript-compatible genes | 2 / 421 / 12,532 | `POST_H2_RESEARCH_DECISION.md:32`; `isef7/README.md:18` |
| 1× energy-filtered genes | 2 / 19 / 2,785 | `POST_H2_RESEARCH_DECISION.md:32` |
| Accessible loci / genes (RNAplfold ≥0.5) | 3/3 · 1,133/1,114 · 204,838/35,268 | `MASTER_COMPARISON_TABLE.md:19` (Item-3 review **open**) |

### 4.3 The mismatch-discrimination signal does NOT offset abundance
- 10× viable-variant fractions: F18 0.00124 / F14 0.00599 / F10 0.00598 (`POST_H2_RESEARCH_DECISION.md:32`; `isef7/README.md:18`).
- Historical normalized ratios were **2.0999** (all edits) and **2.0544** (internal only); they are retained for provenance, not as a mismatch-discrimination headline.
- Validation shows absolute F10/F18 ratios are <1: re-optimized/fixed-register mean ratios **0.803/0.868**, with validated ranges about **0.80–0.96** (`M1_M5_ADVERSARIAL_VALIDATION.md`).
- Dividing by the weaker F10 perfect-match denominator (27.9/12.8 = 2.180) creates the reversal; the normalized ratio is a denominator artifact.
- `RNAduplex --salt` has no numeric effect here; the prior grid is temperature-only (`SALT_PARAMETER_AUDIT.md`).
- **Absolute** per-mismatch penalties are *smaller* for F10 — median ΔΔG (1/2/3 mismatches): F10 1.90/2.96/4.60 vs F18 4.00/7.59/10.41 kcal/mol (`POST_H2_RESEARCH_DECISION.md:32`).

> **Interpretation (honest headline):** under this unmodified-RNA proxy, shorter F10 has far more computational match opportunities and does **not** gain enough modeled mismatch discrimination to offset them. This exposes a **model-dependent design tradeoff**, not F10 superiority or a biological discovery (`ISEF7_RUN_SUMMARY.md:33`).

### 4.4 Mechanism schematic (conceptual only)
M4 is a literature-grounded **conceptual schematic**, not a molecular/atomic structure. Primary ISTL1/TIA1-site source reached (PMC3783185 = NAR 41:8144); ISS-N1 discovery/hnRNP claims remain secondary-sourced; TSL3 **UNVERIFIED-FROM-REPO** (`M4_MECHANISM.md:3,34`). Our computation measures hybridization/accessibility/match proxies only — **no** protein binding, U1 recruitment, or splicing outcome (`M4_MECHANISM.md:38-43`).

## 5. Negative results (reported, not hidden)

| Finding | Result | 95% CI | n | Verdict | Source |
|---|---|---|---|---|---|
| **H1** (binding→PSI, experimental) | — | — | — | **BLOCKED** (Holgersen tested-exon universe unavailable) | `POST_H2_RESEARCH_DECISION.md:7` |
| **H2** exon-context features | ΔAUROC **+0.0007** | [−0.012, +0.013] | 724 events / 63 ASOs (fair set n=717) | **NEGATIVE** | `H2_RESULTS.md:16,39`; `POST_H2:7` |
| **H2b** accessibility feature | ΔSpearman **+0.076** | [−0.103, +0.242] | 256 events / 48 ASOs | **NEGATIVE / inconclusive** | `H2B_RESULTS.md:6,14` |
| **M2** thermodynamics-vs-PSI regression | — | — | — | **BLOCKED** | `M2_EVIDENCE_AUDIT.md:73-75` |

Honest reading (`POST_H2_RESEARCH_DECISION.md:7`): H2 does not support further optimizing the *same* exon-context features; H2b does **not** prove accessibility useless (only 88/256 reconstructed placements matched published edit distances — `H2B_RESULTS.md:3`; `POST_H2:7`); neither establishes cross-transcriptome specificity/FPR/safety. Both are retrospective/exploratory and responder-conditioned.

## 6. Limitations

Retrospective/exploratory proxies with no tested negative universe; no specificity/FPR/safety endpoint; unmodified-RNA thermodynamics with unsupported Mg²⁺ and no effective RNAduplex salt axis; unresolved exon-7 gel identities; unauthenticated 3′UP8; one ASO family; limited primary-source mechanism coverage. M7 is **DONE—DESCRIPTIVE**: 1× matched/CNS>=1 TPM = 2/16/2,279 and 2/9/1,323; 10× = 2/352/9,805 and 2/217/5,978. Expression != exposure != toxicity; no safety claim. The 1× set is energy-filtered, not necessarily exact sequence.

## 7. Conclusion & next decisive experiment

The defensible original contribution is a **reproducible audit of where computational proxies agree, conflict, and become unidentifiable** (`ISEF_1_TO_7_CLAIM_AUDIT.md:39`). "F10 is the superior precision candidate" remains a **hypothesis, presently disfavored** by match-abundance proxies (`ISEF_1_TO_7_CLAIM_AUDIT.md:19`). The next decisive step is to **freeze** a chemistry-matched, denominator-complete validation **before** looking: authenticated sequences/placements, a prespecified mismatch/register panel, appropriate controls and replicates, blinded lane/product identities, and no threshold tuning after outcomes (`ISEF_PAPER_POSTER_OUTLINE.md:11`; `POST_H2_RESEARCH_DECISION.md:30`).

## 8. Future work (data/authorization gates)

Lane→ASO map (7-27/7-28); one amplicon-size/sequence anchor; authenticated 3′UP8 sequence+placement; exposure/outcome data beyond the completed GTEx join; explicit permission to use the excluded exon-7 workbook; modified-chemistry/MOE calibration; a frozen, chemistry-matched, denominator-complete prospective test.

---

## 9. Figure / table plan (only items backed by existing outputs)

| # | Item | Backing file(s) | Note |
|---|---|---|---|
| Table 1 | Master F18/F14/F10 comparison matrix | `isef7/MASTER_COMPARISON_TABLE.md` | Reproduce as-is; keep `MISSING/BLOCKED` cells visible |
| Table 2 | Abundance-vs-discrimination tradeoff (viable fraction, no-duplex count, median ΔΔG, 1×/10× gene counts) | `tradeoff_summary.tsv`, `mismatch_energy_summary.tsv` | Core result §4.2–4.3 |
| Table 3 | Per-mismatch-count median ΔΔG by ASO | `m1m5/model_summary.tsv`, `m1m5/mismatch_variants.tsv` | Shows F18 larger absolute penalties |
| Table 4 | Negative-results summary (H1/H2/H2b/M2) | `H2_RESULTS.md`, `H2B_RESULTS.md`, `M2_EVIDENCE_AUDIT.md` | = §5 table |
| Figure 1 | ISS-N1 mechanism conceptual schematic | `isef7/m4/mechanism_schematic.svg` | Label "conceptual, not structural" |
| Figure 2 | Scatter: 10× viable-variant fraction vs transcript-compatible gene count (3 points) | `tradeoff_summary.tsv` | Derived plot; 3 ASOs only — annotate small-n |
| Figure 3 (optional) | Normalized versus absolute F10/F18 mismatch ratios | `validation/v3_normalization.tsv`, `M1_M5_ADVERSARIAL_VALIDATION.md` | Show denominator-driven direction reversal; do not present 2.10 as independent mechanism |

**Do NOT plot:** any experimental PSI ranking, MOE/efficacy/FPR curve, GTEx-derived safety/risk figure, or 3′UP8 point. M7 expression is descriptive only.

---

## 10. "What a judge will attack" — Q&A (honest answers)

**Q: Did you discover that F10 is more precise?**
No. The proxies point the *opposite* way: F10 has vastly more predicted matches (12,532 vs 2 genes at 10×) and its relative mismatch-penalty advantage is a normalization artifact that fails re-optimization robustness (`m1m5/README.md:67-70`). F10 superiority is an unproven hypothesis (`ISEF_1_TO_7_CLAIM_AUDIT.md:19`).

**Q: Are these real binding energies?**
No — unmodified RNA:RNA nearest-neighbor proxies. No 2′-MOE/phosphorothioate calibration; Mg²⁺ unsupported (`m1m5/README.md:3-5,55`). They are a modeling chemistry, not measurements.

**Q: Was the mismatch threshold pre-registered?**
No, and we say so. It was written the same session as the computation with no independent timestamp, so it is exploratory, not prospective (`m1m5/README.md:14-22`).

**Q: Why not just regress energy against your lab PSI data?**
Blocked: no lane→ASO map, no amplicon-size anchor, no replicate structure, no authorization; exon-7 band identity is disputed/unresolved; all July gels were already seen (not prospective). We audited this rather than fit it (`M2_EVIDENCE_AUDIT.md:73-81`).

**Q: Your gene counts look like off-targets.**
They are **predicted** sequence-match/energy-filtered genes, not observed off-target activity, FPR, or toxicity (`MASTER_COMPARISON_TABLE.md:7,27`). The "445 genes" from the published study are measured DE genes, not our predictions (`ISEF_1_TO_7_CLAIM_AUDIT.md:12`).

**Q: Does the schematic prove a 10-mer displaces a protein / restores U1?**
No result here shows that; the schematic is conceptual and measures no protein binding or splicing outcome (`M4_MECHANISM.md:27,38-43`).

**Q: Isn't H2's +0.0007 just a null?**
Yes — a reported negative result (CI spans 0), post-hoc and responder-conditioned. We present it as evidence against further same-feature engineering, not as a finding (`H2_RESULTS.md:39`; `POST_H2:7`).

**Q: n=3 ASOs — is any of this powered?**
The length comparison is 3 nested sequences; the tradeoff is descriptive over complete enumerated variant universes (F18/F14/F10 = 23,464/10,690/3,676 ≤3-sub variants — `POST_H2:28`), not a powered hypothesis test. H2/H2b use 63/48 ASOs but are retrospective.

**Q: Is combining thermodynamics + structure + context novel?**
No, not by itself (`ISEF_1_TO_7_CLAIM_AUDIT.md:38`). The original piece is the reproducible, hashed, negative-aware audit of proxy (dis)agreement and identifiability.

---

## 11. References needed (TODO — do NOT invent citations)

Full bibliographic details are **not in-repo**; cited here by role only. Repo pointers show where each is referenced.

1. **TODO — Singh et al. (2006), ISS-N1 discovery.** Supports: ISS-N1 = 15-nt silencer, `CCAGCAUUAUGAAAG`, intron-7 +10..+24, two weak hnRNP A1/A2 motifs. *Primary paper NOT reached in repo — secondary-sourced only (`M4_MECHANISM.md:3,6`). Must obtain primary.*
2. **TODO — Singh et al., NAR 41:8144 (2013) = PMC3783185.** Supports: ISTL1 long-distance stem-loop, TIA1 site, 3′-strand-blocking ASO corrects exon 7. *Primary, reached (`M4_MECHANISM.md:9`).*
3. **TODO — 2026 F18MOE / nusinersen length-series study.** Supports: length/register-dependent F18/F14/F10MOE outcomes; POLR2H exon-2 case; "445" DE genes. *(`POST_H2:38`; `ISEF_1_TO_7_CLAIM_AUDIT.md:12-13`.)*
4. **TODO — 2026 nusinersen review.** Supports: background, 2′-MOE mechanism model. *(`POST_H2:38`; `M4_MECHANISM.md:8`.)*
5. **TODO — Holgersen (2021).** Supports: complementarity-only screening limits; responder-only S4 universe. *(`ISEF_1_TO_7_CLAIM_AUDIT.md:35-36`.)*
6. **TODO — Scharner (2020).** Supports: predicted-site limitation; "17/108" is one ASO's tested sites. *(`ISEF_1_TO_7_CLAIM_AUDIT.md:37`.)*
7. **TODO — Reviews PMC4651915, PMC7105407, PMC3461520.** Support: ISS-N1 context, hnRNP competition / U1-unmasking model, stronger-U1-pairing result. *(`M4_MECHANISM.md:6-9,13-14`.)*
8. **TODO — NCT02594124.** Supports: nusinersen 2′-MOE clinical protocol context. *(`M4_MECHANISM.md:8,13`.)*
9. **TODO — ViennaRNA 2.7.2 (Lorenz et al.).** Supports: RNAduplex / RNAplfold / fold_compound methods. *(`m1m5/README.md:43`.)*
10. **TODO — IntaRNA.** Supports: ≤3-substitution variant enumeration / match landscape. *(`isef7/README.md`, `item1_dg_raw.tsv`.)*
11. **TODO — GENCODE v50 / GRCh38.** Supports: transcript-compatible gene spans. *(`MASTER_COMPARISON_TABLE.md:17`.)*

> Any literature detail not traceable to a repo file is marked **`UNVERIFIED-FROM-REPO`** and must be confirmed against the primary source before submission.
