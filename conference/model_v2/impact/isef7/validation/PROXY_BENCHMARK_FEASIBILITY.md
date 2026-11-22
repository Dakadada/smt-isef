# Proxy Benchmark Feasibility: RNA:RNA NN proxies vs published modified-ASO:RNA thermodynamics

**Role:** feasibility scout. **Date:** 2026-11-22. **Scope:** desk assessment only — no lab data, no new
experiments, no large downloads. All web findings from title/snippet level unless marked otherwise; I did
**not** open full texts or supplementary files. Items I could not confirm are marked **UNVERIFIED**.

## 1. The idea under test

Benchmark whether an RNA:RNA nearest-neighbor (NN) proxy — ViennaRNA `RNAduplex`/`RNAeval` with
Turner param sets selectable via `-P` (RNA default, `-P DNA` for DNA params) — reproduces *published*
thermodynamic **trends** of chemically modified ASO:RNA duplexes (2'-MOE, DNA gapmers, LNA), specifically
Tm or ΔG as a function of (a) duplex length and (b) single-mismatch position/type. The proxy is the same
class of tool the model_v2 work already leans on; the question is whether its *predicted* trend tracks the
*measured* trend well enough to justify using it as a cheap stand-in.

Key structural fact up front (shapes the whole verdict): **ViennaRNA has no 2'-MOE parameters and no native
modified-ASO energy model.** Vienna 2.6.0+ added a modified-base framework, but it "applies corrections only
when ... corresponding parameters are available, and otherwise uses standard Turner NN parameters," and the
built-in modified sets are "limited to only a handful of datasets" (PMC10676514, snippet). So the benchmark
is necessarily a test of an **unmodified RNA:RNA (or RNA/DNA via `-P DNA`) surrogate against modified
measurements** — a proxy-adequacy test, not a parameter-matched comparison. That is a legitimate and
honest framing, but it must be stated as the hypothesis, not hidden.

## 2. Candidate published data sources

For each: citation (only what I actually saw in snippets), what numeric data exist, open-access/machine-
readable status, rough size, # of mismatch/length points, and benchmark usability. **No supplementary file
was opened**, so "machine-readable" is inferred from venue/format and marked UNVERIFIED where relevant.

### 2.1 Freier & Altmann 1997 — modified DNA:RNA duplex stability (2'-MOE context)
- **Citation (seen):** Freier S.M., Altmann K.H. "The ups and downs of nucleic acid duplex stability:
  structure-stability studies on chemically-modified DNA:RNA duplexes." *Nucleic Acids Res.* 1997 Nov 15;
  25(22):4429–4443. (doi 10.1093/nar/25.22.4429)
- **What data:** ΔTm-per-modification style stability comparisons across 2'-O-modified chemistries; a
  related source cites "~7 °C per modification" for some 2'-O-modified DNA-RNA duplexes (snippet, Tereshko/
  Egli/Altmann). The actual NN/Tm tables were **not** in snippets. **UNVERIFIED** whether it gives
  per-length or per-mismatch-position numeric series.
- **Open/machine-readable:** Classic NAR; likely open via PMC but **UNVERIFIED**. Tables would be PDF —
  not machine-readable without extraction.
- **Usability:** Useful as the canonical 2'-MOE reference *trend* (modification stabilizes, A-form lock),
  but likely coarse for a position-resolved mismatch benchmark. **Supply candidate** (user must provide PDF/table).

### 2.2 Sugimoto 1995 — RNA/DNA hybrid NN parameters (1 M NaCl)
- **Citation (seen):** Sugimoto et al. 1995, "Thermodynamic parameters to predict stability of RNA/DNA
  hybrid duplexes," *Biochemistry* 34(35), doi 10.1021/bi00035a029. 64 hybrids → 16 NN params + 1 initiation.
- **What data:** ΔH/ΔS per NN (Watson-Crick only); predicts Tm to ~1 °C (per an arXiv modeling snippet).
- **Open/machine-readable:** Behind ACS; table values are re-published inside tools (MELTING software).
  **Supply candidate** or extract from MELTING. Salt = 1 M NaCl (confound, see §4).
- **Usability:** Good as the **`-P DNA` reference model** for the RNA/DNA-hybrid arm, not as experimental
  "truth." Watson-Crick only — **no mismatch coverage**.

### 2.3 Banerjee et al. 2020 — improved RNA/DNA hybrid NN at 100 mM NaCl ★ strongest hit
- **Citation (seen):** Banerjee et al., *Nucleic Acids Res.* 2020, doi 10.1093/nar/gkaa572; PMC7708073.
  **Correction** PMC8561253 (revised ΔS° values). PubMed 32663294.
- **What data:** measured thermodynamics for 38 RNA/DNA hybrids at **100 mM NaCl** (near-physiological);
  reports agreement of predicted ΔG°37 / Tm to 2.9% / 1.1 °C. Open-access companion website for computing
  duplex stability at 100 mM or 1 M NaCl (snippet).
- **Open/machine-readable:** NAR = open access; PMC hosts it. Supplementary tables **UNVERIFIED** but NAR
  supplements are typically .xlsx/.docx (plausibly machine-readable). **Strong supply candidate.**
- **Usability:** **High.** Physiological salt removes a major confound; gives a length/sequence Tm+ΔG set for
  the hybrid arm. Watson-Crick only (no mismatch).

### 2.4 Kierzek et al. — 2'-O-methyl RNA/RNA NN parameters
- **Citation (seen):** Kierzek, Mathews, Ciesielska, Turner, Kierzek (PMC1540717) — 2'-O-methyl RNA/RNA NN
  params fit to INN-HB model from optical melting. Follow-up: Kierzek et al. 2005 NAR 33(16):5082
  (LNA-modified 2'-O-methyl/RNA duplexes; "preliminary NN free-energy increments at 37 °C").
- **What data:** ΔG°37/ΔH°/ΔS° NN increments for 2'-OMe/RNA (Watson-Crick). Values not in snippets.
- **Open/machine-readable:** PMC1540717 open; tables PDF. **Supply candidate.**
- **Usability:** Best available for the **2'-OMe arm** and the closest *parameterized* analogue to 2'-MOE.
  Watson-Crick only.

### 2.5 You et al. 2006 — LNA single-mismatch, position-resolved ★ best mismatch set
- **Citation (seen):** You et al. 2006, *Nucleic Acids Res.* 34(8):e60 (gkl175). UV melting of LNA/DNA
  duplexes with **every mismatch at a position**; "Set" = 16 duplexes (4 match + 12 mismatch) at position x;
  triplet of LNA around mismatch gives largest discrimination; single-mismatch ΔTm "usually small (0.5–3 °C)."
- **What data:** per-position, per-mismatch-type Tm / ΔTm across several sequence sets. This is the only
  source found with **systematic single-mismatch position coverage**.
- **Open/machine-readable:** NAR, PDF available (gkl175.pdf seen). Tables PDF — extraction needed. **Strong
  supply candidate for the mismatch arm.**
- **Usability:** **High for the mismatch-position question**, but chemistry is LNA/DNA, not MOE/RNA.

### 2.6 Xiang/Feng/Xing/Zhang 2022 — RNA/DNA single internal mismatch NN ★ full mismatch NN
- **Citation (seen):** "Thermodynamic Parameters Contributions of Single Internal Mismatches In RNA/DNA
  Hybrid Duplexes," bioRxiv 2022.11.25.517909. 99 eleven-bp RNA/DNA duplexes, central mismatch; SVD →
  113 NN params (16 WC + 96 mismatch + initiation). Supplementary Table S1 lists 99 duplexes (33 RNA + 99 DNA
  oligos). Earlier NAR 2011 (39(5):1894) covered 4 mismatch types / 54 duplexes.
- **What data:** measured Tm/ΔG for 99 centrally-mismatched hybrids + full mismatch NN set.
- **Open/machine-readable:** bioRxiv = open PDF + supplement; **UNVERIFIED** format/peer-review status
  (preprint — flag as non-peer-reviewed). **Strong supply candidate for RNA/DNA mismatch arm.**
- **Usability:** **High** for mismatch *type* (central position fixed, so limited position sweep). Pairs well
  with Sugimoto/Banerjee as the WC baseline.

### 2.7 Kuroda et al. 2024 — AmNA gapmer Tm prediction model (context/novelty anchor)
- **Citation (seen):** Kuroda et al., *Mol. Ther. Nucleic Acids* 2024, doi 10.1016/j.omtn.2024.102272;
  PMC11339022. 157 AmNA + 3 all-DNA oligos, Tm measured, lengths 15–20; ML + MD Tm-prediction model.
- **What data:** 160-point Tm library (AmNA chemistry, lengths 15–20). Open access (MTNA + Osaka repo).
- **Usability:** Chemistry is AmNA (not MOE/LNA/DNA) so **not** a direct benchmark target, but it is the
  **state-of-the-art comparator** proving that (a) modified-ASO Tm prediction is an open problem and (b) the
  field solves it with ML/MD, **not** with unmodified RNA NN proxies. Critical for the novelty argument (§6).

### 2.8 Patents (US 6794499, 6670461, 8518908, etc.)
- Contain LNA mismatch Tm example tables. **Not recommended**: unsystematic, hard to extract, provenance/
  conditions murky. Ignore unless a specific gap must be filled.

### 2.9 ViennaRNA capability note (not a dataset)
- Varenyk et al. 2023 "Modified RNAs and predictions with the ViennaRNA Package" (PMC10676514): modified-base
  framework accepts user-supplied JSON NN params; ships only a handful of modified datasets; **no confirmed
  2'-MOE set.** This defines the proxy's ceiling.

### Source summary table

| Source | Chemistry | Length series? | Mismatch pos/type? | Open? | Machine-readable? | Role |
|---|---|---|---|---|---|---|
| Freier&Altmann 1997 | 2'-MOE/DNA:RNA | partial (UNVERIFIED) | no/coarse | PMC? UNVERIFIED | no (PDF) | MOE trend anchor |
| Sugimoto 1995 | RNA/DNA | via NN model | no | ACS/MELTING | yes (in tools) | `-P DNA` ref model |
| Banerjee 2020 ★ | RNA/DNA 100mM | yes (38 duplexes) | no | yes (PMC) | likely (UNVERIFIED) | hybrid truth set |
| Kierzek PMC1540717 | 2'-OMe/RNA | via NN model | no | yes (PMC) | no (PDF) | 2'-OMe arm |
| You 2006 ★ | LNA/DNA | some | yes (per-position) | yes (NAR) | no (PDF) | mismatch arm |
| Xiang 2022 ★ | RNA/DNA | fixed 11bp | yes (96 types) | yes (bioRxiv) | UNVERIFIED | mismatch NN set |
| Kuroda 2024 | AmNA | yes (15–20) | no | yes (PMC) | UNVERIFIED | novelty comparator |

## 3. Minimal bounded benchmark design

**Hypothesis (pre-registered):** ViennaRNA RNA:RNA / `-P DNA` predicted duplex ΔG (and ΔG-derived Tm trend)
correlates with published measured ΔG/Tm trends of modified ASO:RNA duplexes across (A) length and
(B) single mismatch — well enough to use as a *relative* ranking proxy, despite having no MOE term.

**Inputs:** sequences + measured Tm/ΔG from §2 sources (user-supplied extracts). No synthesis, no wet lab.

**Predictors:**
- `RNAduplex` / `RNAeval` default (Turner 2004 RNA) for the RNA:RNA surrogate.
- `RNAduplex -P DNA` for the RNA/DNA-hybrid comparison.
- Record exact ViennaRNA version and param file names in provenance (mirror existing `v3_provenance.json`
  practice at `conference/model_v2/impact/isef7/validation/v3_provenance.json`).

**Two arms:**
- **A. Length arm:** predicted ΔG vs published ΔG/Tm across the length-varying duplex set (Banerjee 2020 for
  hybrid; Kierzek/Freier for modified where available). Metric: **Spearman ρ** (rank/trend) + **Pearson r**
  on ΔG; report slope of predicted-vs-measured.
- **B. Mismatch arm:** predicted **ΔΔG** (match − mismatch) vs published **ΔΔG or ΔTm** per mismatch
  position/type. Primary sources You 2006 (position) + Xiang 2022 (type). Metric: **Spearman ρ of predicted
  ΔΔG vs measured ΔΔG/ΔTm**, computed per sequence set, then aggregated.

**Primary metric:** Spearman ρ (trend is the claim, not absolute kcal/mol). Pearson r + residual plot as
secondary. Report n, 95% CI (bootstrap), and per-arm separately — never pool chemistries into one ρ.

**Pre-registered STOP/GO:**
- **GO** (proxy usable as relative ranker) if Spearman ρ ≥ 0.6 on the mismatch arm **and** ≥ 0.7 on the
  length arm, each with CI lower bound > 0.4, on ≥ 2 independent sequence sets.
- **STOP / report negative** if ρ < 0.4 on either arm, or CI crosses 0. A negative result is a *publishable,
  honest* outcome ("unmodified NN proxy does not transfer to modified ASO mismatch discrimination").
- **Hard gate:** register thresholds in a committed file *before* computing any ρ. No post-hoc threshold moves.

**Compute footprint:** trivial — dozens-to-low-hundreds of `RNAduplex` calls, each milliseconds. Fits HPC
guest limits; no Slurm, no large downloads. All inputs are small text tables.

## 4. Expected confounds (must be controlled/disclosed)

1. **No MOE/LNA term in Vienna.** The proxy literally cannot see the modification chemistry. Any success is
   "the *sequence* NN signal survives modification," any failure is expected. State this as the hypothesis.
2. **Tm vs ΔG mismatch.** Published truth is often Tm (°C); proxy outputs ΔG (kcal/mol). Converting needs ΔH
   and strand concentration; converting *down* (Tm→ΔG) is lossy. **Compare ΔΔG↔ΔTm by rank only**, do not
   force unit conversion. Keep arms unit-consistent.
3. **Salt.** Sugimoto = 1 M NaCl; Banerjee = 100 mM; ViennaRNA default salt model differs again. Vienna's
   salt correction ≠ experimental salt-correction formula (melting-forum note, snippet). Fix/record salt per
   source; do not cross-compare Tm across salts.
4. **Strand concentration / Tm definition.** Tm is concentration-dependent; sources may differ. Only meaningful
   within a source's own series. Hence per-set ρ, never global.
5. **Modification position vs mismatch position confounding** (You 2006): LNA residues *around* the mismatch
   drive discrimination — a pure NN proxy has no term for this, so expect systematic miss at edges.
6. **Preprint status** (Xiang 2022) — flag non-peer-reviewed; sensitivity-check by dropping it.
7. **Extraction error** — PDF-table extraction (Freier, Kierzek, You) introduces transcription risk; prefer
   machine-readable supplements (Banerjee, maybe Xiang) and hand-verify a sample.

## 5. Novelty vs existing literature

- NN proxies are **already** the accepted baseline for *unmodified* duplexes (Sugimoto, Kierzek, Banerjee all
  build NN models). Using Vienna as an unmodified NN proxy is not itself novel.
- Modified-ASO Tm prediction is an **active open problem** solved with ML/MD (Kuroda 2024 AmNA; Qiagen LNA
  calculator). Nobody in these hits claims an *unmodified RNA:RNA* NN proxy is adequate for modified ASO
  mismatch discrimination.
- **The novel, defensible contribution** is therefore a *negative/boundary* result: quantifying **how far** a
  cheap unmodified NN proxy transfers to modified ASO trends, and **where it breaks** (chemistry, mismatch
  edge, salt). That is a real, honest gap — and it directly tests whether the model_v2 pipeline's reliance on
  such proxies is sound. Framing it as "we validate the proxy's transfer limits," not "we predict modified Tm,"
  is what keeps it honest and non-overclaimed.

## 6. ISEF fit and risk

**Fit:** Strong. Entirely computational, reproducible, small footprint, uses only published open data,
produces a clean quantitative figure (predicted vs measured ΔΔG, per arm) with a pre-registered stop/go — good
scientific-method optics for judges. Ties to the existing validation harness in this directory.

**Risks:**
- *Data-access risk (main):* several key tables are PDF-only (Freier, Kierzek, You); extraction is manual and
  error-prone. Machine-readable truth likely only from Banerjee 2020 + possibly Xiang 2022.
- *Overclaim risk:* must not present this as "predicting modified ASO Tm." Present as proxy-transfer test.
- *Chemistry-coverage risk:* no clean *2'-MOE position-resolved mismatch* dataset was found openly — the MOE
  arm may collapse to the Freier trend only. LNA (You) and RNA/DNA (Xiang) carry the mismatch arm.
- *Negative-result risk:* ρ may be low. Acceptable and pre-declared; design treats it as a valid outcome.

## 7. Verdict

**Feasible — with a reduced, honestly-scoped target, using current open data.**

- **Clearly feasible now (open, likely machine-readable):** RNA/DNA-hybrid **length arm** via Banerjee 2020
  (PMC7708073, open) and **mismatch arm** via Xiang 2022 bioRxiv + You 2006 (open PDFs). Vienna `-P DNA` is the
  natural predictor. This supports a full Spearman-ρ benchmark with pre-registered stop/go.
- **Feasible but weaker:** the **2'-MOE and 2'-OMe arms** — only coarse/Watson-Crick-only open data (Freier
  1997, Kierzek PMC1540717), both PDF tables. No open 2'-MOE position-resolved mismatch set was found.
- **Not feasible:** a parameter-*matched* comparison (Vienna has no verified 2'-MOE params). Must be framed as
  a proxy-adequacy test, not parameter validation.

**Papers/tables the user must supply if web fetch stays limited (I did not open full texts/supplements):**
1. Banerjee 2020 NAR gkaa572 **supplementary tables** (38 hybrids, ΔG/Tm, 100 mM) + the 2021 correction. ★
2. Xiang 2022 bioRxiv 2022.11.25.517909 **Supplementary Table S1** (99 duplexes + NN params). ★
3. You 2006 NAR e60 (gkl175) **main tables / supplement** (per-position LNA mismatch Tm). ★
4. Kierzek PMC1540717 **2'-OMe/RNA NN parameter table** (for the 2'-OMe arm).
5. Freier & Altmann 1997 NAR 25(22):4429 **stability tables** (only verified open 2'-MOE trend source).
6. (optional) Sugimoto 1995 Biochemistry NN table — or extract from MELTING software — for the 1 M NaCl ref.

**Bottom line:** Build the benchmark on the RNA/DNA-hybrid + LNA mismatch open data first (arms A and B are
fully doable with Banerjee/Xiang/You). Treat MOE/OMe as a secondary arm contingent on the user supplying
Freier and Kierzek tables. Pre-register ρ thresholds before computing. A negative result is a legitimate,
ISEF-worthy finding.

---
*All citations reflect search-snippet level only; no full text or supplementary file was opened. Dataset
sizes, open-access status, and machine-readability of supplements are **UNVERIFIED** pending direct file
inspection. Verify every table before use.*
