> **CURRENT STATE — 2026-11-22.** Written before the validation package. M7 is **DONE—DESCRIPTIVE**; the F10 ratio is a normalization artifact (absolute ratio **0.80–0.96**, see `M1_M5_ADVERSARIAL_VALIDATION.md`); Option A's premise is **SUPERSEDED**. See `SCIENTIFIC_GO_NO_GO.md`.

# Next-direction options after ISEF items 1–7

Date: 2026-11-22. Author role: research strategist / prior-art skeptic.
Scope: repository artifacts and a small bounded re-computation only. No genome-scale
scan, no sealed `feng` data, no excluded exon-7 workbook, no 3′UP8 placement, no new
experimental inference. Literature statements not traceable to a repo file are marked
**UNVERIFIED** (web check only; full texts/supplements not audited here).

## 0. What is actually verified (the usable base)

From `ISEF7_RUN_SUMMARY.md`, `POST_H2_RESEARCH_DECISION.md`, `ISEF_1_TO_7_CLAIM_AUDIT.md`,
`PRIOR_ART.md`, `isef7/validation/OFFTARGET_TRADEOFF_AUDIT.md`, and
`isef7/MASTER_COMPARISON_TABLE.md`:

- **Sequences/registers verified.** F18 `UCACUUUCAUAAUGCUGG`, F14 `UUUCAUAAUGCUGG`,
  F10 `AUAAUGCUGG`, nested ISS-N1 intron-7 registers (`m1m5/sequence_verification.tsv`).
- **Complete Hamming-ball energy tables exist** at ≤3 substitutions: 23,464 / 10,690 /
  3,676 variants (F18/F14/F10), IntaRNA 3.4.1, plus the full 1/3/10/30/100× threshold
  sweep with genome-match counts (`OFFTARGET_TRADEOFF_AUDIT.md`, `tradeoff_summary.tsv`,
  `mismatch_energy_summary.tsv`).
- **Mismatch/ddG proxy artifacts exist** per-variant: `m1m5/mismatch_variants.tsv`,
  `designed_mutant_ensemble_proxy.tsv`, `position_summary.tsv`, `sensitivity_grid.tsv`,
  `model_summary.tsv`, produced by `m1m5/run_m1m5.py`, which calls `RNAduplex` with
  **default (Turner-2004) parameters and no `-P` flag** (`run_m1m5.py:22`,
  `run_m1m5.py:225–278`) and stores both a re-optimized ddG and a fixed-register ddG,
  each normalized by that ASO's perfect-match dG.
- **Analytic combinatorial baseline already computed**: expected placements
  `L·Σ_{j≤m} C(k,j)3^j / 4^k` with L=3.1e9 (`OFFTARGET_TRADEOFF_AUDIT.md` "Length-only
  expectation"), giving F14/F18≈117× and F10/F18≈10,267× from length alone.

**Historical snapshot (SUPERSEDED):** Hard boundaries that kill most "biology" directions: everything requiring a tested-site
**denominator** (Holgersen full universe, Scharner), **MOE/phosphorothioate calibration**,
**authenticated chemistry/placement**, **GTEx**, or the **excluded workbook** is BLOCKED
(`CLAIM_AUDIT.md` matrix; `M7_BLOCKED.md`). The project's one defensible original asset,
per `CLAIM_AUDIT.md` line 39, is *"the reproducible audit of where computational proxies
agree, conflict, and become unidentifiable."* Strong next steps live in that methods lane,
not in a biological claim.

The central **quantitative** result the project leans on is the fixed-register F10/F18
single-edit ddG disproportion ≈ **2.05 (internal) / 2.10 (all-edit)**, already flagged as
**normalization-sensitive and not robust under RNAduplex re-optimization** (CI crosses 1:
[0.9536, 2.2635]) (`MASTER_COMPARISON_TABLE.md` line 18; `ISEF7_RUN_SUMMARY.md` M5).

---

## Option A — Parameter-set robustness of the F10/F18 mismatch-discrimination ratio [SUPERSEDED]

**Question.** Is the F10/F18 single-edit ddG disproportion (≈2.0×) a property of the
sequences, or an artifact of the single Turner-2004 nearest-neighbor parameter set? Does
the fixed-register result hold across the other RNA parameter sets shipped with ViennaRNA
(Turner 1999, Andronescu 2007, 2018)?

**Hypothesis + falsifier.** H_A: the disproportion is a stable ordinal property — the
fixed-register F10/F18 cluster-mean ddG ratio stays > 1 with a cluster 95% CI excluding 1
under *every* tested parameter set. **Falsified** if, under any shipped parameter set, the
cluster CI includes 1 or the ordering inverts (F10 ≤ F18). (Pre-declared primary estimand =
internal-edit fixed-register ratio, matching `m1m5`.)

**Data needed / in repo?** Fully in repo. Inputs: the three sequences and the existing
designed-variant list `m1m5/mismatch_variants.tsv` (75/133/207 variants). Re-score only;
no new variants, no genome, no thresholds. Re-run the existing
`run_m1m5.py:eval_fixed_register` path with `RNAduplex -P <paramfile>`.

**Compute cost.** Trivial. ≤ (207+133+75) duplexes × 3–4 parameter sets × 2 evaluators
≈ a few thousand short-duplex RNAduplex calls, seconds of CPU. No Slurm, no genome. Within
HPC guest limits.

**Novelty after prior art.** ViennaRNA ships Turner-2004 (default), Turner-1999,
Andronescu-2007, and a 2018 set, all selectable via `-P` (**UNVERIFIED** that this exact
installed build exposes all four — step 0 verifies). General NN-parameter sensitivity is
known; a BMC Bioinformatics 2010 benchmark compared UNAFold/Vienna/NN on 695 DNA duplexes
(**UNVERIFIED**, web only). But a *parameter-set robustness audit of this project's own
headline ratio* is original because the claim and its register-fixed estimator are the
project's own; no prior work has tested it. The repo flagged non-robustness only under
alignment re-optimization, **not** under a parameter-set swap — a genuinely different axis.

**ISEF-fit.** High for an honest computational-methods project. It converts an anecdotal
caveat into a quantified, pre-registered robustness result and is decisive either way:
robust → the fragility is confined to alignment choice (sharpens the claim); fragile →
the disproportion is doubly non-robust (clean honest retraction). Not an overclaim.

**Risk.** Low. Main risk: the answer partly rhymes with the known re-optimization
fragility, so the "robust" branch is the more novel outcome. Secondary: a build shipping
only Turner-2004 would shrink it to a 1-vs-1 (Andronescu) comparison — still a result.

**Smallest decisive test.** Re-score the F10 and F18 designed-variant sets under
Turner-1999 and Andronescu-2007 in fixed register; recompute the cluster-mean ratio and CI.
If both agree with Turner-2004 (CI > 1), robust; if either crosses 1, model-dependent.

---

## Option B — Does the unmodified RNA:RNA proxy even track published modified-ASO duplex stability?

**Question.** The whole M1/M5 stack uses ViennaRNA RNA:RNA energies as a proxy for 2′-MOE
ASOs it cannot parameterize. Does that proxy reproduce the *trend* (ordinal ranking) of
published duplex-stability (Tm or ΔG) measurements for modified ASO:RNA or DNA:RNA duplexes,
after controlling for GC/length?

**Hypothesis + falsifier.** H_B: the proxy is ordinally faithful — Spearman ρ between
proxy ΔG and published Tm is ≥ a pre-set bar (e.g., 0.6) within a sequence series.
**Falsified** if ρ ≤ 0.3 or is not significant, or if the correlation vanishes once GC
content is partialled out (i.e., the proxy only re-reads base composition).

**Data needed / in repo?** **Not in repo.** Requires a published, sequence-matched duplex
Tm/ΔG dataset. Candidates (**UNVERIFIED**, web only, full texts not audited): Freier &
Altmann 1997 NAR 25(22):4429 (the standard modification/Tm compilation, but mostly per-
modification ΔTm on DNA:RNA, not a clean sequence-matched series); a 2024 bioRxiv NN model
for 2′-MOE+PS that checks against experimental Tm. Extraction is manual and the comparison
is intrinsically confounded: MOE raises Tm ~0.5–1.5 °C/mod and single-mismatch ΔTm is only
~0.5–3 °C (**UNVERIFIED**), so ViennaRNA — which has *no* MOE term — is mis-specified a
priori; only the ordinal/within-series question is answerable.

**Compute cost.** Low compute, **high human/data-assembly cost**. Scoring 15–40 literature
duplexes in ViennaRNA is seconds; building a trustworthy, transcription-checked table is the
real work.

**Novelty after prior art.** Highest ceiling of the three. No direct benchmark of an NN
RNA:RNA proxy for modified-ASO mismatch discrimination was found (**UNVERIFIED**). A clean
negative would bound the entire project's proxy premise; a clean positive would retroactively
justify it. Both are real, general findings.

**ISEF-fit.** High in principle (methods validation of a tool everyone uses), but delivery
risk is real: a thin or confounded dataset yields an uninterpretable ρ.

**Risk.** **High**, and entirely on data availability/quality. If no sequence-matched series
with ≥ ~15 independent points and trustworthy values can be assembled from accessible text,
the project collapses to a confounded GC proxy. Must be gated by a data-adequacy check
*before* any scoring.

**Smallest decisive test.** Assemble one published within-series Tm set (one chemistry, one
target, ≥15 variants); compute proxy ΔG; report Spearman ρ and the GC-partialled ρ. Decide
on those two numbers.

---

## Option C — Combinatorial length/mismatch-tolerance model vs J3/J6 site-level data

**Question.** Does the simple iid combinatorial expectation
(`L·Σ C(k,j)3^j/4^k`) predict the *site-level* match distribution per length, and where does
the real genome deviate? J3/J6 retains site/gene (and some transcript) identifiers that the
Item-3 aggregate discarded (`OFFTARGET_TRADEOFF_AUDIT.md` "What is counted").

**Hypothesis + falsifier.** H_C: observed/expected site counts share a constant multiplier
across F18/F14/F10 (pure combinatorics). **Falsified** if the observed/expected ratio differs
systematically by length — implicating composition/repeat structure beyond length.

**Data needed / in repo?** In repo (J3/J6 site tables + the analytic baseline already in the
audit). No genome re-scan needed if J3/J6 site tables are reused as-is.

**Compute cost.** Low (tabulation + a ratio comparison), if J3/J6 tables are already
materialized. No new alignment.

**Novelty after prior art.** Low-to-moderate. `OFFTARGET_TRADEOFF_AUDIT.md` already did the
aggregate reconciliation and declared **novelty NEGATIVE for discovery**. The only new slice
is the site-level deviation structure, which is incremental and risks re-deriving the known
"length dominates" conclusion.

**ISEF-fit.** Moderate. Safe and fully in-repo, but the audit already tells the headline, so
it reads as a refinement, not a new finding.

**Risk.** Low technical risk, **high "so what" risk** — likely confirms existing conclusions.

**Smallest decisive test.** For one shared cutoff, compute observed/expected per length from
J3/J6 site counts; if the three ratios agree within noise, it adds nothing.

---

## Ranking (with reasons)

**1 — Option A (recommended).** Only one that is simultaneously (i) in-repo and
compute-trivial, (ii) decisive either way, (iii) pre-registrable with a crisp numeric
falsifier, and (iv) aimed at the project's *own* central quantitative claim. It directly
answers the question an ISEF judge will ask — "is your one number real, or a parameter
artifact?" — and the repo's existing honesty flag makes this the natural, defensible next
step rather than a stretch.

**2 — Option B.** Highest novelty ceiling and most general, but gated by external
data-assembly risk and an a-priori model mis-specification that limits it to an ordinal
claim. Worth doing *only* after a data-adequacy gate passes; otherwise it burns time for a
confounded ρ. Keep as the "if A is clean and time remains" stretch.

**3 — Option C.** Technically safe but the audit already reports the answer; low marginal
novelty. Use only as a small supporting panel, not a headline.

### Bluntly rejected (do not pursue)

- **More H2 exon-context / accessibility feature engineering** on Holgersen S4. Explicitly
  STOP'd (`POST_H2_RESEARCH_DECISION.md` Part I & rank-5): two negative looks already
  (dAUROC +0.0007; dSpearman +0.076 CI crossing 0), responder-only data → no FPR/specificity,
  high forking-path risk. Dead.
- **Any "F10 is the precision candidate" biological claim.** Disfavored by match-abundance
  proxies and blocked without a tested denominator + MOE chemistry (`CLAIM_AUDIT.md` line 19).
- **GTEx/toxicity, lane-map regression, 3′UP8, POLR2H "validation."** All BLOCKED on
  authorization/data; not reopenable here.
- **A new general ASO-ranking tool.** Prior art (`PRIOR_ART.md` §3): not original.

---

## Recommendation: Option A — concrete plan with PRE-REGISTERED stop/go

*(Criteria below are frozen BEFORE any computation. Writing them after seeing results voids
the result.)*

**Pre-registration (frozen now).**
- **Primary estimand:** cluster-mean fixed-register F10/F18 **internal-edit** single-substitution
  ddG ratio, normalized by each ASO's perfect-match dG, computed exactly as the existing
  `m1m5` pipeline (reuse `eval_fixed_register`; do not change register, normalization, or the
  clustering used for the published CI).
- **Parameter sets tested:** every RNA parameter file the installed ViennaRNA exposes via
  `-P`, from {Turner-2004 (baseline, reproduce first), Turner-1999, Andronescu-2007, 2018}.
  Exact file list is fixed at step 0 and not changed afterward.
- **Secondary (reported, not decisive):** the all-edit ratio and the RNAduplex-reoptimized
  ratio, for completeness.
- **No** new variants, thresholds, genome alignment, or outcome fitting enter this test.

**GO / robust verdict:** for **every** tested parameter set, the internal-edit cluster-mean
ratio is > 1 **and** its cluster 95% CI excludes 1. → Report: "the F10/F18 fixed-register
disproportion is robust to NN parameter choice; its known fragility is specific to alignment
re-optimization."

**STOP / model-dependent verdict:** if under **any** tested parameter set the CI includes 1
**or** the ordering inverts. → Report: "the disproportion is parameter-dependent"; do not
present ≈2.0× as a stable figure; fold into the honest-boundary language already in
`MASTER_COMPARISON_TABLE.md`.

**Abort (integrity) conditions, also frozen:** (a) step-0 baseline re-score does not
reproduce the published Turner-2004 ratio within rounding → tooling broken, fix before
proceeding, do not reinterpret; (b) the installed build exposes only Turner-2004 → downgrade
to a 1-vs-1 Turner-2004-vs-Andronescu comparison and say so; (c) input hashes of
`mismatch_variants.tsv` do not match `SHA256SUMS` → stop.

**Steps.**
0. Verify `RNAduplex --help` / shipped `.par` files; freeze the parameter-file list; confirm
   input hash. Reproduce the published Turner-2004 ratio (sanity gate).
1. For each frozen parameter set, re-run only the fixed-register evaluator over the existing
   designed-variant list with `-P <file>` (write results to a NEW file under
   `isef7/validation/`; do not overwrite `m1m5` artifacts).
2. Recompute the cluster-mean ratio + CI per parameter set using the existing method.
3. Apply the frozen GO/STOP rule; write the verdict and a per-parameter-set table.

**Expected effort:** well under the session budget; pure CPU-light re-scoring.

**Honest ceiling:** this strengthens or retracts an existing number. It is a robustness/
methods finding, not a biological discovery — consistent with the project's defensible scope.
It does not establish efficacy, specificity, FPR, safety, or F10 superiority.
