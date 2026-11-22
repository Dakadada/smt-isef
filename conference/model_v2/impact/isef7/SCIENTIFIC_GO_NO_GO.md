# Scientific go / no-go: the F18/F14/F10 computational tradeoff

Date: 2026-11-22. Scope: desk assessment of existing ISEF7 artifacts only. No new
computation, no genome scan, no sealed `feng` data, no excluded exon-7 workbook, no
3′UP8 placement. Literature claims not traceable to a repo file are marked **UNVERIFIED**.

## Bottom line (5 lines)

1. **Reproducible: YES.** Two independent model families + two evaluator paths agree to <1e-6 on the fixed-register ddG numbers and the ~2.1× normalized ratio.
2. **Survives model/normalization choices: NO — the headline 2.0–2.1× ratio is a denominator artifact.** The *raw* F10/F18 mismatch penalty is *smaller* for F10 (~0.80–0.96×); the direction only flips after dividing by each ASO's perfect-match dG (factor 27.9/12.8 = 2.18, which alone exceeds the ratio).
3. **Nontrivial beyond length: NO.** Off-target audit returns **novelty NEGATIVE**; the 2/421/12,532 gene ordering is dominated by combinatorics (length-only expectation F10/F18 ≈ 10,267×), and thermodynamic filtering does not overturn it at any recorded cutoff.
4. **Supports an original ISEF *biological* question with current data: NO.** M7 is now **DONE—DESCRIPTIVE** (GTEx v10 joined to J3 site genes), but expression != exposure != toxicity and supplies no safety claim; the remaining biological lanes still lack a tested-site denominator, MOE/PS calibration, authenticated chemistry, or authorized outcomes.
5. **There is no discovery here.** The one defensible asset is a reproducible, negative-aware *methods* audit. The only forward direction with real novelty ceiling is a proxy-validation study — and it needs external data the repo does not contain.

---

## A. Is the computational tradeoff reproducible?

**YES, at high fidelity.** The fixed-register energies and the normalized ratio reproduce
across independent model families and evaluator code paths:

- Independent Claude check vs the original Codex pipeline: 126/126 single-mismatch rows,
  **max abs ddG diff 0.000001 kcal/mol**, 0 class disagreements; perfect-match dG identical
  to results.json (`validation/CLAUDE_INDEPENDENT_CHECK.md:20-28,12-14`).
- Normalized ratio reproduced: all-edit 2.09994284 vs results.json 2.09994304; internal
  2.05441810 vs 2.05441828 (`validation/CLAUDE_INDEPENDENT_CHECK.md:45-46`).
- Off-target sweep counts are hash-pinned (source SHA-256 in
  `validation/OFFTARGET_TRADEOFF_AUDIT.md:59`); input hashes bind code/outputs
  (`validation/README.md:10-18`, `REVIEW_CLOSURE_LEDGER.md:34`).

**Caveat on reproducibility:** the ISEF7 *execution logs* (`ISEF7_*.out`) are local,
untracked, and **not pushed/publicly reproducible** at HEAD (`REVIEW_CLOSURE_LEDGER.md:32`).
The numerical artifacts are tracked; the review narrative can be checked locally only. The
numbers reproduce; the audit trail is not externally verifiable yet.

## B. Does it survive reasonable model / normalization choices?

**NO. The headline ratio is a normalization (denominator) artifact, not a mismatch-discrimination mechanism.**

- **Normalized ratio** (the project's headline): fixed-register internal 2.0544, all-edit
  2.0999 (`ISEF7_RUN_SUMMARY.md:13`; `POST_H2_RESEARCH_DECISION.md:48`).
- **Absolute / raw ratio is the opposite direction (<1):** re-optimized mean abs ddG ratio
  **0.803**, fixed-register mean **0.868** (`M1_M5_ADVERSARIAL_VALIDATION.md:17-18`);
  median-based raw ratio **0.9634** (all-edit) / **0.9425** (internal)
  (`validation/CLAUDE_INDEPENDENT_CHECK.md:45-46`). F10 mismatches carry a *smaller* absolute
  penalty, not a larger one.
- **The normalization factor exceeds the ratio.** Dividing by each ASO's own perfect-match dG
  multiplies the raw ratio by **27.9/12.8 = 2.180** (`M1_M5_ADVERSARIAL_VALIDATION.md:28`;
  `validation/CLAUDE_INDEPENDENT_CHECK.md:45`). Log-share of the ratio from normalization is
  **105.0%** (all-edit) / **108.2%** (internal) — i.e. the denominator supplies *more* than
  the whole effect and the raw numerator pushes the other way
  (`validation/CLAUDE_INDEPENDENT_CHECK.md:67-71`).
- **Position-matching removes it.** At equal distance from the nearest end, mean F10/F18 ddG
  ratio is **0.8111** (median 0.8217) — again <1
  (`validation/CLAUDE_INDEPENDENT_CHECK.md:52-60`).
- **`RNAduplex --salt` has no effect in this build.** Every 50/150/300/1021 mM result is
  identical within temperature; only temperature moves the number
  (`SALT_PARAMETER_AUDIT.md:14-24`). The prior `Na+: SUPPORTED` provenance line is
  "numerically misleading for RNAduplex and is superseded" (`SALT_PARAMETER_AUDIT.md:59-61`).
  So there is no validated ionic/physiological axis to appeal to.
- **Only the normalized direction is model-stable; the absolute direction is not a discovery.**
  Across Turner 1999/2004, 32/37/42 °C, dangles 0–3, G:U paired/unpaired, all 48/48 normalized
  point estimates exceed the old 1.25 threshold (1.870–2.075) — **but the raw-mean ddG ratio is
  0.866–0.938 in every one of those settings** (`M1_M5_ADVERSARIAL_VALIDATION.md:84-88`). The
  model robustness confirms the *artifact*, not a signal.
- **Re-optimized ratio is not robust:** CI **[0.9536, 2.2635] includes 1**
  (`ISEF7_RUN_SUMMARY.md:13`; `REVIEW_CLOSURE_LEDGER.md:14`).

Plain-words verdict from the validation itself: "The headline F10/F18 disproportion is
therefore primarily a normalization/length effect … It should not be presented as an
independent mismatch-sensitivity mechanism" (`M1_M5_ADVERSARIAL_VALIDATION.md:95-98`).

## C. Nontrivial beyond known length effects?

**NO — novelty is NEGATIVE.** The off-target audit's explicit verdict: "**NOVELTY: NEGATIVE
for a biological or methodological discovery.** Sequence length predicts the dominant
direction, and relative unmodified-RNA duplex filtering does not overturn it"
(`validation/OFFTARGET_TRADEOFF_AUDIT.md:55-57`).

The exact-match abundance numbers and what is (and is not) combinatorics:

- **10× energy-filtered counts (viable / exact-align / any-strand gene / transcript-compatible
  gene):** F18 29/3/3/**2**, F14 64/910/773/**421**, F10 22/51,663/18,627/**12,532**
  (`validation/OFFTARGET_TRADEOFF_AUDIT.md:29,34,39`). The 2/421/12,532 figure is the
  transcript-compatible-gene column at 10×.
- **This is NOT a favorable-cutoff artifact** — the length ordering holds at every threshold,
  including 1× (2/19/2,785) (`validation/OFFTARGET_TRADEOFF_AUDIT.md:43`).
- **But most of it is just combinatorics.** Length-only iid expectation gives F10/F18 ≈
  **10,267×** from length alone (`validation/OFFTARGET_TRADEOFF_AUDIT.md:51`). Even F10's
  *exact* target already has 7,778 genomic alignments and 2,785 compatible genes
  (`:53`). Thermodynamics "adds a transparent ranking/filter … and shows that modeled mismatch
  discrimination does not reverse the combinatorial burden at any recorded cutoff" (`:53`).
- **Caveats baked into the numbers:** "transcript-compatible" = a genomic hit on the annotated
  gene strand, *not* that an expressed transcript/isoform contains the site; intronic sites
  count; one site can hit multiple overlapping genes; Item-3 kept no site list, so
  site→transcript membership is unreconstructable (`validation/OFFTARGET_TRADEOFF_AUDIT.md:7,46-47`).
  These are gene-span overlap counts, not off-target activity.

The only genuine contribution is "a reproducible, cutoff-complete reconciliation of
length-driven match abundance with a standard thermodynamic proxy" — explicitly *not* a
demonstration that length or mismatches are new (`validation/OFFTARGET_TRADEOFF_AUDIT.md:57`).

## D. Can it support an original ISEF research question with available data?

**Not a biological one.** M7 is **DONE—DESCRIPTIVE**: GTEx v10 was joined to J3 site genes.
At 1×, F18/F14/F10 have 2/16/2,279 matched genes and 2/9/1,323 with CNS >=1 TPM;
at 10×, 2/352/9,805 matched and 2/217/5,978 CNS >=1 TPM (`m7/M7_RESULTS.md`).
The 9,805 GTEx matches versus 12,532 transcript-compatible genes reflect unmatched IDs:
"Source versioned IDs are retained; only separate base IDs are joined. Unmatched IDs retain null expression."
This does not supply exposure, site activity, toxicity, or safety. Other biology lanes still lack a
tested-site denominator, MOE/phosphorothioate calibration, authenticated chemistry/placement, or authorized outcomes.
"F10 is the precision candidate" is a hypothesis **disfavored** by the present proxies
(`POST_H2_RESEARCH_DECISION.md:40`).

**A defensible original *methods* question is available in-repo** — the project's one stated
asset is "the reproducible audit of where computational proxies agree, conflict, and become
unidentifiable" (`validation/NEXT_DIRECTION_OPTIONS.md:36-37`). That is honest and
ISEF-presentable **as a negative/methods result**, but it is not a discovery.

## E. Strongest remaining testable direction + the missing evidence

### Critique of the strategist's Option A (parameter-set robustness)

The strategist ranks **Option A** first: re-score the existing variant list under
Turner-1999 / Andronescu-2007 (/2018) and test whether the normalized F10/F18 ratio stays
>1 with CI excluding 1 (`validation/NEXT_DIRECTION_OPTIONS.md:46-88,199-241`).

**Assessment: Option A as written is low marginal value and should not be the headline.**
Reason: Section B already shows the ~2.1× ratio is **an algebraic denominator artifact** —
≥105% of it comes from the 27.9/12.8 perfect-match-dG normalization, and the raw penalty runs
the *other* way (`validation/CLAUDE_INDEPENDENT_CHECK.md:67-71`). A parameter swap recomputes
numerator *and* denominator together, but the structural fact driving the ratio — a shorter,
weaker F10 duplex has a proportionally smaller denominator — is built into the normalization
by construction. So the "robust" branch of Option A would mostly **re-confirm that a known
artifact is stable**, which is not news; the "fragile" branch is a cleaner retraction but
still only retracts an artifact. The strategist's own honest ceiling concedes this is
"robustness/methods, not a biological discovery" (`validation/NEXT_DIRECTION_OPTIONS.md:243-245`).
Its novelty argument — "the repo flagged non-robustness only under re-optimization, not under
parameter swap, a genuinely different axis" (`:74-75`) — is technically true but answers a
question whose scientific interest collapsed once the ratio was identified as a denominator
effect. **Keep Option A only as a one-paragraph supporting robustness check, not a headline.**

The strategist's **reframed version is the right instinct**: pivot A from "defend our one
number" to a **methods-validation of the RNA:RNA proxy against published modified-ASO Tm/ΔG
data** — i.e. the strategist's **Option B** (`validation/NEXT_DIRECTION_OPTIONS.md:92-133`).
This is the only direction that (i) can produce a *general* finding rather than defend an
artifact, and (ii) tests the premise the entire M1/M5 stack rests on (unmodified ViennaRNA as
a proxy for 2′-MOE chemistry it cannot parameterize). Option C (combinatorics vs J3/J6
site-level) is safe but "the audit already reports the answer" — high "so what" risk
(`validation/NEXT_DIRECTION_OPTIONS.md:153-161`).

### ONE recommendation

**Pursue the reframed methods-validation (Option B) — the ordinal faithfulness of the
unmodified RNA:RNA proxy against a published, sequence-matched modified-ASO Tm/ΔG series — but
only behind a hard data-adequacy gate. If that gate fails, STOP and ship the existing
negative/methods audit as-is. Do NOT headline Option A.**

### Pre-registered stop/go (frozen BEFORE any computation; writing these after seeing results voids them)

- **Primary estimand.** Spearman ρ between proxy ΔG (ViennaRNA, same fixed-register/default
  path as `m1m5`) and published duplex Tm (or ΔG), computed *within a single chemistry and
  single target series*.
- **Confounder control.** Also report ρ after partialling out GC content and length.
- **DATA-ADEQUACY GATE (checked first; no scoring until it passes).** At least **one** published
  within-series set with **one chemistry, one target, ≥15 independent variants**, trustworthy
  transcribed values, and sequence-matched entries. If no such set can be assembled from
  accessible text → **STOP**; the proxy premise is untestable with available data and the
  project reports the negative audit only.
- **GO (proxy validated, ordinal).** GC/length-partialled Spearman ρ ≥ **0.6** and significant.
  → Report: the unmodified RNA:RNA proxy is ordinally faithful within series; the M1/M5 proxy
  premise is retroactively supported (ordinal only; still no MOE calibration).
- **STOP / NEGATIVE.** Partialled ρ ≤ **0.3**, or not significant, or ρ vanishes once GC is
  removed (proxy only re-reads base composition). → Report: the proxy does not track modified-ASO
  duplex behavior; this bounds the whole project's proxy premise. A clean negative is a valid,
  publishable methods result.
- **ABORT (integrity).** (a) Candidate dataset mixes chemistries/targets or has <15 trustworthy
  points → fails the gate, STOP. (b) Any need to infer biological response, FPR, safety, or
  efficacy → out of scope, STOP. (c) The comparison is a-priori mis-specified beyond ordinal
  rescue (ViennaRNA has no MOE term; MOE raises Tm ~0.5–1.5 °C/mod, single-mismatch ΔTm only
  ~0.5–3 °C — **UNVERIFIED**, `validation/NEXT_DIRECTION_OPTIONS.md:109-111`): report ordinal
  claim only, never an absolute-ΔG claim.

### What it needs from the user

1. **The missing evidence that gates everything:** a pointer to (or permission to extract) a
   **published, sequence-matched modified-ASO (or DNA:RNA) Tm/ΔG dataset, one chemistry / one
   target / ≥15 variants** with trustworthy values. Candidates named but **UNVERIFIED** (full
   texts/supplements not audited): Freier & Altmann 1997 NAR 25(22):4429; a 2024 bioRxiv NN
   model for 2′-MOE+PS (`validation/NEXT_DIRECTION_OPTIONS.md:106-108`). Without this, the
   recommendation is: **STOP computing; publish the negative audit.**
2. **A framing decision:** confirm the project is presented as an **honest computational-methods
   / negative-result** study, not an F10-superiority or off-target-safety claim. Everything above
   supports the former and contradicts the latter.
3. **Nothing from the blocked lanes is reopenable here** — do not supply the excluded workbook,
   3′UP8 placement, or sealed data expecting a biological result; those remain BLOCKED on
   authorization and are out of scope for this direction.

---

**One-line honest headline (consistent with `ISEF7_RUN_SUMMARY.md:33`):** the work exposes a
model-dependent, normalization-driven tradeoff — reproducible, but not F10 superiority, not a
length-independent signal, and not a biological discovery.
