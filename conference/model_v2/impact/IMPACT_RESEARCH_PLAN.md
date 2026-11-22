# Impact research plan

Date: 2026-11-20. Branch `model-v2-explore`, HEAD `fe792b4`. Status: PLAN. Nothing below is an
achieved result. Companion files in this directory: `BASELINE_INVENTORY.md`,
`evidence_inventory.json`, `PRIOR_ART.md`, `LAB_FILES_REMEDIATION.md`.

## 0. Headline finding that shapes everything

The public outcome data already in the repo cannot support a cross-study predictive benchmark.
- `artifacts/judge-demo/stageA-complete-20260831/evidence.json` holds **19 observations**, all one
  targeted SMN2 event (on-target), across 7 interventions and 3 study families (GSE167762: 3;
  PRJNA1052769 dCas13d: 4; GSE307431: 12). All 19 are `quantification_tier: targeted` and
  `magnitude_eligible: false`. That is a descriptive on-target direction check, not an ASO-level
  effect table.
- Off-target outcomes in hand are positives-only (GSE307431 validated off-target memo) or responder-only
  (Holgersen S4). Neither supplies a verified negative class.
- Singh gels are n=1, with unresolved lane and band identities, and are already seen.

So the first question is whether the hypothesis is identifiable at all, before any model is run.

## 1. Ranked hypotheses (two testable, one exploratory descriptive question)

The brief asked for three hypotheses. After adversarial review (`PLAN_REVIEW_1`, findings in
section 10) only two have an inferential design. The third is kept as a descriptive question.

Ranking criteria: impact if true, feasibility with data in hand, independence of evidence.

**H1. Context-aided retrieval within a tested candidate universe (impact high, feasibility low-medium).**
Among sequence-matched candidate sites that were experimentally tested, RNA-context features
(accessibility, splice-site geometry, Pangolin sequence-ablation sensitivity) retrieve the
observed splicing events better than complementarity-only and interaction-energy baselines at a
matched follow-up budget, under leave-ASO-family-out and leave-study-out.
- Prior-art position: Holgersen (3) already combined complementarity with splice-model features and
  improved sensitivity from 4% to 26% at fixed FDR 90% on its own denominator (owner-supplied
  summary; full text and supplements not audited). H1 is therefore an externally grouped
  retrospective reanalysis of exposed data, not a first and not independent validation. The words
  "independent" or "prospective validation" are reserved for newly collected outcomes hidden until a
  committed prediction freeze.
- Independence: needs many ASO families with a full tested denominator. Not established.

**H2. Evidence-status descriptors predict where predictions fail (impact medium-high, feasibility medium).**
Prespecified categories (missing or failed features, unstable ranking across the J9 M0-M5
orderings, outside assay coverage, out-of-distribution) are enriched among large
prediction errors on evaluable data.
- Prior-art position: no supplied reference tests this, but the search was not exhaustive. Novelty is
  unverified.
- Independence: needs outcome tables with a per-event error. Responder-only data can support
  within-responder magnitude errors only, with the selection caveat stated.

**Exploratory descriptive question (not a ranked hypothesis): how do predicted binding proxy and measured SMN2 effect compare across chemistries and modalities?**
Descriptive plots only, from existing J9 and Stage-A outputs. No association, significance or
predictive language, because inspecting divergence and then associating residuals would be
outcome-conditioned and circular. Reference 1 already shows chemistry- and length-dependent effects
at ISS-N1, so nothing here is claimed as new. The Stage-A set is 19 observations in 3 families and
the Singh data are already seen.

Ranking: H1, H2. H2 is cheaper than H1 if H1's denominator cannot be obtained, so H2 gains
priority if the audit in section 7 fails the H1 gate but passes the H2 gate.

## 2. Prior-art summary

Established, not claimable: binding plus splice-model features (3), multi-feature ASO annotation (4),
exon-skipping efficacy prediction from combined features (7), chemistry and shortening effects (1),
complementarity-only screening is weak (3, 8), most observed events not hybridization-explained (2).
Different modality, not transferable: RNase H efficacy (6). Guidance, not a benchmark: (5).
Detail and caveats in `PRIOR_ART.md`.

## 3. Datasets that can test each hypothesis (honest accounting)

| Source | Outcome type | Denominator | Independent units | H1 | H2 | Descriptive |
|---|---|---|---|---|---|---|
| Holgersen 2021 S1/S4/S5 (81 SBOs) | Responder events | Responder-only; full tested universe UNKNOWN | Up to 81 ASOs if design join works | Only if tested universe recoverable | Within-responder magnitude only | No |
| Scharner 2020 supplement | 108 predicted sites tested, 17 events (one ASO) | Yes for that ASO (availability UNKNOWN) | 1 ASO | Pilot only | No | No |
| GSE307431 off-target memo | Positives only | None | UNKNOWN | No | No | No |
| HMG 2025 (ref 2), 3 ASOs | Differential events | UNKNOWN | 3 ASOs | Too few | Too few | No |
| Stage-A evidence.json | 19 on-target observations | n/a | 3 families, 1 event | No | No | Descriptive only |
| Published positional inventory | Mixed qualitative and numeric | None | About 11 spatial units (Phase-0 audit, gate was 25) | No | No | Descriptive only |
| Singh exon 3 / exon 7 / dCas13d / fusion | Gel fractions | None | n=1 per ASO, identities unresolved | No | No | Exploratory, already seen |

Hypothesis-to-data tests that are currently identifiable: none confirmed. H1 and H2 hinge on the
Holgersen tested universe and on additional public processed tables not yet inventoried.

## 4. Endpoints, baselines and leakage safeguards

**Endpoints (fixed before any outcome-feature analysis).**
- Retrieval (H1): recall of verified events at matched follow-up budgets k, and the number of
  candidates needed to recover 50% and 80% of verified events. Only where the tested denominator is
  complete. Negatives require prespecified adequate coverage, assay power and a valid nonresponse
  call. All other tested sites are unlabeled and excluded from binary and retrieval denominators.
  Unobserved events are never negatives.
- Budgets k, the "large error" threshold, the null, the equivalence margin, category contrasts and
  sensitivity definitions are frozen in the dated freeze file. Exactly one named primary contrast
  (E versus baseline B, named in the baseline definitions below); every other contrast is secondary and reported
  with multiplicity correction or simultaneous paired contrasts.
- Missing-data policy (H2): every tested row gets an outcome-independent prediction-or-abstention
  rule fixed before analysis. Coverage and abstention are evaluated separately. Error-category
  analysis uses only rows that have a prediction. Rows with missing or failed features are
  reported as an abstention class, not as predicted-error cases.
- Continuous (H2, within responders): MAE and Spearman of predicted versus measured effect magnitude,
  with the selection mechanism reported.
- Reliability (H2): rate of large-error cases within each evidence-status category versus the rest,
  with the category defined before looking at errors.
- No AUROC or AUPRC without genuine labels and denominators.

**Baseline definitions (canonical, nested; pre-specified here, and values for k, the energy model, budgets, null and equivalence margin are fixed in the dated freeze file before analysis).**
A = complementarity and mismatch only (edit distance up to a frozen k). B = A plus interaction-energy
proxy (the conventional binding-only screen). C = B plus accessibility. D = B plus splice-site
geometry and regulatory context. E = all feature classes together. F = Holgersen-style method, only
if recoverable. Primary contrast (pre-specified, pending freeze): E versus B, chosen a priori because the question is what context
adds beyond binding, and not chosen from results. Secondary contrasts: E versus C, E versus D,
E versus F, and A versus B.

No baseline is weakened. The feature sets are nested and cumulative, so each contrast isolates one
added feature class. If F's inputs are not recoverable, say so and do not substitute a weaker version.

**Leakage and independence safeguards.**
- Group by ASO family, overlapping target windows, study and assay. Biological replicates stay together.
- Leave-ASO-family-out and leave-study-out. Report cluster counts and their size distribution. A
  scalar effective sample size is reported only when its assumptions hold: for unequal clusters
  DEFF = 1 + [mbar(1 + CV^2) - 1] rho, which still assumes exchangeable clusters. With nested or
  crossed clustering (study, assay, target window, replicate) it does not hold. In that case
  estimate uncertainty at the highest-level independent cluster and report no scalar ESS.
- Millions of site rows are not millions of observations. Counts are reported per independent unit.
- No sealed feng data, `feng/terminal/`, Phase-9 results or the excluded exon-7 workbook.
- All already-exposed outcome data (Stage-A, Holgersen S4/S5, positional inventory, July gels) is
  labeled EXPLORATORY and is never reclassified as prospective.
- Thresholds, categories and metrics frozen in a dated, committed file before analysis. Any
  deviation is logged.
- If clusters are too few for interval estimation, report that limitation and give no p-values.

## 5. Minimum technical work

- **Audit (all hypotheses):** extract Holgersen S1/S4/S5 tables from the tracked PDFs or retrieve the
  public processed supplements. Count ASOs, events, tested universe, outcome type. Check join
  coverage to J-feature tables (J2-J8, J10). No modeling. Small, in-memory.
- **H1:** only if the audit passes. Build the candidate-by-ASO table, join features, add grouped
  CV, run the A-E ladder. Existing `evaluation_core.py` blocks forbidden sources and unverified negatives.
- **H2:** define status categories from existing J-module missingness and stability fields, then
  evaluate on the same table.
- **Descriptive question:** none beyond descriptive plots using existing J9 and Stage-A outputs.
- **Prerequisite for any reported claim:** fix the Phase-1 defects, namely the J7 merge race with a
  concurrency regression test, J9 full FASTA-byte hash, byte-level production table inspection and
  per-file tests in a memory-adequate slice. This is needed before reporting, not before the audit.

## 6. Success and failure criteria (PROPOSED, to be frozen before analysis)

**Gate G0, identifiability. Split per hypothesis; each is declared unidentified independently.**
- G0-H1 (needs a complete tested denominator with valid negatives): minimum independent ASO-family
  units and minimum units per study, and minimum feature-join coverage.
- G0-H2 (responder-only data suffices only for within-responder magnitude error): minimum
  independent units and join coverage for the evaluable rows.
- Numeric thresholds are NOT fixed here. The starting values (25 units, which reuses the Phase-0
  frozen gate; 3 studies; 70% join) are placeholders with no power justification. Before E0 results
  are read, derive the minimum cluster counts and join coverage from a prespecified precision or
  power analysis (target interval width on the primary contrast), then freeze them.
- Fail means that hypothesis is declared unidentified on available data. Do not relax the gate.

**H1 success (primary contrast pre-specified as E versus baseline B, pending freeze, not a "best of A-D" chosen after seeing results):** E beats baseline B at the frozen matched budget, with the grouped-bootstrap 95% interval
(clustered by ASO family) excluding zero, and the direction repeating in at least 2 leave-study-out folds.
**H1 failure:** interval includes zero, or a baseline matches E. Report it as a negative result.
**H2 success:** a prespecified category has a higher large-error rate than its complement, with the
cluster-bootstrap interval excluding the null, and robustness to the two sensitivity definitions
fixed in advance. **H2 failure:** no association, or categories are too sparse.
**Descriptive question:** no success criterion; inference is not supported.
**Abandon the supervised line** if G0-H1 and G0-H2 both fail.

## 7. Smallest decisive experiment

**E0: identifiability and independence audit.** No model, no outcome-feature correlation, and no sealed
or excluded data. Output is one table per candidate source with ASO families, events, tested-universe
completeness, outcome type, feature-join coverage and cluster structure. G0 pass/fail is assigned only after the power-derived thresholds are set (section 6), as a separate step after the counts. Cost: seconds to
minutes on small supplementary tables. This one result decides whether the project goes toward
H1/H2 or to the identifiability-audit and benchmark-specification outcome in section 9 (not a benchmark performance claim).

## 8. Risks, human decisions and expected limitations

Human decisions needed:
1. Singh lab permission for the tracked files (unknown). See `LAB_FILES_REMEDIATION.md`. Do not push
   more lab material in the meantime.
2. Supply or authorize retrieval of the Holgersen S1/S4/S5 processed tables, the Scharner supplement and
   any public processed tables for refs 1 and 2.
3. Whether to run a new prospective Singh-lab experiment with frozen predictions. This is the only
   route to real independent validation. It needs lane maps, chemistry, replicates and controls
   defined before treatment.
4. Confirm 3UP8 placement. It stays unplaced until then.

Risks: no public dataset provides a complete tested denominator at 25 or more families (the most
probable failure); Holgersen selection bias; the F18MOE paper already shaped our planning; the
exposed data cannot be prospective; Pangolin N-masking is a sequence-ablation proxy and not
physical binding; no safety, efficacy or clinical-utility claim is supportable.

Expected limitations: any result is exploratory unless new prospective data arrives; effective sample
size will be far below row counts; uncertainty may be unestimable, in which case it is reported as such.

## 9. Recommended direction (provisional)

On present evidence the strongest supportable direction is outcome category 3, but only in a limited
form: a dataset-identifiability audit and benchmark specification, built around the finding that the
public data do not (yet) support an independently evaluated predictive claim. If G0 fails, do not
call the output a benchmark or claim predictor performance or reliability. If G0 passes it can become
a benchmark with reliability analysis. It gets upgraded to category 2 (a reproducible insight on why
predictors fail) if G0 passes and H2 or H1 holds, and to category 1 only with a prospective result.
Make no final project title until E0 and, if it passes, the grouped evaluation are done.

## 10. Review log

Round 1 (Codex sol low, read-only, verdict DO-NOT-ADVANCE) raised 10 findings, all applied:
1 negatives require power and coverage (section 4); 2 prediction-or-abstention rule (section 4);
3 G0 split, thresholds derived not inherited (section 6); 4 ESS caveat (section 4);
5 contrasts and multiplicity pre-specified, primary contrast named, pending the freeze file (sections 4 and 6);
6 H3 demoted to a descriptive question (section 1); 7 "independent" replaced by "externally grouped
retrospective reanalysis" (section 1); 8 fallback output named an identifiability audit, not a
benchmark (section 9); 9 owner-supplied numbers labeled in `PRIOR_ART.md`;
10 history-rewrite procedure made executable in `LAB_FILES_REMEDIATION.md`.
Round 2 (terra, targeted): 9 of 10 PASS. Finding 5 FAIL (baselines unnamed) fixed by naming A-F and pre-specifying the primary contrast as E versus B, pending the freeze file; new HIGH (section 7 said "rigorous-benchmark outcome", contradicting section 9) and LOW (remediation numbering) fixed. Fixes are text-only and verified by grep, not re-reviewed by a model.

Round 3 (terra): DO-NOT-ADVANCE on duplicate, inconsistent baseline definitions and 'frozen' wording. Fixed with one nested definition. Round 4 (terra): ADVANCE, with one LOW (stale 'frozen' in this log), corrected here. Final verdict: ADVANCE on plan text. Not final on science until E0 and the human decisions in section 8.

## 11. Order of work

1. E0 audit (needs only the human decision 2 above, or the tracked PDFs).
2. Freeze criteria in a dated commit.
3. Phase-1 correctness items, in parallel and bounded.
4. H1/H2 grouped evaluation, only if G0 passes.
5. Standing gate: sol adversarial review of the plan and of the freeze file before step 4.

## 12. E0 result (counts only; see `E0_AUDIT.md`)

E0 ran on 2026-11-20 (Codex sol low; no model fit, no outcome-feature analysis, no sealed or excluded data).
G0 is not adjudicated, because power-derived thresholds do not exist yet. Facts relevant to it:
- Holgersen 2021: 81 unique SBO sequences, 1 study, 105 comparisons, 1,480 differential events in total
  (median 5 per comparison, range 0-140), S4 = 724 responder events. The row-complete tested-exon
  universe is not in the local supplements, so valid negatives cannot be reconstructed locally and
  H1 is not testable on this source as it stands. Leave-study-out is impossible with one study.
- Stage-A: one event, 3 studies, 4 treated ASO arms plus 1 dCas13d arm. Not usable for H1 or H2.
- Positional literature set: 125 ASO windows, 3 studies, 1 shared event (SMN2 exon 7). Study-level
  uncertainty rests on 3 clusters.
- F18MOE positives: 1 ASO, 8 positive events, no denominator.
- Feature-join coverage: not computed (no paired J-feature table was in scope).
Implication, not a verdict: the only route to H1 is obtaining the Holgersen tested-exon universe
(human decision 2) or a different dataset with a complete denominator. H2 within responders
(724 events, up to 81 ASOs, single study) remains the only currently feasible inferential
option, with a selection caveat and clustering by ASO.

## 13. Human decisions log (2026-11-21)

- Singh lab files: user decision is "do not make them public". 41 lab records were staged for untracking and
  added to `.gitignore` (uncommitted; history still contains them). Permission remains UNKNOWN, not granted.
  History removal is not requested and not done.
- Holgersen tested-exon universe: user reports upload to `data/holgersen`; that path does not exist in the
  repo as of this date. OPEN until the real path is given; E0 re-run for H1 waits on it.
- Prospective wet-lab experiment: explained to the user; no decision yet. OPEN.
- 3UP8 placement: unresolved; stays unplaced until the user confirms it (section 8, item 4). OPEN.
- Holgersen update 2026-11-21: the file at `conference/model_v2/data/holgerson/Supp_TableS4.pdf` is byte-identical to the tracked S4 (SHA-256 e64e1b7b5e554b6b...). It adds no tested-exon universe, so H1 remains blocked. Options: look for a per-exon table in a supplement or deposit (UNKNOWN), request it from the authors, or proceed with H2 only.

## 14. Logged deviation (2026-11-21)

Section 6 said power-derived G0 thresholds would be set before E0 results are read. In practice E0 counts
were read first (section 12). Consequences and constraints:
- The thresholds must still come from a precision/power analysis of the primary contrast (target interval
  width, assumed cluster-size distribution), not from the E0 counts, and not be tuned to produce a pass.
- The structural findings in section 12 do not depend on any threshold: no local complete tested-exon
  universe (H1 blocked), one study in Holgersen (no leave-study-out), one event in Stage-A.
- Any later G0 verdict must cite this deviation. Section 7's wording "a separate step after the counts"
  describes this actual order and is not a claim that the original order was kept.

## 15. User decisions of 2026-11-21 (incorporated; plan structure unchanged)

1. Holgersen: pursue H2 now; H1 BLOCKED pending the per-exon tested table (author request drafted in
   `H1_FEASIBILITY_AND_AUTHOR_REQUEST.md`, not sent). Endpoints are distinguished there. H2 protocol: `H2_PROTOCOL.md`.
   Scoping finding: no existing J2-J11 output has predictions for S4 events, so the only H2 step runnable now is the Step 0
   responder inventory. The context-feature pass is gated and needs user go-ahead.
2. Prospective Singh-lab experiment: conditional go as an optional draft only (`PROSPECTIVE_PROPOSAL_DRAFT.md`). Lab agreement not assumed.
3. Singh lab permission: UNKNOWN. 41 records staged for untracking, uncommitted. Exact changes in `STAGED_UNTRACKING_FOR_APPROVAL.md`, awaiting
   user approval. No history rewrite or force-push.
4. 3UP8: BLOCKED, excluded; see `3UP8_AND_PLACEMENT_VERIFICATION.md`. F18, F14, F10 continue where inputs are verified.
Sections 13 items on these topics are superseded by this section.

## 16. H2 result (2026-11-21; exploratory, retrospective, conditional on responders; numbers POST-HOC after bug correction A2)

Source: `h2/H2_RESULTS.md`; freeze `H2_FREEZE.md` (tag `h2-freeze-20261121`, amendments A1 pre-run and A2 post-hoc). v1 preserved as `h2/H2_RESULTS_v1_UNWEIGHTED_SUPERSEDED.md`.
- Data: 724 S4 responders, 63 ASOs; 717 complete-case rows. Label: exon-body complementarity-screen miss ("background", 430/724 = 59.6%).
- Primary (equal-ASO weights): B' (S4 RNA-plex and RNA-cofold dG) AUROC 0.819; E (B' plus six exon-level context features) 0.820;
  delta +0.0007, ASO-cluster bootstrap 95% CI [-0.012, +0.013]. No-DG992 delta +0.009 [-0.007, +0.026]; cap-10 delta -0.002 [-0.016, +0.014]; padded label -0.007.
  Frozen criteria verdict: NEGATIVE (primary CI includes 0). No demonstrated added value of the exon-level context features over the energy baseline for explaining which responders a complementarity screen misses.
- Magnitude (|dPSI| 0.5 to 0.93, range-restricted): no association for any model (Spearman rho about -0.01 to -0.02).
- Evidence-status instability flag: raw flagged-vs-rest error difference 0.160 [0.081, 0.237], but within bins of distance of the prediction from 0.5 it falls to 0.039 [-0.025, 0.111]: the raw effect is consistent with a mechanical artifact. Verdict: negative or too sparse. Missing-feature and strand-flip flags too sparse; OOD not defined.
- What this does and does not show: it does not show context is useless. Only a narrow, cheap exon-level feature set was tested (MaxEntScan unavailable and dropped; no Pangolin sensitivity; no site-level accessibility, which is undefined for "background" rows). B' is a proximal complementarity-pipeline baseline. Responder-only, one study, 63 ASOs with one carrying 22% of events.
- Disclosed process issues: v1 had an unapplied weighting bug and a mismatched CI, found by adversarial review and corrected under A2; folds are shuffled-group array_split (balances group counts, not sample counts); 91 exon intervals recur across ASOs; leave-one-ASO-out reuses primary OOF predictions; the evaluation worker model differed from the one requested (sol unavailable at one dispatch).
- Re-review of A2 (Codex terra, read-only): all A2 code items PASS (weights, cluster bootstrap, E2 n=294, within-bin control, constants). One FAIL, unverifiable: the pre-A2 `h2_eval.py` was never saved or committed, so "nothing else changed" cannot be proven by diff. The run-log statements in `H2_RESULTS.md` ("self-check passed", "no rerun", "no result-driven change") come from the worker and are UNVERIFIED by execution evidence. The identical v1/v2 CI is expected (same estimand, resampling and seed in v1's bootstrap). The post-A2 script is committed with this note, with its hash recorded in the commit.

## 17. What the H2 negative does and does not exclude (derived from reported numbers only; no new compute)
- Primary delta (E minus B') = +0.0007, 95% cluster-bootstrap CI [-0.0121, 0.0125]. Within this exploratory, responder-conditional,
  post-hoc-corrected analysis, an AUROC gain from the frozen D features (exon length, GC, flank GC, splice-site-window MFE) above ~0.013
  is not supported. Small gains below that remain compatible. The no-DG992 sensitivity (+0.0086, CI [-0.0073, 0.0261]) is wider, so a
  gain up to ~0.026 cannot be excluded when the dominant ASO is removed.
- Not excluded: other features (placement-dependent accessibility, Pangolin/N-mask, splice-site strength), other labels, or any effect
  that needs the tested-exon universe (H1). B' (S4 RNAplex/cofold) is a same-pipeline proxy of the complementarity baseline, so D adding
  nothing is also consistent with D being largely redundant with it.
- Decision recorded: no H2b with richer features is started. A second look after a negative, on the same 724 events, would be a
  forking-paths extension; it needs a new dated freeze and explicit user approval.

## 18. H2b result (exploratory, post-negative, frozen in H2B_FREEZE.md, tag h2b-freeze-20261121; script h2/h2b_run.py; table h2/H2B_RESULTS.md)
- Run on user's repeated "keep going" instruction as go-ahead for Option 1. Codex MCP was unavailable (connection closed), so NO adversarial review has been done on h2b_run.py. (Update: reviewed, see Amendment A3 below; the numbers in this bullet block are v1, SUPERSEDED.)
- E2 (|dPSI|), 256 rows (294 numeric minus 4 missing dG minus 34 with site Hamming >8), 48 SBOs, max SBO share 9.4%.
  delta weighted Spearman, F (B' + site accessibility) minus B': +0.0759, 95% cluster CI [-0.102, +0.238]. No-DG992 +0.0749 [-0.117, +0.238]; cap-10 +0.0702 [-0.116, +0.234]. Criterion: CI includes 0, so NEGATIVE (not supported). Positive point estimate, wide interval; the data neither support nor exclude a modest gain.
- Caveats: site rule (min-Hamming window) agrees with S4's Levenshtein distance on only 88/256 rows (S4 allows indels), so site placement is noisy; this blunts the test of accessibility. B' and A show weak negative association with |dPSI| within the range-restricted responder set (about -0.15 and -0.13).
- Closed. No further H2 variants started; any more would compound forking paths.

### 18a. Amendment A3 (post-hoc, after v1 result seen): adversarial review of h2b_run.py (Codex rescue route, DO-NOT-ADVANCE) and fixes
- Findings fixed: (1) bootstrap applied SBO multiplicity to weights but not to ranks; now resamples expanded rows (copies of each drawn SBO, weight 1/n_events, ranks recomputed). (2) no-DG992 and cap-10 sensitivities reused full-data OOF predictions; now refit within the subset. (3) frozen verdict now computed and printed. (4) 430 background rows now counted as abstentions. (5) N-to-A replacement before folding: counted; zero windows contained N (diagnostic key absent), so no effect on this run.
- v2 numbers: primary +0.0759 [-0.1032, +0.2419]; no-DG992 +0.0875 [-0.1154, +0.2476]; cap-10 +0.0632 [-0.1243, +0.2417]; 48/47/48 SBOs. Verdict NEGATIVE, unchanged. v1 script preserved only outside the repo (scratchpad), so v1-to-v2 diff beyond the listed fixes is not repo-verifiable.
- Not verified by the review: chromosome-end clipping inside fetch0 (fetch returned no failures: fetch_fail count 0) and the ordinal join row order (join asserts equal key sets).
- Terra re-review of A3 fixes: ADVANCE (5/5 pass, static review; v1 not in repo so no full diff). H2b closed.

## 19. ISEF Items 1–7 audit and post-H2 decision (2026-11-21)

- H1 remains BLOCKED; H2 is negative for further optimization of the same exon-context features; H2b is inconclusive and does not establish that accessibility is useless. Both retrospective branches are closed without favorable post-hoc searching.
- [SUPERSEDED by the later completion update below — phase-1 snapshot only] Seven-module verdicts: M1 TESTABLE; M2 BLOCKED for regression/REUSABLE for evidence audit; M3 VERIFIED as a computational artifact but UNSUPPORTED as biological specificity; M4 REUSABLE as a sourced schematic; M5 TESTABLE; M6 VERIFIED as a pipeline null but UNSUPPORTED for zero FPR; M7 BLOCKED pending a versioned expression join.
- Selected question: the tradeoff between exact/near-exact match abundance and mismatch-energy discrimination across F18/F14/F10. One bounded script aggregates existing Item-3 tables only (`impact/isef7/`); it does no genome scan or new scoring.
- Bounded result: 10× viable-variant fractions F18/F14/F10 = 0.00124/0.00599/0.00598; 10× transcript-compatible gene counts = 2/421/12,532. Under the unmodified-RNA proxy, F10's modeled mismatch discrimination does not offset its match abundance. This is descriptive, not an observed off-target, FPR, safety, or MOE-binding result.
- Deliverables: `ISEF_1_TO_7_INTEGRATION_PLAN.md`, `ISEF_1_TO_7_CLAIM_AUDIT.md`, `POST_H2_RESEARCH_DECISION.md`, and `ISEF_PAPER_POSTER_OUTLINE.md`.

## 20. ISEF Items 1–7 autonomous-run results (2026-11-22)

- M1 **DONE—EXPLORATORY proxy**: F18/F14/F10 sequence, orientation, and register verified; ViennaRNA/RNAduplex models unmodified RNA:RNA only. Mg2+ is unsupported and no MOE calibration is claimed.
- M2 audit **COMPLETE**; regression **BLOCKED** by the lane map, amplicon-size/sequence anchor, replicate structure, authorization, and authenticated 3′UP8 placement. Excluded workbooks and sealed outcomes were not used.
- M3 and M6 remain **REUSABLE** computational artifacts, not biological specificity, FPR, or safety evidence.
- M4 **COMPLETE** conceptual schematic; Terra **ADVANCE**. Its evidence is one primary ISTL1/TIA1-site paper plus secondary reviews/protocol; TSL3 remains `UNVERIFIED-FROM-REPO`.
- M5 **DONE—EXPLORATORY proxy**: fixed-register F10/F18 relative single-edit ddG ratio 2.0544 [1.5598, 2.4455] internal-only and 2.0999 [1.0770, 2.2977] all-edit. Perfect-match-dG normalization is a sensitivity caveat; RNAduplex re-optimization is not robust [0.9536, 2.2635]. Unmodified RNA only.
- M7 **BLOCKED** pending Adult GTEx v10 gene-median TPM plus per-ASO site/locus tables with versioned Ensembl gene IDs and required provenance/aggregation fields.
- Honest headline: the current proxies expose a length tradeoff, but do not establish F10 superiority or any biological discovery; a chemistry-matched, denominator-complete prospective test is still required.
