# CLAUDE_REVIEW — adversarial cross-check of ISEF7 impact/validation package

Reviewer: Opus (different model family from the Codex sol/terra/luna reviewers).
Date: 2026-11-22. Scope: the files named in the task only; bounded commands;
no sealed/feng data read, no genome compute, no git mutation. Numbers re-derived
independently with `python3 -I`. Sample checked: >15 numeric values across 6 TSVs
+ 2 JSON-referenced claims + 5 log entries.

## Method / evidence

- Off-target length expectation recomputed from scratch (`L=3.1e9`, `m=3`):
  `L*sum_{j=0..3} C(k,j)3^j / 4^k` gives F18 1.058e3, F14 1.235e5, F10 1.087e7;
  exact-match 0.0451 / 11.5 / 2956; ratios F14/F18 116.6x, F10/F18 10,267x.
  Matches `OFFTARGET_TRADEOFF_AUDIT.md:51` exactly.
- Hamming-ball variant counts recomputed: `sum C(k,j)3^j, j=0..3` = 23,464 /
  10,690 / 3,676 (distance 0–3 incl. on-target), matching `OFFTARGET...:12`.
- 10x viable fractions recomputed: 29/23464=0.00123594, 64/10690=0.00598690,
  22/3676=0.00598477 — match `OFFTARGET...:43`. 10x margin `RT ln(10)` at
  310.15 K = 1.41916 kcal/mol — matches `:19`/`:39`.
- Normalization: 27.9/12.8 = 2.17969 (md "2.180"); all table cells in
  `M1_M5_ADVERSARIAL_VALIDATION.md:16-21` reproduced from `v3_normalization.tsv`
  (reopt mean-abs ratio 0.803, len-norm 1.446/1.563, pm-norm 1.751/1.892,
  denominator-only amplification 2.1797).
- Model robustness: `v3_model_robustness.tsv` = 48 rows, relative ratio range
  1.870–2.075, raw-mean-ddg ratio range 0.866–0.938, 48/48 survive 1.25 — match
  `M1_M5...:84-85`.
- Salt: `v3_salt_command_probes.tsv` (csv-parsed) shows RNAduplex F10 37 C dG
  = −12.8 identical across `--salt` 0.05/0.15/0.3/1.021 and default, exit 0;
  invented option `--definitely-unknown=7` exits 1. `v3_salt_diagnostic.tsv`
  RNAduplex columns identical per temperature; RNAeval F10/F18 37 C 50→1021 mM
  changes −2.27 / −3.07. All match `SALT_PARAMETER_AUDIT.md:14-40`.
- Logs: `ISEF7_m1m5_review_sol.out` is exactly 25 lines / 2,147 bytes (ledger
  `:27`); 5 verdicts confirmed against log text — review1_sol FIX-FIRST
  (`:4627`), rereview1_terra ADVANCE+DO-NOT-ADVANCE (`:3070`,`:2911`),
  m1m5_review_sol2 substantive (1,279 lines, not the aborted echo),
  m4m2_rereview_terra "ADVANCE — no launch-gate findings" (`:1116`),
  final_rereview_terra FIX-FIRST stale module states (`:4397`). All match the
  ledger rows.
- `validate_m1m5.py:48-49,286-288` is genuinely fail-closed (FileExistsError on
  pre-existing outputs), matching `validation/README.md:5`.

## Findings by severity

### CRITICAL
None.

### MAJOR
None.

### MINOR
- `REVIEW_CLOSURE_LEDGER.md:32,34` — tracked/untracked and HEAD/SHA-256 claims
  could NOT be independently verified: `git ls-files`, `git check-ignore`, and
  `git status` are all denied in this sandbox. Logs do exist on disk and the
  25-line/2,147-byte and verdict spot-checks corroborate the narrative, but the
  "untracked, not ignored, not pushed" assertion and the listed file hashes
  remain **UNVERIFIED** here. Not evidence of error — only unconfirmed.
- `M1_M5_ADVERSARIAL_VALIDATION.md:23` vs `OFFTARGET_TRADEOFF_AUDIT.md:17` —
  the F18 perfect-match denominator is −27.9 (RNAduplex/RNAeval register) in the
  M1/M5 normalization but −27.00 (IntaRNA best-E) in the off-target audit; F10 is
  −12.80 in both. Both are tool-disclosed and internally consistent, so no number
  is wrong, but the two "perfect-match |dG|" anchors are from different models and
  a careless reader could conflate them. Transparency nit only.
- `M1_M5...:21` — displayed fixed-register pm-norm ratio "1.892" derives from the
  full-precision tsv value 1.89244; recomputing from the rounded table cells
  (0.270/0.143) gives 1.888. Display rounding only; tsv is authoritative and correct.

## Check-by-check disposition

1. MD numbers vs TSV/JSON (sample ≥15): **PASS** — every re-derived value matches.
2. Salt conclusion supported by raw probe tsv; no physiological correction:
   **PASS** — RNAduplex salt-invariant in this build; RNAeval diagnostic clearly
   fenced as non-MOE, non-physiological (`SALT...:3,36-40`).
3. Normalization conclusion (absolute vs relative, 2.18 factor); no favorable
   normalization selected: **PASS** — raw ratios honestly reported <1 (F10 smaller
   absolute penalty); direction reversal correctly attributed to the unequal
   denominator; no cherry-pick.
4. Position-cluster bootstrap interpretation: **PASS** — `M1_M5...:70-78` correctly
   states it is not sampling uncertainty / population CI / replication for
   deterministic exhaustive enumeration; ledger CIs carry the matching caveat.
5. Off-target analytic length expectation (formula + arithmetic) and novelty
   verdict: **PASS** — formula and all figures reproduced independently; NEGATIVE
   novelty verdict follows (length predicts ordering; relative duplex filter does
   not overturn it at any cutoff, incl. 1x 2/19/2785).
6. Ledger vs logs (spot-check 5) and untracked/tracked claim: **PASS on logs**;
   **UNVERIFIED on git** (see MINOR) — sandbox denied git.
7. No safety/FPR/MOE-calibration/biological-discovery claim: **PASS** — all three
   docs plus the M7 interpretation fence and ledger closure explicitly disclaim.
8. Stale content: **PASS** — M7_INTEGRATION_PLAN supersedes M7_BLOCKED with the
   reconciliation stated, not a dangling contradiction; no stale status found in
   the reviewed files.

## Verdict

**ADVANCE.**

Every quantitative claim the task flagged reproduces exactly from the cited TSVs
and from first-principles recomputation; the salt, normalization, bootstrap, and
off-target-length reasoning are correct and conservatively framed; no
safety/FPR/MOE/biological-discovery claim is asserted. The single open item — the
ledger's git tracked/untracked + SHA-256 assertions — is UNVERIFIED only because
git is denied in this environment, not contradicted, and does not gate any
scientific disposition. Recommend one line in the ledger or README noting that the
git-tracking claim is reproducible only in an environment where `git ls-files`/
`git check-ignore` can run.
