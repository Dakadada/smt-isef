# SMT-ISEF impact program: status report (2026-11-21)

## Honest headline
Public data in hand cannot support a cross-study benchmark of ASO off-target splicing prediction (no tested-exon universe; responder-only).
Two exploratory, retrospective, responder-conditional analyses on Holgersen 2021 S4 (724 events, 63 SBOs) were run. Both NEGATIVE:
- H2 (frozen h2-freeze-20261121): context features (exon length, GC, flanks, splice-site MFE) do not improve on S4 RNAplex/cofold energies for
  predicting complementarity-screen miss. delta AUROC +0.0007, CI [-0.012, +0.013]; bounds any gain at roughly 0.013 (no-DG992: 0.026).
- H2b (frozen h2b-freeze-20261121): site accessibility adds nothing detectable for |dPSI| magnitude. delta rho +0.076, CI [-0.103, +0.242].
Neither is independent validation, a false-positive rate, specificity or clinical risk. Both had post-hoc amendments (A2, A3) after
adversarial review; all disclosed in IMPACT_RESEARCH_PLAN.md sec 16-18. H2b site rule is crude (matches S4 distance on 88/256 rows).

## What exists
Plan, prior art (9 owner-verified refs, novelty exclusions), evidence inventory (19 sources), E0 audit, H2/H2b protocols, freezes, code, results,
lab-file untracking (41 files, local commit ec6cb9e, originals intact), history-removal procedure (review only), prospective-experiment draft,
H1 author-request draft, 3UP8 verification spec. All commits local; nothing pushed; sealed feng benchmark untouched.

## Blocked / unresolved
H1 (needs Holgersen per-exon tested table), Singh-lab permission (UNKNOWN), prospective experiment (lab agreement unknown), 3UP8 placement (UNVERIFIED).

## Decisions only the user can make
1. Send (or edit) the Holgersen request: H1_FEASIBILITY_AND_AUTHOR_REQUEST.md.
2. Obtain written Singh-lab permission; until then keep lab files untracked and unpushed.
3. Approve any push to GitHub. Note public exposure of earlier-tracked lab files in remote history, if already pushed, is not undone by untracking (LAB_FILES_REMEDIATION.md).
4. Whether to approach the lab about the prospective experiment (PROSPECTIVE_PROPOSAL_DRAFT.md).
5. 3UP8: supply vendor/lab records per 3UP8_AND_PLACEMENT_VERIFICATION.md.
