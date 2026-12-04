# Research record, 2026-11-29 → 2026-12-03: Wang SHAPE closure + discovery search
Plain-language state: **no original biological discovery exists yet.** Wang SHAPE comparison = limited methods sanity check (CLOSED). A public-data discovery search
ran; the two directions taken to a gate/review (D1, D4) both failed. No workers running. Nothing here uses Singh-lab/unpublished/restricted data.

## wang_shape_study/  (Wang 2018 in-cell DMSO SHAPE vs RNAfold/RNAplfold)
- CORRECTIONS_ADDENDUM_2026-11-29.md — six corrections + record status + final verdict (read first)
- REPRODUCTION_STATUS_2026-11-29.md — exact reproduction BLOCKED (results.json lost to scratch cleanup; Dataset S1 not downloadable without circumventing bot challenges)
- original_recovered/ — FREEZE.md, run.py, provenance.json (byte-exact, hashes match); two reports (length-matched only); MANIFEST.sha256 (`sha256sum -c`)
- Models: execution/report = claude-opus-5; independent review = claude-opus-4-8; addendum = Sonnet 5.5 (unreviewed). No Codex.

## discovery_search/  (search for an original, public-data-grounded direction)
- reports/scout_A.md (ASO/perturbation data), scout_B.md (splicing MPRA/structure/RBP), scout_C.md (orthogonal) — claude-opus-5 scouts
- reports/synthesis.md — claude-opus-5 synthesizer; ranked D1-D8, provisional primary D1 / backup D3
- reports/review_D1_full.md, review_D2.md, review_D3.md — claude-opus-4-8 adversarial reviewers (all: "survives only if modified"; D2/D3 headline framings killed)
- reports/codex_gate_D1.md — **Codex gpt-5.6-sol (low)**, NOT Claude (user stopped Claude runs to save usage): D1 gate = FAIL, 0/5 KATMAP-validated exons in OpenSplice's 608 exons
- reports/codex_review_D4.md — **Codex gpt-5.6-sol (low)**: D4 (Recinos 2024 SpliceRUSH vs ASO) = REJECTED; "115 positions" refuted (patent = 84 ASOs / 51 start coords / 1 locus)
- prompts/ — exact prompts used. Codex outputs have had no second-model check; the Claude Opus 5/4.8 gate/review runs were killed before output.
- Large raw downloads (KATMAP models, OpenSplice metadata, xlsx) intentionally NOT copied; re-fetch per Zenodo 10.5281/zenodo.15298341 and figshare 32337414 if needed.

## Caveats stated by the user (honor them)
- "~200 independent ASOs" holds only for the curated eSkip-Finder corpus, not the whole literature. "Structure answered negatively" is NOT established generally; Wang is one limited comparison.
- Do not treat a big dataset, a cross-dataset comparison, or a better predictor as a discovery.
