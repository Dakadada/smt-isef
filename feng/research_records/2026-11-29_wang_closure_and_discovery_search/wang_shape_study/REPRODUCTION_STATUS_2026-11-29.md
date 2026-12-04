# Reproduction status — 2026-11-29 (authorized bounded attempt)
OUTCOME: **EXACT REPRODUCTION BLOCKED.** results.json NOT recovered and NOT regenerated. No numerical evidence was reconstructed.
1. Recovery: results.json (f84af0d3…fe3d372f), dmso_profile.tsv, win798.txt, Dataset S1 not found in any bounded known location
   (~/.claude/projects/-home-dashii-smt-isef maxdepth 4, /tmp maxdepth 3, smt-isef-data maxdepth 2, repo maxdepth 4). Scratchpad was wiped by cleanup ~11:36.
2. Dataset S1 (needed to rebuild dmso_profile.tsv, expected sha256 9998e5a2e201e070fce63072f19387aa50895a678ea7f7df8c19b4b569dd3422) cannot be obtained by an ordinary download:
   PMC article-bin URL -> bot-challenge HTML (1816 B); Europe PMC supplementaryFiles -> "not an open access article";
   europepmc.org bin -> HTTP 403; ncbi.nlm.nih.gov/pmc ... -> HTTP 404; pnas.org suppl -> HTTP 403. No challenge circumvented. Nothing saved.
3. Additionally the DMSO-profile extraction script that produced dmso_profile.tsv (bdb30775…f29463e) was never preserved, so even with S1 the input could not be
   shown byte-identical except by matching that hash. run.py itself IS intact (hash-verified); FREEZE.md unchanged.
Unblock path (needs the user, not a circumvention): user downloads sd01 from the PNAS/PMC page in a browser, drops it in a directory; verify sha256 = 9998e5a2…; then rebuild profile,
verify bdb30775…, run the unchanged run.py, compare results.json sha to f84af0d3….
Standing label: Wang = CLOSED — LIMITED INTERNAL METHODS SANITY CHECK. Reported numbers rest on the report tables + the 4.8 reviewer's direct reads of results.json (see addendum).
