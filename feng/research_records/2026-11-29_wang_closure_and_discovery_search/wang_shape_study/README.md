# Wang 2018 in-cell DMSO SHAPE vs RNAfold/RNAplfold — archive (2026-11-29)
Contents: `original_recovered/` (FREEZE.md, run.py, provenance.json byte-exact hash-verified; two reports length-matched only),
`CORRECTIONS_ADDENDUM_2026-11-29.md` (6 corrections, record status, verdict), `MANIFEST.sha256`.
Not here: results.json (lost), dmso_profile.tsv (lost), Dataset S1 xlsx (public, PMC bot-challenge blocked re-download; hash in addendum),
win798.txt (re-derive from pinned GenBank), literature full texts. No Singh-lab / unpublished / restricted data.
Reproduce (NOT run; needs user authorization; recreate inputs first):
  1. obtain Dataset S1 (sha256 9998e5a2e201e070fce63072f19387aa50895a678ea7f7df8c19b4b569dd3422) -> wang2/dl/sd01_final.xlsx
  2. rebuild wang2/win798.txt = SMN2_NG_008728.gb ref 31799..32596 (sha256 b7ab0f72c0a3d8a8abb1faf5f0dc4ab80c902e03b63cfa3eebea9284d20d4f89)
  3. rebuild work/dmso_profile.tsv (sha256 bdb30775...f29463e; cols amp#, base, reactivity, SD, mutrate, depth, NAI(-) mutrate; DMSO channel)
  4. copy FREEZE.md + run.py to <dir>/; verify sha256; cd <dir>; /home/dashii/orcd/pool/smt-isef-env/bin/python -I run.py
  5. expect out/results.json sha256 f84af0d370fef524922f5de255bc04d773f4f5c3cd6c630c6ec52a63fe3d372f (ViennaRNA 2.7.2, seed 20261129)
run.py takes no args and overwrites <dir>/out/.
