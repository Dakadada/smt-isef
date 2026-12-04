Verification done. All 6+ spot-checked table numbers match `results.json` exactly; alignment and primers independently confirmed. Two factual errors found in the justification text, and one unacknowledged internal inconsistency (span150 vs the ISTL1 narrative). Review below.

---

## Reviewer identity
`claude-opus-4-8` (Opus 4.8), 2026-11-29. Read-only adversarial review. No folding, no writes, no network.

## Verdict summary
1. Protocol followed in run.py/results.json — **SUPPORTED**
2. Primer masking + 230-nt universe justified & disclosed — **SUPPORTED** (dominant degree of freedom, honestly flagged)
3. Local/global coordinate & nucleotide conventions equivalent — **SUPPORTED**
4. Block-bootstrap handles dependence appropriately — **SUPPORTED** (with caveats, honestly stated)
5. TSL2 / ISS-N1 interpretations warranted — **PARTLY** (observations real & hedged; the ISTL1 causal story is not warranted and is contradicted by the frozen span contrast)
6. Naked-sequence conclusion not overstated — **PARTLY** (mostly conservative; 2–3 ISS-N1 sentences overstate)
7. Dataset supports a genuinely new mechanistic question — **NOT SUPPORTED** (confirms known limitations only; report concedes this)

## Findings per check

**Check 1 — protocol fidelity: SUPPORTED.**
- FREEZE hash `efa403ac…fca1` matches the pinned value and matches `freeze_sha256_at_run` recorded inside results.json (run.py:262). Timeline: FREEZE mtime 00:52:11 → provenance 00:54 → results 00:56. Results post-date the freeze.
- run.py implements FREEZE faithfully on every checkable axis: observable u=1 via `pfl_fold_up(seq,1,W,L)[i][1]` (run.py:86), global `1−Σp` from `bpp()` (run.py:74-80), CORE=amp24–253 n=230 / ALL n=271 asserted (run.py:58-60), models & windows (run.py:156-160), contexts & offsets 92/0/892 (run.py:31-36,166), seed 20261129, 18-nt blocks, 10000 resamples (run.py:14-16,119-120), paired Δρ on the *same* resamples (run.py:128-129), 20-nt residual windows (run.py:252), no-CI-for-small-regions rule via the SMALL set (run.py:154,201). The no-CI gate matches FREEZE §7's explicit list.
- **1598 vs 1798 label: cosmetic, confirmed.** Context is sliced from 1-based ref coords `30999–32596` (run.py:34); provenance.json records `"len": 1598`. The amplicon offset 892 = 31891−30999 and the 1000-nt intron-6 tail (30999–31998) both follow from the ref interval, not the length label. Nothing numeric depends on "1798". Report §4 discloses this. Agreed: harmless slip.
- The "code bug fixed between crashed and completed run" (report §4): the committed `boot_ci` signature has `paired_y2=None` default (run.py:113); consistent with the report's "missing default on an unused argument." I could not inspect the crashed version, so I cannot *prove* it was design-neutral — but the committed code matches FREEZE with no outcome-relevant freedom, so the risk of a post-hoc design change is low.

**Check 2 — masking/universe: SUPPORTED, but it is the single biggest lever.**
- The 230-nt CORE excludes (a) the −999 sentinels and (b) amplicon 1–23 / 254–276, which I independently confirmed **are** Wang's PCR primer sequences (forward == amplicon 1–23, reverse-complement == amplicon 254–276, exact). In a MaP amplicon the terminal primer sequence replaces template-derived bases, so RT mutations inside those footprints cannot survive — the mechanistic claim is correct for this protocol.
- Data bear it out: amp 4–22 DMSO mutation rate is near-flat and reactivities are mostly tiny/negative. Disclosure is honest: FREEZE §2 states Wang does *not* report excluding primer nucleotides and that Dataset S1 masks only 5; the report shows CORE vs ALL for every cell and flags that A276 local models flip negative on ALL.
- Caveat the reviewer must record: §5.6's own statement that the result "depends on the primer-footprint masking decision more than on anything else modelled" means this is **the** outcome-driving researcher degree of freedom. It is defensible only because it is mechanistically motivated, pre-registered, and its sensitivity is fully shown — all three hold here. Not a discovery; a data-handling choice.

**Check 3 — conventions: SUPPORTED.** `pfl_fold_up` is 1-based and `up[i][1]` is P(position i unpaired) (u=1, "ending at i" ≡ "at i"); the prediction vector is built 1→n then sliced by the 0-based offset, guarded by `assert seq[off:off+276]==ctx_seq["A276"]` (run.py:167), so amplicon index 0 = first amplicon nt in every context. `bpp()[i][j]` upper-triangle is summed into both endpoints (run.py:78-79), giving correct per-position pairing. T→U applied at slice time (run.py:41). No off-by-one. Alignment confirmed independently: amplicon RNA vs the extracted profile base column = **0/276 mismatches**.

**Check 4 — bootstrap: SUPPORTED with honest caveats.** 18-nt contiguous blocks tiled over the (contiguous) CORE index order → 12×18 + 1×14 = 13 blocks; the trailing partial block is included and resampling truncates to n=230. Spearman is recomputed on pooled resampled positions with midrank ties. Percentile 2.5/97.5. Sub-region CIs at 3 blocks are genuinely degenerate — the report both demonstrates it (EXON7 W120/60 point estimate falls on the CI edge: Δρ=−0.046, CI[−0.105,−0.044], which I reproduced) and tells the reader to disregard them. Honest limitations not formally resolved: autocorrelation length is assumed <18 nt but never measured from the data, and percentile CIs at 13 blocks are only a rough sampling-variability estimate — both are stated as such.

**Check 5 — TSL2/ISS-N1: PARTLY.** The numbers reproduce exactly (TSL2 global +0.714 / W120 +0.621, n=19; ISS-N1 global −0.468 / W120 −0.371, n=15). Both rest on <20 nt with no CI, and the report says so and says they "must not be reported as effects." That part is fine. The problem is the **causal narrative** in §6/§7: "models invert at ISS-N1 because of ISTL1 long-range sequestration + TSL3 + protein occupancy." This is not warranted:
- It is partly **contradicted by the frozen span contrast**: forbidding ISTL1-class pairing (span150) left ISS-N1 essentially unchanged (−0.446 vs −0.468). If ISTL1 long-range pairing were what makes the model over-predict pairing at ISS-N1, span150 should have moved it toward the data. It didn't. The report prints −0.446 in the table but never notes that this undercuts its own ISTL1 explanation. **Unacknowledged internal inconsistency.**
- A within-region n=15 rank correlation across mixed A/C/G/U identity can be driven by nucleotide-composition effects on reactivity and on predicted pairing, not by structure. Not ruled out.

**Check 6 — overstatement: PARTLY.** Most of §6/§8 is appropriately conservative (SHAPE ≠ equilibrium unpaired probability; single experiment; normalization unverifiable; context mis-specified). The overstated sentences are the ISS-N1 ones built on the contradicted mechanism — see Required Corrections.

**Check 7 — novelty: NOT SUPPORTED, and the report agrees.** It explicitly disclaims novelty ("comparing partition-function unpaired probability to SHAPE is long-standing prior art"). Of the three "justified" follow-ups: (1) ISS-N1 inversion — only defensible as a *characterised limitation* needing ≥2 independent datasets, exactly as the report caveats, but the ISTL1 attribution should be dropped; (2) primer-footprint masking note — a genuinely useful data-reuse caveat (46/276 nt can't carry signal vs 5 masked), not a discovery; (3) intron-6 3′ss residual — correctly labeled hypothesis-only. Nothing here is publishable as a mechanistic discovery, and the report does not claim otherwise.

**Factual errors found:**
1. **"7 of those 19 reported reactivities are negative"** (report §4; also FREEZE §2) for amplicon 4–22. Actual = **10 of 19** (amp 7,8,14,15,17,18,19,20,21,22). The error happens to *strengthen* the masking argument, so it is not self-serving, but it is wrong.
2. **FREEZE §2: "reactivity range on CORE is −0.114 to 5.796."** The −0.114 value is amplicon 15, which is a *primer-footprint* nucleotide **outside** CORE. Actual CORE min = **−0.062** (amp 66); max 5.796 is correct. Descriptive-only, in FREEZE not the report, but it mislabels the min as inside CORE.
3. Report §5.1: ALL-set range stated as "+0.040 to +0.148." The C798/A276 ALL cells I checked bottom out at +0.050; +0.040 presumably comes from a C1798 cell I did not enumerate. Likely fine within rounding — flagged as unconfirmed, not asserted wrong.

All other spot-checks (≥6 table numbers, span contrast, model–model ρ, residual windows, local-vs-global Δρ, degenerate EXON7 CI) match results.json exactly.

## REQUIRED CORRECTIONS
1. **Report §4 and FREEZE §2** — change "7/19" / "7 of those 19 reported reactivities are negative" to **"10 of those 19."** (FREEZE is frozen; correct it in the report text and footnote the FREEZE figure as a transcription error, do not edit FREEZE.)
2. **FREEZE §2 / any restatement** — the "CORE range −0.114 to 5.796" should read **"−0.062 to 5.796"**; −0.114 (amp 15) is a primer-footprint position outside CORE. Footnote in the report; do not alter the frozen file.
3. **§6, sentence:** "Thermodynamic folding of naked sequence is the wrong instrument for that, and it fails there." → replace with: *"The models rank ISS-N1 residues opposite to the in-cell reactivity (ρ≈−0.3 to −0.47, n=15, no CI). This is a descriptive observation on fewer than one autocorrelation block and cannot establish that the model 'fails'; SHAPE reactivity is not an equilibrium unpaired probability, and a within-region rank inversion over 15 mixed nucleotides may also reflect composition rather than structure."*
4. **§6/§7, the ISTL1 causal claim:** "The models invert at ISS-N1 … where Singh 2013's in-vitro SHAPE shows the residues are sequestered by the long-range ISTL1 helix …" → soften to: *"A published mechanism (ISTL1/TSL3 sequestration, protein occupancy) could in principle explain a model/measurement mismatch here, but the prespecified span-150 contrast — which forbids ISTL1-class pairing — left ISS-N1 essentially unchanged (−0.446 vs −0.468), so the ISTL1 long-range explanation is not supported by this analysis and is at most a hypothesis."* Add the span150/ISS-N1 comparison explicitly so the contradiction is on the page.
5. **§7 ranking:** demote "ISS-N1 sign inversion" from "#1 justified follow-up" to "an observation worth checking against ≥2 independent reactivity datasets before any interpretation," and strip the embedded mechanism.

## Optional suggestions
- Add a one-line empirical autocorrelation estimate of reactivity (e.g. lag-1..20 Spearman) to back the 18-nt block choice, since the files are already on disk.
- State the ALL-set range cell-by-cell (or give the exact min and which context/model) rather than "+0.040 to +0.148."
- Note that the primer-masking claim's strength depends on RT priming chemistry (random vs gene-specific) and on whether ShapeMapper trimmed primer-proximal reads — Wang states neither; the terminal 23 nt are unusable regardless, but internal coverage near the footprint edge is a softer call.

## What you could not verify
- The crashed pre-fix version of run.py (only the completed version exists); I confirmed the committed code is design-neutral but could not diff the two.
- Literature quotes and coordinate assertions sourced from Singh 2007/2013, Wang 2018 Methods, and Addgene (insert 6840 bp, ~5.8 kb intron 6, 2 µM vs 10 µM contradiction, the ISTL1 8/8 reverse-complement) — no network and I stayed off the pinned GenBank file to remain bounded; these are reported as plausible but not independently re-derived here.
- The exact normalization term Wang used (the report's "~2.3× spread" argument) — not recomputed.

## Overall
**Yes, with edits.** This is a competent, honestly pre-registered, faithfully executed sanity check; every outcome number I tested reproduces, the design was frozen before results and followed, and the central conclusion ("weak, stable, low-magnitude rank association; not validation; not novel") is defensible. It may be recorded in HANDOFF as a **limited internal sanity check only** — explicitly not validation, not a discovery, not an ASO or J2/J3-proxy verdict — **after** corrections 1–5 are applied, in particular dropping the ISTL1 causal story for the ISS-N1 inversion (contradicted by the frozen span150 result) and the two negative-count / CORE-range factual fixes.
