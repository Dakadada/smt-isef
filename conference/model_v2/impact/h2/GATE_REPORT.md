# H2 feasibility gate

Scope: protocol sections 3, 6, and 10 only. No feature/outcome association, AUROC, precision, FDR, sealed data, or downloads were used.

## 1. Meaning of S4 `background`

**Resolved: categorical no-hit within the searched edit-distance ceiling, not a random-background score.** The paper states: “Sites without any binding site at the maximum edit distance or lower were labeled as background.” It immediately defines maxima of 4 for 16–17-nt SBOs and 5 for SBOs of at least 18 nt (`feng/holgersen-et-al-2021-transcriptome-wide-off-target-effects-of-steric-blocking-oligonucleotides.pdf`, PDF p. 4, “Quantifying effects by edit distance”). Thus `background` means >4 for 16–17 nt and >5 for >=18 nt, not uniformly “>5.” S4 itself supplies the four distance/mismatch headers but no note defining the literal (`feng/sj-pdf-4-nat-10.1089_nat.2020.0921.pdf`, PDF p. 1); the parser preserves it verbatim (`parse_s1_s4.py:61-79`).

Evidence command: `pdfplumber` extraction of main-paper p. 4 and S4 p. 1. `OPENBLAS_NUM_THREADS=1 ... gate_audit.py` found exon-body `background`: 11/18 events for 16–17 nt and 419/706 for >=18 nt.

## 2. S4 coordinates, assembly, and splice motifs

**Assembly: GRCh37/hg19 is supported; base convention: UNKNOWN; motif test: MISSING.** The paper reports pseudo-alignment to Gencode v27lift37 (main paper PDF p. 4), while S4 prints `chr:start-end:strand` without a coordinate note. The existing inventory likewise records the convention as unknown (`STEP0_INVENTORY.md:43-46`).

No hg19/GRCh37 FASTA is documented in the scoped repo manifests/configs. The only documented genome FASTA is GRCh38 (`conference/model_v2/trans_intervention.py:42`; `conference/model_v2/j8_feature_join.py:222-230`). Therefore AG/GT counts under 0-based half-open versus 1-based inclusive reading were not computed. Needed: indexed `GRCh37.primary_assembly.genome.fa` plus `.fai`, matching GENCODE v27lift37; public source: GENCODE human `release_27lift37/GRCh37.primary_assembly.genome.fa.gz` at `ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/`.

Evidence command: `rg -n -i 'hg19|grch37|...|\.fa(sta)?|chain' conference/model_v2/manifests conference/model_v2/*.py conference/model_v2/jobs feng/src/feng` returned hg19 chain/eCLIP references but no hg19 FASTA path.

## 3. Liftover feasibility and QC

**Available and complete under either candidate convention.** The repo documents a self-contained mapper and UCSC source (`feng/src/feng/rbp/liftover.py:14-30,44-49,144-172`) and pins the production path/hash (`conference/model_v2/j5_rbp_context.py:72-73`). Exact-path `stat`/`sha256sum` found the chain (227,698 bytes), SHA-256 `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`.

Evidence command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=feng/src .../python gate_audit.py`. For both interpretations: input 724; uniquely mapped 724; unmapped 0; multi-mapped 0; chain-orientation strand flips 4. These equal counts do **not** identify the correct coordinate convention.

## 4. Existing feature-code cost test

**Partly reusable, not directly runnable from `(SBO sequence, genomic window)` alone.** J3 is generic after adaptation: `Scorer.__init__(*, backend, genome, cache_path, asos=None, flank=80, window=120, span=60)` and `Scorer.score(row)` (`j3_scoring.py:226-258`) accept custom SBOs, but require a GRCh38/GENCODE-v50 row, exact footprint `target_sequence`, and indexed FASTA (`j3_scoring.py:240-266`). Its duplex/accessibility backend calls are per-site (`j3_scoring.py:271-289`). J7 exposes `geometry(site, tx, proximal=10)` (`j7_context_features.py:175-212`), but its transcript builder selects only manifest-listed J2 transcripts and enforces GRCh38/v50 (`j7_context_features.py:82-146`). J8 exposes `geometry(row,loci)` and `accessibility(row,loci,grids)` (`j8_feature_join.py:170-188`), but accessibility requires exact precomputed J2 locus/position/length grid cells and production joins ingest J6/J2/J3/J4 artifacts (`j8_feature_join.py:235-341,361-398`).

Minimal adapter: establish S4 convention; fetch hg19 exon+200 bp; strand-aware best-match search; lift the selected footprint; fetch/verify GRCh38 target and flanks; create the J3 row with custom `asos`; spatially resolve each lifted event to a GENCODE-v50 transcript for J7. J8's J2 grid is unavailable outside curated loci, so use J3 RNAplfold accessibility or compute new per-site grids. Timing was **not run** because no adapter already works without edits and the hg19 FASTA/placement gate is missing.

## 5. S4 edit-distance reproduction

**MISSING.** No documented hg19 FASTA means neither exon-body nor 200-bp-padded strand-aware best-match search can be recomputed honestly. Match rate on up to 20 events was not run. This blocks the protocol's placement-dependent feature gate (`H2_PROTOCOL.md:49-54,88-91`).

## Recommendation

**BLOCKED on the documented, indexed GENCODE-v27lift37 GRCh37 FASTA and empirical coordinate/reproduction gate.** Liftover itself is ready (724/724 unique), and J3 can be adapted afterward; do not proceed to context feature computation until those blockers are resolved.
