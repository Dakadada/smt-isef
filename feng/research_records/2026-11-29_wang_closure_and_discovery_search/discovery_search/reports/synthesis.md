# Synthesis report — ISEF 2027 discovery search, lead synthesizer (claude-opus-5, 2026-11-29)

Work dir: `/orcd/pool/007/dashii/smt-isef-data/discovery_search_2026-11-29/work_S`. Inputs: `reports/scout_A.md`, `scout_B.md`, `scout_C.md` (all read in full).

## 0. Bottom line first

The three scouts converge on a true statement: **in computational RNA biology, the only corner with large numbers of independent measured perturbations, raw counts, matched wild types, replicate error and open licences is splicing reporter assays** — and two of those datasets (OpenSplice, COMPASS) landed in the last 13 months. Everything exotic they probed failed on denominator, access, or prior art.

I re-verified the decisive dataset facts myself and found three things that change the ranking:

1. **The cross-laboratory replication set is real but far smaller than scouts B and C implied.** All 30 shared exons are genuine (I confirmed them at the sequence level, not just by coordinates), and 2,091 COMPASS single variants fall inside OpenSplice's mutated window — but **95% of them sit on 11 exons**. The exon-level denominator for any cross-lab claim is ~11, not 30.
2. **A silent data hazard in OpenSplice's public metadata:** the `up_5k`/`down_5k` genomic-flank columns do not join to the assayed window for **0 of 608 exons**, and it is not a simple row shift. Any project needing genomic context from that file must regenerate flanks from hg38 coordinates.
3. **COMPASS is CC BY-NC 4.0** (noncommercial), its full text and supplements *are* reachable (PMC12633039) even though bioRxiv blocked all three scouts, and **every one of its 48,290 double variants sits on a strict 6-nt lattice** — confirming scout B's structural objection and demoting scout C's top direction.

I am not offering a winner with confidence. The best-grounded primary is **cis–trans concordance** (do published RBP splicing maps predict what happens when you destroy the sequence at those positions?), with the **assay error budget** as a backup that fails for unrelated reasons.

---

## 1. Cross-read of the three scouts

### 1.1 Agreements (independent, and I checked the load-bearing ones)

| Claim | Who | My status |
|---|---|---|
| OpenSplice + COMPASS reset novelty in splicing-code work; both have raw counts and open access | B, C | **Re-verified** |
| 30 exons are shared between OpenSplice and COMPASS by exact coordinate match | B, C (independently) | **Re-verified + extended** (sequence-confirmed; denominator corrected) |
| "Beat SpliceAI on MPSA data" is dead (SpliceAI median per-exon ρ≈0.73 OpenSplice; Pearson r=0.77 COMPASS, n=70,843) | B, C | **Re-verified in both primary texts** |
| RNA-structure-explains-splicing is a settled negative, not a gap | B, C (and team's own ρ≈0.1–0.15) | Inherited, and I concur; four independent negatives |
| Supervised ASO-efficacy prediction is dead on data (eSkip-Finder = 209 unique ASOs / 566 values; eSkip2 = 568 ASO examples, 6 DMD exons + 1 MSTN exon, RD cells only) | A | **Re-verified** eSkip-Finder verbatim; eSkip2 inherited |
| Metric discipline (ΔPSI vs Δlogit, clipping to [0.01,0.99], depth) is the live hazard | A, B, C | **Re-verified** in COMPASS and OpenSplice texts |
| Nobody has reanalysed SpliceRUSH | A | **Re-verified**: 27 forward citations, none a reanalysis |
| Patent tables are a real, under-used quantitative source | A | Partially inherited (A opened US8361977B2; I did not) |

### 1.2 Contradictions among scouts

1. **Epistasis in COMPASS — direct conflict.** C makes it their top direction (C1: "specific interaction beyond global scaling, multi-exon, multi-cell-type", 15,672 triads). B *tested it* and killed it: residual non-additivity flat across 6–161 nt in three cell lines, median |residual| below propagated replicate noise, and a hard 6-nt floor on inter-variant spacing. **I verified the lattice myself: minimum distance 6 nt, maximum 156 nt, and every distance is a multiple of 6.** The regime where FAS exon 6 found interactions (adjacent / motif-overlapping pairs) is structurally unmeasurable in COMPASS. I side with B; C1 is demoted.
2. **COMPASS replicate structure.** B: "2 biological replicates each". C: "`rep1`–`rep4` for HEK". **Resolved by me:** the table has rep1–rep4 column families; the paper says "at least two replicates per cell line"; HEK is the deep one.
3. **COMPASS identifiers.** A gave PMID 41280078 / PMC12633039; B called the PMCID search-surfaced and unopened; C concluded no PMC full text (HTTP 500 on `PPR1101481`). **Resolved: A is right.** `PMC12633039/fullTextXML` returns the complete paper, and `PMC12633039/supplementaryFiles` returns a zip. This route was available to all three and used by none.
4. **OpenSplice scale.** B: 598,953 variants / 608 exons. C: 590,104 variants / 599 exons. Both correct — the second is the benchmark subset with non-null predictions from all four models. Abstract verbatim: 598,953 / 608.
5. **Cell-type specificity "contradiction".** B frames OpenSplice as contradicting COMPASS. **I checked the sentence in context:** OpenSplice says "Cell type-specific variant effects on splicing are rare⁴⁷,⁴⁸ and not well predicted by computational models⁴⁹" — a *citation of prior literature* in a single-cell-line study, not a measurement that contradicts COMPASS. The contradiction is softer than B presents, which lowers B-3.
6. **Novelty of "position within the exon matters."** A kills it (Goossens 2023); nobody else touches it. No conflict, A is right.

### 1.3 Claims resting on snippet-only or recalled evidence (do not build on these)

- **MFASS primary paper** (Cheung et al., *Mol Cell* 2019): never opened by any scout. "27,733 SNVs / 2,198 exons" is snippet-only; the 30,015 figure is only verified through eSkip2's text. GSE120695 accession existence confirmed, contents unopened.
- **OligoAI held-out median ρ = 0.419** (and ASOptimizer 0.076, OligoWalk 0.147): snippet-only; the sentence was truncated in A's extraction.
- **SPICE** (46,372 sequences × 43 cell lines): abstract only, full text blocked for both B and C, no GEO deposit found. This is the main competitive threat to any cell-type direction and it is unverified.
- **eSkip2 data**: announced at `github.com/riken-yokohama-AI-drug/eskip-data` but embargoed to acceptance — **not public today** (A).
- **Glidden 2021 full text**: abstract only (B). I verified the abstract verbatim, including "the ability of an exon to tolerate a mutation is inversely proportional to the strength of its neighboring splice sites" and "1400 exons", and that the demonstration used "panels of splicing reporters" — so hotspots are classifier-inferred, the inverse-proportionality claim is reporter-based. The *full text* remains unopened; the alleged ΔPSI-vs-Δlogit artifact mechanism is B's hypothesis, not a published statement.
- **Liu / Zhang / Regev (Genome Biology 2026)**: C read it via a delegated fetch, not their own tooling. I confirmed the record exists (PMID 42625183, PMC13495316, OA) but did **not** re-verify the "88–97% of variance" or the p-values.
- **MAP3K7 SHAPE-MaP preprint, RADIS, Baeza-Centurión 2019 scaling law, Julien 2016, Wong 2018 5′SS, Schmok 2024, RBP-Maps, Parada microexon Nature 2026, HELIX, Ke 2018**: all abstract/snippet-level across the three reports. The structure kill and the epistasis prior art both rest partly on these.
- **The SpliceRUSH peer-review comment** ("the comparison of CRISPR-RfxCas13d based screening with ASO walk needs to be performed") surfaced in my own web search. I tried to verify it in the peer-review file (`41467_2024_47140_MOESM5_ESM.pdf`, 2.4 MB) and **could not** — it is an image-only PDF. Treat as **search-snippet only**.

---

## 2. What I re-verified myself, and what is new

All of the following I computed or read myself in this session. Scout downloads already on disk were re-parsed with my own scripts (I did not re-download; the primary-source bytes are the same files).

### 2.1 SpliceRUSH / Recinos 2024 — fully re-verified, one correction

Recinos et al., *Nat Commun* 2024;15:3839 — DOI [10.1038/s41467-024-47140-8](https://doi.org/10.1038/s41467-024-47140-8), PMID 38714659, PMC11076525, CC BY 4.0.

Parsed `Dataset S4` (1,238,243-byte xlsx inside `41467_2024_47140_MOESM4_ESM.zip`) with my own stdlib xlsx reader:

- **1,941 rows = 4 header rows + 1,937 guides.** Minigene field: **SMN2 1,625; NT 160; AS 152**. SMN2 lengths: **814 × 22 nt, 811 × 25 nt**. Region labels: I7 842, I6 353, E6 195, E7 62, plus junction classes.
- **70 columns**, four replicate blocks (`Dual-IN-rep1/rep2`, `Dual-EX-rep1/rep2`), each with read counts + RPM, top-vs-unsorted and bottom-vs-unsorted.
- Combined Z spans **−41.38 to +15.34**. **98/1,625 SMN2 guides at FDR < 0.05 (26 with Z > 0)**; controls **2/160 NT and 1/152 AS**. **152/1,625 carry `Filter = 0`.** Every one of scout A's recomputed numbers reproduces exactly.
- Methods verbatim, re-read by me: library "designed to cover the entire region (835 bp) with gRNAs of sizes 22-nt and 25-nt tiling with a 1-nt step (N = 1625)… control total N = 312"; "Two independent transductions were done for each reporter cell line (a total of four independent transductions)"; "20 × 10⁶ cells per replicate"; "≥1000× guide representation".
- **Data availability is weaker than the supplements imply**, verbatim: "The data supporting this study's findings are available from the corresponding authors upon request. Illumina sequencing data… under accession PRJNA1052769." Per-guide counts are nonetheless public inside Supplementary Data 4.
- **Correction to scout A:** A wrote that "the strongest positive-Z intron-7 guides sit at 378–414, i.e. the ISS-N1 window". True for intron 7, but the **global maximum is an exon-6 guide at start position 27 (Z = +15.3)**, with further positive E6 hits at 63 and 84. ISS-N1 guides follow at +9.7 (384), +6.2 (393), +5.6 (378). Strongest negatives: 340/341/339/344 in E7 (−41.4 to −21.0) and 705–715 in distal I7 (−24.3 to −20.7). The sign convention A inferred is correct; the "ISS-N1 is the top hit" framing is not, and the positive E6 cluster is an unexplained, reporter-architecture-flavoured signal that anyone using this table must address.
- **New, decisive for A-1's novelty:** the paper's ASO arm is **six ASOs at 80 nM, n ≥ 2 independent transfections** (Fig. 6c), 2′-MOE (2′-OMe for the Fig. 2b nusinersen control), sequences in Supplementary Data 1. And Fig. 2c **already plots published ASO RT-PCR data alongside matched gRNA effects**. So a qualitative cross-modality comparison exists in print; a quantitative, position-resolved one does not.
- **Forward citations: 27** (Europe PMC `/MED/38714659/citations`), enumerated by me — reviews, unrelated papers, eSkip2, the POLR3A application, the Singh & Alves commentary. **No reanalysis.**

### 2.2 OpenSplice — dataset facts re-verified live, plus a data hazard I found

Quarantani et al., bioRxiv, DOI [10.64898/2026.05.22.727141](https://doi.org/10.64898/2026.05.22.727141), Europe PMC `PPR1237626` (full text readable via `/PPR1237626/fullTextXML`).

- **figshare API, live:** DOI `10.6084/m9.figshare.32337414` → v5, published 2026-05-24, **licence CC BY 4.0**, **19 files**. Verified sizes: master per-variant+predictor table 425.5 MB gz; `opensplice_predictors_benchmarking_exon_metadata.tsv` 6.2 MB; variant metadata 182.8 MB; `psi_per_barcode_MUT6.tsv` 1,678.5 MB.
- **ENA Portal API, live:** `PRJEB111846`, study title "OpenSplice", first public **2026-05-26**.
- Text verbatim, re-read by me: "598,953 variants on the splicing of 608 diverse human exons"; sensitivity "ranging from 0% to 77.1% (median = 31.5%)"; within the 40–60% WT-PSI stratum "ranging from 13.6% to 72.4% (median = 57.3%)… Baseline PSI alone does not, therefore, fully explain mutational sensitivity"; MaxEntScan predicts splice-site *mutation* effects (3′SS r = 0.72, n = 38,874; 5′SS r = 0.75, n = 15,199) but WT PSI weakly (r = 0.16 / 0.19); SpliceAI median per-exon ρ = 0.73, Pangolin 0.71, "exons poorly predicted by one model tended to also be poorly predicted by all models"; **SpliceMaps: 4,793 putative enhancers (median 6 nt), 1,473 silencers, 3,100 neutral, 1,852 overlap; 37,290 nt E (34.5%), 11,188 S (10.3%)**, Supplementary Table 7.
- **The trans gap, verbatim, confirmed:** "An additional important challenge for future work will be to mechanistically connect splicing cis regulatory architectures to the trans factors that bind them. Combining systematic trans factor perturbation with saturation mutagenesis libraries may be one method to achieve this."
- **Assayed window, now pinned down two independent ways.** Methods: the FAS minigene had "the last 68nt of the intron 5, the entire exon 6 and the first 25nt of intron 6" replaced by the library cassette. My own computation on all 608 rows: `len(wt_seq) = exon_length + 95` for every exon, and on the 30 COMPASS-shared exons the split is uniformly **70 nt upstream intron + exon + 25 nt downstream intron**.
- **NEW HAZARD (mine).** In `opensplice_predictors_benchmarking_exon_metadata.tsv`, the `up_5k` / `down_5k` columns do **not** abut `wt_seq`: 0 of 608 exons match in any orientation, the assayed window's leading 20-mer is absent from the ±5 kb flanks in all 120 exons I probed, and a row-offset scan found a single accidental hit (offset +32), so it is not a simple misalignment. The exon coordinates themselves are sound (see 2.3). **Consequence: regenerate genomic flanks from `start_exon`/`end_exon` + hg38; do not trust those two columns.** Also note the file has **no chromosome column** (scout C flagged this).
- **Supplementary tables 4/6/7/12 are not retrievable through Europe PMC** for this preprint (`/PPR1237626/supplementaryFiles` returns XML, not a zip), and bioRxiv blocked all scouts. Per-variant PSI must come from the 425 MB figshare master table.

### 2.3 COMPASS — re-verified, with four new facts

Koplik et al., DOI [10.1101/2025.10.12.681955](https://doi.org/10.1101/2025.10.12.681955), PMID **41280078**, **PMC12633039**, GEO **GSE307247**, backbone Addgene #247173, code `github.com/skoplik/ESL_MPRA_2025` (MIT).

- **GEO FTP listing, live:** `GSE307247_Processed_PSIs_All_Cells.csv.gz` (35 MB, last modified **2026-03-20**), reference FASTA 4.5 MB, column-description TSV 1.6 KB. `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307247/suppl/`
- My own parse: **87,546 rows × 144 columns**; `seq_type` = 37,933 single / 48,290 double / 1,323 reference; 2,111 unique exon coordinate pairs; 1,323 exons with a WT reference row.
- **NEW: licence is CC BY-NC 4.0** (verbatim in the PMC record) — fine for ISEF and academic publication, relevant if any derived resource is released.
- **NEW: full text and supplements are reachable** via `PMC12633039/fullTextXML` and `PMC12633039/supplementaryFiles` (zip). Re-verified in that text: additivity "almost perfectly additive in logit space… (n = 27,840, Pearson r = 0.929)"; "SpliceAI achieved the strongest performance (n = 70,843, Pearson r = 0.77)"; "20 nt of the corresponding downstream intron and a variable stretch of the upstream intron such that the total length of the assayed region is 161 bp"; "flanked by constant sequences derived from SMN2 introns 6 and 7" (scout A right); "a minimum of 10 reads per replicate… at least two replicates per cell line".
- **NEW: the double-variant lattice.** All 48,290 doubles have inter-variant distance a **multiple of 6**, min 6, max 156 (distance 6: 3,703 pairs; distance 12: 3,516). This is a design lattice, not a sampling accident.
- My count of canonical ±1/±2 single variants (using construct coordinates: last two nt of `intron1`, first two of `intron2`) is **946 (495 acceptor-side, 451 donor-side)**, versus scout C's 885. Same order; the difference is a position-convention detail that must be nailed down before this set is used as a positive control.

### 2.4 The cross-dataset overlap — re-verified, extended, and corrected (the single most important new result)

Matching COMPASS `exon_start_hg38`/`exon_end_hg38` against OpenSplice `start_exon`/`end_exon`:

- **30 exact coordinate-pair matches** (confirms B and C independently). No matches under any ±1 coordinate shift, so the two deposits share a coordinate convention.
- **All 30 are sequence-confirmed by me** (COMPASS exon sequence found inside OpenSplice `wt_seq` allowing ≤1 mismatch, forward or reverse-complement), and exon lengths agree in all 30. **Scout C's chromosome-collision caveat is resolved.**
- **The real denominator, which neither scout had:** of **5,907** COMPASS variant rows on those exons, **4,472 fall entirely inside OpenSplice's mutated window**; of **2,476 single variants, 2,091 are inside**. But the distribution is brutally skewed:

| Shared exon | COMPASS singles inside OpenSplice window |
|---|---|
| HMBS exon 2 | 295 |
| DYSF exon 17 | 292 |
| MUTYH exon 6 | 248 |
| RYR1 exon 94 | 252 |
| HMBS exon 10 | 236 |
| SCN5A exon 24 | 230 |
| KCNQ2 exon 9 | 153 |
| DMD exon 71 | 126 |
| ANK2 exon 36 | 79 |
| CHRND exon 3 | 63 |
| PAX6 exon 6 | 54 |
| remaining 19 exons | 1–12 each |

So scout C's "roughly 8,000 variants plausibly measured independently twice" is **too optimistic by ~4×**, and more importantly the **exon-level n for a lab/backbone variance component is ~11, not 30**. Nineteen of the thirty shared exons carry ≤12 COMPASS variants and cannot support per-exon sensitivity estimates at all. This is the honest gate result for scout C's direction C2 — it passes, but narrowly.

### 2.5 Closest competing papers — existence and decisive quotes re-verified

| Paper | Check I ran | Result |
|---|---|---|
| Glidden 2021, *Nat Commun*, [10.1038/s41467-021-22780-2](https://doi.org/10.1038/s41467-021-22780-2), PMC8115636 | Europe PMC core record | Exists, OA; abstract quotes verified verbatim |
| KATMAP, *Nat Biotechnol* 2026, [10.1038/s41587-025-02881-9](https://doi.org/10.1038/s41587-025-02881-9), PMC13751310 | full text on disk, my grep | 35 SFs (23 RBNS PSAMs + 12 RNAcompete PWMs), **18** with credible maps, **14** in K562+HepG2, cis validation = **5 SFs by minigene** (Suppl. Table 5), "predicted nontargets with eCLIP peaks were no more responsive to knockdown than those without", "fewer than 30% of the significant splicing changes… direct targets". Models at Zenodo [10.5281/zenodo.15298341](https://doi.org/10.5281/zenodo.15298341) |
| Canson 2026, *Genome Med*, [10.1186/s13073-026-01746-3](https://doi.org/10.1186/s13073-026-01746-3), PMC13753216 | full text on disk, my grep | **41,128 variants / 7 MPSAs + 673 / 14 minigene studies**; "five of seven MPSA datasets… not able to clearly differentiate"; ParSE-seq 97% (30/31); gap statement "limited evaluation of splicing data consistency across assay platforms, cell models, and the pipelines" — verbatim |
| POLR3A, *MTNA* 2026, [10.1016/j.omtn.2026.102850](https://doi.org/10.1016/j.omtn.2026.102850), PMC12925453 | fetched, my grep | "it is unclear whether an ASO that matches the sequence of the gRNA could achieve a similar level of interference" — verbatim; tested at **n = 2** gRNA-matched ASOs |
| eSkip-Finder, *NAR* 2021, PMC8265194 | fetched, my grep | "a training set of 566 skipping values from 209 unique ASOs" — verbatim |
| Liu/Zhang/Regev, *Genome Biol* 2026, PMC13495316; eSkip2 `PPR1210748`; SPICE; Parada; HELIX | Europe PMC record checks | All exist as cited; **contents inherited, not re-verified** |
| Novelty searches (cis–trans concordance; dCas13-vs-ASO-walk) | 2 web searches | No prior quantitative concordance study found in either case |

---

## 3. Ranked directions (merged across scouts)

Ratings are qualitative and kept separate, as instructed. No probabilities of winning anything.

---

### D1 — Do published position-dependent RBP splicing maps predict what happens when you destroy the sequence at those positions? *(merges B-2; the cis side is shared with D2)*

1. **Question.** Trans-derived "splicing maps" assert that factor X enhances or represses from particular positions relative to the splice sites. Saturation mutagenesis now measures, nucleotide by nucleotide, what destroying sequence at those positions actually does. Do they agree?
2. **Hypothesis.** For each of the 18 KATMAP-credible splicing factors with an enhancing activity coefficient in position window W, substitutions that destroy that factor's motif inside W have mean ΔLogitPSI < 0 in OpenSplice, with an effect exceeding composition-matched non-motif positions in the same exon, same region class and same distance-to-splice-site stratum. Null: nominated positions are indistinguishable from matched controls.
3. **Closest prior art.** KATMAP (**verified**; cis validation = 5 SFs, minigene RT-PCR, Suppl. Table 5); ENCODE RBP map (Van Nostrand 2020, [10.1038/s41586-020-2077-3](https://doi.org/10.1038/s41586-020-2077-3), PMC7410833 — coarse: eCLIP enrichment tracked knockdown response for 18/28 known splicing regulators, inherited); RBP-Maps (*RNA* 2019, snippet); Ke 2018 (snippet: a correlation of an RBP's exon-definition effect with its splicing effect, one 51-nt exon); OpenSplice names the gap as future work (**verified verbatim**). My own search found no concordance study.
4. **Remaining novelty.** Position-resolved, exon-by-exon concordance between trans-inferred maps and saturation cis measurements, at the scale of 585 SpliceMaps and ~4,800 enhancer / ~1,500 silencer element calls, with within-exon matched nulls. Never done; proposed in print as an experiment the team cannot run, and runnable computationally on public data.
5. **Datasets.** OpenSplice per-variant ΔLogitPSI + SpliceMaps — figshare [10.6084/m9.figshare.32337414](https://doi.org/10.6084/m9.figshare.32337414), CC BY 4.0, 425 MB master table (**verified live**); KATMAP models/targets Zenodo [10.5281/zenodo.15298341](https://doi.org/10.5281/zenodo.15298341) + `gitlab.com/LaptopBiologist/katmap` (cited in the verified paper, **not opened**); ENCODE eCLIP/KD at `encodeproject.org` (**not opened**); COMPASS GSE307247 K562 arm as the cell-type-matched check (**opened by me**).
6. **Observations / independence.** Cis side genuinely large: 585 exons × ~1,000 variants, biological triplicate, HEK293T. Trans side is the bottleneck: **18 factors, one knockdown per cell line, 14 replicated across two lines, 11 with paired eCLIP.** The independent unit is the (factor × exon) pair; the factor axis is *not* replicated. State this, do not hide it.
7. **Methods.** PSAM/PWM scanning; align SpliceMap element coordinates to position-specific activity coefficients; within-exon composition-matched nulls; mixed-effects model with exon random effects; precision/recall of trans nomination against cis measurement; dinucleotide-preserving motif shuffles. Table-scale.
8. **Strongest falsification.** Pre-register the sign per factor, then require nominated positions to beat matched controls *and* require the pipeline to recover KATMAP's own 5 minigene-validated SREs where those exons exist in OpenSplice. Negative controls: factors whose activity maps are not significant; shuffled motifs.
9. **Contribution.** The first quantitative statement of how much of the published RBP splicing-map code is confirmed when the sequence is cut — a per-factor validity list, or a calibrated demonstration that the maps do not transfer to cis measurement.
10. **Most likely failure.** Attribution. A null can be caused by cell-type mismatch (K562/HepG2 maps vs HEK293T cis), by the FAS minigene context, or by crude motif models — not by the maps being wrong. The design must pre-empt this with positive controls, or the project yields an uninterpretable null.
11. **Feasibility.** Moderate–high. All public, all table-scale; the schedule risk is coordinate plumbing (and note the `up_5k`/`down_5k` hazard I found).
12. **Publication potential.** Realistic as a short methods/analysis paper or a solid preprint; a clean per-factor validity table would be cited by anyone building ASO or variant pipelines.
- **Impact: high. Feasibility: moderate–high.**
- **What we might learn that we do not know:** whether the position-dependent regulatory grammar inferred from knocking a factor *out* is the same grammar you see when you knock its *binding site* out — i.e. whether splicing maps describe sequence elements or network responses.

---

### D2 — What makes an exon mutationally fragile? *(B-1, with my corrected denominators)*

1. **Question.** Exon mutational sensitivity varies from 0% to 77.1% of variants; what sets it?
2. **Hypothesis.** H1 (Glidden): sensitivity is inversely related to flanking splice-site strength after controlling for baseline PSI and exon length. H0 (OpenSplice): splice-site strength carries no information once baseline PSI, length and auxiliary-element density are controlled; sensitivity is set by silencer/enhancer density. Sharpened test: inside OpenSplice's own 40–60% WT-PSI stratum, where the 13.6–72.4% spread is unexplained, splice-site strength must still carry signal.
3. **Prior art.** Glidden 2021 (**abstract verified**: "inversely proportional to the strength of its neighboring splice sites", reporter panels, 1,400 inferred hotspots); OpenSplice (**verified**: "splice-site strength… did not predict the overall sensitivity of exons to mutation"); scaling-law work (Baeza-Centurión 2019, Julien 2016 — inherited); Ke 2018 (snippet).
4. **Remaining novelty.** OpenSplice already published a "Determinants of mutational sensitivity" layer (length, MaxEntScan, branchpoint, polypyrimidine tract) — I verified the length/MaxEntScan parts are there. What is open: (i) an explicit confrontation with the 2021 hotspot claim, (ii) whether the discrepancy is a metric artifact (ΔPSI vs Δlogit), (iii) whether anything explains the within-stratum spread, (iv) cross-lab transfer. Note (iv) is weaker than B thought: **the usable held-out set is ~11 exons** (my computation).
5. **Datasets.** OpenSplice (figshare, CC BY 4.0); COMPASS GSE307247 (CC BY-NC 4.0); MaxEntScan; LaBranchoR; VastDB — the last three **unverified by anyone**.
6. **Observations.** 585 site-saturation maps (exon-level n = 585, one cell model, triplicate) + 2,074 COMPASS exon contexts × 5 lines, of which **11** have enough paired variants for a cross-lab comparison.
7. **Methods.** Per-exon sensitivity statistics from published PSI; MaxEntScan on WT sequences; GLM/regularised regression with baseline-PSI and length covariates; variance decomposition; metric-sensitivity analysis; held-out transfer on the 11–30 shared exons.
8. **Strongest falsification.** The splice-site-strength coefficient must survive (a) the 40–60% baseline-PSI stratum, (b) swapping ΔPSI for Δlogit, and (c) out-of-sample prediction on the shared exons in COMPASS cell lines. Any of the three killing it settles the contradiction against Glidden.
9. **Contribution.** Resolution of a live 2021-vs-2026 contradiction plus a reusable per-exon fragility annotation.
10. **Most likely failure.** The two assays' sensitivity metrics are not commensurable (saturation vs ClinVar-biased sampling, different clipping, different dynamic range), and the honest answer becomes "we reproduced OpenSplice's sentence".
11. **Feasibility.** High. Two downloads, published tools.
12. **Publication potential.** Moderate; a focused reanalysis note, or a strong ISEF project with a modest paper.
- **Impact: moderate–high. Feasibility: high.**
- **Biology we might learn:** whether an exon's robustness to mutation is a property of how strongly the spliceosome grips it, or of how many auxiliary regulators it depends on — which determines which exons are plausible therapeutic targets.

---

### D3 — Are splicing MPRAs calibrated well enough to be ground truth? *(C2, gate partially passed by me)*

1. **Question.** How much of the measured disagreement between predictors and assays is *assay* error — backbone, cell model, depth, pipeline?
2. **Hypothesis.** H1: for the same variants in the same exons measured by two labs in two backbones, variant-level agreement is materially below each lab's inter-replicate agreement after noise correction. H2: canonical ±1/±2 variants (near-certain true positives) are recovered well below 100%, with misses concentrated in identifiable technical strata (depth, extreme WT PSI, short flank).
3. **Prior art.** Canson 2026 (**verified**: 41,128 variants / 7 MPSAs, 673 / 14 minigene studies; explicitly did *not* do variant-level cross-platform agreement, and did not include COMPASS or OpenSplice); OpenSplice's own model-agreement analysis (**verified**).
4. **Remaining novelty.** Same-variant, two-lab, two-backbone concordance; a nested variance decomposition (replicate < cell line < lab/backbone); re-attribution of "all models fail on these exons" to cis mechanism vs assay artefact.
5. **Datasets.** COMPASS GSE307247 (**opened by me**); OpenSplice figshare master table (CC BY 4.0, 425 MB, **not opened by anyone**).
6. **Observations — my verified numbers, not inherited.** 30 sequence-confirmed shared exons; **2,091 paired single variants inside both assayed windows; ~11 exons carry 95% of them**; internal positive control **946 canonical ±1/±2 singles** across 5 cell lines. Window geometry: OpenSplice = exon + 70 nt upstream + 25 nt downstream; COMPASS = exon + 51–93 nt upstream + exactly 20 nt downstream.
7. **Methods.** Beta-binomial error models from raw counts; explicit un-clipping/matching of the [0.01,0.99] convention; nested variance components; ROC against the canonical set stratified by depth, WT PSI and flank length.
8. **Strongest falsification.** Pre-declare that cross-lab Spearman on the shared variants will be compared to each lab's inter-replicate Spearman on the *same* variants with attenuation computed explicitly; shuffle lab labels and require the component to vanish. If cross-lab ≈ within-lab, the thesis is dead and the conclusion is "MPSAs are backbone-robust; reported predictor failures are genuine" — a useful positive for clinical use.
9. **Contribution.** An error budget for the data now being used to calibrate ACMG/AMP splicing evidence, extending a 2026 Genome Medicine recommendations paper with the two datasets it could not include.
10. **Most likely failure.** The lab component rests on ~11 exon contexts; harmonising two different PSI definitions wrongly would manufacture a fake lab effect (the team's own past failure mode).
11. **Feasibility.** High — and the week-1 gate C flagged is **already partially passed by me**. What remains is to confirm, in the 425 MB table, that OpenSplice actually measured the same alleles (not just the same positions).
12. **Publication potential.** Good and well-targeted; clinical-genetics venues care about exactly this.
- **Impact: moderate–high (high consequence, modest biology). Feasibility: high.**
- **Biology we might learn:** not biology directly — how much of what we currently call "splicing ground truth" is reporter physics.

---

### D4 — Is the splicing-modulation landscape a property of the RNA position or of the oligonucleotide? *(A-1)*

1. **Question.** When a ~20-nt duplex-forming agent occupies pre-mRNA, is the splicing change set by which nucleotides are occluded or by what does the occluding?
2. **Hypothesis.** The 1,625-position dCas13d occupancy profile predicts the rank order and sign of published 2′-MOE ASO effects over matched SMN2 coordinates (ρ ≥ 0.5, ≥85% sign concordance where both are significant); falsified at ρ ≲ 0.2 or >30% sign discordance.
3. **Prior art.** SpliceRUSH itself (**fully re-verified by me**; ASO arm = 6 ASOs, and Fig. 2c already shows a qualitative gRNA-vs-published-ASO comparison); POLR3A 2026 (**verified**: question stated as open, tested at n = 2); Singh & Alves commentary (inherited); Hua 2007 48-ASO walk, values in figures (A verified; I did not); eSkip2's disclaimer about 1-nt shifts (inherited).
4. **Remaining novelty.** A quantitative, position-matched occupancy-vs-ASO concordance test. Narrowed by my finding that a figure-level comparison already exists, and by the ~115-matched-position ceiling.
5. **Datasets.** SpliceRUSH Supplementary Data 4 (**opened and recomputed by me**; CC BY 4.0; SRA PRJNA1052769 not needed); US 8,361,977 B2 / WO 2010/120820 A1 — 52/53 ISIS compounds, 1-nt microwalks, dual assay contexts, 8-point dose series (A opened; **I did not**); Hua 2007 PMC1820610 (figure-locked).
6. **Observations.** 1,625 occupancy perturbations, 4 independent transductions, 98 significant, 312 controls — versus **~52 position-annotated ASOs and ~115 matched positions** on the other side. The asymmetry is the whole problem.
7. **Methods.** Coordinate harmonisation (SEQ ID NO:1 ↔ reporter frame ↔ hg19/hg38), per-position aggregation of 22/25-nt guide Z-scores, rank/sign statistics with nulls built from the NT/AS control guides, mixed model separating position from length and assay context.
8. **Strongest falsification.** Distance-matched null: concordance must survive conditioning on distance to the nearest splice site. If both modalities agree only because both detect "near the splice site", it is dead. Secondary: systematic 22/25-nt vs 12/15/18-nt disagreement would make it an oligo-property result.
9. **Contribution.** Whether occupancy maps can substitute for ASO walks, with an effect size and a stated denominator instead of an anecdote.
10. **Most likely failure.** The ~115-position denominator cannot separate real concordance from splice-site proximity. Secondary: patent-table extraction error; tertiary: the unexplained positive-Z exon-6 cluster I found suggests reporter-specific signal contaminating the occupancy profile.
11. **Feasibility.** High for the analysis, gated on corpus size; first number in 2–3 weeks.
12. **Publication potential.** Moderate as a methods-validity note.
- **Impact: moderate. Feasibility: high, with a small denominator.**
- **Biology we might learn:** whether splicing regulation is encoded in positions that are blockable by anything, or in interactions whose disruption depends on the blocker's chemistry and footprint.
- **Strategic caveat (C's point, and I agree):** this re-enters SMN2/ASO territory where the team has months of settled negatives. A judge or reviewer may read it as recycling, even though the question is different.

---

### D5 — How many cell-type-specific splicing variant effects survive a properly calibrated null? *(B-3)*

1. **Question.** Does the same variant change splicing differently in different cell types beyond measurement noise, and is the difference explained by differential RBP expression?
2. **Hypothesis.** H1: an identifiable subset shows cell-type-dependent Δlogit(PSI) exceeding a beta-binomial/replicate null, and the sign tracks differential expression of the RBP whose motif is created or destroyed. H0: apparent specificity is binomial sampling + overdispersion + baseline-PSI differences.
3. **Prior art.** COMPASS "a distinct subset of variants that drive cell type-specific splicing programs" and a mingap ≥ 0.25 criterion (**verified in the PMC text by me**); OpenSplice's "rare" statement, which **I verified is a citation of refs 47–49, not its own measurement**; SPICE (43 cell lines, **unverified**).
4. **Remaining novelty.** Thin and shrinking: a calibrated denominator for a claim already in print. SPICE occupies "predict cell-type-specific splicing from sequence".
5. **Datasets.** COMPASS GSE307247 per-replicate counts (**opened by me**; rep1–rep4 column families exist, HEK is the deep line); RBP expression for HEK293/HeLa/K562/MCF7/HMC3 from ENCODE/DepMap/HPA (**unverified**; HMC3 coverage is a real risk).
6. **Observations.** 87,546 sequences × 5 contexts, but **two replicates for most lines** — the binding constraint. Five lines is five contexts, not five samples of "cell type".
7. **Methods.** Beta-binomial per-variant models on raw counts; variant × cell-line interaction with replicate-derived dispersion; label-permutation null; motif create/destroy annotation.
8. **Strongest falsification.** Shuffle cell-line identity across replicate pairs; if the count of "specific" variants at a given FDR is not materially above the permuted distribution, the claim fails. Second arm: the HeLa-minus-K562 sign must track the specific RBP's differential expression and must not track a shuffled assignment.
9. **Contribution.** A calibrated count with a stated noise floor, reconciling three differently-worded claims in the literature.
10. **Most likely failure.** Two replicates give weak dispersion estimates; clipping interacts with between-line baseline differences; SPICE may publish the interesting version first; the honest answer may be "mostly noise" (a caution, not a discovery).
11. **Feasibility.** High technically; novelty risk is the binding constraint.
12. **Publication potential.** Low–moderate standalone; good as a section of D2/D3.
- **Impact: moderate, decaying. Feasibility: high.**
- **Biology we might learn:** whether cis-regulatory splicing logic is essentially cell-type-invariant, with trans context setting only baseline inclusion.

---

### D6 — Is there specific, position-dependent epistasis in splicing beyond one global non-linearity? *(C1 — demoted)*

1. **Question.** Do two variants in the same exon interact beyond the sigmoidal saturation of PSI, and do deep models carry any interaction signal?
2. **Hypothesis.** Specific residuals exceed replicate noise for a spatially structured subset and are reproducible across cell lines.
3. **Prior art.** Baeza-Centurión 2019 scaling law, which already reports that scaling plus pairwise interactions between *neighbouring* mutations predicts complex genotypes (snippet-only); Julien 2016; PNAS 2022 higher-order epistasis on the SMN1 5′SS landscape (snippet); COMPASS's own "almost perfectly additive… r = 0.929" (**verified by me**).
4. **Remaining novelty.** Multi-exon, multi-cell-line specific interaction — but see the kill below.
5. **Datasets.** COMPASS GSE307247 (**opened**).
6. **Observations.** C reports 15,672 triads in ≥1 line and 3,939 in all five across 140 exons. B's direct test used 1,680–5,001 strictly filtered triads per line.
7. **Methods.** Per-exon global-epistasis fit on singles; beta-binomial error propagation; residual interaction with per-triad error bars; partner-shuffle nulls.
8. **Strongest falsification.** Cross-cell-line reproducibility of residuals above a pre-stated threshold.
9. **Contribution.** A bounded statement about non-additivity, plus a structural (not score-based) blind spot of additive-by-construction models.
10. **Most likely failure — and why I demote this.** B already ran the test and it failed: residuals flat across 6–161 nt in three cell lines, medians below propagated replicate noise, mean residuals ≈ 0. **I verified the design reason: all doubles sit on a 6-nt lattice**, so the adjacent/overlapping regime where FAS exon 6 showed interactions is unmeasurable here. C's second hypothesis (models are additive, so they cannot predict interactions) is close to true by construction and is not a discovery.
11. **Feasibility.** High.
12. **Publication potential.** Low as framed; B's bound (specific interaction SD ≲ 0.1–0.2 logit at ≥6 nt separation) is worth publishing *inside* another paper.
- **Impact: low–moderate. Feasibility: high.** Keep only as a methodological appendix.
- **Biology we might learn:** an upper bound on how much splicing regulation is combinatorial at ≥6 nt separation — real, but a constraint, not a finding.

---

### D7 — Build the splice-switching-oligonucleotide corpus with real negatives, from patents *(A-2)*

1. **Question.** Does an ASO's splicing effect transfer between assay contexts (in vitro extract → minigene → endogenous locus), and what predicts discordance?
2. **Hypothesis.** Minigene and endogenous per-oligo effects are not exchangeable (ρ < 0.7), and residual discordance is predicted by position class rather than length/GC/ΔG.
3. **Prior art.** Hua 2007 describes 12/39 microwalk ASOs as discordant, qualitatively (A verified); OligoAI/ASO Atlas is the methodological template and states its own limit — RNase H gapmers only (A verified; I did not re-open); Goossens 2023 for position effects, data figure-locked (A verified).
4. **Remaining novelty.** The splice-switching patent literature has not been assembled; A verified one family carries 1-nt microwalks with dual-context per-compound values plus an 8-point dose series.
5. **Datasets.** US 8,361,977 B2 / WO 2010/120820 A1 (A opened); eSkip-Finder's 209 ASOs as the number to beat (**verified by me**); Hua 2007 as dual-context validation. **Corpus size beyond one family is unverified by anyone.**
6. **Observations.** 52 + 48 + 209, heterogeneous. Realistic ceiling: hundreds to low thousands, not 10⁵. Dose points nest within oligos; they are not independent.
7. **Methods.** USPTO bulk XML retrieval; schema'd table parsing; hand-audited error rate on a random sample (do not inherit OligoAI's 3%/4% — those two numbers are inconsistent within one paper).
8. **Strongest falsification.** Hold out an entire gene/exon target and test the discordance model; separately test whether splicing patents report the full activity range or only successes (OligoAI's claim is about gapmer patents and must be re-tested).
9. **Contribution.** The first public position-annotated SSO corpus *with inactive compounds*, plus the first measured context-discordance rate.
10. **Most likely failure.** The corpus is a few hundred oligos on 3–4 targets — the same starvation that killed eSkip-Finder, re-derived. Secondary: extraction error swamps the effect.
11. **Feasibility.** Medium. The survey is cheap and decisive; kill by week 2 if thin.
12. **Publication potential.** Potentially high as a resource; the mechanistic claim is moderate.
- **Impact: potentially high (resource). Feasibility: medium, gated on an unverified corpus.** Highest variance on the list.
- **Biology we might learn:** whether splice-switching activity is a property of the target site at all, or substantially of the assay context it was measured in.

---

### D8 — Does cryptic splicing silently corrupt reporter-assay classes beyond 3′UTR MPRAs? *(C3)*

1. **Question.** Dao et al. showed an unannotated GFP donor plus U-rich 3′UTR sequence produces cryptic splicing that corrupts 3′UTR MPRAs. Do other transcribed-insert architectures suffer the same?
2. **Hypothesis.** For named libraries whose full reporter transcript is reconstructible from public data, the fraction with high predicted splicing probability exceeds a pre-declared threshold and is associated with systematic measurement shifts in the architecture-implied direction.
3. **Prior art.** Dao et al., [10.1038/s41467-025-62000-9](https://doi.org/10.1038/s41467-025-62000-9), PMC12297286, SRA PRJNA1116243, Zenodo [10.5281/zenodo.15700943](https://doi.org/10.5281/zenodo.15700943) — already extended to four further MPRAs with quantified effects (C verified; I did not).
4. **Remaining novelty.** Other reporter classes only, and conditional on an architecture that retains a usable upstream donor.
5. **Datasets.** **None verified.** The decisive requirement — complete backbone plus insert sequences — is what Dao et al. obtained partly *from the original authors*, which the brief forbids.
6. **Observations.** Unknown until (5) resolves.
7. **Methods.** Reconstruct transcripts, run SpliceAI, associate with published effect sizes. Cheap.
8. **Strongest falsification.** Pre-declare threshold and direction before looking at the published effects.
9. **Contribution.** High if a major non-3′UTR class is contaminated — it would force reinterpretation of a widely used resource.
10. **Most likely failure.** Backbones not publicly reconstructible; or most architectures have no upstream donor, so the artefact is design-specific — which is what Dao's own backbone comparison implies.
11. **Feasibility.** Low–medium, front-loaded with an information problem.
12. **Publication potential.** High if it lands, near-zero if the backbones are unavailable.
- **Impact: high. Feasibility: low, unverified.** One-week feasibility probe on two named libraries, not a plan. I agree with C: list it, do not start it.

**Scouts' killed directions I leave killed:** pooled ASO library screens (modality cannot be pooled); supervised ASO-efficacy prediction; ASO Atlas as a splicing resource; the PNAS hotspot paper as an ASO screen; hybridization-dependent ASO off-targets; "position within the exon matters"; U7/U1 tiling; Cas13 tiling beyond SpliceRUSH; structure-explains-splicing; long-range duplex/PCCR; "binding ≠ function" as a standalone; re-mining MFASS/Vex-seq/MaPSy as primary data; generic predictor-blind-spot stratification; microexons; context-dependent prediction models; SF3B1/U2AF1/SRSF2; m6A; spliceosome-inhibitor sensitivity; poison exons; ENCODE eCLIP+KD trans-only; long-read catalogues; branchpoint MPRAs; risdiplam/branaplam. I disagree with none of these kills. The only one I would soften is **structure**: it is correctly killed as a *primary* direction, but the Liu/Zhang/Regev finding that all three deep models miss structure-driven effects (inherited, unverified) means a structure *term* may still be a legitimate covariate inside D1/D2 — not a project.

---

## 4. Top 3 nominated for adversarial review

1. **D1 — cis–trans concordance.** Highest ceiling, and the specific thing a hostile reviewer should attack is *attribution of a null*: if nominated positions look like matched controls, is that because the maps are wrong, because K562/HepG2 trans maps don't apply in HEK293T, because the FAS minigene lacks the relevant factor, or because PSAM scanning is too crude? Review should demand the positive-control design up front, and should check whether OpenSplice or COMPASS already annotated SpliceMaps with RBP motifs (COMPASS demonstrably did some motif-cluster work — verbatim mention of "Motif Cluster 79" with ERI1/PCBP2/PCBP1/HNRNPK, per scout B).
2. **D3 — assay error budget.** It is the direction whose gate I partially passed, and the review should test exactly the thing I could not: whether the same *alleles* (not just positions) were measured in both labs, inside the 425 MB OpenSplice table. It should also stress-test whether an 11-exon lab component is estimable at all, and whether un-clipping COMPASS's PSI against OpenSplice's hierarchical error model can be done without manufacturing a lab effect.
3. **D2 — mutational-sensitivity determinants.** Nominated because its novelty is the most fragile claim on the list: OpenSplice may already have the regression in a Supplementary figure the team cannot currently obtain (bioRxiv blocked; Europe PMC returns no supplement bundle for `PPR1237626`). Review should force an answer to "what exactly is left after OpenSplice's Fig. 3 and Extended Data Fig. 2?" before any time is spent.

I deliberately do **not** nominate D4 (SpliceRUSH × ASO). It is the best-verified dataset on the list and I reproduced every number in it, but its ~115-position matched denominator plus the strategic optics of returning to SMN2/ASO make it a worse use of adversarial review than the three above.

---

## 5. Provisional recommendation

### PRIMARY: D1 — Do published RBP splicing maps predict measured cis effects at the same positions?

- **Scientific question.** Is the position-dependent regulatory grammar inferred from splicing-factor knockdowns the same grammar revealed by destroying the sequence at those positions?
- **Hypothesis.** For each KATMAP-credible factor with an enhancing coefficient in window W, motif-destroying substitutions inside W shift OpenSplice ΔLogitPSI negative, beyond composition-matched within-exon controls; repressing factors give the opposite sign.
- **Available evidence.** 585 saturation SpliceMaps with 4,793 enhancer / 1,473 silencer element calls (verified); 18 factors with credible activity maps, 14 replicated across two cell lines, 5 with existing minigene cis validation (verified); the gap named as future work by the dataset authors (verified verbatim); no prior concordance study found in my search.
- **Method.** Motif scanning with published PSAMs/PWMs; coordinate alignment of SpliceMap elements to activity windows; within-exon matched nulls stratified by region class and splice-site distance; mixed-effects models with exon random effects; per-factor precision/recall and direction concordance.
- **Falsification.** Nominated positions indistinguishable from matched controls, with the pipeline still recovering the 5 KATMAP-validated SREs (so a null cannot be blamed on the pipeline).
- **Validation.** Cell-type-matched replication in COMPASS's K562 arm; dinucleotide-preserving motif shuffles; non-significant-map factors as negative controls; exon-level held-out splits.
- **Potential discovery.** A per-factor validity list for published splicing maps — which factors' position codes are real sequence elements and which are network responses.

**The smallest first test that can fail.** Not another computational output in the sense that matters: the outcome must be fixed by someone else's measurements under a protocol frozen beforehand. Concretely, **week 1, before downloading any OpenSplice effect values**:

> Fetch KATMAP's Supplementary Table 5 (the 5 factors, QKI/RBFOX2/DAZAP1/PCBP1/HNRNPC, with their minigene-validated SRE positions) and intersect those exons and positions with OpenSplice's 608 exons. Pre-declare: the project proceeds only if ≥3 of the 5 factors have at least one validated SRE position inside an OpenSplice assayed window.

This can fail outright — the overlap may be zero, in which case D1 has no positive control and is not defensible, and the team switches to the backup the same week. If it passes, the second gate is a frozen-protocol prediction on a pre-declared 50-exon subset, with the remaining 535 exons sealed until the protocol is registered.

**Pre-registration outline.**
- *Freeze first:* the trans inputs (KATMAP activity maps + PSAMs/PWMs, by Zenodo version); the matched-null definition (same exon, same region class, same splice-site-distance stratum, dinucleotide-composition-matched); the effect metric (published ΔLogitPSI only — no re-derivation from barcode files); the primary statistic (per-factor mean difference, nominated vs matched) with its threshold; the multiple-testing plan across 18 factors; the 50/535 exon split.
- *Support:* ≥X of 18 factors show sign-correct, significant separation from matched controls, with the 5 positive-control factors among them.
- *Refutation:* separation indistinguishable from matched controls across factors while positive controls still recover.
- *Null model:* within-exon matched positions; plus shuffled motifs; plus non-significant-map factors.
- *Leakage controls:* exon-level splits (never position-level); verify that no evaluated exon contributed to the trans map's own inference; check and document whether OpenSplice or COMPASS already published RBP-motif annotation of these elements, and exclude any analysis that reproduces it; regenerate genomic flanks from hg38 coordinates rather than the broken `up_5k`/`down_5k` columns.
- *Freeze also:* the decision rule for cell-type mismatch — a null is only reported as "maps do not transfer" if it holds in COMPASS's K562 arm too.

**STOP criteria.**
1. Positive-control overlap gate fails (<3 of 5 factors) → stop, switch to backup, week 1.
2. Fewer than 6 of 18 factors have ≥30 nominated positions inside OpenSplice windows after coordinate mapping → stop, week 3.
3. The pipeline cannot recover the 5 validated SREs → stop; the instrument is not calibrated and no null is interpretable.
4. OpenSplice or COMPASS supplements turn out to contain the same per-factor concordance analysis → stop, report as prior art, pivot to backup.
5. No result by the end of month 3 that survives the matched-null design → stop and write up the verification work (which is itself substantial — see §6).

### BACKUP: D3 — the splicing-MPRA error budget

Chosen because it fails for unrelated reasons (metric harmonisation and a small exon count, not trans attribution), and because **I have already partially passed its gate**: 30 sequence-confirmed shared exons, 2,091 paired single variants inside both windows, 946 canonical ±1/±2 internal positive controls, both window geometries pinned down. Its own smallest first test: stream the 425 MB OpenSplice master table and count how many of those 2,091 COMPASS alleles are present as the *same substitution* in OpenSplice with a usable effect estimate. Pre-declare that the project proceeds only above a stated count (I would set it at 500 paired alleles spanning ≥8 exons). That test can fail on contact with the file.

---

## 6. If the main hypothesis is refuted, what is the ISEF project honestly?

It is an audit, and it should be presented as one without inflation:

**"A calibrated concordance audit of published RNA-binding-protein splicing maps against 598,953 measured mutations."** The deliverables that exist regardless of outcome:

- A per-factor table: for each of 18 splicing factors, how many of its map-nominated positions were measurable in a saturation cis library, and whether disrupting them moved splicing in the predicted direction relative to composition-matched controls in the same exon.
- A stated noise floor and a stated denominator for every claim — the discipline the team's earlier work lacked.
- The byproducts I generated today, which are real contributions on their own: the sequence-confirmed 30-exon cross-laboratory overlap with its true variant-level denominator (2,091 singles, ~11 informative exons); the OpenSplice window geometry (exon + 70 nt / + 25 nt); the **finding that OpenSplice's public `up_5k`/`down_5k` flank columns do not join to the assayed window for any of 608 exons**; the COMPASS 6-nt double-variant lattice; the 946-variant canonical positive-control set; and the access routes (COMPASS full text and supplements via PMC12633039 when bioRxiv is closed).

A refuted D1 is a negative result about how the field reads eCLIP- and knockdown-derived maps, which is more useful than a marginal AUROC gain and is honest about what it does not show (attribution between "maps are wrong" and "wrong cell type / wrong backbone"). That is a legitimate ISEF project and a legitimate preprint. It is not a discovery, and the team should not claim one.

---

## 7. Verification ledger

| Item | My status |
|---|---|
| SpliceRUSH Dataset S4: 1,937 guides (1,625 SMN2 / 160 NT / 152 AS), 814×22 nt + 811×25 nt, Z −41.38…+15.34, 98 at FDR<0.05, 2/160 NT, 1/152 AS, 152 `Filter=0`, 70 columns, 4 replicate blocks | **RE-VERIFIED (my own parse + recomputation)** |
| SpliceRUSH methods: N=1625, 1-nt step, 835 bp, control N=312, four independent transductions, 20×10⁶ cells/replicate, "upon request" data statement, PRJNA1052769 | **RE-VERIFIED (my grep of PMC11076525 XML)** |
| SpliceRUSH ASO arm = 6 ASOs at 80 nM, n≥2; Fig. 2c already shows a qualitative gRNA-vs-published-ASO comparison | **NEW, verified by me** |
| Global max positive-Z guide is E6 position 27, not ISS-N1 | **NEW, corrects scout A** |
| SpliceRUSH forward citations = 27, none a reanalysis | **RE-VERIFIED (Europe PMC citations API)** |
| SpliceRUSH peer-review comment about ASO-walk comparison | **SEARCH-SNIPPET ONLY** — peer-review PDF is image-only, not extractable |
| OpenSplice figshare: v5, CC BY 4.0, 19 files, sizes | **RE-VERIFIED live (figshare API v2)** |
| OpenSplice ENA PRJEB111846, first public 2026-05-26 | **RE-VERIFIED live (ENA Portal API)** |
| OpenSplice text: 598,953/608, sensitivity 0–77.1%, 13.6–72.4% within 40–60% stratum, MaxEntScan r values, SpliceAI 0.73, SpliceMap element counts, trans-gap sentence, FAS minigene construction | **RE-VERIFIED (my grep of PPR1237626 full text)** |
| OpenSplice `up_5k`/`down_5k` do not abut `wt_seq` (0/608; not a row shift) | **NEW HAZARD, found by me** |
| OpenSplice assayed window = exon + 70 nt upstream + 25 nt downstream | **NEW, verified two ways (sequence computation + Methods)** |
| COMPASS GEO listing, file sizes/dates | **RE-VERIFIED live (GEO FTP)** |
| COMPASS table: 87,546×144, 37,933/48,290/1,323, 2,111 coord pairs, rep1–rep4 families | **RE-VERIFIED (my parse)** |
| COMPASS licence CC BY-NC 4.0; full text + supplements via PMC12633039 | **NEW, verified by me** |
| COMPASS additivity r=0.929 (n=27,840); SpliceAI r=0.77 (n=70,843); SMN2 intron 6/7 constant flanks; 20 nt downstream + variable upstream = 161 bp; "at least two replicates per cell line" | **RE-VERIFIED (my grep of PMC12633039)** |
| COMPASS doubles on a strict 6-nt lattice (min 6, max 156, all multiples of 6) | **NEW, verified by me; supports scout B's kill** |
| COMPASS canonical ±1/±2 singles = 946 by my count (C said 885) | **RE-COMPUTED; minor discrepancy flagged** |
| 30 shared exons, exact coordinate match, no ±1 shifts | **RE-VERIFIED (my computation; confirms B and C)** |
| All 30 sequence-confirmed; 2,091 paired single variants inside both windows; ~11 exons carry 95% | **NEW, verified by me; corrects scout C's ~8,000/30 estimate** |
| Glidden 2021 abstract quotes; record OA | **RE-VERIFIED (Europe PMC core)**; full text not opened |
| KATMAP: 35/18/14/11 factors, 5-factor minigene cis validation, "no more responsive", "<30% direct targets", Zenodo DOI | **RE-VERIFIED (my grep of on-disk full text)** |
| Canson 2026: 41,128/7 MPSAs, 673/14 minigene, "five of seven… not able to clearly differentiate", gap statement, ParSE-seq 97% | **RE-VERIFIED (my grep)** |
| POLR3A "unclear whether an ASO…" + n=2 ASOs | **RE-VERIFIED (fetched PMC12925453)** |
| eSkip-Finder "566 skipping values from 209 unique ASOs" | **RE-VERIFIED (fetched PMC8265194)** |
| Existence/identifiers: Liu-Regev PMC13495316, eSkip2 PPR1210748, SPICE, Parada, HELIX, ENCODE 2020, Dao 2025 | **RECORD-VERIFIED only; contents INHERITED** |
| US 8,361,977 B2 / WO 2010/120820 A1 contents; Hua 2007; Goossens 2023; OligoAI; MFASS; MaPSy Zenodo 14860734; GSE120695/GSE244179/GSE200096; ENCODE files; KATMAP Zenodo contents; OpenSplice 425 MB master table | **NOT OPENED by me — inherited from scouts at their stated confidence** |

## 8. Disagreements among scouts (consolidated)

1. **Epistasis in COMPASS:** C's top direction vs B's direct negative. **Resolved toward B** (I verified the 6-nt lattice).
2. **Cross-dataset denominator:** C's ~8,000 variants / 30 exons. **Corrected by me to 2,091 singles / ~11 informative exons.**
3. **COMPASS replicates:** B (2 each) vs C (rep1–rep4 for HEK). **Resolved: ≥2 per line, HEK deeper.**
4. **COMPASS identifiers and accessibility:** A right, B hedged, C concluded inaccessible. **Resolved: PMC12633039 works, including supplements.**
5. **OpenSplice scale:** 598,953/608 (B) vs 590,104/599 (C). **Both right, different denominators.**
6. **Cell-type-specificity "contradiction":** B presents OpenSplice as contradicting COMPASS. **Softened: OpenSplice is citing prior literature, not measuring.**
7. **COMPASS licence:** C "UNVERIFIED". **Resolved: CC BY-NC 4.0.**
8. **SpliceRUSH sign convention / top hits:** A's ISS-N1 framing. **Corrected.**
9. **MFASS:** nobody opened the primary paper; A's and C's numbers come from third parties. **Unresolved — must be opened by whoever uses it.**
10. **eSkip2 data availability:** A alone establishes it is embargoed. **Accepted, unverified by me.**
11. **C3 (cryptic splicing):** C lists it as surviving while advising against starting it. **I agree with the advice and keep it ranked last.**
12. **Structure:** B's blanket "recommend against" vs the possibility of a structure covariate inside another project. **Minor; killed as a direction, allowed as a feature.**

---

**Search sources used in this session (beyond the primary sources above):** [Ke et al., Genome Research 28:11](https://genome.cshlp.org/content/28/1/11), [RBP-Maps / genome-biology context](https://genomebiology.biomedcentral.com/counter/pdf/10.1186/s13059-023-03015-7.pdf), [SpliceRUSH publisher record](https://www.nature.com/articles/s41467-024-47140-8.pdf), [SpliceRUSH DOAJ record](https://doaj.org/article/50eafa1abd784c8ab1e55ddaab52c2b2), [Cas13 RNA-targeting patent US 11,970,720](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/11970720).
