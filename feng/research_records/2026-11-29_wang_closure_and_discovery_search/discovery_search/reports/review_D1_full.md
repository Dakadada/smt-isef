## Reviewer identity

Independent adversarial reviewer, model claude-opus-4-8, 2026-11-29. Assigned direction **D1 — cis–trans concordance** (do published position-dependent RBP splicing maps, e.g. KATMAP, predict OpenSplice/COMPASS saturation-mutagenesis effects at the same positions?). I did not write the proposal. Work dir `work_RD1`. Read: `synthesis.md` (full), `scout_B.md` §B-2 (full), plus the relevant cross-reads of A and C. Re-opened on disk: OpenSplice full text (`work_C/dl/opensplice.xml`), OpenSplice exon metadata (`opensplice_exon_metadata.tsv`), KATMAP full text (`work_B/katmap.xml`), COMPASS full text (`work_S/compass_pmc.xml`). Three web searches.

## VERDICT: **SURVIVES ONLY IF MODIFIED**

1. No exact prior art does KATMAP × OpenSplice position-resolved concordance, the data are adequate and open, and OpenSplice's authors name the gap in print — so it is not KILLED.
2. But the core move (RBP-motif disruption → cis saturation effect) is **already published on 2026 saturation data in COMPASS Figure 5**, cis-validated for 5 factors by KATMAP itself, and demonstrated on one exon by Ke 2018; and the computational-vs-experimental endpoints differ in a way that pre-explains the most likely (null) result.
3. As framed ("original discovery") a hostile referee calls it incremental validation. It survives only if reframed as a pre-registered per-factor cis-validation **audit of position-dependence specifically**, with the positive-control overlap gate actually verified (currently unverified and at genuine risk) and degenerate-motif/splice-site confounds controlled.

## Findings per checklist item

**(1) Prior art.** No single paper runs the exact test (confirmed by targeted search: "I found no source that tests KATMAP against OpenSplice"). But three pieces of prior art each take a large bite:

- **COMPASS (Koplik 2025, PMC12633039), Figure 5 — "Cis-regulatory effects of RBP motifs across exon and intron regions"** (VERIFIED-OPENED, my grep). Verbatim aims: *"we aim to explain variant effects by identifying putative RBP motifs and comparing the impact of variants that disrupt them across different sequence contexts."* They clustered motifs into **209 consensus motif clusters** (from oRNAment = SELEX/RNAcompete + curated CLIP), then *"For each pair of motif cluster and exon family, we … divide the family into members that contain a motif from that cluster and those that do not,"* with **"Concordance filtering of motif effect sizes"** and named examples (Motif Cluster 79 = ERI1/PCBP2/PCBP1/HNRNPK). This is the D1 concept — disrupt an RBP motif in a 2026 saturation MPRA, ask if the effect is concordant — already in print on the sister dataset. What COMPASS did *not* do: use a **position-relative-to-splice-site activity map**; it used motif presence/absence per exon family.
- **KATMAP (PMC13751310) itself** (VERIFIED-OPENED). Verbatim: *"For five SFs (QKI, RBFOX2, DAZAP1, PCBP1 and HNRNPC), we chose … target exons … and evaluated the effects of mutating their predicted SREs (Supplementary Table 5)"* — low-throughput minigene (RHCglo), incl. NF2 exon 16 for QKI/RBFOX2. KATMAP already publishes a cis validation of its maps, plus the eCLIP concordance (*"nine of 11 showed clear eCLIP enrichment at predicted targets"*). D1 is the higher-throughput extension of KATMAP Supplementary Table 5.
- **Ke et al., Genome Research 2018** (SNIPPET-ONLY, search). Saturation mutagenesis of one 51-nt exon; measured RBP-domain binding affinities (CISBP-RNA) tracked splicing efficiency "in both directions." The principle (RBP binding ↔ saturation splicing) is 8 years old; D1 scales it.
- Van Nostrand 2020 ENCODE (SNIPPET-ONLY / scout VERIFIED): coarse concordance, 18/28 known regulators.

Net: no decisive single-paper kill, but the novelty that remains is narrow — **position-dependence**, not "motifs act like ESE/ESS in an MPRA" (that is done).

**(2) Dataset adequacy/availability.** Cis side adequate and open (OpenSplice figshare CC BY 4.0, 608 exons; verified live by synthesizer). Exon metadata re-opened by me: columns are `ensembl_exon_id, strand, start_exon, end_exon, up_5k, wt_seq, down_5k, exon_length` — **no gene name, no chromosome column**, and the synthesizer's `up_5k`/`down_5k` join-failure hazard is real. The **trans side is the weak dependency**: KATMAP models/target tables (Zenodo 10.5281/zenodo.15298341) and PSAMs/PWMs are **RECALLED-UNVERIFIED — not opened by any scout, synthesizer, or me**. The entire direction rests on files nobody has confirmed contain position-specific activity coefficients in usable form. This must be opened in week 1.

**(3) Confounds.** Several, and they stack:
- *Cell-type / backbone mismatch.* KATMAP maps = K562/HepG2 KD; OpenSplice cis = HEK293T in a **FAS minigene**; a factor may not be expressed or active in that context. The proposed COMPASS-K562 rescue shares only ~11 informative exons (synthesizer's corrected denominator) — underpowered.
- *Exon selection bias (serious, under-stated).* OpenSplice selected exons *"ranked by the number of pathogenic mutations annotated in ClinVar, … top three exons per gene"* and intermediate-PSI (VERIFIED-OPENED, my grep). KATMAP's 5 validated target exons were picked because they respond to a specific KD. **These selection axes are orthogonal**, so the make-or-break positive-control overlap is not guaranteed and is currently unverified.
- *Degenerate-motif / splice-site artifact.* Several of the 18 factors have low-complexity motifs (hnRNPC U-rich, PTBP CU-rich) that overlap the polypyrimidine tract / 3′SS. "Motif disruption near 3′SS" then = "PPT disruption," which trivially lowers inclusion — concordance becomes a splice-site-strength restatement, not map validation. Distance-matched nulls mitigate but the overlap is tight.
- *Circularity/leakage (minor, controllable).* KATMAP activity maps are fit on ENCODE genome-wide cassette exons; an OpenSplice exon could be among them, but each exon's contribution to the aggregate position map is negligible and the cis saturation data were never seen by KATMAP. Note and exclude; not a kill.
- *Ceiling/baseline PSI.* ΔLogitPSI with [0.01,0.99] clipping; extreme-PSI exons attenuate detectable disruption. Within-exon matched nulls handle it.
- *Multiple testing.* 18 factors × windows — manageable, but see (4).

**(4) Statistical design.** The claimed "thousands of (factor×exon) pairs" overstates evidence: each factor contributes **one knockdown per cell line**, so the factor axis is unreplicated and the honest independence unit for "do maps transfer" is **≈18 factors (≈6 after the ≥30-position gate)**. Proposal concedes this in point 6 but then leans on the pair count. Pre-registration, exon-level (not position-level) splits, and leakage exclusion are specified and appropriate. Design is sound *if* reported at the true altitude.

**(5) Prediction/endpoint mismatch — the sharpest problem.** KATMAP's map predicts the effect of **removing the whole factor (KD)** on inclusion, as a function of where a site *would* sit; OpenSplice measures **destroying one existing cis site**. KATMAP's own text: *"in most ENCODE knockdowns, fewer than 30% of the significant splicing changes were predicted … to be direct targets."* So for the bulk of the genome, KD effect ≠ single-site cis effect by construction (redundancy, indirect/network effects, factor not expressed). A **low global concordance is the expected, already-explained outcome**, not a discovery; a high concordance at bona-fide SREs is what KATMAP already showed for 5 factors. The informative result is a per-factor "cis-confirmed or not" list — real, but modest.

**(6) Simpler explanation.** "Enhancer motif disrupted → inclusion down; silencer up, strongest near splice sites" is the ESE/ESS paradigm (Fairbrother 2002, Wang 2004/2012, Ke 2018) and is reproduced in COMPASS Fig 5. Much of any positive signal is this known effect; only position-dependence *beyond* splice-site proximity is new.

**(7) Hostile-referee view.** An ISEF judge or journal referee can fairly say: COMPASS already did RBP-motif-disruption cis analysis on 2026 saturation data; KATMAP already cis-validated its maps; the ESE/ESS principle is two decades old; so D1 = "validate KATMAP on a bigger MPRA," a methods/validation note, not an original discovery. Defensible as a preprint; vulnerable as an ISEF "discovery" claim.

**(8) What makes it survive — see Required modifications.** All feasible on public data the team already has; the only missing fact (positive-control overlap) is resolvable in week 1 from files on hand.

## Decisive prior art found (with quotes)

- **COMPASS, PMC12633039, Figure 5** (VERIFIED-OPENED): *"identifying putative RBP motifs and comparing the impact of variants that disrupt them across different sequence contexts"*; *"we clustered individual motifs into 209 consensus motif clusters"*; *"Concordance filtering of motif effect sizes in HEK293."* → The central D1 analysis, on 2026 saturation data, minus the position-map axis.
- **KATMAP, PMC13751310** (VERIFIED-OPENED): *"For five SFs (QKI, RBFOX2, DAZAP1, PCBP1 and HNRNPC) … evaluated the effects of mutating their predicted SREs (Supplementary Table 5)"* → cis validation of the maps already exists at n=5.
- **Ke et al., Genome Research 2018** (SNIPPET-ONLY): saturation mutagenesis of a 51-nt exon with RBP-affinity concordance "in both directions" → principle established.
- **No KATMAP × OpenSplice study exists** (search, VERIFIED-negative): the *specific* position-resolved concordance is unoccupied.

## Required modifications to the design

1. **Reframe as a pre-registered position-dependence audit, not a discovery.** Headline claim must be the one that is new and can surprise: *does KATMAP's position-relative-to-splice-site activity (sign AND magnitude as a function of distance) hold up against cis site-destruction, where COMPASS Fig 5 tested only motif presence/absence per exon family?* Freeze the protocol before touching OpenSplice effect values.
2. **Carve novelty explicitly against COMPASS Fig 5 and KATMAP Table 5** in the write-up, and *exclude* any analysis that reproduces COMPASS's oRNAment motif-cluster result.
3. **Verify the positive-control overlap gate before committing** (week 1): map OpenSplice `ensembl_exon_id`s to genes, obtain KATMAP Supplementary Table 5 (the 5 factors' validated target exons, incl. NF2 exon 16), and confirm ≥3 of 5 fall inside an OpenSplice assayed window. If <3 → the instrument cannot be calibrated and the direction is not defensible. This is currently **unverified and at real risk** because OpenSplice is ClinVar-biased while KATMAP picked KD-responsive exons.
4. **Open the KATMAP Zenodo/GitLab trans inputs in week 1** and confirm position-specific activity coefficients are present and mappable; the whole direction depends on it.
5. **Drop or specially control factors whose motif is confounded with the PPT/splice sites** (hnRNPC, PTBP, etc.); require concordance to survive distance-to-splice-site and dinucleotide-composition matched nulls, or it is a splice-site-strength artifact.
6. **Report the honest independence unit (~18 factors / ~6 post-gate), not thousands of pairs**, and pre-state the cell-type-mismatch decision rule (a null is "maps don't transfer" only if it also holds in COMPASS K562 — acknowledging ~11 informative exons).

Feasibility of the modifications: high. All public (OpenSplice figshare, KATMAP Zenodo, COMPASS GEO), no wet lab, no unpublished data. Nothing above needs data the team lacks.

## What I could not verify

- **KATMAP Zenodo 10.5281/zenodo.15298341 and `gitlab.com/LaptopBiologist/katmap` contents** — not opened by anyone; the position-activity coefficients that D1 depends on are assumed, not confirmed.
- **The positive-control overlap** (KATMAP's 5 validated exons ∩ OpenSplice's 608) — not computed; OpenSplice metadata lacks gene names, KATMAP Supp Table 5 (MOESM7) not downloaded. This is the single most important open fact.
- OpenSplice per-variant ΔLogitPSI values (425 MB master table — not downloaded per the brief); I verified exon selection, metadata schema and SpliceMap/"regulatory map" usage only.
- Whether any factor's motif, when restricted to OpenSplice windows, yields ≥30 nominated positions (synthesizer's STOP gate 2) — uncomputable without the trans inputs.

## One-paragraph recommendation

The team can do D1, but not as pitched. It is the highest-ceiling idea on the list and the one dataset gap named in print by the source authors, and no one has done the KATMAP × OpenSplice position-resolved test — so it is a legitimate, publishable *analysis*. But it is not an "original discovery" in the form "do maps predict cis effects," because COMPASS Figure 5 already disrupted RBP motifs in a 2026 saturation assay, KATMAP already cis-validated its own maps at n=5, and the computational-vs-experimental endpoints differ in a way that pre-explains the likely null. Before spending five months, the team must (a) open the KATMAP Zenodo inputs and (b) verify the 5-factor positive-control overlap — both in week 1 from material at hand; if the overlap fails, switch to the backup that week. If both pass, the project must be reframed and pre-registered as a *position-dependence* audit that explicitly out-flanks COMPASS Fig 5, and reported at the honest altitude of ~18 factors. Relative to the other directions: I would rank it **above D6/D5/D4** (demoted/decaying/small-denominator) but I would make the week-1 go/no-go against the backup **D3** (the assay error budget, whose gate the synthesizer has already partly passed) the gating decision — D1 should proceed only if its two unverified week-1 checks both clear, otherwise do D3 instead.
