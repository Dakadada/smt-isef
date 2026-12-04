## Reviewer identity

Independent adversarial reviewer, Codex, 2026-11-29. I re-parsed the published SpliceRUSH Supplementary Data 1–4, opened the full-text primary studies, and reconstructed the US patent tables. Scout statements are not treated as evidence unless explicitly marked **INHERITED**.

Evidence labels:

- **VERIFIED-OPENED** — directly read or recomputed from an opened primary source.
- **SNIPPET-ONLY** — search-result evidence only.
- **INHERITED** — retained only from the earlier reports.
- **UNVERIFIED** — not established from accessible material.

## VERDICT: REJECTED

The proposed “~115 matched-position” denominator is not a set of 115 independent ASO measurements: it conflates nucleotide coverage with interventions. The patent provides 84 targeted ASOs at only 51 target-start coordinates, all from one locus and strongly overlapping walks.  
Recinos et al. already performed the modality translation at the relevant SMN2 regions, including six active 2′-MOE ASOs, while POLR3A subsequently repeated guide-to-ASO translation at two other regions.  
A retrospective dCas13-versus-ASO correlation can benchmark candidate ranking, but it cannot identify whether discordance is caused by RNA position, oligonucleotide chemistry, affinity, length, delivery, expression, or assay context.

## Findings 1–7

### 1. Actual SpliceRUSH denominators

**VERIFIED-OPENED — Supplementary Data 4 recomputation**

| Quantity | Exact count | Interpretation |
|---|---:|---|
| SMN2 guide rows | **1,625** | Experimental targeting guides |
| Distinct SMN2 guide sequences | **1,625** | Every SMN2 spacer sequence is unique |
| 22-nt guides | **814** | Starts 1–814 |
| 25-nt guides | **811** | Starts 1–811 |
| Unique guide start coordinates | **814** | Not 1,625 unique positions |
| Unique `(start,end,length)` intervals | **1,625** | Two overlapping length series |
| Non-targeting controls | **160** | Control class |
| Antisense/sense-orientation controls | **152** | Control class |
| Total rows | **1,937** | 1,625 + 312 |
| Significant SMN2 guides, FDR <0.05 | **98** | 26 positive-Z, 72 negative-Z |
| Significant controls | **2/160 NT; 1/152 AS** | Recomputed |
| Screen transductions | **4** | Two Dual-IN plus two Dual-EX |
| Per-guide primary replicate contrasts | **8** | Top-versus-unsorted and bottom-versus-unsorted in each of four screens |
| Combined reported outcome | **1 Z-score/FDR per guide** | Derived from the replicate contrasts |

The true screen unit is a **guide construct/target interval**, not an individual nucleotide. The 22- and 25-nt guides beginning at the same coordinate are distinct interventions but are not independent positional observations. The four screens are independent transductions of two reporter architectures, not four independent genes or biological contexts. **VERIFIED-OPENED.**

Supplementary Data 1 contains **eight unique ASO sequences used experimentally**:

- One 18-mer nusinersen/ISS-N1 ASO in Fig. 2, 2′-OMe.
- Seven Fig. 6 ASOs: six targeted plus one non-targeting control, all 2′-MOE.

Thus the exact counts are **8 ASO molecules total**, **7 targeted molecules**, and **6 targeted molecules in the Fig. 6 endogenous validation experiment**. Calling Fig. 6 “six ASOs” silently excludes its NT control. **VERIFIED-OPENED.**

The paper and supplementary tables are publicly accessible through the [SpliceRUSH article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11076525/).

### 2. dCas13d findings already validated with ASOs

**VERIFIED-OPENED**

The endogenous Fig. 6 experiment used HEK293T cells, Lipofectamine 3000, **80 nM**, harvest at 48 hours, radioactive/restriction-assisted RT-PCR of endogenous SMN2 exon 7 inclusion, with **two independent transfections** per condition.

| Region | gRNA tested endogenously | Fig. 6 ASOs | Chemistry | Result |
|---|---|---|---|---|
| Exon-7 enhancer | E[21,45] WT | E[21,45] WT | 2′-MOE | Reduced inclusion |
| ISS-N1 | D[10,34] | D[10,34], D[11,35] | 2′-MOE | Increased inclusion |
| Newly identified ISE-D1 | D[333,357] | D[329,353], D[333,357], D[334,358] | 2′-MOE | Reduced inclusion from 81% to approximately 36–48.5% |
| Control | NT gRNA | NT ASO | 2′-MOE | Negative control |

Only three ASOs are a local one-nucleotide-shift series around ISE-D1. Consequently, Recinos provides **three matched biological regions**, **three exact gRNA/ASO sequence matches**, and six active ASO molecules—not six independent discoveries.

Separately, Fig. 2 treated the reporter with an 18-mer 2′-OMe nusinersen ASO over a 5–80 nM range, but its dose series was **N=1**. The study also placed previously published ASO RT-PCR results beside selected gRNA effects in Fig. 2c. **VERIFIED-OPENED.**

### 3. Mechanistic discoveries already established by Recinos et al.

Recinos et al. established the following, rather than merely proposing them:

- SpliceRUSH can recover known exon-7 enhancer and ISS-N1 regions and identify a **“previously unknown distal intronic SRE.”** **VERIFIED-OPENED.**
- Blocking ISE-D1 with either dCas13d/gRNA or three nearby 2′-MOE ASOs decreased endogenous SMN2 exon-7 inclusion. **VERIFIED-OPENED.**
- The screen showed that **“small shifts … can frequently result in drastic differences.”** This is already an explicit position/sequence-resolution conclusion. **VERIFIED-OPENED.**
- Effects were orientation-specific and reproducible between two Dual-IN and two Dual-EX transductions. **VERIFIED-OPENED.**
- The screen has false negatives: known weaker SREs and the 3′ splice site were missed, while the 5′ splice-site effect was only moderate. **VERIFIED-OPENED.**
- Their mechanistic interpretation is steric competition with RBPs, spliceosomal recognition, or RNA structure, but the screen does not determine which blocked molecular interaction produced each guide effect. **VERIFIED-OPENED; inference explicitly limited by the assay.**

Therefore, “can a dCas13 hit nominate an ASO-active region?” is already answered affirmatively by the paper itself.

### 4. Is a matched-position comparison identifiable, and what is the real ASO denominator?

#### US 8,361,977 / WO2010/120820 family

I reconstructed the structured HTML tables in [US8361977B2](https://patents.google.com/patent/US8361977B2/en). **VERIFIED-OPENED.**

The earlier claim of “52 unique ISIS compounds” is incorrect for the complete US patent:

- Table 1 lists **103 unique targeted ISIS compound IDs**.
- Quantitative Tables 6, 8, 9, 12 and 13 contain **85 unique compound IDs**: **84 targeted ASOs plus one control, ISIS 372693**.
- The 84 targeted quantitative ASOs represent **84 unique target intervals** but only **51 unique target-start coordinates**.
- Their intervals collectively cover **100 distinct sequence coordinates**, distributed across separated intron-6, exon-7 and intron-7 blocks.
- They do **not** constitute 100 or 115 independently measured “positions.”
- Tables 8/9 provide three outcomes per ASO: SMN2 minigene, endogenous SMN2, and endogenous SMN1.
- Table 12 provides two outcomes; Table 13 three outcomes; Table 6 supplies an SMA-fibroblast inclusion value.
- Across those tables there are **223 printed outcome cells**, but many are outcomes from the same ASO in different assay contexts. They are not 223 independent interventions.
- Tables 10–11 add dose/time measurements for two selected ASOs; dose and time points are repeated measurements, not additional ASOs.

The patent does not clearly state biological replicate numbers for the large walk tables. Their uncertainties cannot be reconstructed from the published tables. **UNVERIFIED for patent replicate n.**

WO2010/120820 is the same experimental family and must not be added as an independent dataset. **VERIFIED-OPENED.**

#### Hua et al. 2007

The [Hua 2007 primary article](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.0050073) contains:

- **9** initial 15-mer ASOs covering the 54-nt exon in 5-nt increments.
- **39 new ASOs** in two microwalks: 17 in region A and 22 in region B.
- Total: **48 unique targeted 2′-MOE phosphodiester ASOs**, plus an unrelated control.
- Assays: HeLa nuclear-extract minigene splicing; HEK293 pCI-SMN2 minigene; endogenous HEK293 SMN1/SMN2.
- Walk-screen concentrations: eight-point 1–400 nM in vitro for the coarse walk, 100 nM for the microwalk screen, and 10 μM by electroporation for cellular validation.
- Per-ASO percentages are printed beneath autoradiograms in figures, not supplied as a tidy table.
- The reported **three independent experiments** apply to selected dose-response/time-course measurements; the paper does not establish three biological replicates for every one of the 48 walk × context measurements.

Hua already reports substantial assay-context discordance: **12 of the 39 microwalk ASOs** are described as inconsistent between assay contexts. **VERIFIED-OPENED.**

#### Comparability

The assays are not exchangeable:

| Dataset | Cell/context | Modality | Chemistry/length | Readout |
|---|---|---|---|---|
| SpliceRUSH screen | Stable HEK293-derived Dual-IN/Dual-EX reporters | Lentiviral guide + expressed nuclear dCas13d | 22/25-nt RNA spacer plus large protein | FACS-bin enrichment Z-score |
| SpliceRUSH ASO validation | HEK293T endogenous SMN2 | Transfected ASO | 2′-MOE, mostly 25 nt; 80 nM | RT-PCR PSI, n=2 |
| Hua 2007 in vitro | HeLa nuclear extract/minigene RNA | Added ASO | 12–18-nt 2′-MOE phosphodiester | Gel-derived inclusion |
| Hua 2007 cellular | HEK293 minigene/endogenous | Electroporated ASO | Same; commonly 10 μM | RT-PCR inclusion |
| Patent walks | HEK293 minigene/endogenous; some SMA fibroblast assays | ASO | 12–18-nt 2′-MOE; assorted doses | Percent inclusion |
| POLR3A 2026 | EcR293, MO3.13, HOG mutant minigenes | dCas13Rx then ASO | 24-nt 2′-OMe or 16-nt alternating 2′-OMe/MOE | RT-PCR PSI; technical triplicates |

The independent experimental unit depends on the claim:

- For an **oligo-efficacy** claim: one ASO molecule in one assay condition.
- For a **position** claim: one target interval, with shifted/length variants nested within it.
- For a general biological claim across loci: one independently tested gene/exon. Here the dense matched dataset has **one locus, SMN2 exon 7**.

### 5. Can discordance identify steric interference versus other causes?

No. **VERIFIED-OPENED plus design inference.**

A dCas13 intervention changes far more than target position:

- A 22/25-nt RNA spacer is presented by a large dCas13 protein; a 12–25-nt chemically modified ASO is not.
- The protein–RNA complex and ASO have different footprints, affinities, kinetics, subcellular delivery and concentrations.
- Guides are continuously expressed; ASOs are pulsed by transfection or electroporation.
- SpliceRUSH measures a reporter/FACS enrichment score; historical studies measure gel-derived PSI or percent inclusion.
- The reporter and endogenous transcript differ in transcriptional context and higher-order RNA structure.
- Nearby ASOs differ in length and sequence composition; they are not position-only interventions.
- Stable spliceosomal complexes may resist either modality differently.

Hua’s within-ASO cross-assay discordance already shows that changing assay context can reverse or alter an apparent positional effect. POLR3A likewise concludes that chemistry, length and sequence require systematic analysis.

Accordingly:

- Concordance would show only that one modality has some predictive value for another.
- Discordance could not uniquely assign causality to RNA position, chemistry, binding affinity, delivery, steric footprint, reporter context, or measurement scale.
- No retrospective statistical adjustment can identify those mechanisms because modality is perfectly confounded with all of them.

### 6. What novel hypothesis could existing data actually falsify?

The strongest defensible hypothesis is narrower:

> Within the same SMN2 assay context and chemistry class, target-region identity explains more ASO outcome variance than length/one-nucleotide sequence shifts, and the resulting region ranking predicts SpliceRUSH sign out of sample.

This can be tested with the patent’s repeated-length designs at shared starts and then evaluated against the SpliceRUSH profile. **VERIFIED-OPENED feasibility; hypothesis proposed here.**

However, it would test **candidate-ranking portability**, not “whether the landscape belongs to position or oligonucleotide.” Its falsification criterion would be:

- zero or reversed held-out sign/rank concordance after conditioning on distance to splice sites; or
- within-position variation among ASO lengths/shifts as large as or larger than between-position variation.

There is no clean existing independent validation set:

- Recinos already tested three regions and six active ASOs.
- [POLR3A 2026](https://pubmed.ncbi.nlm.nih.gov/41732205/) tested only **two guide-selected intronic regions**, then four corresponding active ASOs: two 24-nt 2′-OMe molecules and two 16-nt mixed 2′-OMe/MOE molecules. It used technical triplicates and mutant minigenes; there were no guide-selected negative regions. **VERIFIED-OPENED.**
- The founding CasRx studies used only a few guides per target rather than matched ASO walks. **SNIPPET-ONLY for the exact guide count.**
- Dense SSO walks exist, but generally lack a matched dCas13 map and use heterogeneous chemistry, doses, genes and readouts. **VERIFIED-OPENED for the SMN2 examples; no exhaustive negative search can prove nonexistence.**
- A 2026 AACR abstract reports a PD-1 ASO derived from a dCas13-screened region, but it is unpublished single-region evidence rather than a positional comparison. **SNIPPET-ONLY.**

### 7. Is the 115-position denominator verified?

**No—refuted as stated.**

The number appears to have been obtained by treating a broad coordinate span as if every nucleotide supplied an independent matched ASO outcome. My reconstruction gives:

- **84** targeted patent ASOs with quantitative values.
- **51** unique target-start coordinates.
- **84** distinct target intervals.
- **100** nucleotide coordinates covered by at least one quantitative ASO interval.
- **1** dense biological locus.
- **0** set of 115 independently measured matched positions.

Adding Hua 2007 does not produce 132 independent ASOs because the patent and Hua materials overlap scientifically and likely experimentally; at minimum they share investigators, locus, chemistry and many target regions. Exact molecule-level deduplication between every Hua oligo and patent entry would require a formal sequence join, but simple addition is invalid. **VERIFIED-OPENED for overlap in authors/design; exact cross-source duplicate count UNVERIFIED.**

The effective denominator for modality concordance is therefore at most **84 patent target intervals**, with strong local dependence, plus figure-derived Hua measurements that are neither independent nor assay-matched. For a general claim, the locus-level denominator remains **n=1**.

## Decisive prior art

1. **Recinos et al. 2024 itself** already compares selected gRNAs with published ASO effects, translates three screen-nominated regions to six active 2′-MOE ASOs, and concludes that the identified regions can be targeted with ASOs. **VERIFIED-OPENED.**

2. **Hua et al. 2007** already establishes that one-nucleotide shifts and oligo length materially change efficacy and that assay context can reverse effects. This directly weakens the premise of a position-only landscape. **VERIFIED-OPENED.**

3. **POLR3A 2026** states the exact translational uncertainty—whether a matching ASO can reproduce gRNA interference—and experimentally tests it at two regions, two exons, three cell lines, two ASO lengths and two chemistry formats. It is small but very close prior art. **VERIFIED-OPENED.**

Thus the remaining novelty is merely a larger retrospective correlation at one over-studied locus, not a newly identifiable mechanism.

## If anything survives: the smallest test and decisive falsification criterion

A two-day feasibility audit could survive as a **benchmark**, not as direction D4:

1. Extract the 84 targeted patent ASOs and their assay-specific values.
2. Join their exact intervals to SpliceRUSH 22/25-nt guides.
3. Predefine one patent context—preferably endogenous HEK293 SMN2—and do not pool it with minigene or fibroblast values.
4. Collapse overlapping ASOs into non-overlapping target-region clusters so the nominal n is not mistaken for independence.
5. Test held-out sign and rank prediction after matching on splice-site distance.
6. Use the three Recinos regions only as positive controls, not as independent validation.

Decisive falsification: **drop the direction** if concordance is absent after splice-site-distance matching, changes sign between minigene and endogenous assays, or fails leave-one-region-out validation. Even a positive result should be described only as “SpliceRUSH helps rank SMN2 ASO regions under these conditions.”

## What you could not verify

- **UNVERIFIED:** biological replicate numbers and uncertainty estimates for the large patent walk tables.
- **UNVERIFIED:** exact molecule-level duplication between all 48 Hua ASOs and all patent-family compounds.
- **UNVERIFIED:** a complete public corpus proving that no other matched Cas13/ASO positional dataset exists; targeted searches found no dense example.
- **SNIPPET-ONLY:** the PD-1 2026 conference abstract and several general reviews.
- **UNVERIFIED:** raw numerical extraction from every Hua gel figure; the article confirms the displayed percentages, but I did not digitize all panels.
- **INHERITED and not used decisively:** the earlier claim that all 27 SpliceRUSH forward citations contain no reanalysis.

## Recommendation

**Drop D4 as a primary project.**

The proposed biological dichotomy—RNA position versus oligonucleotide—is not identifiable from these data, the “115 positions” are not 115 interventions, the dense evidence comes from one locus, and the closest modality-transfer experiment is already in Recinos. At most, retain a small, explicitly non-mechanistic audit asking whether SpliceRUSH ranks historical SMN2 ASOs better than splice-site distance alone.
