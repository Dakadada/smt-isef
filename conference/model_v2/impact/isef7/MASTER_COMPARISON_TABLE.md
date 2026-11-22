# Part III-B — F18/F14/F10 master comparison

All computational energies are **unmodified RNA:RNA proxies**, not calibrated 2'-MOE measurements, efficacy estimates, observed off-target activity, exposure, or safety. Empty evidence is written as `MISSING/BLOCKED`.

| Dimension | F18 | F14 | F10 | Evidence / boundary |
|---|---|---|---|---|
| Verified ASO sequence (5'->3') | `UCACUUUCAUAAUGCUGG` | `UUUCAUAAUGCUGG` | `AUAAUGCUGG` | Cross-record agreement in `m1m5/sequence_verification.tsv`. |
| Verified length | 18 nt | 14 nt | 10 nt | Same source. |
| Experimental chemistry | **MISSING/BLOCKED** | **MISSING/BLOCKED** | **MISSING/BLOCKED** | Item1's `RNA:RNA` is a modeling chemistry. `PRIOR_ART.md` identifies literature F18MOE as 2'-MOE but does not authenticate these three experimental materials. |
| Intended intron-7 register | +10..+27 | +10..+23 | +10..+19 | Reverse-complement register verified in `m1m5/sequence_verification.tsv`. |
| Predicted on-target energy: Item1 | IntaRNA -27.0; buffer-adjusted NN -24.71 kcal/mol | -18.89; -16.95 | -12.8; -11.11 | `conference/artifacts/item1_dg_raw.tsv`; **RNA:RNA proxy**. Item1 ranks F18 > F14 > F10 by more-negative energy. |
| Predicted perfect-match energy: M1+M5 | RNAduplex/fixed -27.9/-27.9 kcal/mol | -19.2/-19.1 | -12.8/-12.8 | `m1m5/README.md`; **RNA:RNA proxy**, method-specific baselines. |
| Match-site landscape | Raw genes 1,518; 10x energy-filtered genes 2 | 37,713; 421 | 71,148; 12,532 | `tradeoff_summary.tsv`; GENCODE v50 transcript-compatible gene spans. Predicted matches are not observed effects. |
| Mismatch sensitivity | Reference member for F10/F18 comparison; 207 designed variants | 133 designed variants; no confirmatory pairwise verdict | 75 designed variants; fixed-register relative single-edit penalty / F18 = 2.0999, cluster 95% CI 1.0770-2.2977 | `m1m5/README.md`. M1+M5 sol review `FIX-FIRST` -> fixes -> terra re-reviews; terminal-unpaired vs internal-1x1 distinction resolved. Internal-only fixed-register F10/F18 ratio 2.0544, cluster CI [1.5598, 2.4455]; all-edit 2.0999, [1.0770, 2.2977]. Exploratory unmodified-RNA proxy; ratio normalization by each ASO's perfect-match dG makes F10/F18 sensitive/unstable, and the result is not robust under RNAduplex re-optimization (cluster CI [0.9536, 2.2635]). |
| Context/accessibility | 3 accessible loci / 3 genes | 1,133 loci / 1,114 genes | 204,838 loci / 35,268 genes | `item3_spec_gated.tsv`, RNAplfold mean unpaired probability >=0.5; counts are concentration-invariant. Item3 adversarial review remains open. |
| Example occupancy proxy at 100 nM | `sum_theta_off` 3.00 | 1,132.98 | 148,952.13 | Same table; assumes free ASO equals total and omits abundance, competition, uptake, kinetics, and chemistry. |
| Experimental exon-7 outcome | **NOT AUTHORIZED/BLOCKED** | **NOT AUTHORIZED/BLOCKED** | **NOT AUTHORIZED/BLOCKED** | Excluded workbook and sealed `feng` were not read. No experimental ordering is imported. |
| POLR2H literature effects | Literature case named; effect detail **UNVERIFIED-FROM-REPO** | Literature case named; effect detail **UNVERIFIED-FROM-REPO** | Literature case named; effect detail **UNVERIFIED-FROM-REPO** | `PRIOR_ART.md` does not name POLR2H. Integration plan labels POLR2H exon 2 a published case study, not model validation. Literature, not ours. |
| GTEx tissue expression | **BLOCKED** | **BLOCKED** | **BLOCKED** | `m7/M7_BLOCKED.md`: no local GTEx file and no item3 gene-ID lists. No expressed-gene counts were produced. |
| Evidence strength | Verified sequence/register; exploratory proxy modeling; unreviewed item3 context | Same | Same | No row supplies biological specificity, efficacy, exposure, toxicity, or therapeutic performance. |
| Missing data | Authenticated chemistry; site-gene list; GTEx join; transcript/isoform expression; exposure; outcome-linked tested universe | Same | Same | Also missing independent experimental validation and final review closure. |

The apparent increase in predicted match burden as length shortens is a **supported computational comparison within these artifacts**, not evidence of toxicity or therapeutic inferiority/superiority.
