# Off-target tradeoff audit

Date: 2026-11-22. Scope: bounded re-analysis of existing artifacts only; no genome scan, energy rerun, sealed-data read, or experimental inference.

## What was compared

F18, F14, and F10 use the same staged GENCODE v50 GRCh38 primary-assembly FASTA, matching GENCODE v50 primary-assembly GTF, and Bowtie index. The energy extension enumerates each complete Hamming ball through three substitutions, scores isolated target variants with IntaRNA 3.4.1, and exact-aligns only the union passing the 100x screen back to that same genome. The raw comparator also uses that reference/annotation pair. This is a genome-plus-gene-span analysis, not a transcriptome alignment: “transcript-compatible” means a genomic hit on the annotated gene strand, not that an expressed transcript or isoform contains the site.

Search assumptions differ by layer and must not be conflated:

- Raw Item 3: Bowtie 1 end-to-end `-a -v 3`, hence 0–3 substitutions for every length; both genomic strands are searched, then the primary count keeps overlaps on the annotated gene strand. No gaps/indels/bulges and no seed rule/best-stratum filter. BLAST is a separate audit (`blastn-short`, both strands, E=1000, dust off), not the headline counter.
- Energy layer: all unique length-specific variants at Hamming distance 0–3: F18 23,464, F14 10,690, F10 3,676. No seed rule, indels, or bulges. Passing variants are reverse-complemented and aligned exactly (`-a -v 0`). Thus all three allow three mismatches, but three mismatches represent 16.7%, 21.4%, and 30% of F18/F14/F10 respectively.
- J6/J3 is also substitution-only Hamming K=3 over GENCODE-v50 gene bodies (introns plus exons), correct gene strand, with no intergenic or splice-concatenated search. It is methodologically compatible but is not the source of the Item-3 sweep counts.

## Energy filters

For fold `f`, a variant passes when `dG_variant <= dG_on-target + RT ln(f)` at 310.15 K, with R=0.001987204 kcal mol^-1 K^-1. IntaRNA's best-interaction total `E` is used in kcal/mol (not raw `E_hybrid`). The on-target references are F18 -27.00, F14 -18.89, and F10 -12.80 kcal/mol, scored identically to every variant.

Therefore 1x means no weaker than that ASO's own modeled on-target dG (margin 0); it does **not** mean exact sequence and can admit non-identical variants. 10x permits an equilibrium weakening factor of ten, i.e. a +1.419155 kcal/mol margin. These are relative, ASO-specific cutoffs, not absolute dG thresholds. Ten-fold was predeclared as primary and 1/3/10/30/100x was the recorded sweep. The thermodynamic identity `RT ln(f)` justifies the conversion; it does not biologically validate 10x, and the unmodified RNA:RNA model is not calibrated for 2'-MOE/phosphorothioate ASOs.

## Complete existing threshold sweep

Counts below are `viable variants / exact genomic alignments / any-strand genes / transcript-compatible genes`; intended-target sequence/site/gene are retained.

| ASO | fold (margin kcal/mol) | counts |
|---|---:|---:|
| F18 | 1 (0.000) | 4 / 2 / 2 / 2 |
| F18 | 3 (0.677) | 15 / 2 / 2 / 2 |
| F18 | 10 (1.419) | 29 / 3 / 3 / 2 |
| F18 | 30 (2.096) | 60 / 9 / 9 / 5 |
| F18 | 100 (2.838) | 149 / 17 / 16 / 11 |
| F14 | 1 (0.000) | 1 / 53 / 45 / 19 |
| F14 | 3 (0.677) | 26 / 470 / 410 / 222 |
| F14 | 10 (1.419) | 64 / 910 / 773 / 421 |
| F14 | 30 (2.096) | 107 / 1,920 / 1,571 / 844 |
| F14 | 100 (2.838) | 223 / 4,145 / 2,965 / 1,671 |
| F10 | 1 (0.000) | 1 / 7,778 / 4,923 / 2,785 |
| F10 | 3 (0.677) | 7 / 35,200 / 14,446 / 9,325 |
| F10 | 10 (1.419) | 22 / 51,663 / 18,627 / 12,532 |
| F10 | 30 (2.096) | 47 / 260,331 / 35,498 / 27,746 |
| F10 | 100 (2.838) | 174 / 800,427 / 48,456 / 40,488 |

The 10x viable fractions are 29/23,464 = 0.00123594, 64/10,690 = 0.00598690, and 22/3,676 = 0.00598477. The 2/421/12,532 gene result is not a favorable-cutoff artifact: the same length ordering holds at every available relative threshold, including 1x (2/19/2,785).

## What is counted

An exact alignment is one genomic placement of a viable variant. Any-strand and transcript-compatible gene counts deduplicate GENCODE `gene`-span overlaps across all passing variants within ASO/cutoff. They are neither transcript counts nor isoform counts; intronic sites count, overlapping genes can make one site contribute to multiple genes, and many sites can collapse to one gene. Item 3 retained no site list, so site-to-transcript/isoform membership cannot be reconstructed from its aggregate tables. J3/J6 separately retains site, gene, and (when available) transcript identifiers.

## Length-only expectation

For an iid four-base genome of length `L`, expected placements within Hamming distance `m` are approximately `L * sum[j=0..m] C(k,j)3^j / 4^k`. With L=3.1e9 and m=3 this gives F18 about 1.06e3, F14 1.23e5, and F10 1.09e7 placements: F14/F18 about 117x and F10/F18 about 10,267x from length alone. Exact-match expectations are 0.045, 11.5, and 2,956. These are analytic baselines, not predictions of the observed GRCh38/gene-span counts; repeats, composition, overlapping variants, gene coverage, and strand filtering matter.

The raw Bowtie gene counts (1,518/37,713/71,148) and the 1x F10 result show that much of the ordering is already expected from combinatorics: even F10's exact target has 7,778 alignments and 2,785 compatible genes. Standard duplex thermodynamics adds a transparent ranking/filter over the Hamming ball and shows that modeled mismatch discrimination does not reverse the combinatorial burden at any recorded cutoff. It adds no measured expression, exposure, intracellular availability, splice activity, toxicity, or chemistry-aware binding evidence.

## Novelty verdict

**NOVELTY: NEGATIVE for a biological or methodological discovery.** Sequence length predicts the dominant direction, and relative unmodified-RNA duplex filtering does not overturn it. The useful contribution is a reproducible, cutoff-complete reconciliation of length-driven match abundance with a standard thermodynamic proxy for this exact F18/F14/F10 set. It does not establish that length or mismatch energetics are new, nor that F10/F14/F18 differ in biological off-target activity or safety.

Sources: `audit_tradeoff.py`, `README.md`, `item3_README.md`, `item3_energy_provenance.txt`, `item3_spec_provenance.txt`, `item3_software_versions.txt`, `item3_query_manifest.tsv`, `item3_energy_filtered_sweep.tsv`, and J6/J7/J8/J10 code/result briefs. Source sweep SHA-256: `bd9e5ff71f0b1010e6eaf2563156f73b2641d073f6d7ec1f5fc61ce5097d2e2c`.
