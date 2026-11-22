# M7 tissue-expression join — BLOCKED

Status: **BLOCKED; no expression join or expressed-site-gene counts were produced.**

## Bounded inventory

| Resource | What is present | Location / evidence | Consequence |
|---|---|---|---|
| Genome annotation | GRCh38 / GENCODE v50 primary-assembly GTF, 124,650,284 bytes | `/home/dashii/orcd/scratch/feng/gencode/v50/gencode.v50.primary_assembly.annotation.gtf.gz`; `conference/artifacts/item3_energy_provenance.txt` | Item3 gene overlaps use GENCODE v50 gene spans. |
| Genome sequence | GRCh38 primary-assembly FASTA, 3,151,417,447 bytes | `/home/dashii/orcd/scratch/feng/gencode/v50/GRCh38.primary_assembly.genome.fa`; same provenance | Annotation support only; no genome computation was run here. |
| Prospective manifests | J2 phase-1/phase-2 loci (GENCODE v50 canonical protein-coding transcript universe) | `conference/model_v2/manifests/j2_loci_phase{1,2}.tsv`; `j7_context_features.py:1-8` | Transcript-aware context exists, but it is not expression. |
| Local expression resource | **MISSING** | No GTEx, TPM, or transcriptome-wide expression resource was found in the bounded `j5`, `j7`, `j10_*`, `manifests/`, `data/`, or `conference/artifacts/item3_*` inventory. `item3_spec_provenance.txt:8` says expression is unavailable. | No CNS/non-CNS expression classification. |
| Item3 predicted-site gene IDs | **MISSING** | `item3_gene_counts.tsv` and `item3_energy_filtered_sweep.tsv` contain aggregate gene counts only. `item3_energy_variant_scores.tsv` contains variant energies, not genomic gene IDs. | Even with GTEx, the requested gene-ID join cannot be performed from the named outputs. |
| Item3 aggregate landscape | Present | Raw transcript-compatible genes F18/F14/F10 = 1,518/37,713/71,148; 10x energy-filtered genes = 2/421/12,532 (`tradeoff_summary.tsv`). | Counts are not substitutable for gene lists. |

The scoped code also defines scratch defaults for J10 parquet outputs, but no GTEx path or GTEx cache is referenced. No broad scratch/pool traversal was performed.

## Exact bounded GTEx input requested

- Required site-to-gene input: one table for each ASO (F18/F14/F10), with columns **site/locus ID**, **versioned Ensembl gene ID**, **assembly + annotation version** (e.g., GRCh38/GENCODE vN), **transcript-compatible status** (Y/N, where Y means the site is present in the annotated transcript sequence used for the site call and N means it is not), and **mismatch/threshold class** that qualifies the site (the prespecified class, not a post hoc label).
- Locus-to-gene aggregation rule: dedupe unit = gene; a locus overlapping multiple genes contributes once to each overlapping versioned Ensembl gene ID, while multiple loci and multi-isoform hits for the same gene count once. Retain the row-level locus, isoform, compatibility, and class details; isoforms do not become separate genes.
- Version: **Adult GTEx Analysis V10**, RNA-SeQC v2.4.2, gene-level median TPM by tissue.
- File: `GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz`.
- Official portal listing: <https://gtexportal.org/home/datasets/>.
- Official public-bucket object attempted: <https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz>.
- Portal-advertised compressed size: **8.4 MB** (below the 50 MB limit).
- Local fetch result: **FAILED before transfer** (`Could not resolve host: storage.googleapis.com`); no partial file exists.
- SHA-256: **BLOCKED/MISSING** until a successful download; never guessed.
- Annotation caveat: GTEx v10 uses a GENCODE v39 collapsed gene model, whereas item3 uses GENCODE v50. A future join must normalize versioned Ensembl gene IDs and report matched, unmatched, and ambiguous IDs; it must not silently equate changed annotations.

## Planned summary, once both blockers are supplied

For each F18/F14/F10 table, report the deduplicated gene count and denominator with median TPM `>=1` and `>=5` in (a) any CNS tissue column (all `Brain - *` columns plus `Spinal cord (cervical c-1)`) and (b) a declared non-CNS summary. The primary threshold is **1 TPM** and **5 TPM** is sensitivity. The non-CNS summary must be defined before viewing results (proposed: maximum median TPM across all non-CNS tissues, matching the “expressed in any tissue” CNS rule).

**Interpretation fence:** gene expression != isoform expression != predicted site presence != in-vivo exposure != toxicity. GTEx bulk gene medians cannot establish which transcript carries a site or whether an ASO reaches, binds, perturbs, or harms a tissue.

POLR2H exon 2 is listed only as a **literature case**, not our result or a validation set (`conference/model_v2/impact/ISEF_1_TO_7_INTEGRATION_PLAN.md:13`). `PRIOR_ART.md` does not name POLR2H or provide a gene-level effect value, so any more specific POLR2H claim is **UNVERIFIED-FROM-REPO**.
