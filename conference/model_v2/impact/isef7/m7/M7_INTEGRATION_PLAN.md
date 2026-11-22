> **CURRENT STATUS — EXECUTED 2026-11-22.** User-authorized GTEx v10 download and bounded join completed; see `M7_RESULTS.md` and `provenance.json`. The plan below is retained as historical planning text.

# M7 expression-context integration plan

Historical status (SUPERSEDED): **BOUNDEDLY FEASIBLE, NOT EXECUTED.** The prior `M7_BLOCKED.md` conclusion was correct for aggregate Item-3/J10 tables, but a validated local J3/J6-derived site universe supplies the missing site-to-gene mapping. The remaining external input is Adult GTEx v10 gene-median TPM.

## Inputs and bounded evidence

1. **Expression:** official GTEx Portal file `GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz`, approximately 8.4 MB as reported by the portal. Official URL to use when downloads are authorized:
   `https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz`
   Destination: `conference/model_v2/data/external/gtex_v10/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz`.
   Network download was prohibited in this audit. On arrival, record the actual byte count, retrieval UTC time, final resolved official URL, HTTP metadata if available, and `sha256sum`; never prefill or guess the SHA-256. Retain the compressed source unchanged and add a small provenance manifest.
2. **Sites and genes:** `/home/dashii/orcd/scratch/feng/model_v2/j3_genome_v1/j3_shardNNNN_of0256.parquet`, the validated J3 output derived from J6. A schema/head-only check of the specifically named shard `j3_shard0000_of0256.parquet` found 43,317 rows and fields including `site_id`, `aso_id`, versioned `gene_id`, `gene_name`, coordinates, strand, mismatch count, `assembly=GRCh38`, and `annotation=GENCODE v50`. Example IDs include `ENSG00000296732.1`. The documented complete universe is 11,002,701 rows.
3. **Context cross-check:** named merged J7 v2 file `/home/dashii/orcd/scratch/feng/model_v2/j7_context_v2/shards/j7_context.parquet` exists with 11,002,701 rows and carries `site_id` plus `gene_id`; it is a sidecar, not the preferred source for ASO/coordinate/mismatch fields.
4. **Not a site-gene source:** `/home/dashii/orcd/scratch/feng/model_v2/j10_offtarget_v2/j10_profile.parquet` exists but is a 2,292-row aggregate table without `site_id` or `gene_id`. J10 JSON retains only selected SMN rows. Item-3 gene tables are also aggregate-only.

No new genome-wide computation is required: the join can stream the already computed J3 Parquet shards. Before any future execution, require the J3 run/source commitment and all expected shard `.done` hashes to pass the existing validation gate; do not treat file presence alone as validation.

## Provenance-preserving join

1. Acquire the official GTEx file under explicit network authorization; hash before decompression. Parse the GCT metadata/header and retain tissue column names exactly.
2. Confirm GTEx gene identifiers and release metadata from the file itself. Normalize only for joining by splitting the Ensembl version suffix into separate `gene_id_versioned` and `gene_id_base` columns on both sources. Never overwrite source IDs. Report duplicate/collision counts after suffix removal; if multiple GTEx rows map to one base ID, stop rather than average silently.
3. Stream only required J3 columns (`site_id`, `aso_id`, `gene_id`, `gene_name`, coordinates, strand, mismatch count, assembly, annotation, channel status fields if used) in small Arrow batches. Do not rescan genome sequence and do not materialize an uncontrolled all-column copy.
4. Left-join each site to GTEx by base Ensembl gene ID, retaining source versioned IDs and an explicit `expression_join_status` (`matched`, `unmatched_site_gene`, `ambiguous_gtEx_id`). Missing expression stays null, never zero.
5. Emit a new versioned output directory only. Recommended bounded products: (a) one site-level Parquet preserving the original site key plus GTEx tissue medians; (b) an ASO/gene/tissue summary that first deduplicates `(aso_id,gene_id,tissue)` so sites do not multiply gene expression; (c) QC TSV/JSON with source hashes, row/match/null/collision counts, schema, software versions, parameters, and source commitments.
6. Keep denominator choices explicit. Report site-weighted and unique-gene summaries separately; do not call either “risk.” Transcript/isoform expression cannot be inferred from gene-median TPM, and gene-body sites may be intronic or absent from a particular isoform.
7. Validate with fixed invariants before interpretation: output site rows equal input site rows; no duplicate `site_id`; ASO/site/gene counts reconcile to J3; assembly/annotation are uniformly GRCh38/GENCODE v50; unmatched and ambiguous counts are nonzero-capable and reported; a small manually inspected sample preserves IDs/coordinates.

## Interpretation fence

GTEx gene-median TPM is descriptive adult tissue expression. Expression does not establish tissue exposure to the ASO, cellular uptake, endosomal escape, nuclear concentration, site accessibility, duplex formation, splice modulation, off-target activity, adverse effect, or toxicity. The M7 result may prioritize predicted site-bearing genes by expression context; it cannot convert predicted matches into biological off-targets or safety evidence.

Historical decision (SUPERSEDED): **ADVANCE a future bounded join only after the official GTEx bytes and SHA-256 are recorded and the existing J3 shard commitments pass. No download or join was performed here.**
