# M7 GTEx v10 expression-context results

## Descriptive summary

| Filter | ASO | Site-genes | GTEx matched | CNS >=1 TPM | CNS >=5 TPM | Any non-CNS >=1 TPM | Any non-CNS >=5 TPM |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1x | F18 | 2 | 2 | 2 | 1 | 2 | 2 |
| 1x | F14 | 19 | 16 | 9 | 4 | 14 | 7 |
| 1x | F10 | 2781 | 2279 | 1323 | 993 | 1805 | 1382 |
| 10x | F18 | 2 | 2 | 2 | 1 | 2 | 2 |
| 10x | F14 | 421 | 352 | 217 | 155 | 286 | 215 |
| 10x | F10 | 12520 | 9805 | 5978 | 4493 | 8006 | 6332 |

Fractions relative to matched genes and the declared cross-ASO background are in `m7_gene_expression_summary.tsv`.

## Tissue definition

CNS columns (exact GTEx GCT header names):
- `Brain_Amygdala`
- `Brain_Anterior_cingulate_cortex_BA24`
- `Brain_Caudate_basal_ganglia`
- `Brain_Cerebellar_Hemisphere`
- `Brain_Cerebellum`
- `Brain_Cortex`
- `Brain_Frontal_Cortex_BA9`
- `Brain_Hippocampus`
- `Brain_Hypothalamus`
- `Brain_Nucleus_accumbens_basal_ganglia`
- `Brain_Putamen_basal_ganglia`
- `Brain_Spinal_cord_cervical_c-1`
- `Brain_Substantia_nigra`

Non-CNS means any remaining GTEx tissue column; the statistic uses the maximum tissue median TPM.

## POLR2H literature case

POLR2H (`ENSG00000163882.10`) is **literature-only**. Its maximum CNS median TPM is 48.8568; no measured effect is assigned here.

## Join/QC

- GTEx: 59,033 genes x 68 tissues; suffix-removal collisions: 0.
- J3 rows streamed with projection: 11,002,701; GRCh38 / GENCODE v50 enforced.
- Source versioned IDs are retained; only separate base IDs are joined. Unmatched IDs retain null expression.
- J3 is a gene-body, transcript-compatible-strand universe; site presence does not establish isoform membership.

## Interpretation fence

**gene expression != isoform expression != site presence != drug exposure != off-target activity != toxicity.** GTEx is descriptive adult bulk-tissue context and cannot establish uptake, accessibility, binding, splice modulation, adverse effect, or safety.

No claim is made that F10 is safer or riskier than F14 or F18.
