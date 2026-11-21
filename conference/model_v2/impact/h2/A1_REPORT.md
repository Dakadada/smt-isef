# H2 Amendment A1 report

## Reference

- FASTA: `/home/dashii/orcd/scratch/feng/gencode/v50/GRCh38.primary_assembly.genome.fa`
- FASTA size: 3151417447 bytes
- FAI SHA-256: `a2c323ea4cff34d7123ace4578f7e122b2d2f5a22f40dc23eb8b97d17723d169`
- Assembly/annotation: GRCh38 / GENCODE v50 (repo-documented J9/J3 reference).

## Check 1 — coordinate convention

- 0-based-half-open: AG 370/720 (51.389%); GT 345/720 (47.917%); both 0/720 (0.000%); strand flips 4/724 (excluded from threshold denominator).
- 1-based-inclusive: AG 718/720 (99.722%); GT 714/720 (99.167%); both 712/720 (98.889%); strand flips 4/724 (excluded from threshold denominator).

**PASS:** adopted `1-based-inclusive` (both ≥90%); `0-based-half-open` is <50%.
Strand flips were handled by inverting the lifted transcript strand and were excluded only from the convention threshold as specified.

## Check 2 — edit-distance reproduction

Definition fixed before examining agreement: the main-paper Methods define edit distance as Levenshtein distance (insertions, deletions, substitutions). SBOs were normalized U→T, reverse-complemented as DNA, and compared by the minimum Levenshtein distance over every exon-body substring. Background is distance >4 for 16–17 nt and >5 for ≥18 nt.
Sampling used seed 20261121; separate numeric/background proportional SBO strata, capped at 5 per SBO; iterative largest-remainder allocation and within-stratum random sampling.
- numeric: 90/100 exact agreements (90.0%): PASS against fixed ≥80% threshold.
- background: 100/100 exact agreements (100.0%): PASS against fixed ≥80% threshold.

**Overall: PASS**. Both Amendment A1 checks passed.

## Deviations

None.
