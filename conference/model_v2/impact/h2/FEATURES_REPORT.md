# H2 feature build report

Feature-only build under the frozen H2 specification; no outcome, label-derived, association, or model computation was performed.

## Build

- Rows: 724 (one per S4 event).
- Coordinates: GRCh38, A1-adopted source reading (1-based inclusive); output is 1-based inclusive.
- FASTA access: indexed random slices only through the existing `.fai`.
- Thread environment: OPENBLAS/OMP/MKL/NUMEXPR/VECLIB each pinned to 1.
- MaxEntScan availability check: both `score3.pl` and `score5.pl` must be on PATH; unavailable, so both frozen optional features were dropped.

## Availability, missingness, and timing

| feature | available | missing | compute seconds |
|---|---:|---:|---:|
| rnaplex_dG | yes | 7 | 0.000000 |
| rnacofold_dG | yes | 7 | 0.000000 |
| log10_exon_length | yes | 0 | 0.000654 |
| exon_gc_fraction | yes | 0 | 0.226061 |
| upstream_50nt_gc_fraction | yes | 0 | 0.161212 |
| downstream_50nt_gc_fraction | yes | 0 | 0.139197 |
| rnafold_3ss_mfe | yes | 0 | 4.415191 |
| rnafold_5ss_mfe | yes | 0 | 4.358238 |
| maxentscan_3ss_score | no | NA | 0.000000 |
| maxentscan_5ss_score | no | NA | 0.000000 |

- Total wall time: 9.447935 seconds.

## Sanity examples

First three rows in source order; feature values only (no identifiers, coordinates, or outcomes).

| rnaplex_dG | rnacofold_dG | log10_exon_length | exon_gc_fraction | upstream_50nt_gc_fraction | downstream_50nt_gc_fraction | rnafold_3ss_mfe | rnafold_5ss_mfe |
|---|---|---|---|---|---|---|---|
| -23.70000076 | -4.76953125 | 2.255272505 | 0.5333333333 | 0.42 | 0.54 | -21.29999924 | -27.5 |
| -19.10000038 | -5.19140625 | 2.021189299 | 0.419047619 | 0.32 | 0.28 | -21 | -12.19999981 |
| -17.79999924 | -4.44921875 | 2.021189299 | 0.3142857143 | 0.3 | 0.42 | -12.60000038 | -13.69999981 |

## Unavailable frozen features

- MaxEntScan 3′ score: unavailable; dropped.
- MaxEntScan 5′ score: unavailable; dropped.
- No substitute features were added.
