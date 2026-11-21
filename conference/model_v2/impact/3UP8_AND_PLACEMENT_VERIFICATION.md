# 3UP8 and placement verification (remains BLOCKED)

Decision (user, 2026-11-21): 3UP8 stays excluded from any analysis that needs verified target placement. No placement
is inferred from a plausible sequence match. SMN1 and SMN2 are never merged. F18, F14 and F10 continue wherever their own
inputs are verified.

## Why it is blocked
- 3UP8's binding location is not authenticated in the repository.
- SMN coordinates in the repo are derived, not confirmed against a GTF (`BASELINE_INVENTORY.md`).
- SMN1 and SMN2 paralogs differ by few bases. A sequence match alone cannot tell them apart.
- A guessed position would silently corrupt every placement-dependent feature (accessibility window, splice-site distance, mismatch pattern).

## Evidence needed, and where it must come from
| Needed | Acceptable source |
|---|---|
| Exact ASO sequence 5'-3', length, chemistry, backbone | Vendor synthesis record or lab oligo sheet |
| Intended strand and target transcript | Lab design document or the publication describing it |
| Binding coordinates (start, end, strand) on a named assembly | Lab or publication, then independently reproduced by alignment |
| Reference mapping | Assembly version, transcript IDs (SMN1 vs SMN2), GTF release, FASTA with full-file hash (J9 currently authenticates by path/size/mtime/FAI SHA only) |
| Paralog specificity | Alignment showing which positions distinguish SMN1 from SMN2 and the number of full-length hits in each |
| Human confirmation | A named person signs off the placement in a committed file |

## Rules while blocked
- 3UP8 rows get an explicit `placement_status = UNVERIFIED` and are excluded from placement-dependent features,
  baselines and rankings. They are not imputed or dropped silently. Counts of excluded rows are reported.
- Features for F18, F14 and F10 are used only if their sequence, strand, coordinates and reference are verified by the same table above.
- No claim about 3UP8 efficacy, binding or mechanism in any report.
