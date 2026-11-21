# H2b freeze (exploratory, post-negative; frozen 2026-11-21 BEFORE any site or association computed)

Authority: user instruction "keep going, don't stop" (twice) taken as go-ahead for the recommended Option 1 of H2B_PROTOCOL_DRAFT.md.
If the user objects, delete the h2b results; nothing else depends on them. Disclosures: H2 results (negative, D features) were seen; the
S4 numeric/background split (294/430) was seen; no site-level association has been seen. Not independent validation.

## Rows
Events with numeric exon-body edit distance (n=294 expected) AND non-missing RNAplex/RNAcofold dG. Others abstain, counted. Strand-flip rows kept, flagged.

## Site (fixed rule, differs from S4's Levenshtein search; disclosed)
Exon sequence = GRCh38 lifted interval (1-based inclusive, A1 convention), oriented to the exon strand. Target = reverse complement of the SBO.
Site = fixed-length window (len SBO) in the exon body with minimum Hamming distance to the target; ties -> 5'-most. No indels.
Diagnostic only (no gate): agreement of that Hamming minimum with S4 distance (equal / differs). If site Hamming min > 8 for a row, that row abstains.

## Accessibility features (the single new family)
RNA.pfl_fold_up, ulength 1, window 80, span 40, on exon plus 100 nt flank each side (genomic fetch, strand-oriented, capped by chromosome ends).
acc_mean, acc_min = mean and min per-nucleotide unpaired probability over the site. Nothing else added.

## Endpoint and models
E2 = |dPSI|. Ridge (alpha=1, features standardized in training fold), 10-fold shuffled-group array_split by SBO, seeds 1..20, OOF averaged.
Model B' = [rnaplex_dG, rnacofold_dG]. Model F = B' + acc_mean + acc_min. Primary statistic: delta = rho(F) - rho(B'), where rho = weighted Spearman
(Pearson of global average ranks, weight 1/n_events_of_SBO). Cluster bootstrap over SBOs, 2000, seed 1, percentile 95% CI, same estimand as point.
Sensitivities: no-DG992; cap-10 per SBO (seed 1); leave-one-SBO-out of delta (OOF reused, no refit). Descriptive: rho of A (edit distance alone), unweighted rho.
## Criteria
Positive: CI lower bound > 0 in primary AND no-DG992, >=40 SBOs contributing. Negative: otherwise. Abandon: <40 SBOs or accessibility unavailable. No change after viewing.
Range restriction (|dPSI| in (0.5,1]) attenuates rho; label as within-responder. Not specificity/risk. No lab data, no 3UP8, no sealed data.
