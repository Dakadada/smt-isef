# ISEF7 bounded tradeoff audit

This directory contains one small, deterministic aggregation script and its outputs. It reuses existing Item-3 artifacts; it performs no genome scan, energy scoring, model fit, sealed-data read, or wet-lab analysis.

Run:

```bash
/home/dashii/orcd/pool/feng-env/bin/python conference/model_v2/impact/isef7/audit_tradeoff.py --self-test
/home/dashii/orcd/pool/feng-env/bin/python conference/model_v2/impact/isef7/audit_tradeoff.py
```

Outputs:

- `mismatch_energy_summary.tsv`: complete ≤3-substitution variant universe by ASO and mismatch count; no-duplex count, median ΔΔG, and 10×-viable fraction.
- `tradeoff_summary.tsv`: 1×/10× energy-filtered exact alignments and transcript-compatible genes plus raw Bowtie-v3 genes.
- `provenance.json`: direct SHA-256 hashes for inputs, the aggregation script, and both output TSVs; generation worktree state; parameters; seed; and limitations.

Retrospective/exploratory descriptive headline: the 10× viable-variant fraction is about 0.00124/0.00599/0.00598 for F18/F14/F10, while energy-filtered gene counts are 2/421/12,532. Under this unmodified-RNA proxy, F10 does not show mismatch discrimination sufficient to offset its much greater match abundance. This aggregation is not a hypothesis test.

Do not interpret this as observed off-target activity, FPR, safety, exposure, or calibrated 2′-MOE binding. The 1× set can include non-identical variants whose predicted energy is no weaker than the intended target; it is an energy-filtered set, not always a pure exact-sequence count.

M7 is **DONE—DESCRIPTIVE**: GTEx v10 was joined to J3 site genes (`m7/M7_RESULTS.md`). F18/F14/F10 have 1× matched counts 2/16/2,279 and CNS>=1 TPM counts 2/9/1,323; at 10×, 2/352/9,805 and 2/217/5,978. The 9,805 GTEx-matched genes versus 12,532 transcript-compatible genes reflect unmatched IDs: "Source versioned IDs are retained; only separate base IDs are joined. Unmatched IDs retain null expression." Gene expression != isoform expression != site presence != drug exposure != off-target activity != toxicity; no safety claim.
