# Part III-C — translational statement classification

Classification is limited to repository evidence. `UNVERIFIED-FROM-REPO` means the repository does not contain enough source detail to support the statement, even if it may be true elsewhere.

| Statement | Class | Repository basis / boundary |
|---|---|---|
| F18MOE is a 2'-MOE splice-switching ASO directed at SMN2 ISS-N1. | established-literature | Owner-supplied literature summary in `impact/PRIOR_ART.md:31-38`; full supplements were not audited. |
| Shortening this ASO family has been reported to reduce off-target splicing. | established-literature | `PRIOR_ART.md:35-38,125-128`; literature result, not this project's observation. |
| Chemistry can affect hybridization-mediated off-target effects. | established-literature | `PRIOR_ART.md:31-38,105-113,125-128`. |
| Complementarity-only screening is insufficient to predict observed splice effects. | established-literature | Holgersen and Scharner summaries in `PRIOR_ART.md:49-62,105-113`; denominators and generalization remain constrained. |
| In these computational artifacts, shorter F18->F14->F10 sequences have progressively more predicted transcript-compatible match genes. | supported-inference | `tradeoff_summary.tsv`: raw genes 1,518/37,713/71,148 and 10x energy-filtered genes 2/421/12,532. This is a model-derived landscape, not biology. |
| F10 has a disproportionate relative single-edit energy penalty versus F18 in the fixed-register proxy. | unsupported/artifact | M1+M5 sol review `FIX-FIRST` -> fixes -> terra re-reviews; terminal-unpaired vs internal-1x1 distinction resolved. Exploratory unmodified-RNA proxy: all-edit ratio 2.0999, cluster CI [1.0770, 2.2977]; internal-only ratio 2.0544, cluster CI [1.5598, 2.4455] (`m1m5/README.md`). The ratio is a normalization (denominator) artifact; the absolute ratio is <1, so this is not a mismatch-discrimination result. |
| RNA accessibility may help prioritize which predicted sites merit experimental follow-up. | speculation | `PRIOR_ART.md:142-153` states this as proposed Hypothesis G; item3 accessibility is not outcome-validated. |
| GTEx CNS expression identifies biologically active off-target sites for these ASOs. | unsupported | M7 is **DONE—DESCRIPTIVE** (GTEx v10 joined to J3 site genes); expression != exposure != toxicity and the join does not establish isoform expression, site presence, binding, or effect. |
| POLR2H exon 2 validates this prediction pipeline. | unsupported | `ISEF_1_TO_7_CLAIM_AUDIT.md:13`; it is a published case study, not a preregistered independent validation. Specific effects are **UNVERIFIED-FROM-REPO** because `PRIOR_ART.md` does not name POLR2H. |
| The three candidates' experimental exon-7 outcomes establish an efficacy ranking. | unsupported | Outcomes are **NOT AUTHORIZED/BLOCKED** for this deliverable; no excluded workbook or sealed `feng` evidence was used. |
| Any candidate is safe, less toxic, better-penetrating, or therapeutically superior. | unsupported | No repository evidence in scope measures clinical safety, toxicity, penetration/exposure, or therapeutic superiority; computational match/energy proxies cannot establish them. |

These classifications do not convert exploratory computational outputs into biological or clinical claims.
