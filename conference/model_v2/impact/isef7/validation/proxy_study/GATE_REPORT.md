# Proxy-validation study: Step 1 data-adequacy gate

**Verdict: FAIL — STOP. Do not score and do not run ViennaRNA.**

Checked: 2026-11-28. This report applies the frozen gate in
`SCIENTIFIC_GO_NO_GO.md` Section E without changing it: at least one published,
openly accessible within-series dataset must have one chemistry, one target,
at least 15 independent sequence-matched variants, and trustworthy measured
duplex Tm or ΔG values. No audited candidate satisfies all criteria at once.

## Criterion-by-criterion verdict

| Frozen criterion | Verdict | Evidence |
|---|---|---|
| Published | PASS for individual candidates | Banerjee et al. is a 2020 *Nucleic Acids Research* article (DOI [10.1093/nar/gkaa572](https://doi.org/10.1093/nar/gkaa572)); its 2021 correction is DOI [10.1093/nar/gkab780](https://doi.org/10.1093/nar/gkab780). Freier and Altmann is a 1997 *NAR* article ([PMC147101](https://pmc.ncbi.nlm.nih.gov/articles/PMC147101/)). You et al. is a 2006 *NAR* article ([PMC1456327](https://pmc.ncbi.nlm.nih.gov/articles/PMC1456327/)). |
| Open-access, extractable measured values | PASS for Banerjee and You | Banerjee's corrected Table 1 is available in the open correction and gives RNA sequences plus measured ΔH°, TΔS°, ΔG°37, and Tm ([PMC8561253](https://pmc.ncbi.nlm.nih.gov/articles/PMC8561253/)). You Table 1 openly supplies Tm for matched and mismatched duplexes in multiple modification-pattern columns ([article PDF](https://pmc.ncbi.nlm.nih.gov/articles/PMC1456327/bin/gkl175.pdf)). |
| One chemistry | PASS for a Banerjee-only arm | All 38 Banerjee measurements are complementary RNA/DNA hybrid duplexes in 100 mM NaCl. This is one experimental duplex chemistry. It is **DNA:RNA, not 2'-MOE:RNA**. It can therefore test only whether an unmodified proxy preserves ordinal sequence ranking in this proxy system; it cannot calibrate or validate 2'-MOE energetics. |
| One target | **FAIL** | Banerjee Table 1 contains 38 different RNA oligomer sequences, each with its own complementary DNA oligomer; the paper explicitly describes “the RNA oligomers of Table 1 and their complementary DNA oligomers” ([main article](https://doi.org/10.1093/nar/gkaa572)). Thus the 38 measurements are not variants against one fixed target sequence. In You Table 1, the nominal 16-entry grid is the full X•Y base-pair grid: changing Y changes the target at the test site. Holding one target Y fixed leaves only four X entries, not 15 ([PMC1456327 Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC1456327/)). |
| At least 15 independent sequence-matched variants within that one-target series | **FAIL** | Banerjee has 38 measured sequence/complement pairs but zero qualifying fixed-target series of at least 15. You has at most four probe variants for any fixed target-base identity in a sequence set. Freier and Altmann reports Tm values for six unmodified DNA sequences against their RNA complements and chemistry summaries/ΔTm-per-substitution comparisons, not a qualifying one-target series of at least 15 ([article](https://academic.oup.com/nar/article/25/22/4429/2359104)). |
| Trustworthy transcription | NOT REACHED for a qualifying set | The corrected Banerjee table is authoritative and extractable, but transcribing it cannot repair the failed one-target criterion. No values were copied into a benchmark dataset after the gate failed. |

## Candidate audit

### Banerjee et al. 2020 plus correction — closest candidate, but fails

- **What is verified:** 38 measured RNA/DNA hybrids; RNA sequences and measured
  thermodynamic values are printed in corrected Table 1; 100 mM NaCl; open
  article and correction.
- **Why it fails:** the 38 rows are different RNA targets paired with their
  respective complementary DNA strands. Pooling them would silently delete the
  frozen “one target” restriction.
- **Chemistry caveat:** RNA/DNA hybrid is a DNA:RNA proxy, not 2'-MOE. Even if a
  qualifying series existed, a GO could be **ordinal-only** and would not be a
  2'-MOE calibration or an absolute-ΔG claim.

Sources: [main article](https://doi.org/10.1093/nar/gkaa572), [open correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC8561253/), [correction DOI](https://doi.org/10.1093/nar/gkab780).

### You et al. 2006 — values accessible, fixed-target count too small

Table 1 has 16 X•Y combinations per modification pattern, but it varies both
sides of the central base pair. For one fixed target-base identity (one Y), only
four probe identities (X) remain. It therefore cannot supply at least 15
variants against one target. Combining columns would also mix modification
patterns, violating one chemistry.

Source: [PMC1456327](https://pmc.ncbi.nlm.nih.gov/articles/PMC1456327/).

### Freier and Altmann 1997 — open review/compilation, not a qualifying series

The open paper surveys more than 200 modifications, but its accessible tables
compare multiple chemistries and report only six unmodified DNA sequences in
the sequence table relevant here. It does not expose one chemistry/one target/
at least 15 sequence-matched measured variants.

Source: [PMC147101](https://pmc.ncbi.nlm.nih.gov/articles/PMC147101/).

### Sugimoto et al. 1995 — not openly extractable here and not one target

The publisher page identifies an experimental multi-sequence RNA/DNA NN study,
but the full article and supplements were access-restricted in this check. The
accessible record describes many distinct hybrid sequences rather than at least
15 variants of one fixed target. Values remain **UNVERIFIED** and were not
transcribed.

Source: [publisher record](https://pubs.acs.org/doi/10.1021/bi00035a029).

## Frozen downstream decision rules (unchanged; not evaluated)

- **GO:** GC/length-partialled Spearman ρ ≥ **0.6** and significant.
- **STOP / NEGATIVE:** partialled ρ ≤ **0.3**, not significant, or lost after
  controlling for GC.

No correlation was computed. Because the data-adequacy gate failed, these
thresholds remain preregistered but unevaluated.

## Required action

**STOP the proxy-validation computation and report the existing negative/methods
audit only.** Do not create `dataset.tsv`, score candidates, or run ViennaRNA.
A future restart would require a newly located published open dataset that
already satisfies the unchanged one-chemistry, one-fixed-target, ≥15-variant
gate; it must not be rescued by pooling targets or chemistries.
