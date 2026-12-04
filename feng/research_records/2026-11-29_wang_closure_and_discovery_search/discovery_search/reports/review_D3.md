# Reviewer identity

Independent adversarial reviewer, `claude-opus-4-8`, 2026-11-29. Did not write the proposal. Assigned: **D3 — splicing-MPRA error budget / cross-laboratory concordance (OpenSplice vs COMPASS on 30 shared exons)**. Read in full: `synthesis.md`; D3-relevant sections of `scout_B.md`, `scout_C.md` (C2), `scout_A.md`. Work dir `work_RD3` was empty (no prior state to inherit). Did **not** download the 425 MB OpenSplice master table (per rules and per instruction).

# VERDICT: SURVIVES ONLY IF MODIFIED — and the headline framing is KILLED

1. The stated thesis — a **nested variance decomposition (replicate < cell line < lab/backbone) that re-attributes "predictor failure" to assay error** — is statistically **not identifiable**: there are exactly 2 labs, and "lab" is perfectly confounded with backbone, cell model, pipeline, and PSI definition. You cannot estimate a variance component from 2 confounded levels, and any cross-lab gap is indistinguishable from genuine, already-documented backbone/context-dependence of splicing.
2. The denominator is ~11 informative exons (synthesizer's own corrected number), and the single most load-bearing fact — that OpenSplice measured the **same alleles**, not just the same positions, with usable effect estimates — is **unverified by anyone** and sits behind the 425 MB file I was barred from opening.
3. What survives modification is a **descriptive** two-backbone concordance + canonical-variant recovery audit with no causal "error budget" — modest, ~11 exons, and partly occupied by Canson 2026 and by COMPASS's own MFASS comparison.

# Findings per checklist item

**(1) Prior art that already answers it.** No paper does *same-allele, two-lab, two-backbone* ΔPSI concordance on these specific datasets — the narrow novelty claim holds. But three pieces of prior art corner it badly:
- **Canson et al. 2026, Genome Medicine** (synthesis VERIFIED; I confirmed record only): evaluated 41,128 variants / 7 MPSAs + 673 / 14 minigene studies, ran the ±1/±2 positive-control recovery (ParSE-seq 97%, MFASS 83%, Vex-seq 76%) and the clinical-calibration critique. D3's **H2 arm is a reproduction of this on two newer datasets.** They name the gap ("limited evaluation of consistency across platforms/cell models/pipelines") — so the gap is real but the referee reads D3 as "the obvious next increment on Canson," not a discovery.
- **Smith & Kitzman 2023, Genome Biology** (PMC10187268; SNIPPET-ONLY): already *aggregated 4 MPSA saturation datasets* (2,230 variants, +BRCA1 SGE/MLH1 → 3,912 SNVs/33 exons/6 genes) and benchmarked predictors, flagging train/test overlap circularity. Cross-dataset variant-level agreement is the one thing they stopped short of — thin remaining room.
- **Lin et al. 2021, Front. Genet.** (PMC8375439; SNIPPET-ONLY): the decisive one for the *confound*. Same GT>GC variants in two minigene backbones gave **70% (pET01) vs 44% (pSPL3)** WT-transcript rates, and the authors attribute discordance to **sequence/genomic context, not assay error.** This is published proof that cross-backbone discordance is expected and is *biological context*, not a "lab error budget."

**(2) Dataset adequacy — the crux, and it is unverified.** The overlap chain is sound where I could check it: 30 exact coordinate-pair matches, synthesizer sequence-confirmed all 30, 2,091 paired singles inside both windows, **95% on ~11 exons**, 19 of 30 exons carry ≤12 variants. But the master table holds the PSI; the variant_metadata file is sequences-only (scout-verified). So "OpenSplice measured the same *substitution* with a usable effect estimate" is **inherited/unverified** — the project's own week-1 go/no-go. I could not open it under the <=50 MB rule. **Cannot determine** whether the usable paired-allele count clears the synthesizer's own 500-allele / ≥8-exon bar; it could collapse further on contact with the file. Everything downstream is conditional on a check nobody has run.

**(3) Confound making the hypothesis unidentifiable — FIRES HARD.** "Lab/backbone" is one 2-level factor confounding at least four things: backbone (FAS minigene vs SMN2 minigene), cell model (HEK293T vs HEK293/HeLa/K562/MCF7/HMC3), pipeline (barcode-derived PSI vs junction-read PSI), and the [0.01,0.99] clipping / PSI definition. Plus baseline-PSI/ceiling effects: ΔPSI is baseline-dependent (Baeza-Centurión 2019, eLife 59959 — the "A" biophysical rescaling exists precisely because raw ΔPSI is not comparable across backbones with different WT inclusion). So a measured cross-lab gap cannot be assigned to "assay error" vs real backbone-dependent biology. Multiple-testing and the ~11-exon ceiling compound it.

**(4) Statistical design — the kill.** The proposed variance decomposition has **1 degree of freedom at the top level** (2 labs). A variance component is not estimable from 2 levels; "lab/backbone variance" is a single squared contrast with no sampling distribution. The design's own falsification ("shuffle lab labels, require the component to vanish") degenerates to a two-group permutation test between two *confounded, non-exchangeable* groups — it will reject for reasons that are not error, so a positive result is uninterpretable. Independence unit for any lab/backbone claim is the exon (~11), not the 2,091 variants (which share backbone + WT within exon). This is a structural, not a tuning, problem.

**(5) Prediction/endpoint mismatch.** Minor — the project's endpoint *is* the measurement, so no model-vs-assay mismatch. But H2's "canonical variants should be ~100%" imports an idealization the assays don't promise; misses are expected from depth and dynamic range, which is exactly what Canson already showed.

**(6) Simpler explanation.** Yes, and it's published: cross-backbone discordance = genuine context-dependence (Lin 2021; GT>GC minigene-vs-full-length). The "expected" finding (cross-lab < within-lab) has a mundane cause that is *not* an error budget, and the opposite finding (cross-lab ≈ within-lab) is the synthesizer's own fallback ("MPSAs are backbone-robust") — which COMPASS *already* gestured at by reporting concordance with MFASS across an SMN2-vs-SMN1 backbone difference.

**(7) Hostile judge/referee.** Reads it as "a re-description of Canson 2026 extended to two datasets, on 11 exons, with a variance decomposition that can't decompose." Clinical-genetics referees care about this topic, which cuts both ways: they also know ENIGMA already ran multi-centre splicing-assay concordance QC, and they will demand the lab factor be more than n=2. Trivial-ity risk is real on the H2 arm; the H1 variance-budget arm is attackable as unidentifiable.

**(8) What makes it survive — see modifications below.** Feasible only as a reframed descriptive audit; the causal error-budget cannot be rescued with data the team has.

# Decisive prior art found (with quotes)

- **Lin et al. 2021** (SNIPPET-ONLY, PMC8375439 / 10.3389/fgene.2021.701652): same variants, two minigene vectors → "**pET01 … 14 (70%) of 20 … generated wild-type transcripts … pSPL3 … 8 of 18 (44%)**"; cause = "an inherent drawback of the minigene splicing assay is the **lack of the wider genomic sequence context** … can lead to inaccurate conclusions." → cross-backbone discordance is published, and attributed to real context, not error.
- **Canson et al. 2026** (synthesizer VERIFIED-OPENED; I confirmed record): positive-control recovery "ParSE-seq 97% (30/31), MFASS 83% (180/217), Vex-seq 76% (16/21)"; gap statement "limited evaluation of splicing data consistency across assay platforms, cell models, and the pipelines." → D3's H2 is an increment on this.
- **Smith & Kitzman 2023** (SNIPPET-ONLY, PMC10187268): "pooled … 2,230 variants from four massively parallel splice assay … studies"; "predictions were less concordant … for exonic variants versus intronic." → MPSA aggregation + predictor benchmarking already done; cross-dataset variant-level agreement the only sliver left.
- **Baeza-Centurión 2019** (SNIPPET-ONLY, eLife 59959): ΔPSI depends on baseline inclusion; rescaling parameter "A … always the same regardless of the inclusion levels." → the harmonization D3 needs has a known confound *and* a known correction, which a referee will expect it to use and which weakens the "novel error budget" framing.

# Required modifications to make it defensible

1. **Delete the variance-decomposition / "error budget" framing.** With 2 confounded labs it is unidentifiable. Replace with an explicitly **descriptive** cross-backbone concordance: report paired-variant Spearman and Bland–Altman, per-exon, with the exon (n≈11) as the unit, and state plainly that any gap confounds backbone + cell + pipeline and **cannot** be attributed to assay error.
2. **Run the 425 MB same-allele check first** (the team can download it; I can't). Pre-declare the project dies below the synthesizer's 500-allele / ≥8-exon bar. Report the real identity rate (same substitution, not same position).
3. **Harmonize ΔPSI with the Baeza-Centurión rescaling** (or logit + explicit un-clipping), pre-registered, and show the concordance result is stable to the harmonization choice — otherwise a manufactured lab effect (the team's own past failure mode) is the likely artifact.
4. **Lead with H2 (canonical-variant recovery) as the positive control, not the headline**, and position the whole thing as "extending Canson 2026 to the two newest/largest datasets it could not include" — honest, bounded, not a discovery.
5. **Pre-register per-exon splits**, never variant-level; acknowledge the factor axis (labs) is n=2 and non-replicable.

None of these need data the team lacks — except that modification 1 downgrades the ceiling to a modest methods note, and modification 2 could kill it outright.

# What I could not verify

- **Same-allele identity in the 425 MB OpenSplice master table** — the decisive gate. Barred from downloading; inherited only. **Cannot determine.**
- Full texts of Lin 2021, Smith & Kitzman 2023, Baeza-Centurión 2019, ENIGMA QC — **SNIPPET-ONLY** (search extracts; not opened).
- Canson 2026 full text, COMPASS/OpenSplice primary numbers, the 30-exon sequence confirmation, the 2,091/~11 denominator, the 946 canonical singles — **inherited from synthesizer/scouts (VERIFIED-OPENED by them, re-verified by me only at the record level)**, not re-opened by me this session.
- COMPASS's reported MFASS concordance across backbone — **SNIPPET-ONLY** (scout C flagged bioRxiv-blocked).

# Recommendation

**Do not do D3 as its own project, and do not do it instead of D1.** The error-budget thesis is dead on identifiability (2 confounded labs, ~11 informative exons, cross-backbone discordance already published as genuine context not error), and the salvageable descriptive audit is a modest increment on Canson 2026 — a defensible preprint section, not an ISEF discovery, and only *after* the unverified same-allele check clears. Its correct role is what the synthesizer already assigned it: a **backup/robustness section inside D1 or D2** (the 946-variant canonical set and the sequence-confirmed overlap are genuinely useful *inputs* to a cis-concordance project), not a standalone direction. If the team wants a clinical-genetics angle, the honest framing is "we extended Canson's cross-platform recommendations to COMPASS+OpenSplice and found them backbone-robust/not" — low-risk, low-ceiling, and worth at most one week of the shared gate before folding it under D1.

Sources: [Lin 2021 (PMC8375439)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8375439/), [Smith & Kitzman 2023 (PMC10187268)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10187268/), [Baeza-Centurión 2019 (eLife 59959)](https://elifesciences.org/articles/59959), [ENIGMA splicing QC (PMC3327263)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3327263/).
