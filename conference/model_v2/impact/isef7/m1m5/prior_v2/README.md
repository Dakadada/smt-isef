# M1 + M5 bounded thermodynamic proxy analysis

State: **EXPLORATORY**. All energies are unmodified RNA:RNA nearest-neighbor
proxies, not calibrated MOE measurements, efficacy estimates, genomic
off-target measurements, or safety claims.

## Decision-rule timing and question

The threshold rule was written during the same work session as the computation.
It has no Git history or other independent timestamp proving that it preceded
the results, so it is not described as predeclared or prospective. Its use here
is exploratory: compare F10 with F18 using
`median(single-edit ddG) / abs(method-specific perfect-match dG)`; call the
threshold outcome `SUPPORTED` only when the F10/F18 point ratio is at least
1.25 and the 10,000-replicate row-bootstrap 95% CI (seed 20261121) excludes
1.0. The position-cluster bootstrap is the dependence-aware robustness check.

The question is whether F10 has a larger relative single-edit penalty than F18.
It is evaluated separately with RNAduplex-reoptimized structures and with the
fixed-register evaluator below. No threshold was altered in this repair.

## Inputs, register, and methods

The repository records agree on these antiparallel reverse-complement pairs:

| ASO | ASO RNA 5'->3' | target RNA 5'->3' | intron-7 register |
|---|---|---|---|
| F18 | UCACUUUCAUAAUGCUGG | CCAGCAUUAUGAAAGUGA | +10..+27 |
| F14 | UUUCAUAAUGCUGG | CCAGCAUUAUGAAA | +10..+23 |
| F10 | AUAAUGCUGG | CCAGCAUUAU | +10..+19 |

The supplied 15-nt ISS-N1 motif `CCAGCAUUAUGAAAG` is not the full F18
footprint: F18 extends it by `UGA` through +27. No 3'UP8 placement was inferred.

- RNAduplex-reoptimized scoring independently finds the best local duplex for
  each edited sequence; it may truncate, bulge, or change the register.
- Fixed-register scoring uses ViennaRNA 2.7.2
  `fold_compound.eval_structure` on the same target nucleotides. Every intended
  pair is forced; G:U edits remain paired, while each other edit and its
  registered ASO partner are both left unpaired as a symmetric 1x1 loop. The
  fixed structure and per-edit mode are present in `mismatch_variants.tsv`.
- Each method uses its own evaluated perfect-match energy. RNAduplex gives
  F18/F14/F10 = -27.90/-19.20/-12.80 kcal/mol; fixed-register evaluation gives
  -27.90/-19.10/-12.80. This avoids mixing evaluator baselines.
- Single edits cover all three substitutions at every target position. Double
  edits use the documented cyclic substitution at each unordered position pair.
- Temperature and Na+ are supported by RNAduplex. Mg2+ is not supported and all
  requested Mg rows remain `NOT_SUPPORTED`; indels remain uncomputed.
- Position/count OLS R2 is descriptive. Its bootstrap is not a hypothesis test.

## Results

RNAduplex-reoptimized single edits kept the edited nucleotide paired in only
8/54 F18, 7/42 F14, and 5/30 F10 variants. Fixed-register scoring retained the
edited nucleotide as a G:U pair in 10/54, 9/42, and 6/30; every other edit used
the documented registered 1x1 loop. These flags are row-level outputs, not
inferences from the energy values.

The exploratory RNAduplex-reoptimized F10/F18 ratio is 1.3186, row-bootstrap
95% CI [1.0101, 2.1797], but position-cluster CI [0.9536, 2.2635]. Its threshold
outcome is `SUPPORTED`, yet the disproportion result does **not** survive the
cluster robustness check.

The requested fixed-register ratio is 2.0999, row-bootstrap 95% CI
[1.1936, 2.2625], and position-cluster CI [1.0770, 2.2977]. Its exploratory
threshold outcome is `SUPPORTED`, and the F10 disproportion result **does
survive** the same position-cluster robustness check. This is evidence only
within the explicit fixed-register unmodified-RNA model; it is not biological
selectivity, efficacy, or a confirmatory finding.

The position/count analysis is repeated for both scoring methods in
`model_summary.tsv` and `position_summary.tsv`, identified by `scoring_method`.

## Designed-mutant-ensemble association/occupancy proxy

This is an equal-weight artificial ensemble of designed mutations of the
intended target, not an off-target ensemble. The all-defined composition varies
with ASO length (F18/F14/F10 = 207/133/75) because the number and proportion of
double edits depend on length. `designed_mutant_ensemble_proxy.tsv` therefore
also reports a composition-matched `singles_only` comparison (54/42/30; the
same three-single-substitutions-per-position recipe) for both scoring methods.

At 10 nM, the all-defined intended/designed-mutant association proxies are
40.39/20.81/18.50 under reoptimized scoring and 43.15/21.85/19.68 under
fixed-register scoring for F18/F14/F10. With singles only they are
10.56/6.78/7.66 and 11.28/7.15/8.04, respectively. Thus the exact values depend
materially on ensemble composition. The occupancy calculation assumes free ASO
equals total ASO and ignores structure, abundance, competition, uptake,
kinetics, and chemistry.

## Provenance

`prior_v1/` preserves the complete previous bundle, including its generator,
README, outputs, and manifest. `provenance.json` records tool versions,
capabilities, parameters, input/script hashes, current output hashes, and hashes
for every preserved v1 file. `SHA256SUMS` is the current verification manifest;
it self-excludes to avoid a circular hash.
