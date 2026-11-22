# M1 + M5 bounded thermodynamic proxy analysis

State: `[candidate]`; retrospective/descriptive computation. All energies are
unmodified RNA:RNA nearest-neighbor proxies, not calibrated MOE measurements,
efficacy estimates, or safety claims.

## Predeclared question and decision rule (written before computation)

Question: does shortening change the mismatch penalty such that F10 loses
duplex stability disproportionately relative to its perfect-match stability,
compared with F18?

For each length, the primary relative-loss statistic is
`median(single-mismatch ddG) / abs(perfect-match dG)` at 37 C and ViennaRNA's
1.021 M reference salt. The F10/F18 ratio is the primary contrast. The analysis
supports “disproportionate F10 loss” only if (1) the point ratio is at least
1.25 and (2) a row bootstrap (10,000 replicates, seed 20261121) gives a 95% CI
whose lower bound is greater than 1.0. Otherwise the result is “not supported.”
If either perfect-match `abs(dG) < 2 kcal/mol`, the ratio is declared unstable
and no decision is made. The null is no disproportionate relative loss. No
threshold will be changed after seeing results.

## Design fixed before computation

- Inputs: repository ASO source records and Item-1 documentation/artifacts
  listed in `provenance.json`; no sealed data or exon-7 workbook.
- Backend: installed RNAduplex only. Temperature and Na+ are passed through
  supported CLI parameters. Mg2+ is never approximated.
- Primary mismatch setting: 37 C, RNAduplex reference salt 1.021 M.
- Single mismatches: every target-RNA position, all three substitutions.
- Double mismatches: every unordered target-position pair, with fixed cyclic
  substitution `A->C, C->G, G->U, U->A` at both positions.
- Position coordinates are reported in target-RNA 5' order and mapped to the
  antiparallel ASO's 5' and 3' ends; G:U/U:G pairs are flagged.
- Indels are not computed: RNAduplex finds an unconstrained best duplex and
  provides no anchored indel identity model, so an indel result would not be
  comparable to the registered sequence-edit analysis.
- Position explanatory value is descriptive OLS R2. A count-only model is
  compared with an additive position-indicator model; incremental R2 and its
  row-bootstrap CI use seed 20261121. This is not an inferential hypothesis test.
- Occupancy uses `fraction = C/(Kd+C)`, `Kd=exp(dG/RT) * 1 M`, with free ASO
  approximated by total ASO at 1, 10, and 100 nM. It ignores structure,
  abundance, competition, uptake, kinetics, and chemistry.
- Ensemble off-target dG is `-RT*ln(mean(exp(-dG_i/RT)))` over the complete
  defined single+double mismatch ensemble. `SI=exp((dGoff-dGon)/RT)` is a
  model-dependent association-constant ratio, not biological selectivity.

## Results

### Sequence/register verification

All three repo records match `conference/aso_pipeline/sequences.py` and the
independent registry in `conference/model_v2/trans_intervention.py`:

| ASO | ASO RNA 5'->3' | target RNA 5'->3' | intron-7 register |
|---|---|---|---|
| F18 | UCACUUUCAUAAUGCUGG | CCAGCAUUAUGAAAGUGA | +10..+27 |
| F14 | UUUCAUAAUGCUGG | CCAGCAUUAUGAAA | +10..+23 |
| F10 | AUAAUGCUGG | CCAGCAUUAU | +10..+19 |

Each target is the exact reverse complement of the stated ASO, with both
strands written 5'->3' and therefore paired antiparallel. Discrepancy: the
prompt defines ISS-N1 as the 15-nt motif `CCAGCAUUAUGAAAG` at +10..+24. That
motif is not the full F18 footprint in the repo: F18 extends it by `UGA` to
+27. F14 and F10 are prefixes ending at +23 and +19. No 3'UP8 placement was
read or inferred.

### Tool support and M1

RNAduplex/ViennaRNA 2.7.2 was installed; the Python ViennaRNA module was
importable. Executable and import probes found no NUPACK. RNAduplex explicitly
supports temperature (`-T`) and Na+ (`--salt`, M), but not Mg2+. Thus 27 T/Na
cells were computed with Mg unspecified/unmodeled; all 54 requested cells at
Mg=0 or 1.5 mM are `NOT_SUPPORTED`. At each fixed temperature the reported dG
was invariant from 50 to 300 mM Na+, despite the accepted salt parameter; this
negative sensitivity result is retained.

Perfect-match proxy dG at 37 C/reference 1.021 M salt was F18 -27.90, F14
-19.20, and F10 -12.80 kcal/mol. Across 32/37/42 C it was respectively
-30.07/-27.90/-25.58, -20.71/-19.20/-17.62, and
-13.94/-12.80/-11.59 kcal/mol. These are unmodified RNA:RNA proxies only.

### M5 mismatch, position, and selectivity results

The complete defined universes contain 207 F18, 133 F14, and 75 F10 variants:
3 substitutions at every position plus one cyclic-substitution variant for
every position pair. Raw rows retain mismatch count, identity, G:U status, and
coordinates from both ASO ends and center. Some single variants have dG equal
to or 0.1 kcal/mol more favorable than perfect; these are retained as
model/rounding artifacts rather than clipped to zero.

RNAduplex optimizes an unconstrained local duplex, not a forced full-register
duplex. Only 48/54, 34/42, and 21/30 single-edit F18/F14/F10 structures covered
the full target, and only 8/54, 7/42, and 5/30 kept the edited base paired in
the selected structure. The tables expose these flags. Consequently all ddG,
position R2, occupancy, and SI results below are **unconstrained sequence-
perturbation responses**, not clean fixed-register mismatch penalties.

Count-only R2 was 0.536/0.413/0.339 for F18/F14/F10. Additive position R2 was
0.877/0.882/0.864, an incremental 0.342 [0.270,0.441], 0.470
[0.361,0.606], and 0.524 [0.374,0.696]. Under this descriptive encoding,
position explains substantial variation beyond mismatch count; this is not a
causal or inferential claim.

The predeclared relative single-mismatch penalties were 0.1452, 0.2057, and
0.1914 for F18/F14/F10. F10/F18 = 1.3186, bootstrap 95% CI
[1.0101,2.1797], so the predeclared row-bootstrap rule returns **SUPPORTED**.
A post-review position-cluster bootstrap, which keeps the three substitutions
at a position together, gives [0.9536,2.2635]; therefore the result is **not
robust to within-position dependence** and should not advance as a stable
finding. This is also model-dependent and does not mean F10 has better selectivity:
the equal-weight single+double ensemble SI proxies were 40.39, 20.81, and
18.50 for F18/F14/F10. At 10 nM, modeled on/ensemble-off bound fractions were
approximately 1.000/1.000, 1.000/0.99994, and 0.913/0.361. Saturation for the
longer duplexes illustrates why these absolute occupancy proxies should not be
read as cellular binding or specificity.

## Files and SHA256 provenance

Generated hashes are recorded in `provenance.json`; its own hash is listed
below. Only this README excludes its own hash to avoid circular self-reference.

Inputs/script:

| Path | SHA256 |
|---|---|
| `conference/aso_pipeline/sequences.py` | `fb47f19f1b9f8415d1f9ca8ccf0fe3d387b9edbbb360d4941a2f2aeaed80110a` |
| `conference/model_v2/trans_intervention.py` | `c999351a039fcea33f0d9c9b9f7d049f2b4a9b46af217f129f0041b45582feb0` |
| `conference/artifacts/item1_README.md` | `e9f286481556c0a45c64bacc90a8a4017a4d811a5e12448924da7c9c4058a4e2` |
| `conference/artifacts/item1_provenance.json` | `41ea68f727f700db665d51059a7f18f30c082c534d0a9bca8c8190dd12cd61a5` |
| `conference/artifacts/item1_dg_raw.tsv` | `231d2651d93ff7d7450b8135b29378a5e93822123e76186c9946e8c4b830df1c` |
| `run_m1m5.py` | `5f4a6f96608437654c12a42fc88caae699030287b75efc6e47518938f61ccd60` |

Outputs:

| Path | SHA256 |
|---|---|
| `sequence_verification.tsv` | `649d78614ba00665231b646eed5e853bc74d42bf23abdd90fb9cbaf87f6d647d` |
| `sensitivity_grid.tsv` | `9b0cc63da80bd21e61ccb1042d77badbd3d6a67c48dd7fd1238961559e724157` |
| `mismatch_variants.tsv` | `1458d93492924fa465e469e2bf769cc0b6cbbb6dbc1720998f9e6a5772599162` |
| `position_summary.tsv` | `7d4c8139ca5b44516f69a0a3b4897a4cf46b06589865ec1088459fe0cdc84360` |
| `model_summary.tsv` | `05fd95dce55d5aaeaaa2d31f3c0eda64c93b192db315223bb1c08376693ecde0` |
| `occupancy_selectivity.tsv` | `5255e71d7f8298942a69e2447cb9d2e217e6adf60b389e8997f2e300426e440e` |
| `results.json` | `ac0d0706efccca1e0cb4d9791cc61a9e35fc268faa0d9902e046a2a324a1ddd1` |
| `provenance.json` | `657a76e1ca92e9af9fd4322d56e28f7238527ad84d0fa8fc3237620ccf8d2da4` |
| `SHA256SUMS` | self-excluded manifest; hashes README, provenance, script, inputs, and data outputs |
