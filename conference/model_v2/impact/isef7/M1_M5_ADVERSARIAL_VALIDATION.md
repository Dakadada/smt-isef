# M1/M5 adversarial validation

State: **exploratory exact enumeration; unmodified RNA:RNA proxy**. No cutoff
was optimized. The prior 1.25 point threshold is shown only where already
defined; deterministic model variants do not support a sampling-probability
claim.

## 1. What creates the F10/F18 ratio?

All 3 substitutions at every position are retained. Values below are means;
the complete table also reports medians and per-mismatch-nucleotide values
(identical to absolute values for single edits).

| Scoring | Quantity | F18 | F10 | F10/F18 |
|---|---|---:|---:|---:|
| re-optimized | mean absolute ddG | 3.785 | 3.040 | 0.803 |
| re-optimized | ddG / ASO length | 0.210 | 0.304 | 1.446 |
| re-optimized | ddG / perfect-match \|dG\| | 0.136 | 0.238 | 1.751 |
| fixed register | mean absolute ddG | 3.985 | 3.460 | 0.868 |
| fixed register | ddG / ASO length | 0.221 | 0.346 | 1.563 |
| fixed register | ddG / perfect-match \|dG\| | 0.143 | 0.270 | 1.892 |

Perfect-match denominators are F18 -27.9, F14 about -19.1/-19.2, and F10
-12.8 kcal/mol. Consequently, dividing by each ASO's own perfect-match
strength multiplies the F10/F18 raw ratio by **27.9/12.8 = 2.180**. The raw
mean penalty is smaller for F10; the direction reverses only after length or
perfect-match normalization. This algebraic denominator expectation explains
the normalized ratio without a null simulation. All requested normalizations,
including F14 and medians, are in
[`validation/v3_normalization.tsv`](validation/v3_normalization.tsv).

At nearest fractional positions, mean F10-minus-F18 ddG is -0.150 kcal/mol for
re-optimized scoring and +0.227 for fixed-register scoring. Leaving out each
matched position in turn spans -0.478 to +0.196 and -0.059 to +0.463,
respectively; even the sign is position-sensitive. Exact pairs and leave-one-
position-out results are in
[`validation/v3_position_pairs_and_loo.tsv`](validation/v3_position_pairs_and_loo.tsv).

## 2. Re-optimization changes the question

RNAduplex may select a truncated, bulged, or shifted local duplex, whereas the
fixed evaluator prices the specified register. Classification against the exact
fixed structure gives:

| ASO | singles | kept register | truncated | bulged/shifted |
|---|---:|---:|---:|---:|
| F18 | 54 | 46 | 6 | 2 |
| F14 | 42 | 3 | 8 | 31 |
| F10 | 30 | 20 | 9 | 1 |

Among kept-register singles, mean re-optimized ddG is 3.135 (F10) versus 3.826
(F18): raw ratio 0.819, or 1.785 after the same perfect-match normalization.
Thus restricting register does not rescue an absolute F10 penalty; it preserves
the relative ratio because the unequal denominator remains. Counts for all
single and double variants are in
[`validation/v3_reoptimization_geometry.tsv`](validation/v3_reoptimization_geometry.tsv).

## 3. Position, ends, G:U, and loop treatment

Terminal edits are weaker than internal edits in both lengths (fixed-register
means: F10 1.167 vs 4.033; F18 1.567 vs 4.283). G:U edits are also much weaker
than non-G:U edits (F10 1.283 vs 4.004; F18 0.930 vs 4.675). In the fixed
model, G:U remains paired; other terminal edits leave two external bases
unpaired; other internal edits form a symmetric 1x1 loop, whose loop energy is
included by `eval_structure`. Full min/Q1/median/Q3/max distributions for every
stratum and both scoring methods are in
[`validation/v3_single_edit_distributions.tsv`](validation/v3_single_edit_distributions.tsv).

## 4. What the bootstrap can and cannot mean

The variants are deterministic, exhaustively generated model inputs, not a
random biological sample. A position-cluster bootstrap can describe sensitivity
to which positions/substitutions happened to be included in a hypothetical
reweighted set. It is **not** sampling uncertainty, a population confidence
interval, or experimental replication. A more defensible report is the exact
enumeration: complete distributions, equal-fractional-position paired
differences, and leave-one-position-out stability. Those descriptive outputs
are reported here without a probabilistic verdict.

## 5. Reasonable model choices

The fixed-register mean-relative ratio was recomputed for Turner 1999 and 2004,
32/37/42 C, dangles 0/1/2/3, and G:U either paired or forced unpaired: all
**48/48** point estimates exceed the prior 1.25 threshold (range 1.870-2.075).
But the corresponding raw-mean ddG ratio is **0.866-0.938 in every setting**.
So the normalized direction survives these model choices; the absolute-penalty
direction does not. This is exact enumeration with no CI. Results are in
[`validation/v3_model_robustness.tsv`](validation/v3_model_robustness.tsv).

## Verdict in plain words

There is a physical/model signal that a mismatch is a larger *fraction* of a
short weak duplex's total binding energy. There is no evidence here that F10
mismatches carry a larger absolute energetic penalty: they generally carry a
smaller one. The headline F10/F18 disproportion is therefore primarily a
normalization/length effect, with additional sensitivity to position and to
whether the duplex is re-optimized. It should not be presented as an
independent mismatch-sensitivity mechanism or an MOE/biological validation.

