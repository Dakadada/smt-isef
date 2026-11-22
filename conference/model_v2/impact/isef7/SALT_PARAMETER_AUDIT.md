# Salt-parameter audit of M1/M5

State: **exploratory diagnostic; unmodified RNA:RNA only**. This audit does not
construct a physiological ionic correction and does not model MOE chemistry.

## Finding

ViennaRNA is exactly 2.7.2 in all three checked interfaces (`RNAduplex`,
`RNAeval`, and Python `RNA`). `RNAduplex --help` documents `--salt=DOUBLE` in
molar units with default 1.021 M, and `RNA.md().salt` is present and defaults to
1.021. No local `RNAduplex` man page is installed (`man` exit 16). An invented
option is rejected (exit 1), so options are not generally ignored silently.

Nevertheless, **`--salt` does not change RNAduplex numbers in this build**.
For both F10 and F18, every directly invoked 50/150/300/1021 mM result is
identical within each temperature. Temperature does work:

| ASO | 32 C, all salts | 37 C, all salts | 42 C, all salts |
|---|---:|---:|---:|
| F10 | -13.94 | -12.80 | -11.59 |
| F18 | -30.07 | -27.90 | -25.58 |

Raw stdin, stdout, stderr, arguments, parsed energies, and exit codes are in
[`validation/v3_salt_command_probes.tsv`](validation/v3_salt_command_probes.tsv).

## Independent same-toolchain diagnostic

`RNAeval --salt` applied to the fixed, full perfect-match register does change
energy at 37 C:

| ASO | 50 mM | 150 mM | 300 mM | 1021 mM | 50-to-1021 mM change |
|---|---:|---:|---:|---:|---:|
| F10 | -10.53 | -11.66 | -12.15 | -12.80 | -2.27 |
| F18 | -24.83 | -26.52 | -27.17 | -27.90 | -3.07 |

Thus the ViennaRNA toolchain contains a salt correction, but this is only a
small fixed-register RNA:RNA diagnostic. It is not an MOE correction, does not
establish physiological conditions, and should not be substituted silently for
the original RNAduplex estimator. Full temperature/salt results are in
[`validation/v3_salt_diagnostic.tsv`](validation/v3_salt_diagnostic.tsv).

## Why 1.021 M and 50-300 mM both appear

`run_m1m5.py` sets `REFERENCE_SALT = 1.021` and uses it for the primary perfect
matches and every mismatch variant; 1.021 M is also ViennaRNA's documented
default. Separately, `NA_MOLAR = (0.050, 0.150, 0.300)` defines a sensitivity
grid intended to probe lower salt. The script passed those values to
RNAduplex, labeled the rows supported, and recorded `primary_salt_molar: 1.021`
in provenance. The constants are therefore internally traceable, but the
capability claim was not validated against changing output.

## Correct interpretation

The existing `sensitivity_grid.tsv` is a valid **temperature sensitivity**
grid with three duplicate requested-salt rows per ASO/temperature. It is not
evidence of Na+ insensitivity and not a computed salt sensitivity analysis.
The primary and mismatch RNAduplex numbers should be described as ViennaRNA
2.7.2 RNAduplex results at its effective/default salt behavior; their requested
salt cannot be inferred from output. The old provenance statement
`Na+: SUPPORTED (--salt, M)` is syntactically true but numerically misleading
for RNAduplex and is superseded by this audit.

