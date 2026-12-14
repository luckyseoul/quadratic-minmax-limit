# Preserved speculative/conditional notes

This snapshot preserves the six unique files from
`speculative/conditional-notes` at
`567ce773baccfa06b204b11aa768c02f77b96c55`. Every original file is byte-for-byte
unchanged; `manifest.json` records the source commit, sizes and SHA-256 hashes.
The branch's explicit disposition was **unadmitted research**. Bringing its
contents into this quarantine directory does not change that disposition or
add a completion proof for the original quadratic-minmax problem.

The `src/` and `tests/` below belong to this snapshot. They are not the
repository's active `src/` or root test suite. The original relative links in
the notes are preserved too; resolve missing referenced proof files against
the source commit or the main repository rather than treating this six-file
snapshot as a self-contained proof package.

The September 15 note claims the universal asymptotic lower bound
`liminf alpha_n > 1/pi + 10^-6`. **That claim is not admitted here.** Its scalar
checker only verifies rational constants and update coefficients; it does not
verify the matrix estimates, the imported uniform Gaussianization lemma, or
the all-orders argument. The note's title and original wording are retained
as historical source text and do not supersede this status.

The September 23 evaluator computes rational conditional row/pair moments
after independent Boolean masks, with shared pair masks, endpoint
conditioning and the old spin kept at a zero local field. Its finite
identities do not close arbitrary outer mixtures, adaptive iteration, a
uniform numerical lower bound, a one-vertex extension, a cross-order
comparison, or convergence. The old-spin zero-field convention is part of
this evaluator; it must not silently be substituted for the later
tie-resolved ladder's different convention.

The original notes refer to historical review and retained-input execution
receipts that are not among these six files. Their prose does not establish
that those runs were retained or passed. After snapshot preparation, all
[12 evaluator tests](../../branch_integration_20261113/receipts/conditional_evaluator.json)
and [11 scalar checks](../../branch_integration_20261113/receipts/conditional_scalar.json)
passed in a separate November 13 run. This validates those fixtures and
constants only. The broader mathematical claims remain unadmitted.

To run only the small-fixture evaluator tests on an external compute host,
use this directory as the working directory and run:

```sh
python3 -B -m unittest discover -s tests -p test_boolean_mean_update.py -v
```

The suite compares the implementation with a separate direct mask oracle on
fixed order-2, order-5 and order-6 fixtures. It does not enumerate a family of
signings or prove an asymptotic statement. From the same working directory,
the separate scalar-only corroboration is:

```sh
python3 -B evidence/explicit_original_lower_20260915/check_constants.py
```

`check_real_domain.py` is a separate Z3 task with two workers and a 60-second
timeout per query. It is outside the evaluator suite. If independently
exercised, retain both query outcomes; `UNKNOWN` is not a passing result.
No tests or mathematical checkers were executed while preparing this snapshot.
