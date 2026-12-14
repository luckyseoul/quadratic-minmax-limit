# Integration review, 2026-11-13

This package is finite exploratory scratch. It settles neither the original
limit nor the exact value at order 16. The admitted bracket remains
`m_16 in {28,30}`. The knife-edge statement is conditional arithmetic about
that bracket, already identified in earlier research notes.

The files in `results/` are the original November 4 record and have not
been edited or recomputed. Their field names are historical. In particular:

- Results 1--4 describe finite table predicates. A field called an analytic
  ceiling at `1/2` is an asymptotic reference, not a proved finite-order
  majorant or an all-future bound.
- The original Python candidate scorer multiplied `int8` arrays and could
  overflow. Greedy inner maximization also supplies only a lower estimate
  of a candidate's norm. Any historical `upper_f`/`upper_F` field produced
  by that heuristic is uncertified and must not be used as a bound on `m_n`.
- The original Python experiment-1 runner described a different hypothesis
  from the PowerShell experiment-1 runner while targeting the same output
  name. The stored experiment-1 data identify the PowerShell finite-table
  calculation; the new Python output has a distinct name and schema.
- The scalar B2 grid/polish values are floating numerical locators. The old
  arbitrary decaying-field ladder is an illustration, not a certified
  lower bound on `B_infty`. Its historical field name does not certify it.
- The exact-scoring candidate hunts are not exhaustive searches over
  signings. A failed hunt supplies no lower bound on `m_16`. The old
  Sylvester diagnostic also used an unsafe `int8` quadratic product.

The maintained code now promotes before matrix multiplication, retains
heuristic candidate matrices, labels estimates explicitly, and makes Python
imports free of experimental work. User-specific witness/output paths were
removed. New output is placed in fresh directories under `runs/` or an
explicit nonexistent `--output-dir`; files are created exclusively. Saved
`results/` cannot be overwritten by the normal runners. The exact scratch
enumerator rejects orders outside 1--7, avoiding uncontrolled enumeration
and PowerShell's large-shift truncation. Candidate search is opt-in in the
Python table runner.

All Python entrypoints are invoked from this package with `python3 -m
experiment.MODULE`. For example, the pure table diagnostic is:

```sh
python3 -m experiment.run_experiment1 --skip-constructive --output-dir NEW-DIRECTORY
```

The C# tools accept explicit command-line inputs and new output directories;
`--help` returns without starting work. PowerShell runners accept
`-OutputDir NEW-DIRECTORY`; experiment 1 defaults to reading the stored
table and uses `-MaxExact` only for an explicitly requested small replay.

Focused implementation checks are in
`tests/test_order16_scratch_integration.py`. They cover overflow, estimate
scope, retained matrices, output preservation, import safety, and optional
PowerShell/Mono checks. They launch no research hunt. A skipped language
runtime check must be reported as unavailable rather than passed.

## Scoped external verification

On November 13, one external CPU worker ran the focused test file against
commit `406e7f85523fffef36683046dfba7c7d695af8f2`. The result was
**10 passed, 2 skipped**, exit 0, with pytest reporting 0.59 seconds.
The skips were explicit: PowerShell and the Mono compiler/runtime were
unavailable. Their source corrections have no executed PowerShell or C#
runtime verification from this run. No research hunt was launched.

The [raw receipt](integration_20261113/order16_tests.json) preserves the
exact command, output, timing, source commit and manifest hash. The
[receipt SHA-256](integration_20261113/order16_tests.json) is
`b2ee0b11376246dabdd2533d08df345839a2e144735f6cbc6c72e790758346d2`.
The
[input manifest](integration_20261113/order16_inputs.json) has SHA-256
`e95532460eea16193efabf4ba203fbb7fbb680dee5378c8cf3e6454f06f4af8f`.
It records the tested commit's files, including the unchanged historical
results. The later documentation-only update does not alter that tested
snapshot or imply another test execution.

## December 14 follow-up

The two previously skipped checks [passed on Soulkiller](../branch_integration_20261214/order16_compilers/result.json)
using temporary PowerShell 7.7.1 and Mono 6.14.1 installations. The
[input manifest](../branch_integration_20261214/order16_compilers/inputs.json)
covers the same test file and implementations. PowerShell parsed every
script and checked exclusive output and the order guard. Both C# programs
compiled and returned help. The order-16 runner scored the all-positive
edge fixture at 120 and rejected it before beginning a hunt. These checks
leave the historical results and the mathematical bracket unchanged.
