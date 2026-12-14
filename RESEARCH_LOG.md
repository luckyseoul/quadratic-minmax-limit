# Current attempts at the convergence comparison

This is a working index for resuming the proof, started 14 December 2026.
The goal is $H=L$ or $H>L$ for the actual minima. [CORE](CORE.md)
and [STATUS](STATUS.md) distinguish reviewed claims from drafts.
[HANDOFF](HANDOFF.md) gives the history and [the prior audit](evidence/PROPOSITION_DEDUP_AUDIT_2026-08-30.md)
indexes earlier propositions. This page covers the current attempts.
It is not an exhaustive history.

## How to avoid a repeat

Identify an attempt by the quantity being optimized, the quantifiers
and the inequality needed. Check the nearest entry here, then search
the underlying notes, code, other worktrees, branch heads and archives
for that implication. A different parameter name, faster device or
larger sample does not change it. Record the new ingredient or the
reason to put it aside. For a run, link the inputs and outcome and
retain failures that affect the conclusion. The same entry can be
updated in place as evidence changes.

## Live comparison

**Deletion with the spin reoptimized.** The [vertex-price argument, §§2–5](evidence/NOTE_2026-12-14_VERTEX_PRICES.md)
at `806b2de` reduces a possible gap to two sequences of supported
orders. At the negative bias it suffices to find a deletion saving
$3/4-O(1/\log^2 n)$ of the hidden saving at one allowed block size.
The positive bias gives the alternative of (9) for whole replacement
rows. Quantifiers matter. The two biased orders can differ and one
replacement must work simultaneously against every remaining spin.
See the [finite comparisons](evidence/vertex_prices_20261214/result.json).

**Current attempt, 14 December.** Use the actual symmetric pressure
minimum and remove one vertex at the same raw inverse temperature.
The exact ratio of deleted to full partition functions is the full
Gibbs expectation of the hyperbolic secant of the incident field.
The needed statement is a bound on the log of that expectation after
accounting for the change of normalization with order. The
[September row comparison](evidence/NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md)
bounds the row cost from above. The [cavity counterexample](evidence/NOTE_2026-09-05_FULL_ROW_CAVITY_COUNTEREXAMPLE.md)
concerns arbitrary cavity measures and does not settle the actual
optimizer. Check the order change and the contribution of rare spins
before drawing any conclusion from a mean field.

## What to reuse or put aside

| Attempt | What was obtained | What would change the conclusion |
| --- | --- | --- |
| Fixed sign, centered Gaussian test, `5051c31` | [Two-root expansion and exact optimization at a fixed mean](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md). The deletion gain has order $t^{3/2}$ for $t=o(n)$. | A bound for the interaction of retained and deleted spins on the larger scale $t\sqrt n$. Improving the fixed coefficient alone cannot supply this. |
| Two-coordinate score, `5051c31` | [Rational lower endpoint above 0.45522345](evidence/centered_fields_20261214/result.json) on [these inputs](evidence/centered_fields_20261214/inputs.json). [Draft and upstream credit](evidence/NOTE_2026-12-14_TERMINAL_REGION.md). | Independent review of the signed expansion and analytic inequalities. The exploratory GPU value near 0.4578 used noncumulative probabilities and is discarded. The corrected finite grid did not reach the analytic bound. |
| Menus of whole rows, `578525c` | [Signed disagreement](evidence/NOTE_2026-12-14_SIGNED_DISAGREEMENTS.md) reduces the extension cost to a constant times $n\sqrt t$. | Use each spin's deficit to change the order of the cost. The old worst-case estimate is too large. |
| Replication, `392aa9c` and `9871fd0` | [Prescribing the copied action](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md) succeeds on selected sources. Section 6 rules out the separated variance charge for transferring arbitrary near-minima. | Joint control of the energy of cell means and the residual on the same spin, or a different lift. |
| Affine copies, `79f4f64` | [Exact allocation at subpolynomial width](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md). Even width one can exceed the old maximum. | Control both the allocation and the energy of many individually small coefficients in (8) near $L$. |
| Directed shuffles, `d984a8c` | [Draft upper endpoint below 0.499886](evidence/NOTE_2026-12-14_DIRECTED_SHUFFLES.md). | Relate the construction to arbitrary sources approaching $L$. A new upper constant alone does not compare orders. |
| Critical pressure and disorder averaging | [The common-temperature estimates](evidence/NOTE_2026-09-02_THERMODYNAMIC_INTERPOLATION_GATE.md) leave an extensive gap. [The exact balanced interpolation, (19)](evidence/NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md) retains a signed imbalance. | Control the imbalance at the actual minimum or the exponentially weighted disorder law. The 14 December inverse-partition attempt leaves an edge-removal correction. An interpolation allowing repeated edges also permits cancellations forbidden in the complete signing. No comparison with the required model was obtained. |

## Last major checkpoint

The 14 December fixed-orientation and terminal-region draft was pushed to
`main` at `5051c31943ac4f6d3deb034cc7336ca9a5977545`.
All 13 finite tests and the separate rational enclosure passed.
The input manifest and result have respective SHA-256 digests
`00490a32609d604f897828915599f432951a1a5ff1aab1060410f8eebee47c19` and
`edca8e9fbc5f2f172a4a8ede1382dc6fadffb27bdef5087cbc51825010bc12b5`.
The full archive, Git metadata, bundle and checksums were verified at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261214T225012Z-5051c31943ac-centered-fields-4552.wKeZza`.
The SHA-256 digest of `SHA256SUMS` is
`f386901a97ea2b7255fe36a19735423d93adaeb848fe7fbe409d51ff279987b0`.
