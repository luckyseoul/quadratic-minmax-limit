# Quadratic minimax limit

Does the sequence

`alpha_n = n^(-3/2) min_{a_ij in {+1,-1}} max_{x in {+1,-1}^n} |sum_{i<j} a_ij x_i x_j|`

converge as `n` tends to infinity?

The original MO limit is OPEN. A proof of existence need not identify its
value. The current author-reviewed bounds are
`B_infty <= liminf alpha_n <= limsup alpha_n <= 1/2`, where
`B_infty > B_2 > B_opt > B_noise > B_both > B_int > B_tilt = 0.3258530333538241...`.
Here `B_infty` is the supremum of an explicit infinite hierarchy of
fixed-finite-depth ACTUAL successor certificates; every rung is strictly
stronger than the preceding rung. The construction and proof are in
[CORE.md, Section 4](CORE.md#4-a-uniform-gaussian-lower-bound) and
`evidence/NOTE_2026-09-24_TIE_RESOLVED_INFINITE_LADDER.md`. The previously
reported two-step numerical locator is about `0.3258669876`; no new decimal
is assigned to `B_infty`.

**December 14, pending independent review.** The
[replication argument](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md)
preserves the normalized score of specially chosen signings below
$1/2$ for every multiplier $d\ge n^4$. For unrestricted minimizers,
the old energy and the residual must be controlled on the same spins
to make this approach work. Section 6 shows why optimizing separate
variance charges still leaves a strict gap if the strict upper bound holds.

The
[Fourier lift](evidence/NOTE_2026-12-14_FOURIER_SIGN_GRAMS.md)
has best iterated limit $1/2$ within its own family. At fixed source
order, allowing several directions per fiber recovers the full real
vector optimum on the cross terms. The [finite check](tests/test_fourier_sign_grams.py)
exhibits a strict gain on a complete signing of order 125.

**December 13 drafts, pending independent review.** The
[adaptive Gaussian lower bound](evidence/NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md)
and [signed shuffle upper bound](evidence/NOTE_2026-12-13_GAUSSIAN_SHUFFLE_BOUND.md)
together give
$$
 0.407162113429<\liminf_n\alpha_n\le\limsup_n\alpha_n\le0.499999.
$$
The first also bounds the product of the two one-sided maxima and
compares $m_N$ with $m_{N-t}$ from below. The second gives an explicit
gap for the [December 12 construction](evidence/NOTE_2026-12-12_STRICT_UPPER.md)
and a bilinear Gale–Berlekamp upper coefficient of $0.995$.
The proposed gap refutes asymptotic Paley optimality E(1) already at
$n=p^2+1$. Neither proof establishes convergence.

The separate [deletion argument](evidence/NOTE_2026-12-13_DELETION_AND_PACKING.md)
shows why clustering of near-maximizers matters for comparing orders.
It forces exponentially many separated witnesses at a positive
fraction of orders and in every putative oscillation band. This draft
uses only the reviewed numerical bounds and awaits independent review.

In the other direction, a [conditional entropy bound](evidence/NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md)
gives a proposed extension cost of at most $(549/550)n$ for one new
vertex at large orders, with a separate saving for growing blocks.
The bound remains above the $\sqrt n$ scale for a single vertex.
The [stable-state packing test](evidence/NOTE_2026-12-13_STABLE_PACKING_AND_ROUNDING.md)
gives a conditional comparison at the exact neutral increment and a
necessary separation property for every nondecreasing step.

A [limit on local comparisons](evidence/NOTE_2026-12-13_COST_OF_LOCAL_COMPARISON.md)
shows that on a positive fraction of doublings between exact minimizers,
a vanishing-error comparison using odd functions of disjoint groups
needs at least $\exp(c n^{3/4})$ choices, even with shared randomness.
This draft does not rule out direct comparisons of the maxima.

A separate September-24 cross-order theorem now applies the new
Guo--Fang--Lu Komlós vector-balancing result to one-vertex extension.
It gives a deterministic reciprocal-square stable-deficit criterion for
`alpha_(n+1)<alpha_n`; conversely, every nondecreasing step forces a linear
family of active stable near-edge states. See
`evidence/NOTE_2026-09-24_KOMLOS_ONE_VERTEX_EXTENSION.md`.

Start with [CORE.md](CORE.md) for the route-neutral mathematics,
[STATUS.md](STATUS.md) for current claims, and [HANDOFF.md](HANDOFF.md) for
continuation. [ARTIFACTS.md](ARTIFACTS.md) records the September reset,
the December branch merges and the scope of the archived research.

The long [solution.md](solution.md), proof notes under `evidence/`, and
theorem checkers under `src/` retain scoped mathematical results. They are
not a complete solution. Historical Paley, residual-(ii), and amplification
ledgers are optional research routes, not global acceptance criteria.

Global status is tracked in `src/original_mo_status.py`; the old E1 status
interface is retained only with separate route-local diagnostics.

A `ReviewedCompletionProof` entry may optionally pin a machine-checked
formalization (`formal_proof_path`/`formal_proof_sha256`, plus a free-text
`formal_verification_note`) alongside its theorem/review pair, following the
provenance pattern of a human-reviewed writeup plus a hash-pinned, ideally
independently-re-kernel-checked formal proof. This is additive schema only:
it does not change how an entry is admitted, and the production registry
remains empty (`OPEN`) regardless.
