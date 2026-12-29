# The convergence question on one page

For each complete signing $A$, let $\Phi(A)$ be the largest absolute
score a player can obtain by choosing spins. Put $m_n=\min_A\Phi(A)$.
Does $\alpha_n=m_n/n^{3/2}$ converge? [See the game](README.md#a-game-on-five-vertices).

The original MO limit is OPEN. Either a complete convergence proof or a
complete nonconvergence proof answers the question. Identifying a value
is a separate claim and is not required for an existence proof.
The [audit](AUDIT.md) gives the exact finish line, [error budgets](docs/audit/benchmarks.md)
and [what has already been tried](docs/audit/routes.md).

## A second sufficient comparison

Keep the minimum over signings and replace only the spin maximum by
$$
 P_n(c)=\frac1n\min_A\log\mathbb E_x\cosh(cQ_A(x)/\sqrt n).
$$
For $c>0$, $0\le\alpha_n-P_n(c)/c\le(\log2)/c$ by keeping a
maximizing antipodal pair. Thus a common order limit at unbounded
fixed $c$ would suffice. The [December 29 draft](evidence/NOTE_2026-12-29_HARD_PRESSURE.md)
gives a limit on an interval starting at zero. Its formula has
limiting slope $1/2$ and would conflict with the [strict upper
draft](evidence/NOTE_2026-12-15_FIRST_SPLIT.md) at large $c$.

The [real pressure](evidence/small_c_pressure_20261217/) uses two
exponential averages over the same signings and spins as the game.
Its value divided by $c$ differs from $\alpha_n$ by at most
$(1+1/n+1/(2\lambda))(\log 2)/c$. Convergence at arbitrarily
large fixed $c$ with $c\lambda\to\infty$ would therefore suffice.
The new argument proves convergence on a small interval of
positive $c$. The formula there [cannot hold throughout](evidence/NOTE_2026-12-16_PLANAR_SERIES.md#5-why-continuing-the-series-does-not-reach-low-temperature).

## One deletion that would suffice

Allow each edge to flip independently with a small fixed probability
$q$. Write $P_q(A)$ for the expected maximum **after** the player
sees the flips. Choose $A$ minimizing it and write $M=M_q(n)=P_q(A)$.
Let $A^{-i}$ delete vertex $i$ and its incident edges.

| Quantity | Why it matters |
| --- | --- |
| $2M/n$ | Average loss on deleting a vertex if the player keeps the old spins and overall sign. Each edge has two endpoints. |
| $3M/(2n)$ | Loss that preserves the normalization to first order. It is the slope of $M(s/n)^{3/2}$ at $s=n$. |
| $M/(2n)$ | If the player recovers at most this much on average, some vertex works. A larger average still leaves individual choices. |

**Missing inequality.** For arbitrarily small fixed $q>0$ and all
sufficiently large $n$, find one exact minimizer and one vertex $i$
chosen **before** the flips such that, after the player chooses again,

$$
 P_q(A)-P_q(A^{-i})\ \ge\ \frac{3M}{2n}-C_q\frac{\sqrt n}{\log^2 n}.
$$

**Why this would finish.** The left side is at most $M_q(n)-M_q(n-1)$.
After normalization all downward steps would sum to a finite amount,
since $\sum_n 1/(n\log^2 n)$ converges from $n=2$ onward. The bounded
normalized minima would converge for each such $q$. Their
[uniform distance](evidence/NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders)
from $\alpha_n$ is at most $4\sqrt q$. Let $q$ decrease to zero **last**.
[Full implication and weaker hypotheses](HANDOFF.md#next-estimate-to-try).

[Moving the deleted row's noise](evidence/NOTE_2026-12-16_CUT_COMPARISON.md#5-how-much-must-come-from-the-deterministic-fields)
onto the surviving edges gives another comparison. In the
modified single deletion, [the lost gain](evidence/NOTE_2026-12-16_ROW_REMAINDER.md#6-what-this-rules-out)
rules out its uniform target with a fixed positive transfer
fraction. Keep the change in the survivor and the row together.

[Keeping the mean absolute field for every spin](evidence/NOTE_2026-12-16_FOLDED_TRANSFER.md#5-what-the-board-gains)
allows half the variance to move. But [the value of seeing
the rows](evidence/NOTE_2026-12-16_GAIN_FROM_OBSERVING_ROWS.md#5-which-uniform-tests-fail)
still rules out using that endpoint alone uniformly at fixed
positive $h$, even in the ordinary growing block comparison.

The [near-winner draft, (7)](evidence/NOTE_2026-12-16_NEAR_WINNERS.md#3-smoothing-at-the-scale-of-one-deletion)
also permits a smooth maximum and any edited survivor fixed before
the flips. [At order ten](evidence/deletion_game_20261215/README.md#an-exact-four-edit-barrier),
the best pair of edits leads away from every shortest repair.
At budget $r=O_q(n/\log^2 n)$ one may [use fractional edits or
stop when no addition, drop or exchange helps](evidence/NOTE_2026-12-16_LOCAL_EDITS.md).
Either costs at most the allowed error compared with the best list
of at most $r$ edits. It remains to show enough saving.

## When the designer can see noise

At order ten [one bit about four flips](evidence/preprint_delta_20261220/)
lets the designer choose between two deletions and meet the target
throughout the test interval. The conditional survivor law changes.
For an all-orders proof the cost of this change matters.

In the [protected version](evidence/NOTE_2026-12-20_PARITY_REPAIRS.md)
the designer may ask product questions, choose the vertex, rearrange
the edges and replace individual signs with products. A total of
$O_q(n/\log^2 n)$ questions and replacements fits the error above.
Choosing **only** the vertex has [limited benefit](evidence/NOTE_2026-12-20_PARITY_PRICES.md).
At that budget it improves the best fixed deletion by $o(\sqrt n)$.
The remaining test is to achieve the slope with an affordable rule
at an exact minimum, including the change in the fee.

For a deletion alone, [seeing a first round of flips](evidence/NOTE_2026-12-16_EARLY_FLIPS.md#4-which-comparisons-the-bound-permits)
at rate $O_q(1/\log^6 n)$ costs at most the allowed error.
[Paying to leave some signs fixed](evidence/NOTE_2026-12-16_PROTECTED_EDGES.md#5-use-the-smaller-boards-freedom-to-protect-edges)
also permits changing $O(\sqrt n)$ signs **after** that first round
in a modified comparison.

## Which evidence changes the next move?

* [Five vertices](README.md#what-would-prove-convergence) show how the
  player can recover every lost point. Track the new maximum.
* [A counterexample at arbitrarily large orders, equation (12)](evidence/NOTE_2026-12-15_SIGNING_PRICES.md#5-the-entropy-difference-alone-can-miss-the-drift)
  defeats averaging over deletions of arbitrary near-minimizers.
  Keep the exact optimizer and the freedom to choose one vertex.
* [Adding a random vertex](evidence/NOTE_2026-12-15_EDGE_ROW_COMPARISON.md)
  gives an upper estimate of order $\sqrt n$ for fixed $q$.
  It does not supply the lower estimate or the coefficient above.
* [Keeping a random subset](evidence/NOTE_2026-12-16_MASKED_FIELDS.md)
  of at most $76.3\%$ of any board gives an exponentially small
  chance of reaching normalized score $1/2$ or lower as the subset
  grows. The one-vertex choice lies outside this range.
* For a [uniform growing block](evidence/NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md)
  of size $k=o(N)$ in a minimizing board, the typical optimum
  matches the independent sign limit after normalization. Its
  scale $k^{3/2}$ falls short of $k\sqrt N$. Keep the interaction
  with the rest of the board.

These recent arguments are drafts. The [reviewed bounds](CORE.md)
locate the possible limits. [Building larger signings](README.md#can-we-build-up-from-a-good-order-instead)
would also suffice if the error stayed small for **all** large multiples.
No proof architecture is prescribed.

Keep this page short. Change it when a result proves a needed implication,
changes its hypotheses or rules out the proposed step. Keep supporting
calculations and other attempts in the [log](RESEARCH_LOG.md) and
[archive](ARTIFACTS.md).

Completion requires a self-contained, reviewed proof whose actual
conclusion answers the original question. Finite computations, conditional
lemmas, renamed gates, or all-true route checkboxes are not completion.
