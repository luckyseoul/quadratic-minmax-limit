# What is settled, and what would prove convergence?

**Research audit · 21 December 2026 · Paused**

[Proof benchmarks](docs/audit/benchmarks.md) · [Results by route](docs/audit/routes.md) · [Evidence and corrections](docs/audit/README.md) · [Filterable work index (Excel)](docs/audit/work-index.xlsx)

**The missing result is control of the change in the optimum across orders.**
We know an interval containing every possible limiting score. We can
transfer results between nearby orders. We have no bound forcing the
difference between arbitrarily late high and low optima to vanish.
A proof can settle existence without computing the limiting number.

## Scorecard

For a symmetric zero-diagonal matrix whose off-diagonal entries are signs, write

$$
Q_A(x)=\sum_{i\lt j}A_{ij}x_ix_j,\quad
\Phi(A)=\max_{x\in\{\pm1\}^n}|Q_A(x)|,
\qquad m_n=\min_A\Phi(A),\qquad \alpha_n=m_n/n^{3/2}.
$$

Let $L=\liminf\alpha_n$ and $H=\limsup\alpha_n$. The designer commits to
**one complete signing** before the player chooses the spins. The [global
registry](src/original_mo_status.py) is valid and empty at the audited revision.

| Question | Status | What the evidence supports |
| --- | --- | --- |
| Are the scores bounded and are the cluster points understood? | **Reviewed** | The raw minima increase weakly. Consecutive normalized changes tend to zero. The set of limit points is the entire interval $[L,H]$. [Core proofs](CORE.md) |
| How far apart can the endpoints be? | **Reviewed** | $B_\infty\le L\le H\le 1/2$. The lower constant is a supremum of fixed-depth bounds, with $B_\infty>B_2$ and $B_2\approx0.3258669876$. The upper bound uses admissible constructions. [Hierarchy](evidence/NOTE_2026-09-24_TIE_RESOLVED_INFINITE_LADDER.md) |
| How much tighter are the proposed bounds? | **Draft** | [Terminal region](evidence/NOTE_2026-12-14_TERMINAL_REGION.md) and [first split](evidence/NOTE_2026-12-15_FIRST_SPLIT.md) would give $0.4552\lt L\le H\lt0.49978$, hence $H-L\lt0.04458$. Both analytic arguments await independent review. |
| Which small minima are known? | **Finite** | [Values through 15](evidence/exact_m_table.json) include external lower-bound certificates. Order 16 is still either 28 or 30 under that record. Larger witness scores give upper bounds. [Trust boundaries](docs/audit/routes.md#finite-minima-and-witnesses) |
| Does a good order control all later ones? | **Partial** | [Ratio-dense transfer](CORE.md#5-transfer-along-ratio-dense-subsequences) works when consecutive reference orders have ratio tending to one. Whether near-best orders can cover every large scale is unknown. |
| Is the Paley score always within two of optimal for primes $p\ge5$? | **Refuted** | At order 26 the reference scores 65 and a signing scores 61. At order 50 the scores are 175 and 169. [Eventual and normalized gaps](docs/audit/routes.md#paley-and-the-historical-propositions) are separate questions. |
| Does the sequence converge? | **Unproved** | Need $H=L$. No route below has supplied the comparison for actual minima with its full quantifiers. |
| Does it fail to converge? | **Unproved** | Need $H>L$. No separated infinite subsequences of actual optimal values have been certified. |
| Is a limiting value known? | **Unproved** | Even if existence is proved, identifying the common endpoint is a separate step. Neither $1/2$ nor any other value is assumed. |

“Reviewed” records the repository's author-reviewed core. A finite
certificate settles only its stated finite object. A draft may contain
a complete argument on paper while still needing review. A conditional
result leaves its hypothesis to be proved. See the [ledger of scoped
results, counterexamples and retractions](docs/audit/routes.md).

![The reviewed interval and the proposed tighter interval on a common scale](docs/figures/bounds.svg)

The upper bar uses the explicit weaker lower bound $B_{\rm tilt}$.
The length of either bar measures uncertainty about the endpoints.
It gives no percentage of a convergence proof.

## The exact finish line

For every $\varepsilon>0$, find $N$ so that

$$
\alpha_m\ge\alpha_n-\varepsilon\qquad\text{whenever }m\ge n\ge N.
$$

**This one-sided test is necessary and sufficient.** Indeed, the largest
possible drop after $N$ is bounded by the range of that tail, which
tends to $H-L$. For every $N$ one can choose $n\ge N$ with $\alpha_n$
arbitrarily close to $H$ and then a later $m$ with $\alpha_m$
arbitrarily close to $L$. So the supremum of those drops tends to
exactly $H-L$. The same reasoning
with the low order first shows that a uniform bound on late rises,
$\alpha_m\le\alpha_n+\varepsilon$ for $m\ge n\ge N$, is also equivalent.

This explains the difficulty with local evidence. Tiny adjacent steps
can accumulate over arbitrarily long runs. The [scalar counterexample](evidence/NOTE_2026-10-20_SCALAR_AXIOM_FULL_GAP.md)
obeys monotonicity and the raw step ceiling while oscillating across
any prescribed positive subinterval of $(0,1/2]$. It is an artificial
sequence. It rules out that inference from the bounds alone.

For a **negative** answer it would suffice to find fixed $a\lt b$ and
two sequences of growing orders. On the low orders exhibit one signing
with score at most $a n^{3/2}$. On the high orders prove **every**
signing scores at least $b n^{3/2}$. Two different construction
scores, or a counterexample to one proof strategy, cannot supply the
second assertion.

## One concrete theorem that would finish the job

Flip each edge independently at rate $q$. Let $P_q(A)$ be the expected
maximum after the player sees the flips, and $M_q(n)=\min_A P_q(A)$.

**Missing.** For arbitrarily small fixed $q>0$, find a constant $C_q$
such that at every sufficiently large $n$, some exact minimizer $A$
has a vertex $i$ chosen **before** the flips with

$$
P_q(A)-P_q(A^{-i})\ \ge\
\frac{3M_q(n)}{2n}-C_q\frac{\sqrt n}{(\log n)^2}.
$$

The average loss with the old spins and their old orientation is
$2M_q(n)/n$ because every edge has two ends. The target asks for one
deletion that keeps three quarters of **that average** after the player
optimizes again, up to the stated error. It makes no demand on the
other vertices.

**Why it works.** The smaller minimum is at most $P_q(A^{-i})$.
Thus the displayed saving is a lower bound for the increase of the
minima from $n-1$ to $n$. After normalization the possible drops
are summable. For each such fixed $q$ the normalized noisy minimum
would converge. The [uniform approximation](evidence/NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders)
then gives $H-L\le4\sqrt q$. Take $q$ to zero last. The [full
calculation](docs/audit/benchmarks.md#the-error-that-can-be-summed)
includes the exact slope, the error test and the order of limits.

**What the games established.** At $n=10$ and $q=1/16$, the zero-error
target is about $2.646$. Every fixed deletion saves about $2.451$.
An observer who first reads three chosen flips and can report all
three answers can reach about $2.662$. That choice conditions the
surviving signs on the answers. The smaller board can therefore have
a different probability law from the one defining $M_q(9)$.
[Exact game and decision rules](evidence/preprint_delta_20261220/README.md#exact-thresholds)

**Where work stopped.** We can bound the cost of some decisions made
after observing noise. The open step is to show that an admissible
decision actually saves enough at an exact optimum, including its fees.
The small example leaves the eventual test with its allowed error
undecided. The successive-row entropy calculation counts information already present
in the comparison. [Why that calculation is parked](docs/audit/benchmarks.md#two-temperatures-and-the-duplicate-calculation)

## Other ways to finish

Each row is an alternative. **One** valid comparison suffices. The
[benchmarks](docs/audit/benchmarks.md) give the precise hypotheses and
indicate which steps are conditional on drafts.

| Route | Available | Still needed |
| --- | --- | --- |
| [Extension](docs/audit/benchmarks.md#add-a-vertex) | Exact row formula and sufficient geometric tests | One legal row at the normalization threshold with summable excess at all large orders, or an equivalent cumulative guarantee |
| [Amplification](docs/audit/benchmarks.md#transfer-across-scales) | Restriction fills small gaps. Special sources can be enlarged. | Enlarge sources approaching $L$ to **all** sufficiently large multiples with a uniform error going to zero, or prove both summable multiplier bounds |
| [Paley orders](docs/audit/benchmarks.md#transfer-across-scales) | The reference score is exact at $p^2+1$. These orders capture both endpoints. | Convergence of the normalized gap between reference and optimum, allowing a positive limiting gap |
| [Counting](docs/audit/benchmarks.md#count-actual-signings) | A threshold between the endpoints would alternate between empty and exponentially populated. | Exclude that alternation on a dense set of thresholds for the hard maximum |
| [Pressure](docs/audit/benchmarks.md#take-the-large-coupling-limit-last) | Uniform approximation and a draft limit at small positive coupling | Real pressure limits at arbitrarily large fixed couplings with vanishing approximation error |
| [Edited deletion](docs/audit/benchmarks.md#compare-one-edited-survivor) | Several draft bounds pay for selection, perturbations and repairs. | Reach the slope in **one** objective under its own cost and information rules |

## What to carry forward

* Start with the [route ledger](docs/audit/routes.md) and the [searchable
  index](docs/audit/work-index.xlsx). Look up the quantity, order of play,
  hypotheses and required error before considering a repeat. The
  [research log](RESEARCH_LOG.md) and [historical proposition audit](evidence/PROPOSITION_DEDUP_AUDIT_2026-08-30.md)
  hold the longer arguments and abandoned variants.
* A new proof must supply the missing inequality or a different implication
  for the actual sequence. Larger games, a tighter fixed interval, a new
  identity with the same unknown term, or closing one optional Paley lemma
  do not meet that test.
* For admission, provide a self-contained all-orders theorem and a separate
  review of the conclusion, assumptions and dependencies. Pin both files
  by SHA-256 in the [registry](src/original_mo_status.py). A formalization
  is optional. File integrity and proof review answer different questions.

This audit covers [the paused snapshot](https://github.com/luckyseoul/quadratic-minmax-limit/tree/8f1dc094124fed8b7465b54a23dc60452ed923d7).
It reconciles the research record and verifies provenance. It does not
independently reprove every lemma or rerun the historical searches.
[Coverage, discrepancies and receipts](docs/audit/README.md) · [Handoff](HANDOFF.md)
