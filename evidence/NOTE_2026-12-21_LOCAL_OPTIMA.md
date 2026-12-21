# Scarce successful deletions even after exact local optimization

21 December 2026. Analytic corollary of the
[repair cost draft](NOTE_2026-12-21_REPAIR_COST.md), for independent review.

Write $a(A)=\Phi(A)/n^{3/2}$ at order $n$,
$\Phi(A)=\max_{x_i=\pm1}|x^TAx|/2$, $\alpha_n=\min_A a(A)$ and
$L=\liminf\alpha_n$. Use complete symmetric signings with zero diagonal.
Let $d_*(A,B)$ count the fewest unordered edge reversals needed at
equal order, allowing permutations, vertex switching and global
negation for free. This gives a metric on symmetry classes.

**Claim.** There are absolute $b,c,C>0$ with the following property.
For every fixed $0<\delta<1/100$ there are arbitrarily large orders
$n$ and signings $A$ with $a(A)\le L+\delta$ such that

1. For **every** signing $D$ of the same order,
   $$
      \Phi(A)-\Phi(D)\le C\delta\,d_*(A,D)/\sqrt n.                   \tag{1}
   $$
   In particular no change of fewer than $2\sqrt n/(C\delta)$
   edges improves the score, by parity.
2. Simultaneously for **every** $1\le t\le n/2$, the fraction of
   $t$-sets $J$ for which **some** signing $B$ on the survivors satisfies
   $$
     d_*(A^{-J},B)\le b t n,\qquad
     a(B)\le a(A)+\frac{\delta t}{8n}                               \tag{2}
   $$
   is at most $e^{-ct}$.

This improves the [mean deletion obstruction](NOTE_2026-12-14_WALK_RESTRICTIONS.md#3-what-this-rules-out-for-deleting-one-vertex)
in several respects. The same example works at every indicated block
size. The player making the edits can read the entire board, choose
the most helpful edits after deletion, and use a linear budget per
vertex removed. Even the original signing is locally optimal.

For $t=1$ a positive fraction of vertices must fail (2) for every
permitted repair. At a failing set, with $1\le t\le n/2$,
$$
 \Phi(A)-\Phi(B)<
 t\sqrt n\left(\frac32 a(A)-\frac{\delta}{8\cdot2^{3/2}}\right).    \tag{3}
$$
Indeed $1-(1-u)^{3/2}\le 3u/2$ and $(1-u)^{3/2}\ge2^{-3/2}$ in this
range. One may take $\delta\downarrow0$ along a sequence so slowly
that $\delta\log^2 n\to\infty$. The deficit in (3) then exceeds
any fixed multiple of the summable error per vertex. On the same
sequence $a(A)-\alpha_n\to0$ since $\liminf\alpha_n=L$.

## Proof

Use [the fixed fraction estimate (1)](NOTE_2026-12-21_REPAIR_COST.md#1-the-fixed-fraction-estimate)
at initial score cap one, $z=0.52$ and $k/N\in[1/4,1/2]$.
There are absolute $c_0,\eta>0$ such that, uniformly over these
integers $k$, the probability for a uniform $k$-set that its
restriction can be edited to normalized score at most $0.52$
using at most $\eta N^2$ reversals is at most $e^{-c_0 N}$.
Indeed [the masked coefficient (3)](NOTE_2026-12-16_MASKED_FIELDS.md#2-splitting-the-randomness-between-the-bit-and-the-seed)
gives $K\sqrt{1-p}$, which exceeds $0.52$ throughout the interval since
$K>0.76275$. If uniformity failed,
take budgets and exponents tending to zero and a convergent
subsequence of fractions. This contradicts (1) there at the
limiting fraction, since $k\ge N/4$. The score and the allowed
distance are unchanged on applying the free symmetries to an
output to align it with the sampled labels.

Take arbitrarily large $N$ with $\alpha_N\le L+\delta/8$ and an
order-$N$ minimizer. At every order $m\in[N/4,N]$, every score
is at least $L-\delta/8$ in normalized units when $N$ is large
enough. Set
$$
 \lambda=4\delta/(\eta N^2),\qquad b=\eta/4,\qquad
 C=4/\eta,\qquad c=c_0/2.
$$
At any current board $U$ replace it by a minimizer $D$ of
$$
                    a(D)+\lambda d_*(U,D)                          \tag{4}
$$
at the same order. The triangle inequality gives
$a(D)\le a(E)+\lambda d_*(D,E)$ for every $E$. Since the order
$m$ is at most $N$, this gives (1) for $D$ with $n=m$.
The decrease in normalized score is at least $\lambda d_*(U,D)$.
At the initial minimizer no such repair is necessary.

Suppose that at every such locally optimized board of order
$m>N/2$ reached with score at most $L+\delta$, the scarcity conclusion
fails. Choose deterministically one violating size $1\le t\le m/2$.
Draw a uniform $t$-set of remaining labels. With probability greater
than $e^{-ct}$ it is successful as in (2). On success take a witnessing
$B$, then apply (4). On failure abort. Stop successfully on reaching
an order $k\le N/2$. The last order then satisfies $k>N/4$.

On any path of successes, $\sum t/m\le 2\sum t/N\le2$.
Thus (2) increases the normalized score by at most $\delta/4$
in total, and (4) never raises it. Every tested state has score
at most $L+3\delta/8<L+\delta$. By telescoping, the total number
of changes charged by (4) is at most
$$
  \frac{(L+\delta/8)+\delta/4-(L-\delta/8)}{\lambda}
                     =\eta N^2/8 .
$$
The repairs in (2) cost at most $b\sum t m\le\eta N^2/4$.
The terminal signing therefore differs on fewer than $\eta N^2$
edges from the original restriction up to the free symmetries.
Its normalized score is below $0.52$ since $L\le1/2$ by
[the core bound](../CORE.md).

The chance of reaching the terminal interval successfully is at least
$e^{-c N}$. Indeed from order $m$ it is at least $e^{-cm}$ by
induction, multiplying the success probability for the chosen $t$
by the bound for $m-t$. Generate all the draws instead by consuming
a uniform random permutation of the original labels in successive
blocks. The chosen sizes depend only on the revealed history.
Carrying labels through the free permutations keeps the unseen order
uniform conditionally at each step. On a successful path **one**
unconditional suffix of that permutation has a cheap repair.
A union bound over all $k$ in the terminal interval gives probability
at most $N e^{-c_0N}$, a contradiction. Hence at some reached board
all the conclusions hold. Its order exceeds $N/2$, as required.

## Exact minimizers

For every sufficiently large $N$ there exist an order $m\in(N/2,N]$
and an **exact** minimizer $A$ at that order such that simultaneously
for every $1\le t\le m/2$,
$$
 \Pr_J\left\{\min_{B\in\mathcal M_{m-t}}d_*(A^{-J},B)\le btm\right\}
 \le e^{-ct},                                                     \tag{5}
$$
where $J$ is uniform among $t$-sets and $\mathcal M_j$ consists of all
exact minimizers at order $j$. Use the same $b,c$ as above.

Indeed, if this failed for a given large $N$, start at any order-$N$
minimizer. At every order above $N/2$ choose a violating block size
for the current minimizer. After a uniform deletion, move to a
witnessing **exact** minimizer when possible and otherwise abort.
Omit (4) entirely. The induction above gives probability at least
$e^{-cN}$ of reaching some $k\in(N/4,N/2]$ at total cost at most
$bN^2$. Every terminal minimizer has normalized score at most $0.52$
for large $N$ by the limsup bound. The same permutation union bound
gives probability at most $N e^{-c_0N}$, a contradiction.

## Scope

Condition (1) is a price for every edit and an exact exclusion of
small improvements. A true global minimizer would allow price zero.
The proof uses a positive price to keep the accumulated repair cost
below a quadratic budget. Furthermore $e^{-ct}\binom nt$ may exceed
one, even by an exponential factor. In (5) the starting board is globally optimal and the target is
also globally optimal. In (2) the target allows drift but the starting
board need only be locally optimal. The two conclusions need not
hold on the same board. Neither rules out **one** exceptional
successful deletion at an exact minimizer.
