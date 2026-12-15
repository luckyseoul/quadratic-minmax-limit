# Comparing a fair new row with random changes on old edges

15 December 2026. Analytic draft for independent review.

Let $B$ be obtained from **any** order-$n$ template by flipping each
sign independently at rate $0\lt q\le1/2$. Add $1\le t\le n$ vertices
with independent fair signs on all new edges to get $B^{+t}$. Write
$Q_B(x)=x^TBx/2$ and $\Phi(B)=\max_x|Q_B(x)|$ on the sign cube. For
$n\ge4$, with absolute implied constants,
$$
 0\le\mathbb E[\Phi(B^{+t})-\Phi(B)]
       \le O\!\left(\min\{t\sqrt{n/q},\, n\sqrt t\}\right).            \tag{1}
$$
The first bound improves the dependence on $q$ in the
[grouping construction](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders)
and removes its score cap. For $t=1$ it also improves the
[second moment argument](NOTE_2026-12-15_NOISY_ENTROPY.md#3-a-direct-row-estimate-including-almost-global-reversals)
in the range $nq\to\infty$ as a bound on the mean. The proof
keeps the old score deficits throughout. The constants below
were chosen for a simple comparison and are large.

A row tests individual spins. A change on an old edge tests only
their products, so it cannot see a global reversal. We first compare
the two tests in a Hamming ball, with one orientation of the spins
fixed. A packing estimate for the old edges pays for choosing the
ball, and concentration pays for the two possible reversals.

## 1. A comparison for arbitrary even scores

Take any even function $f$ on $\{\pm1\}^n$. Put
$d(x)=\max f-f(x)$. For independent uniform ordered pairs
$(I_l,J_l)$ in $[n]^2$ and independent fair signs $\eta_l$ define
$$
 Z_x=2\sum_{l=1}^{Rn}\eta_l x_{I_l}x_{J_l},\qquad
 W=\mathbb E\max_x(Z_x-d(x)),\qquad R=65536 .
$$
Pairs may repeat. A loop gives a common random constant. In particular
$W\ge0$ by testing one maximizer of $f$. If $a$ has independent fair
sign entries, then
$$
 U=\mathbb E\max_x(a\cdot x-d(x))\le W+6\sqrt n.                     \tag{2}
$$
By evenness the maximum in $U$ also allows $|a\cdot x|$.
The process in $W$ is independent of $f$. In particular (2) can be
used conditionally on a realized old signing.

### Comparison inside a ball

For any nonempty $S$ contained in a Hamming ball of radius $n/8$,
$$
 \mathbb E\max_{x\in S}(a\cdot x-d(x))
                  \le \tfrac34 W-\tfrac14\min_{x\in S}d(x).          \tag{3}
$$
First retain only the first sampled pair with first coordinate $i$,
for every $i$ that occurs. Conditional on the list of first
coordinates, all unused terms can be dropped by convexity. The
retained signs $b_i$ and second indices $j_i$ are independent fair
signs and uniform indices, independent of the list. Supply independent
copies also for missing $i$. Average the indicators of occurrence
conditional on $b,j$ and use convexity again to get
$$
 W\ge\mathbb E\max_x\left(2p\sum_i b_i x_i x_{j_i}-d(x)\right),
 \qquad p=1-(1-1/n)^{Rn}\ge1-e^{-R}\ge8/9 .
$$
This step needs no independence between the indicators.

For one coordinate $i$, hold all other terms fixed as scores $u_x$
on $S$. The expected maximum after adding $\frac43 a_i x_i$ is
$$
 \tfrac12\max_{x,y\in S}
       \left(u_x+u_y+\tfrac43|x_i-y_i|\right).
$$
The corresponding expression for $2p b_i x_i x_{j_i}$ is the
expectation over $j_i$ of the same formula with the last term
replaced by $2p|x_i x_{j_i}-y_i y_{j_i}|$. Move the expectation
inside the maximum for a lower bound. If $x_i\ne y_i$, then
$x_j=y_j$ for at least $3n/4$ coordinates, so this new term
averages at least $2p(3/4)|x_i-y_i|\ge\tfrac43|x_i-y_i|$.
For $x_i=y_i$ the comparison is immediate. Replace all coordinates
one at a time and then enlarge $S$ to the full cube on the edge side.
Thus $W\ge\mathbb E\max_{x\in S}(\tfrac43 a\cdot x-d(x))$.
Rearranging gives (3).

### Counting the balls with small deficit

Choose a point $x_1$ of least deficit and remove all points within
Hamming distance $n/8$ of $x_1$ or $-x_1$. Continue on the remaining
set, always choosing a least-deficit point $x_j$. Write $d_j=d(x_j)$.
This produces a partition into pairs of sets $S_j,-S_j$, where $S_j$
lies in the ball about $x_j$ and both minima are $d_j$. For all $j$,
$$
                  W+d_j\ge10\sqrt{n\log j}.                          \tag{4}
$$
For $j\ge2$ compare the first $j$ centers. The fraction $u$ of
coordinates on which any two differ lies in $[1/8,7/8]$, hence
the probability of different products at a sampled pair is
$2u(1-u)\ge7/32$. With probability at least $1/2$, for **all**
pairs of centers the corresponding product vectors of length $Rn$
differ in at least $Rn/10$ positions. Indeed the probability of
failure is at most
$$
    4^n \exp\{-2Rn(7/32-1/10)^2\}\le1/2
$$
by the exponential bound for sums of independent indicators. One
proof bounds the centered log moment generating function by
$\lambda^2/8$ per indicator by integrating its tilted variance,
then optimizes over $\lambda$.

On this event the product vectors have pairwise squared Euclidean
distance at least $D=2Rn/5$. The
[separated sign estimate (10)](NOTE_2026-12-15_NOISY_EXTENSION.md#4-a-sharper-test-on-separated-contenders)
with one row gives
$$
   \mathbb E_\eta\max_{k\le j} Z_{x_k}
          \ge 2\min\{D/64,\sqrt{D\log j/256}\}.
$$
On the other event the conditional expectation is nonnegative.
Now $W+d_j\ge\mathbb E\max_{k\le j}Z_{x_k}$.
Use $\log j\le n$ and $2R/(5\cdot256)\ge100$ to get (4).
For $j=1$ use $W\ge0$.

### Putting the pieces together

By (3)–(4), the mean of the row maximum on either piece of pair
$j$ is at most $W-\frac52\sqrt{n\log j}$. Changing one row entry
can change the maximum by at most two. Revealing entries successively
and using the centered exponential bound for conditional ranges of
length at most two gives a tail at distance $v\ge0$ above the mean
of at most $\exp(-v^2/(2n))$. Thus for $z\ge0$ the probability that
the full row maximum exceeds $W+z$ is at most
$$
   2e^{-z^2/(2n)}\sum_{j\ge1}j^{-25/8}\le4e^{-z^2/(2n)}.
$$
Integrate in $z$ and use $4\sqrt{\pi/2}\lt6$, proving (2).

## 2. Cost of the edge tests after independent noise

Let the upper entries of $B$ be independent signs with probabilities
$p_e\in[q,1-q]$ of a plus, allowing different means. Put
$V=\sum_e 2p_e(1-p_e)$ and $Z^0=B-\mathbb EB$. Then
$$
 K:=\mathbb E\Phi(Z^0)\le\sqrt{8(n+1)(\log2)V}.                       \tag{5}
$$
This is the [symmetrization in (4)](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders).
Subtract an independent copy of $B$ by Jensen. Conditional on the
set of disagreements, the nonzero differences are fair signs times
two. Bound the exponential moment of each signed spin score by
$\exp(2\lambda^2\#\text{disagreements})$, use $2^{n+1}$ tests and
optimize before averaging the square root.

Fix $s=\pm1$, take $f(x)=s Q_B(x)$, and apply the tests of §1.
Before test $l+1$, condition on the first $l$ pairs and their signs.
The current score is
$$
                sQ_B(x)+Q_T(x)+c,\qquad \sum_{i<j}|T_{ij}|\le2l ,
$$
where $T$ and $c$ are fixed under this conditioning. Let $x_*$ be
a maximizing spin chosen by a fixed rule, and let $I$ contain the
edges whose product $x_i x_j$ differs from that of $x_*$ for some
spin at deficit **strictly less than four** in this current score.
Let $I^+$ be those edges of $I$ with $sB_{ij}x_{*,i}x_{*,j}=1$.
Then
$$
 4q(1-q)\mathbb E_B|I^+|\le K,\qquad |I|\le2|I^+|+2l.              \tag{6}
$$

For the first claim use the [switch proof (1)](NOTE_2026-12-15_SPIN_AGREEMENT.md#1-count-edge-products-changed-by-any-contender).
Reversing an edge of $I^+$ makes its opposite product strictly
preferable. Given the other edges, let $y^+,y^-$ be the two
possible winning signed products $s x_i x_j$ for $B_e=1,-1$.
We have $y^+\ge y^-$. The conditional expectation of
$Z^0_e s x_{*,i}x_{*,j}$ is $2p_e(1-p_e)(y^+-y^-)$.
Membership in $I^+$ requires $y^+-y^-=2$. Sum over edges and
use $\sum_e Z^0_e s x_{*,i}x_{*,j}\le\Phi(Z^0)$.

For the second claim partition the vertices into classes on which
$x_i x_{*,i}$ is identical for all these contenders. Precisely the
crossing edges form $I$. Flipping a class of the winning spin
cannot improve its current score. Sum over classes and divide out
the double counting to obtain
$$
 0\le\sum_{ij\in I}(sB_{ij}+T_{ij})x_{*,i}x_{*,j}
            \le 2|I^+|-|I|+2l .
$$

For a sampled non-loop $ij$, let $g$ be the least current deficit
among spins with $x_i x_j=-x_{*,i}x_{*,j}$. For the two choices of
the next sign, the maximum changes by $2$ and $\max(-2,2-g)$.
The conditional mean increase is exactly $(4-g)_+/2$, at most
$2\mathbf1_{\{ij\in I\}}$. A loop has zero mean cost. Every
unordered non-loop has probability $2/n^2$. Summing over $l$
and applying (6) proves
$$
 \mathbb E_B W
       \le \frac{2R K}{n q(1-q)}+4R^2 .                             \tag{7}
$$
Repeated pairs are allowed. The term $4R^2$ pays for the entire
change to the edge coefficients in (6).

## 3. One vertex and a block

For a fixed orientation $s$ the score after adding one row $a$
is $\max_x(s Q_B(x)+|a\cdot x|)$, by optimizing the added spin.
Its increase over $\max_x s Q_B(x)$ is nonnegative. The increase
of the absolute maximum is at most the sum of these increases
over the two orientations. Thus (2) and (7) give
$$
 \mathbb E[\Phi(B^{+1})-\Phi(B)]
       \le 12\sqrt n + \frac{4R K}{n q(1-q)} + 8R^2.                \tag{8}
$$
These expectations include both the old signs and the new row.
If the original flips have common rate $q$, then
$V=n(n-1)q(1-q)$. This proves the one-vertex estimate in (1).

For $t\le nq$ expose the new vertices successively. After $j<t$
additions the order is at most $2n$ and $V\le qn^2+2nj\le3qn^2$.
All entries remain independent with probabilities in $[q,1-q]$.
Equations (5) and (8) bound every expected increment by
$O(\sqrt{n/q})$. For every $t\le n$, the matrix of just the new
edges has at most $2nt$ independent fair signs. By subadditivity
and the same exponential estimate its expected maximum bounds
the cost by $O(n\sqrt t)$. For $t\gt nq$ this is the smaller bound.
Restriction gives nonnegativity. This proves (1).

## 4. Consequences for the minima

For independent flips of a template $A$, put
$P_q(A)=\mathbb E\Phi(B)$, $M_q(n)=\min_A P_q(A)$ and
$m_n=\min_A\Phi(A)$. As in the grouping proof, independent fair
template edges remain independent and fair after the flips.
Average over them to get one fixed extension of a minimizing template.
Thus, uniformly in $0\lt q\le1/2$,
$$
 0\le M_q(n+t)-M_q(n)\le C\min\{t\sqrt{n/q},n\sqrt t\}.              \tag{9}
$$
This is useful even for $q=o(1)$ and $t=o(nq)$.
At $q=1/2$ a [single winning spin](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders)
already gives a lower bound of order $\sqrt n$ for one fair row.
No optimality in the dependence on $q$ is claimed.

Transferring (9) directly to $m_{n+t}-m_n$ costs up to
$4\sqrt q\,n^{3/2}$ for the initial noise. Balancing this with
$t\sqrt{n/q}$ gives order $n\sqrt t$ again. At fixed noise the
coefficient needed for the one-sided order comparison is still
missing. The result describes expected increases under prescribed
randomness. It does not prove a bound of order $\sqrt n$ on
$m_{n+1}-m_n$.

The [finite checks](edge_row_comparison_20261215/result.json)
on [these inputs](edge_row_comparison_20261215/inputs.json)
cover the comparison, switching and block identities. The
all-orders bounds use the proof.
