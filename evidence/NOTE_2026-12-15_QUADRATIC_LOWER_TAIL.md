# A lower tail at speed n² for Boolean quadratic maxima

15 December 2026. Analytic research draft for independent review.

**Main result.** Assign independent fair signs to the edges of the
complete graph. For every fixed $z<2/\pi$ there is $c_z>0$ such that
for all sufficiently large $n$,
$$
 \Pr\{\Phi(A)\le z n^{3/2}\}\le \exp(-c_z n^2),\qquad
 \Phi(A)=\max_{x_i=\pm1}\left|\sum_{i<j} A_{ij}x_ix_j\right|.       \tag{1}
$$
For $z=1/2$ one may take $c_z=1/750$. Even if the signing on the
first $\lfloor n/2\rfloor$ vertices is prescribed arbitrarily, one
may take $1/30000$ with the other edges independent fair signs.
All constants here use natural logarithms.

This answers the question of the **scale** of rarity in a range
covering the reviewed interval for both limiting endpoints.
For $1/2<z<2/\pi$, [CORE §6](../CORE.md) supplies a good signing
eventually, so the probability is between $\exp(-\binom n2\log2)$
and $\exp(-c_z n^2)$. For $z\le1/2$ we allow empty events.
The [September greedy estimate (19)](NOTE_2026-09-05_INDUCED_OPTIMIZER_RESTRICTIONS.md)
gave an exponent of order $n$ below $2\sqrt{2/\pi}/3$.

**Remaining question.** The [direct-limit criterion](NOTE_2026-09-02_DIRECT_LIMIT_LITERATURE_AUDIT.md)
would use convergence of the rate, allowing infinity. A positive
lower bound on the rate cannot distinguish emptiness from a small
positive probability. Section 6 places the result alongside the
existing abundance bound.

## 1. Free edges and a change of measure

Let $G=([n],E)$ be the graph of free edges, with degrees
$d_i\ge\delta n$ for a fixed $\delta>0$. On the other edges fix arbitrary
signs. Write $U$ for the independent fair law on $E$, $P$ for any
other law there and $D=D(P\Vert U)$. We use $\Phi$ on the completed
signings. Take fixed nonnegative weights $w_0,\ldots,w_L$, with
$\sum w_j^2=1$ and $w_j=0$ for $j>L$. Define
$$
 \begin{aligned}
 a&=\sum_{j\ge0}w_j w_{j+1},\qquad
 \mu_G=\frac1n\sum_i\sqrt{d_i/n},\\
 b_{lh}&=\sum_{j\ge0}w_{h+j}w_{l-h+j}\quad(0\le h\le l),\\
 T_l&=\sum_{h=0}^l b_{lh},\qquad
 R=\sum_{3\le l\le2L,\ l\ {\rm odd}}\frac{T_l^2}{l+1}.
 \end{aligned}
$$
In particular $T_1=2a$. We prove the uniform inequality
$$
 \frac{\mathbb E_P\Phi}{n^{3/2}}\ge
 \frac2\pi\left[
 a\mu_G-\left(\sqrt2\,a+\sqrt{R/(2\delta)}\right)
                       \sqrt{2D/n^2}\right]-o_{L,\delta}(1).         \tag{2}
$$
The error is uniform in $P$, the graph and the prescribed signs.

The idea is to generate a spin test from a *fair* random signing
$J$. A coupling changes $J$ to a signing $Y$ with law $P$. We use
the same spin test to score $Y$. For this to cost little, the
correlations of the test must have small sum of squares. Exposing
the edges in random order further reduces the cost of long paths.

Here is the coupling in detail. Choose a uniform random ordering
of $E$ independently of $J\sim U$. For each successive edge $e$
let $m_e$ be its conditional mean under $P$ given the earlier $Y$'s
in this order. When $m_e>0$, change $J_e=-1$ to $+1$ with
probability $m_e$, leaving $+1$ alone. Use the sign-reversed rule
when $m_e<0$, and no change at zero. Use fresh independent coins.
This gives $Y\sim P$ for every order. Conditional on the order,
the past and the whole $J$, averaging the new coin gives
$$
 \mathbb E[Y_e-J_e\mid\text{order, past},J]=m_e-|m_e|J_e .
$$
The chain rule gives $\sum_e\mathbb E m_e^2\le2D$ since the relative
entropy of a sign of mean $m$ from a fair sign is at least $m^2/2$,
by two derivatives. In particular, for any functions $f_e$ of $J$,
$$
 \left|\mathbb E\sum_e(Y_e-J_e)f_e(J)\right|
 \le 2\sqrt{2D}\left(\sum_e\mathbb E_U f_e(J)^2\right)^{1/2}.        \tag{3}
$$
Here and below, sums over $e$ are over free edges unless specified.
One cannot treat $Y_e-J_e$ as independent of the test.

## 2. Spin tests from simple paths

Draw a fair orientation $s=\pm1$, independent of the signing and
coupling. For a simple path $p=(v_0,\ldots,v_r)$ in $G$ let
$$
 W(p)=\prod_{i=0}^{r-1}d_{v_i}^{-1/2},\qquad
 J(p)=\prod_{i=0}^{r-1}J_{v_i v_{i+1}} .
$$
The empty products for a path of length zero equal one. With
$e_j$ the coordinate vectors define
$$
 V_i(s)=\sum_{r=0}^L w_r s^r
       \sum_{p:\,v_0=i,\ |p|=r} W(p)J(p)e_{v_r},\qquad
 M_{ij}(s)=\langle V_i(s),V_j(s)\rangle .
$$
Only paths with all vertices distinct are used. Normalize each
$V_i(s)$ to length one, assigning a private orthogonal unit vector
if it vanishes. Denote the resulting Gram matrix by $H(s)$.
Take the signs of the projections of a common independent standard
Gaussian onto these unit vectors. The conditional signed correlation
of the spins, averaged over $s$ and the Gaussian, is
$$
 C_{ij}(J)=\mathbb E[s x_i x_j\mid J]
          =\frac2\pi\mathbb E_s\arcsin H_{ij}(s) .
$$
The equality follows by the uniform angle in the plane of the
two vectors, also at parallel or opposite vectors by continuity.

For each $i\ne j$, $\mathbb E_U C_{ij}=0$, including on prescribed
edges. Switching the free signs incident to $i$ multiplies every
path product by the switching signs at its endpoints. Thus the Gram
entry changes sign while the two norms stay the same. The zero-vector
convention also gives zero off-diagonal correlations there.
Prescribed edges contribute zero **in expectation** to our signed
score. We conclude that
$$
                    \mathbb E_P\Phi\ge\mathbb E\sum_{e}Y_e C_e(J).
                                                                    \tag{4}
$$
No maximizer of $Y$ has to be predicted by the test.

## 3. Which paths survive the correlation calculation

For a simple path $p=(v_0=i,\ldots,v_l=j)$ define
$$
 g_{ph}=\prod_{0\le k\le l,\ k\ne h}d_{v_k}^{-1/2},\qquad
 B_p=\sum_{h=0}^l b_{lh}g_{ph}.
$$
This is invariant under reversal. Define the odd path polynomial
$$
 Z_{ij}=\sum_{l\le2L,\ l\ {\rm odd}}\ \sum_{p:i\to j,\ |p|=l}
                      B_p J(p).
$$
Uniformly for $i\ne j$ we claim
$$
       \left\| C_{ij}-\frac2\pi Z_{ij}\right\|_{L^2(U)}
                             =O_{L,\delta}(1/n).                    \tag{5}
$$
All constants in this section may depend on the fixed $L,\delta$.

**Path count.** An entry of $M(s)$ sums pairs of paths starting
at $i,j$ with a common end. Split according to whether the union
is a tree or contains a cycle. For $i\ne j$ the part containing
cycles has second moment $O(n^{-2})$. Indeed in the expansion of its
square the union of the four paths is connected, contains a cycle
and includes both fixed vertices. A nonzero expectation requires every
edge to occur an even number of times. If the total path length is
$m$, there are at most $m/2$ distinct edges and hence at most $m/2$
vertices, by the cycle. For each of the boundedly many abstract
patterns there are at most $n^{m/2-2}$ labelings and the weight is
$O(n^{-m/2})$. When $i=j$ there is only one fixed vertex, yielding
$O(n^{-1})$ instead.

In a tree the two paths have a common tail after they meet. For
$i=j$ they coincide. Their total contribution then equals
$\sum_r w_r^2$ up to $O(1/n)$, since the sum of $W(p)^2$ at each
length is the probability a simple random walk has not repeated
a vertex. At any step the probability of hitting an earlier vertex
is at most $(2L+1)/(\delta n)$.

For $i\ne j$, the two paths before meeting form a unique simple path
$p$ from $i$ to $j$, meeting at its $h$th vertex. The tail of length
$m'$ contributes its squared weight. Summed over allowed tails this
is $1+O(1/n)$, by the same walk bound also avoiding the rest of $p$.
The remaining weight is $g_{ph}w_{h+m'}w_{l-h+m'}$ and the sign is
$s^l J(p)$. Thus the tree part has coefficients $s^l B_p$ up to a
relative $O(1/n)$, by nonnegativity of the weights. The distinct
simple paths for fixed ordered endpoints have distinct edge sets,
so their sign products are orthonormal. There are at most $n^{l-1}$
paths of length $l$ with coefficients $O(n^{-l/2})$. Consequently
$$
 \|M_{ii}(s)-1\|_2=O(n^{-1/2}),\quad
 \|M_{ij}(s)\|_2=O(n^{-1/2}),\quad
 \|\mathbb E_s s M_{ij}(s)-Z_{ij}\|_2=O(1/n)
 \quad(i\ne j\text{ for the last two}).
$$
The last estimate uses the orientation average to remove even lengths.

**Normalization.** The first two estimates hold also in $L^4$.
Indeed every polynomial $f$ of degree at most $m$ on the fair sign
cube satisfies $\|f\|_4^2\le3^m\|f\|_2^2$. Write $f=g+\epsilon h$
in the last variable and use
$\mathbb E f^4=\mathbb E(g^4+6g^2 h^2+h^4)
\le(\|g\|_4^2+3\|h\|_4^2)^2$. Induct on the number of variables,
using degree at most $m-1$ for $h$ and starting with constants.

Both diagonals lie in $[1/2,3/2]$ outside an event of probability
$O(n^{-2})$. On the good event,
$$
 |\arcsin H_{ij}-M_{ij}|
 \le C\big[|M_{ij}|^2+
          |M_{ij}|(|M_{ii}-1|+|M_{jj}-1|)\big] .
$$
Use $|\arcsin u-u|\le C u^2$ on $[-1,1]$ and the derivative of the
inverse square root on the stated interval. The $L^2$ error here is
$O(1/n)$ by Cauchy–Schwarz. On the exceptional event the bounded
arcsine contributes $O(1/n)$ to this norm and the $M_{ij}$ term
does too by its fourth moment. This proves (5).

## 4. Revealing the edges

By (5), replacing the correlations in (4) by $(2/\pi)Z_e$ costs
$O(n)$ in absolute expected score, since $|Y_e|=1$. The length-one
term of $Z_{ij}$ on $e=ij$ is $a_e J_e$ where
$a_e=a(d_i^{-1/2}+d_j^{-1/2})$. Hence
$$
 \sum_e a_e=a n^{3/2}\mu_G,\qquad
 \sum_e a_e^2\le2a^2 n,\qquad
 \mathbb E Y_e J_e=1-\mathbb E |m_e|.
$$
The total loss on these terms is at most $\sqrt{2D}\sqrt{2a^2 n}$.

For an odd simple path $p$ of length $l\ge3$ from $i$ to $j$ the
edge $e=ij$ does not occur in $p$. Thus the $J_e$ and $|m_e|J_e$
terms of the coupling have zero product expectation with $J(p)$.
Only $m_e$ can contribute. As $m_e$ depends only on the order,
earlier fair signs and earlier coins, we may discard every path
containing an edge later than $e$. Write $Z_e^{\rm past}$ for the remaining
sum over lengths at least three. Orthogonality conditional on the
order yields
$$
 \sum_e\mathbb E (Z_e^{\rm past})^2
     =\sum_{e=ij}\sum_{\substack{p:i\to j\\l\ge3\ {\rm odd}}}
                      B_p^2/(l+1)
     \le nR/(2\delta),                                              \tag{6}
$$
where each free edge is counted in one orientation and $l=|p|$.
The factor $1/(l+1)$ is the probability of $e$ coming last among
these $l+1$ distinct edges.

For the inequality, allow all simple paths of length $l$ in both
directions and divide by two. For each $h$,
$g_{ph}^2=W(p)^2 d_{v_h}/d_{v_l}\le W(p)^2/\delta$.
Summing $W(p)^2$ costs at most $n$ over all starts. By the triangle
inequality in the Euclidean norm over paths, $\sum_p B_p^2\le
nT_l^2/\delta$ before dividing by two. Cauchy–Schwarz gives a loss
of at most $\sqrt{2D}\sqrt{nR/(2\delta)}$ on the long paths.
Adding the two losses in (4) proves (2).

## 5. Lower tails, including completions

For a nonempty event $\mathcal A_z=\{\Phi\le z n^{3/2}\}$, take
$P=U(\cdot\mid\mathcal A_z)$ in (2). Then $D=-\log U(\mathcal A_z)$.
For any sequence of free graphs as above, put
$\mu=\liminf\mu_G$. For $a>0$ this gives
$$
 \liminf_{n\to\infty}\frac{-\log U(\mathcal A_z)}{n^2}
 \ge \frac{(a\mu-\pi z/2)_+^2}
           {2(\sqrt2\,a+\sqrt{R/(2\delta)})^2}.                     \tag{7}
$$
Use infinity for an empty event. The bound is uniform over prescribed
signs, even if they depend on $n$. For equal weights on $0,\ldots,L$,
$a=L/(L+1)$, so every $z<2\mu/\pi$ gives a positive bound by choosing
a sufficiently large **fixed** $L$. In particular $\mu=1$ gives
(1). For the complete graph one can pass to $\delta\uparrow1$ in
(7), using the bound separately for each $\delta<1$.

More generally, fix all signs inside $k$ vertices where $k/n\to r<1$.
Then $\mu=1-r+r\sqrt{1-r}$.
When $k=\lfloor n/2\rfloor$ we may take $\delta=1/2$,
$\mu=(1+1/\sqrt2)/2$, so the threshold is about $0.54339$.
For $z=1/2$ use these finite choices, normalizing each weight list
by its Euclidean length.

| Free edges | Weights before normalization | $a$ | Upper bound on $R$ | Lower bound in (7) exceeds |
| --- | --- | --- | --- | --- |
| All | $1,2,3,4,4,3,2,1$ | $14/15$ | $4.241$ | $1/750$ |
| All except the first block of size $\lfloor n/2\rfloor$ | $1,2,3,4,5,6,6,5,4,3,2,1$ | $88/91$ | $10.662$ | $1/30000$ |

For example the odd $T_l$ starting with $l=1$ are
$(112,174,174,130,70,24,4)/60$ and
$(352,622,766,780,690,532,350,190,80,24,4)/182$.
Use $\pi<22/7$, $\sqrt2<1.415$, $1/\sqrt2>0.707$ and upper bounds
$1.457,3.266$ for the two square roots involving $R$. The strict
inequalities allow the stated constants eventually. No numerical
threshold for how large $n$ must be is claimed.

**Consequence for construction.** Even given a best signing of
order $\lfloor n/2\rfloor$, any list of $\exp(o(n^2))$ completions
with uniform marginals conditional on the given signing fails to
reach $\Phi\le n^{3/2}/2$ with probability tending to one.
Use the union bound. Independence across the list is unnecessary.
This does not preclude choosing a structured or nonuniform completion.

## 6. Where the count still enters

Write $d=\binom n2$, $C_n(z)=\#\{A:\Phi(A)\le z n^{3/2}\}$ and
$s_n(z)=d^{-1}\log(1+C_n(z))$ as in the
[bounded counting entropy criterion](NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md).
For every $z\le1/2$, (1) with the explicit constant gives
$$
               \limsup_n s_n(z)\le\log2-2/750 .                    \tag{8}
$$
Indeed $C_n(z)\le 2^d\exp(-n^2/750)$ eventually. This upper bound
grows exponentially, so adding one does not affect its rate.
Conversely at every $z>\liminf\alpha_n$ the September counting
argument gives $\limsup s_n(z)>0$, even an explicit bound depending
on the distance to that endpoint.

Thus a threshold strictly between the two limiting endpoints would
have to alternate between an empty event along one subsequence and,
along another, a set with positive entropy **strictly below** the
full entropy. To conclude convergence one still needs to rule out
that alternation. No existence of a limiting rate function, no
numerical improvement to the endpoints and no distribution of
optimizers follows from (2).

**Checks.** The [finite tests](../tests/test_quadratic_lower_tail.py)
include exact path and coupling calculations and verify the rational
margins in §5. They do not prove the uniform estimates as $n$ grows.
