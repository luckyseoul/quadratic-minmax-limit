# Matching a positive fraction of the Taylor coefficients can miss the minimum

16 December 2026. Analytic draft for independent review.

For the [pressure with a minimum over signings](NOTE_2026-12-16_PRESSURE_SERIES.md), even **exact**
agreement of the first $\delta n^2$ Taylor coefficients can coexist
with a fixed gap at a positive real temperature. Here $\delta>0$
is absolute. The example uses a second probability law on the same
complete signings. It has full support, agrees with the independent
fair law on every set of up to $\delta n^2$ edges, and differs from
that law by exponentially little in both directions of relative
entropy. The conclusion concerns attempts to recover the answer
from low degrees or an approximate law. Whether the original fair
law gives a convergent pressure is a separate question.

## 1. Two averages over the same signings

Write $E$ for the edges of the complete graph, $m=|E|=\binom n2$
and $U$ for the independent fair signs on $E$. For a signing $A$
and independent uniform spins $x_i=\pm1$, let
$$
 Q_A(x)=\sum_{i<j} A_{ij}x_ix_j,\qquad
 \Phi(A)=\max_x |Q_A(x)|,\qquad
 Z_s(A;c)=\mathbb E_x \exp(sc Q_A(x)/\sqrt n),\quad s=\pm1 .
$$
For $d,\lambda>0$ put
$$
 \begin{aligned}
 a&=(\log Z_++\log Z_-)/2,& b&=(\log Z_+-\log Z_-)/2,\\
 F_d(A;c)&=a+\frac n d\log\cosh(db/n),\\
 V_P(c)&=-\frac1{\lambda n^2}\log\mathbb E_{A\sim P}
                              \exp(-\lambda n F_d(A;c)).
 \end{aligned}                                                     \tag{1}
$$
All logs use base $e$. At real $c\ge0$,
$$
 0\le F_d(A;c)/n\le c\Phi(A)/n^{3/2},\qquad
 F_d(A;c)/n\ge c\Phi(A)/n^{3/2}-(1+1/d)\log 2.                    \tag{2}
$$
Indeed both spin logs are nonnegative by Jensen. Their maximum
lies in $[c\Phi(A)/\sqrt n-n\log 2,c\Phi(A)/\sqrt n]$ by retaining
one maximizing spin. The loss in replacing their maximum by $F_d$
is at most $(n/d)\log 2$.

**Theorem.** There are absolute $\delta,\eta>0$ and full-support
laws $P_n$ on complete signings, invariant under vertex permutations,
switching signs at vertices and global sign reversal, such that for
all sufficiently large $n$ the following hold.

* $P_n$ and $U$ agree on every marginal on at most $\delta n^2$
  edges. Also
  $D(P_n\Vert U)+D(U\Vert P_n)+\|P_n-U\|_{\rm TV}\le e^{-\eta n^2}$.
* For **all** $\lambda,d>0$ the Taylor coefficients of $V_{P_n}$
  and $V_U$ at zero agree through degree $\lfloor\delta n^2\rfloor$.
* At $c=40,\ d=\lambda=1$,
  $$
     \liminf_n V_{P_n}(40)-\limsup_n V_U(40)>1.                    \tag{3}
  $$

The first two conclusions hold before any real parameters are
chosen. In particular they include mixed derivatives in $\lambda,d$
of the specified coefficients wherever defined.

## 2. A general way to remove an event

On the fair $m$-cube let $B$ be any event of mass $p$. Let $\Pi$
be the orthogonal projection onto the monomials
$\chi_S(A)=\prod_{e\in S}A_e$ with $|S|\le k$. They are orthonormal
and number $D_k=\sum_{j\le k}\binom mj$. The projection kernel is
$\sum_{|S|\le k}\chi_S(A)\chi_S(A')$, of magnitude at most $D_k$.
Thus the operator $T f=\Pi(\mathbf1_B f)$ satisfies
$$
        \|Tf\|_\infty\le pD_k\|f\|_\infty .
$$
If $q=pD_k\le1/4$, the series $f=\sum_{j\ge0}T^j 1$ converges
uniformly, lies in the range of $\Pi$ and obeys
$\|f-1\|_\infty\le q/(1-q)\le2q$. In particular $f>0$.
Set $\rho=\mathbf1_{B^c} f$. Then
$$
      \Pi\rho=f-Tf=1,\qquad 0\le\rho\le1+2q.                      \tag{4}
$$
The first identity gives total mass one and zero expectation of
every nonconstant monomial of degree at most $k$. This gives every
specified fair marginal by expanding its indicator. It also shows
that suppressing the event need not require a signed measure.
Every signed permutation of cube coordinates preserving $B$
commutes with $T$ and preserves $\rho$.

For full support take $\rho_*=(1-r)\rho+r$ with $r=e^{-100n^2}$,
and let $P=\rho_* U$. This preserves the projection and the two bounds in (4). The total variation
distance is bounded by $p+2q$. Since $\rho_*\ge1-2q$ off $B$
and equals $r$ on $B$, we have
$$
 \begin{aligned}
 D(P\Vert U)&\le\log(1+2q),\\
 D(U\Vert P)&\le100 n^2 p-\log(1-2q).
 \end{aligned}                                                     \tag{5}
$$
In particular $P(B)=r p$.

## 3. Application to the optimization

Use $B=\{\Phi(A)\le0.58 n^{3/2}\}$. The
[quadratic lower tail](NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md)
gives $p\le e^{-\gamma n^2}$ for an absolute $\gamma>0$ eventually.
Section 4 below includes the short version needed here. Choose
$k=\lfloor\delta n^2\rfloor$ with $\delta>0$ small enough that
$D_k\le e^{\gamma n^2/2}$ eventually. Indeed for $1\le k<m$,
$D_k\le(em/k)^k$ by putting $z=k/m$ in $z^{-k}(1+z)^m$.
Equations (4)–(5) give the first conclusion for $P_n=P$,
including the symmetries since they preserve $\Phi$.

Each coefficient $[c^j]Z_s$ is a polynomial of degree at most $j$
in the signs. This property survives finite sums and products and
composition with analytic functions at a constant term independent
of the signs, by the Taylor rule for composition. The spin logs
at zero vanish, so it applies to $[c^j]\exp(-\lambda nF_d)$.
Using $A_e^2=1$, this coefficient lies in the range of $\Pi$ for
$j\le k$. Thus the two expectations agree to that order. Their
common constant term is one, so taking the outer log preserves
agreement. This proves the second conclusion.

Finally [the all-orders upper bound](../CORE.md) gives
$\min_A \Phi(A)/n^{3/2}\le1/2+o(1)$. Retain just one minimizer
of probability $2^{-m}$ in the fair expectation in (1) and use
(2). At $c=40,\ d=\lambda=1$,
$$
           V_U(40)\le20+(\log 2)/2+o(1).
$$
On $B$ bound the exponential in (1) by one, and off $B$ apply
the lower bound in (2). This gives
$$
 \mathbb E_{P_n}\exp(-n F_1(A;40))
 \le e^{-100n^2}+\exp[-n^2(23.2-2\log 2)] .
$$
Therefore $\liminf_n V_{P_n}(40)\ge23.2-2\log2$. Subtracting
the preceding upper bound proves (3).

## 4. The needed lower tail directly

Here is a self-contained specialization of the simple-path and
coupling arguments of the [lower-tail note](NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md).
Let $J\sim U$. We construct a random spin depending on $J$, with
conditional pair correlations $f_{ij}(J)$ such that
$$
 \mathbb E\sum_{i<j}J_{ij}f_{ij}(J)
   =\left(\frac2\pi\frac{12}{13}+o(1)\right)n^{3/2},\qquad
 \mathbb E\sum_{i<j} f_{ij}(J)^2=O(n).                            \tag{6}
$$
For $L=12$, let $e_j$ denote the standard basis and define
$$
 V_i=(L+1)^{-1/2}
     \sum_{\ell=0}^L n^{-\ell/2}
       \sum_{\substack{p=(i=v_0,\ldots,v_\ell)\\
                       \text{all vertices distinct}}}
         \Big(\prod_{a=1}^\ell J_{v_{a-1}v_a}\Big)e_{v_\ell},
 \qquad R_{ij}=V_i\cdot V_j .
$$
The term at length zero uses an empty product. Each expectation
of a product of edge signs is zero unless every edge is used evenly.
For a diagonal entry only pairs of identical paths contribute to
its mean, giving
$\mathbb E R_{ii}=(L+1)^{-1}\sum_{\ell=0}^L (n-1)_\ell n^{-\ell}
=1+O(1/n)$ with falling factorials.

For $i\ne j$ we have $\mathbb E R_{ij}^2=O(1/n)$. In the four
paths of a nonvanishing term of total length $h$ there are at
most $h/2$ distinct edges. Their union including the endpoints is
connected because each pair has a common terminal vertex and the
two pairs start at $i,j$. There are at most $h/2-1$ free vertex
labels since $i,j$ are fixed. Each pattern has weight $O(n^{-h/2})$
and there are only boundedly many equality patterns at fixed $L$.
For $\operatorname{Var}(R_{ii})$ first remove all deterministic
pairs of identical paths. There is now one fixed root, but equality
with $h/2$ free labels would require a tree. On a tree the two
simple paths in each pair with the same endpoints must coincide.
This proves $\operatorname{Var}(R_{ii})=O(1/n)$.

The terms contributing to $\mathbb E J_{ij}R_{ij}$ have symmetric
difference of edge sets equal to the single edge $ij$. One path
is the other preceded by that edge, because the longer simple
path visits the shorter path's initial vertex only once.
Counting both orders gives
$$
 \mathbb E J_{ij}R_{ij}=\frac{2}{(L+1)\sqrt n}
                  \sum_{\ell=0}^{L-1}(n-2)_\ell n^{-\ell}
               =\frac{2L}{(L+1)\sqrt n}+O(n^{-3/2}).
$$
Take $x_i$ to be the sign of $V_i\cdot g$ for one standard
Gaussian vector $g$ independent of $J$, with independent fair
ties. Conditional on $J$ the correlation $f_{ij}$ is
$(2/\pi)\arcsin(R_{ij}/\sqrt{R_{ii}R_{jj}})$ for nonzero vectors,
by the uniform angle in their plane, and zero if a vector vanishes.
On the event $R_{ii},R_{jj}\in[1/2,3/2]$ use
$|\arcsin u-u|\le C u^2$ for $|u|\le1$, the bounded derivatives
of the normalizing factor there and Cauchy–Schwarz. We get
$\mathbb E|f_{ij}-(2/\pi)R_{ij}|=O(1/n)$ on this event with the
indicator inside the expectation. Its complement has probability
$O(1/n)$, so contributes the same bound by $|f_{ij}|\le1$ and
$\mathbb E R_{ij}^2=O(1/n)$. The latter second moment and
$|\arcsin u|\le(\pi/2)|u|$ similarly give $\mathbb E f_{ij}^2=O(1/n)$.
These estimates prove (6).

If $p>0$, construct $Y\sim U(\cdot\mid B)$ using $J$ in a fixed
edge order. For each edge $e$ let $m_e$ be the conditional mean
of $Y_e$ given its already generated past. Turn a $J_e$ opposed
to the sign of $m_e$ into its opposite with probability $|m_e|$,
using an independent fresh coin. Leave all other signs unchanged.
This gives the required conditional law since the past is independent
of the next $J_e$. The chain rule for relative entropy gives
$$
       \sum_e\mathbb E m_e^2\le 2D(U(\cdot\mid B)\Vert U)
                                =2\log(1/p),
$$
using the binary divergence lower bound $m_e^2/2$ by two
derivatives in the mean. Conditional on the past and the entire
$J$, the mean change is $m_e-|m_e|J_e$. Thus, by Cauchy–Schwarz,
$$
 \left|\mathbb E\sum_e(Y_e-J_e)f_e(J)\right|
       \le 2\sqrt{2\log(1/p)\,\mathbb E\sum_e f_e(J)^2}.
$$
For fixed $Y,J$ the spin test always gives $\sum_e Y_e f_e(J)
\le\Phi(Y)\le0.58 n^{3/2}$. By (6) and $(2/\pi)(12/13)>0.58$
the left side is at least a positive constant times $n^{3/2}$
eventually. Hence $\log(1/p)\ge\gamma n^2$ for some absolute
$\gamma>0$. The case $p=0$ needs no estimate.

The proof keeps the original sign space and the exact nonlinear
pressure. The new law changes the probability of rare low scores,
which can dominate the outer expectation. An argument exploiting
the full product law past the specified degrees could still
distinguish the two cases.
