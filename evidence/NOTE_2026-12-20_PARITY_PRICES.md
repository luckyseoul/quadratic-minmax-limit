# What a product of noisy signs buys

20 December 2026. Analytic draft. A choice among $n$ deletions
after $d$ product questions improves on the best fixed choice by at most
$$
                  O_q(\sqrt{d\log n}+d/\sqrt n)
$$
in expected score. The query count can be an expectation. In particular
$d=o(n/\log n)$ cannot make up a fixed positive multiple of $\sqrt n$.
At $d=O(n/\log^5 n)$ the entire advantage fits in the summable
error in [the deletion test](../GOAL.md). The bound is uniform in
the starting template. It explains a limitation of the
[order-ten success](preprint_delta_20261220/).

## 1. A bound for linear statistics

Let $X_j$ be independent signs with means $b_j$ and both probabilities
at least $q>0$. A finite decision tree reads products of any subsets,
possibly overlapping, with expected query count $d$. It may use an
independent seed. Write $Z$ for its transcript including the seed.
For a fixed list of real coefficient vectors $w_a$ and a choice
$A=A(Z)$ from the list, suppose $|w_{aj}|\le L$. Then
$$
 \boxed{\displaystyle
 \mathbb E\left[\sum_j w_{Aj}(X_j-b_j)\right]
       \le L\sqrt{5d\,H(A)/q}.}                                    \tag{1}
$$
Entropy here and below uses natural logs. In particular a list of
$k$ choices costs at most $\log k$ in entropy. One may subtract
a common vector from every $w_a$ before computing $L$, since the
corresponding centered sum has mean zero. This assertion concerns
linear statistics alone and needs no spin estimates.

**Proof.** Normalize $L=1$, the zero case being immediate.
Use the [refinement for products](NOTE_2026-12-20_PARITY_REPAIRS.md#2-conditioning-on-a-product-query).
At a refined leaf $z$ a set $J$ of free signs has its original product
law. The other $D$ coordinates are signed products of those free signs,
including constants, and $\mathbb E D\le d/(2q)$. The refinement is
for analysis only.

Fix one row $w=w_a$ and set $U=\sum_j w_j(X_j-b_j)$,
$\psi(\theta)=\log\mathbb E\exp(\theta U)$ under the original law.
For all real $\theta$,
$$
 \log\mathbb E[\exp(\theta U)\mid z]
 \ \ge\ \psi(\theta)+\theta\mathbb E[U\mid z]
                         -\tfrac52\theta^2 D .                      \tag{2}
$$
Indeed tilt the free terms by $\exp(\theta\sum_{j\in J}w_j(X_j-b_j))$.
This gives the original log moment contributions on $J$. The missing
$D$ contributions to $\psi$ are at most $\theta^2/2$ each, by the
second derivative bound on the log moment of one sign. Apply Jensen
to the remaining exponential under the tilted free law. For a free
mean $m_j(\theta)$ in that law,
$m'_j=w_j(1-m_j^2)$. Thus the derivative of the expectation of
**any** signed product on a set $S\subseteq J$ has absolute value at
most
$$
   \sum_{j\in S}(1-m_j^2)\prod_{h\in S\setminus\{j\}}|m_h|
   \le 2\sum_{j\in S}(1-|m_j|)\prod_{h\in S,\,h<j}|m_h|
   \le 2 .
$$
Each lost coordinate consequently costs at most another $2\theta^2$.
At zero tilt the centered free sum has conditional mean zero.
This proves (2), even if many products involve the same free signs.

Write $U_a$ for the statistic of each action. Exponentiating (2)
and averaging shows that for each fixed $a$,
$$
       \mathbb E\exp(\theta\mathbb E[U_a\mid z]
                              -\tfrac52\theta^2 D)\le 1 .
$$
If $\pi_a=\Pr(A=a)$, multiply by $\pi_a$, sum and keep just the
chosen term at each leaf. Jensen for the log yields
$\theta\mathbb E U_A\le H(A)+\tfrac52\theta^2\mathbb E D$.
Minimizing over positive $\theta$, using a limit in a degenerate
case, proves (1).

## 2. Menus of deletions and repairs

Write $m=n-1$ and take a finite list of actions. For action $a$ let
$C^a$ be a board of order $m$ in which each edge is a fixed sign
or $\pm X_j$ with prescribed multiplier. No input is used twice
in any one board. Require the random edges on each board to satisfy
the [two cut conditions](NOTE_2026-12-20_NOISE_GRAPH.md#1-the-two-cut-conditions)
with the same fixed $\alpha>0$. A fixed potential and constraints may
vary with the action. Let $g_a(X)$ be the resulting maximum, with
any deterministic fee included. Define
$$
   c_a=\mathbb E g_a(X),\qquad
   w_{aj}=\tfrac12\big(\mathbb E[g_a\mid X_j=1]-
                       \mathbb E[g_a\mid X_j=-1]\big).
$$
These are expectations **before** querying. Each $|w_{aj}|\le1$
and an unused input has coefficient zero. In the ordinary game with
$X_j=1$ for a retained sign and $X_j=-1$ for a flip, this coefficient
is the [template reversal price](NOTE_2026-12-16_EARLY_FLIPS.md#2-the-part-of-the-variance-seen-by-individual-edges)
on the survivor divided by $2(1-2q)$ for $q<1/2$.

For every choice $A$ by the preceding tree,
$$
 \mathbb E g_A(X)\ge
     \mathbb E\left[c_A+\sum_j w_{Aj}(X_j-b_j)\right]
                         -C_{\alpha,q} d/\sqrt m,                    \tag{3}
$$
$$
 \min_a c_a-\mathbb E g_A(X)
    \le L\sqrt{5d\,H(A)/q}+C_{\alpha,q}d/\sqrt m,                    \tag{4}
$$
where $L=\tfrac12\max_j(\max_a w_{aj}-\min_a w_{aj})\le1$.
Use (1) on the negatives of the prices after subtracting the
midpoint at each coordinate to get (4) from (3). Subtracting
the same full score for every action has no effect. Taking all
vertex deletions on the ordinary noisy template gives the opening
claim. It also applies to every optimizer of the
[protected game](NOTE_2026-12-16_PROTECTED_EDGES.md#3-every-optimizer-has-few-exceptions-per-row)
with its deterministic fee differences.

**Proof of (3).** At a refined leaf with action $a$, use the actual
free signs but replace each of the $D$ lost signs by an independent
private copy from its original law. Call the resulting input $V$.
It has the unconditioned product law. Let $Y_j(V)$ be the winning
spin product at the edge using $V_j$, times its multiplier, or zero
if unused. Evaluating that same response on the actual board gives
$$
 g_a(X)\ge g_a(V)+\sum_{j\notin J}(X_j-V_j)Y_j(V).
$$
At the leaf both covariances of $X_j,V_j$ with $Y_j(V)$ are
$O_{\alpha,q}(1/\sqrt m)$ by the
[product calculation (3)](NOTE_2026-12-20_PARITY_REPAIRS.md#3-testing-a-product-against-the-winning-spin).
For this version each omitted random edge leaves the two cut
conditions with parameter $\alpha/2$ at large orders. Thus the
same proof applies. Moreover $|\mathbb E Y_j(V)-w_{aj}|
\le C_{\alpha,q}/\sqrt m$. The half difference of the two maxima
at the two settings of $V_j$ lies between the two winning products,
which differ only on the deficit-four event. All these bounds
use the independent reference $V$ at the leaf. Replace the mean
of $Y_j$ by $w_{aj}$, losing at most a constant times $1/\sqrt m$
per lost sign. Free terms have zero conditional mean after centering.
Finally average and use $\mathbb E D\le d/(2q)$.

## 3. One question

For a single query $P=\prod_{j\in U}X_j$ the first-order
approximation is two-sided. For fixed $a$ set
$R_a=g_a-c_a-\sum_j w_{aj}(X_j-b_j)$. Apply the leaf proof
of (3) on each of the two answer events separately. Each
$\mathbb E[\mathbf1_{\{P=\pm1\}}R_a]$ is bounded below by
$-C_{\alpha,q}/\sqrt m$ and their sum is zero. Hence
$$
 \operatorname{Cov}(P,g_a)=
       \sum_{j\in U} w_{aj}(1-b_j^2)
              \prod_{\ell\in U\setminus\{j\}}b_\ell
                    +O_{\alpha,q}(1/\sqrt m).                       \tag{5}
$$
In fact (5) holds for **any** sign answer computed using $d$
expected product questions if the displayed sum is replaced by
$\sum_j w_{aj}\operatorname{Cov}(P,X_j)$ and the error by
$O_{\alpha,q}(d/\sqrt m)$.

For $h\ge1$ noisy inputs of common mean $\rho=1-2q\ge0$,
the advantage of choosing between two actions by their product
is at most
$$
             L(1-\rho^2)h\rho^{h-1}+O_{\alpha,q}(1/\sqrt m) .         \tag{6}
$$
Here $\rho^0=1$. Indeed the two actions with their original
probability weights cost at least the best fixed value. The
remaining signed difference is half the difference of their
covariances in (5). Thus at fixed $q$ the leading term is
exponentially small in the length of a long product. Reading
the individual factors, or a nonlinear statistic of them, is a
different experiment.

Neither (4) nor (6) bounds the full value of choosing among an
unrestricted number of ways to rearrange the survivor by a
constant independent of the menu. The
[comparison with the minimum](NOTE_2026-12-20_PARITY_REPAIRS.md)
allows that freedom and has a different reference value.
