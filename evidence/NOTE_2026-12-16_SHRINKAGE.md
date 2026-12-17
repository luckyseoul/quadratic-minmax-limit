# Deleting vertices while readjusting every edge magnitude

16 December 2026. Analytic draft for independent review.

Reduce the magnitude of any edge from one to $1-h_e$, charging
$h_e^2/(2\lambda)$. The designer chooses all the reductions and
the initial signs. A cubic charge on $\lambda$ allows the
**same** scale when comparing different orders. This gives an
approximation to the original normalized minima, as accurate as
desired, whose deletion comparison takes the following form.

* The common law in §2 is supported entirely on winning signed
  spins. It can prescribe a whole box of correlations on the erased
  edges while preserving the required correlations off those edges.
* The new choice of **every surviving magnitude** after a deletion
  gives a nonnegative extra saving $R_S$. Equation (8) evaluates
  $R_S$ exactly, with no rounding error on the deletion step.
* In the averaged test (12) the charge for edges lost under a
  deletion cancels the entire contribution of both penalties
  to the first-order target. What remains is the actual interaction
  with the surviving spins and the saving from readjustment.

The last inequality needed for convergence is open. The calculation
uses the [sparse rounding estimate](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#1-uniform-sparse-rounding-near-the-sign-domain)
and [the idea of an order-independent cubic charge](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#1-a-penalty-independent-of-the-order).
The [earlier pressure repair](NOTE_2026-12-15_DELETION_REPAIR.md)
charges violations of a threshold and rounds on the survivor.
Here the game has a hard maximum throughout.

## 1. A modified minimum with a common scale

Write $E$ for the unordered pairs of $[n]$, $n\ge2$. For real
coefficients $C$ let
$$
 Q_C(x)=\sum_{i<j} C_{ij}x_i x_j,\qquad
 \Phi(C)=\max_{s,x_i=\pm1} sQ_C(x).
$$
For a complete signing $A$ and reductions $h\in[0,1]^E$, put
$C_e=A_e(1-h_e)$. Fix $0<\tau\le1$. With Euclidean norms counting
each edge once, define
$$
 \begin{aligned}
 J_\lambda(A)&=\min_h \left\{\Phi(C)+\|h\|^2/(2\lambda)\right\},\\
 F_n&=\inf_{\lambda>0,A}\left\{J_\lambda(A)+
                              \lambda^3/(3\tau^4)\right\}.
 \end{aligned}                                                     \tag{1}
$$
Set $F_0=F_1=0$. The ordinary minimum is $m_n=\min_A\Phi(A)$.
We have
$$
 \begin{aligned}
 0\le m_n-F_n&\le O(\sqrt\tau\,n^{3/2}+n),\\
 p=\frac{\|h\|^2}{2\lambda}
    &=\frac{\lambda^3}{\tau^4},\qquad F_n=\Phi(C)+4p/3 .
 \end{aligned}                                                     \tag{2}
$$
The second line holds at every joint minimum, which exists and
has $\lambda>0$. For sufficiently small fixed $\tau$ and large $n$
there are absolute constants $c,C_0>0$ with
$$
         c\tau^2\sqrt n\le\lambda\le C_0\tau^{3/2}\sqrt n .           \tag{3}
$$

**Proof.** At fixed $h\ne0$ the unique minimizing scale satisfies
$\lambda^4=\tau^4\|h\|^2/2$. After minimizing over the scale the
charge is a constant times $\tau^{-1}\|h\|^{3/2}$, continuous also
at $h=0$. Thus the infimum is attained in $A,h$. Uniformly reducing
all edges by $\epsilon$ at $h=0$ saves $\epsilon\Phi(A)>0$ to
first order and costs $O_{n,\tau}(\epsilon^{3/2})$. This excludes
$h=0$. We have $F_n\le m_n\le n^{3/2}$ by [the core bounds](../CORE.md).
Differentiation in the scale gives $p=\lambda^3/\tau^4$ and
$\|h\|=\sqrt2\lambda^2/\tau^2$.

Round $C$ to independent signs with means $C_e$. The centered
variables have absolute value at most two and total variance
$V\le 2\sum h_e\le2\sqrt{|E|}\|h\|\le2n\lambda^2/\tau^2$. The
[rounding bound (1)](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#1-uniform-sparse-rounding-near-the-sign-domain)
gives a realization of score at most
$\Phi(C)+\sqrt{2VL}+4L/3$, where $L=(n+1)\log2+1$.
In particular
$$
 \frac{\lambda^3}{\tau^4}\le m_n-\Phi(C)\le C_2(n\lambda/\tau+n).
$$
If the first term on the right dominates,
$\lambda\le\sqrt{2C_2}\tau^{3/2}\sqrt n$. Otherwise
$\lambda\le (2C_2)^{1/3}\tau^{4/3}n^{1/3}$ and
$m_n-\Phi(C)=O(n)$. For $n\tau\ge1$ this second upper bound
on $\lambda$ is also $O(\tau^{3/2}\sqrt n)$. This gives
(2) and the upper bound in (3). In particular $\Phi(C)\ge c_1n^{3/2}$ for
small enough $\tau$ and sufficiently large $n$ by the lower
bound in [CORE](../CORE.md). The lower bound on $\lambda$ will
follow from §2. The sequence $F_n$ is nondecreasing, by restricting
at the same scale and averaging over the removed spins.

## 2. Exact optimization on an orthant

Let $\mathcal K_A$ be the convex hull of the vectors
$y_e=s A_{ij} x_i x_j$ over signed spins. For $z\in\mathcal K_A$
and one scalar $v$ define
$$
 \begin{aligned}
 u(v)&=\min(1,\max(0,\lambda v)),\\
 b(v)&=\max_{0\le d\le1}\{dv-d^2/(2\lambda)\}
         =u(v)v-u(v)^2/(2\lambda),\\
 g(v)&=v-b(v).
 \end{aligned}
$$
Then
$$
      J_\lambda(A)=\max_{z\in\mathcal K_A}\sum_e g(z_e).              \tag{4}
$$
Indeed the minimum in $h$ of
$(1-h)\cdot z+\|h\|^2/(2\lambda)$ gives the displayed sum,
with unique minimizer $u(z)$ coordinate by coordinate. The
convex minimax theorem applies on the two compact convex sets.
Equivalently, at the minimizing $h$ for the maximum, the convex
hull of its active gradients intersects the cone of gradients
nonnegative on all feasible directions. If disjoint, strict
separation would give a feasible direction decreasing every
active branch, hence decreasing their finite maximum. This
intersection supplies a maximizing $z$ and gives (4).

Strict convexity makes $h$ unique for fixed $\lambda,A$. Every
maximizing $z$ and that $h$ form a saddle pair. Its representing
spin law is supported on winners for $C$ and satisfies
$$
 \begin{cases}
 z_e\le0 & h_e=0,\\
 z_e=h_e/\lambda & 0<h_e<1,\\
 z_e\ge1/\lambda & h_e=1 .
 \end{cases}                                                       \tag{5}
$$
In particular $\Phi(C)=(1-h)\cdot z\le\sum_e h_e/\lambda$.
Since $\|h\|=\sqrt2\lambda^2/\tau^2$, this yields
$\Phi(C)\le n\lambda/\tau^2$, finishing (3).

**Simultaneous prescription on erased edges.** Suppose $A$
minimizes $J_\lambda$ among all signings. Let $Z=\{e:h_e=1\}$.
For every list $v\in[-1/\lambda,1/\lambda]^Z$ there is a
law supported on winners for $C$ with $z_e=v_e$ on $Z$ and
the first two lines of (5) everywhere else. The convention for
$z$ always refers to the original $A$. For entries below
$1/\lambda$ this need not be a maximizing dual law in (4).

In fact reversing any subset of $Z$ in $A$ keeps $C$ unchanged
at $h$. Hence $h$ is still minimizing in this new orthant.
By (5) a winning law realizes the required conditions off $Z$
and simultaneously $\epsilon_e z_e\ge1/\lambda$ on $Z$ for any
sign choices $\epsilon_e$. The projection onto $Z$ of the compact
convex set of winning laws satisfying the off-$Z$ conditions has
support function at least $\|a\|_1/\lambda$ in every direction $a$
by taking $\epsilon_e=\operatorname{sgn}a_e$. This proves the box
inclusion by separation. No coordinatewise combination of unrelated
laws is needed.

For example, if $W$ is the number of distinct winning product
vectors, then for every $I\subseteq Z$ with $I\ne\varnothing$,
$$
       |I|\le 2\lambda^2\log W_I,\qquad
       W_I=\#\{y|_I:y\text{ wins}\}\le W.                            \tag{6}
$$
Indeed independent fair signs $a_e$ on $I$ must give
$\max_{y\text{ wins}}\sum_{e\in I} a_e y_e\ge |I|/\lambda$
for every outcome. The mean of this maximum is at most
$\sqrt{2|I|\log W_I}$ by summing exponential moments and using
$\cosh u\le e^{u^2/2}$. Also $W_I\le 2^{v(I)}$, with $v(I)$
the number of vertices meeting $I$, by common spin reversal.
Thus every induced subgraph on $t$ vertices contains at most
$2(\log2)\lambda^2 t$ erased edges.

## 3. Reoptimizing the survivor and retaining the interaction

Take a joint minimum in (1). Delete a vertex set $S$ of size
$t$, with complement $U$, lost edges $D$ and surviving edges
$E_U$. Write $A_U,C_U$ for the restrictions and use the same
$\lambda$ as in the original game. Put
$$
 \begin{aligned}
 d_S&=\Phi(C)-\Phi(C_U),&
 p_S&=\sum_{e\in D} h_e^2/(2\lambda),\\
 R_S&=\Phi(C_U)+p-p_S-J_\lambda(A_U)\ge0.
 \end{aligned}
$$
Here $R_S$ counts what is saved by choosing the surviving
reductions anew, keeping the original signs. Thus
$$
              F_n-F_{n-t}\ge d_S+p_S+R_S .                          \tag{7}
$$

For a law $\nu$ on signed spins $(s,x)$ of $U$, use
$v_e=\mathbb E_\nu s A_e x_i x_j$ on each surviving edge and
$v_e=0$ otherwise. This is a point of $\mathcal K_A$ by extending
with independent fair spins. Set
$$
 B(d,v)=b(v)-dv+d^2/(2\lambda)
       =\frac{(d-u(v))^2}{2\lambda}
           +(u(v)-d)(v-u(v)/\lambda)
       \ \ge\ \frac{(d-u(v))^2}{2\lambda}.
$$
The last product is nonnegative in all three regions of the
clipping formula. Subtract (4) on the survivor from the primal
value on the full board. Since $B(h_e,0)=h_e^2/(2\lambda)$,
$$
 \boxed{\displaystyle d_S+R_S=
   \min_\nu\left\{\Phi(C)-\mathbb E_\nu sQ_{C_U}(x)
               +\sum_{e\in E_U}B(h_e,v_e)\right\}.}                 \tag{8}
$$
In particular the attaining law is supported on winners for the
**readjusted** survivor. For any attaining law, $u(v_e)$ is the
unique new reduction on $e\in E_U$. Denote this vector by $h^S$.
Then
$$
             R_S\ge \frac1{2\lambda}
                  \|h^S-h|_{E_U}\|^2.                              \tag{9}
$$
To see this subtract $d_S$ from (8) and use the old survivor
score as an upper bound for $\mathbb E_\nu sQ_{C_U}$.

Write $P=C[S,U]$ and $C_S=C[S]$. For each fixed surviving
response $(s,x)$, extend with $y_i=\operatorname{sgn}(s(Px)_i)$,
choosing either sign at zero. The increase in signed score is
at least $\|Px\|_1-\Phi(C_S)$. Thus at the law attaining (8)
we have the additional bound
$$
      d_S+R_S\ge
       \mathbb E_\nu\|Px\|_1-\Phi(C_S)
              +\frac{\|h^S-h|_{E_U}\|^2}{2\lambda}.                \tag{10}
$$
For a single vertex the internal cost is zero. For a uniform
$t$-set with $t\le n/2$, the [sampling calculation](NOTE_2026-12-14_VERTEX_PRICES.md#3-comparing-variable-numbers-of-whole-rows)
uses only the cap $\Phi(C)\le n^{3/2}$, a zero diagonal and
entries bounded by one. It gives $\mathbb E_S\Phi(C_S)\le96t^{3/2}$.
The interaction in (10) and the change of reductions concern
the **same** reoptimized board.

## 4. What would suffice for convergence

For a uniform $t$-set, each edge is lost with probability
$2t/n-t(t-1)/(n(n-1))$. In (7), using $3F_n/2=3\Phi(C)/2+2p$,
$$
 \begin{aligned}
 F_n-F_{n-t}-\frac{3t}{2n}F_n
   \ \ge\ \mathbb E_S(d_S+R_S)
       -\frac{3t}{2n}\Phi(C)-\frac{t(t-1)}{n(n-1)}p .               \tag{11}
 \end{aligned}
$$
This cancellation is exact. There is no approximation error
from changing the scale with the order.

For example it would suffice to prove, for arbitrarily small
fixed $\tau>0$ and every sufficiently large $n$, at some joint
minimizer and one size $1\le t\le n/(\log n)^4$,
$$
 \boxed{\displaystyle
 \mathbb E_S(d_S+R_S)\ge
       \frac{3t}{2n}\Phi(C)-O_\tau(t\sqrt n/(\log n)^2).}            \tag{12}
$$
In the same range (10) allows replacing $d_S+R_S$ in the
expectation by
$\mathbb E_\nu\|Px\|_1+\|h^S-h|_{E_U}\|^2/(2\lambda)$,
since the averaged internal charge fits the allowance.
One may choose any attaining law for each deletion. For $t=1$,
(12) is equivalently
$$
 \sum_i \big[\Phi(C^{-i})-\Phi(C)+
             s x_i(Cx)_i-R_{\{i\}}\big]
       \le \tfrac12\Phi(C)+O_\tau(n^{3/2}/(\log n)^2)
$$
for one or every full winning $(s,x)$, by summing its incident
contributions. The first three terms inside the sum measure the
gain from reoptimizing the spins. The last term offsets this gain
by reoptimizing magnitudes. A large positive correlation on the old
survivor alone does not lower bound $R_S$.

**Proof of sufficiency.** Let $f_n=F_n/n^{3/2}$. By (11) and
$p=O(n^{3/2})$, (12) implies
$f_{n-t}\le f_n+O_\tau(t/(n\log^2 n))$, using
$1-3t/(2n)\le(1-t/n)^{3/2}$. From any large $n$ step down until
first reaching $k\le m$, for any sufficiently large fixed threshold
$m<n$. The accumulated upper error is at most
$O_\tau(\int_k^\infty du/(u\log^2u))=O_\tau(1/\log m)$, since
$k/m\to1$ uniformly as $m\to\infty$. More precisely, the last
step starts at $k'>m$ and has size at most $k'/(\log k')^4$,
so $m\ge k\ge m(1-1/(\log m)^4)$. To compare to a prescribed
order $l$, use $m=\lceil l(1+2/(\log l)^4)\rceil$, so $k\ge l$.
Monotonicity of $F$ yields $f_l\le (k/l)^{3/2}f_k$. Take $n$
along a lower-limit subsequence first and then $l$ along an
upper-limit subsequence to obtain convergence of $f_n$.
Finally (2) lets $\tau$ decrease to zero and proves convergence
of $m_n/n^{3/2}$ under the stated hypothesis.

## 5. A small example with erased edges

For $n=3$ and fixed $\lambda>1$, every signing gives
$\Phi(C)=\sum_e(1-h_e)$ since the overall sign and three spins
can align every nonzero term. Thus $h_e=1$ on all three edges.
All eight product vectors win, so their convex hull contains
the box in §2. A new law is needed for different prescriptions.
The joint minimum over $\lambda$ requires its own scale from (2).
