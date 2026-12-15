# A diagonal price for deleting, copying and changing signs

15 December 2026. Analytic draft for independent review.

The [vertex prices](NOTE_2026-12-14_VERTEX_PRICES.md) compare exact
Boolean minima with all signings. The [two-spin argument](NOTE_2026-12-15_FLIP_SCORES.md)
controls the spectrum at minima of a sum of pressures. Here a single
diagonal matrix gives a spectral bound and pays for changes of order
directly in the Boolean objective.

**Implication.** If the normalized minima oscillate, there must be
signings approaching their lower limit with all of the following
properties at once.

* Their operator norm is at most $\sqrt n(\log n)^2$.
* No change of fewer than $(\log n)^2/2$ edges improves the Boolean
  maximum. There is also a test for denser changes in (6).
* For one choice of bias, every deletion of at most half the vertices
  saves strictly less than the neutral price per vertex, $3\Phi(A)/(2n)$.
  This persists even if the remaining
  edges are edited with a budget proportional to $\sqrt n$ per deleted
  vertex. For the other bias, **every** duplication of a set of
  inexpensive vertices costs strictly more than the neutral price.

The two biases can select different sequences. Optimality is exact for
a penalized norm. The signings need not minimize the unpenalized norm
among all signings. Compared with [same-order regularization](NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md),
the diagonal is chosen inside the minimization and the same signing
satisfies every comparison below.

## 1. The diagonal cost

For a real symmetric matrix $W$ of zero diagonal put
$$
 Q_W(x)=x^TWx/2,\quad \Phi(W)=\max_{x_i=\pm1}|Q_W(x)|,\qquad
 \tau(W)=\min\{\operatorname{tr}D:D\text{ diagonal},\ D\succeq\pm W\}.
$$
Both semidefinite inequalities are required. The minimum is attained
since the entries of $D$ are nonnegative and bounded on a trace
sublevel. We use subadditivity of $\tau$ by adding feasible diagonals,
and the following bounds with $\kappa=\log(1+\sqrt2)$:
$$
  2\Phi(W)\le \tau(W)\le \Gamma\Phi(W),\qquad
  \Gamma=2\pi/\kappa<8,\qquad
  \tau(W)\le 2\sum_{i<j}|W_{ij}|.                               \tag{1}
$$
Testing $D$ on the Boolean cube gives the lower bound. The diagonal
of absolute row sums proves the last bound by $2|uv|\le u^2+v^2$.

For the middle bound, the semidefinite dual maximizes
$\operatorname{tr} W(X-Y)$ for $X,Y\succeq0$ with
$\operatorname{diag}(X+Y)=\mathbf1$. Both sides have strictly
feasible points, namely a sufficiently large multiple of the identity
and $X=Y=I/2$. For Gram vectors $v_i,w_i$ of $X,Y$ take unit vectors
$u_i=v_i\oplus w_i$ and $z_i=v_i\oplus(-w_i)$. Then
$\langle u_i,z_j\rangle=X_{ij}-Y_{ij}$. Apply the
[finite tensor rounding and polarization inequalities (6)–(7)](NOTE_2026-09-05_NORM_CAP_FIELD_RESPONSE.md)
to these two lists. This uses one joint diagonal optimization.

Write $m_n=\min_A\Phi(A)$ over order-$n$ complete signings and
$\alpha_n=m_n/n^{3/2}$ for $n\ge2$. Use
$$
 \lambda_n=1/(\log n)^2,\quad P_n(A)=\Phi(A)+\lambda_n\tau(A),
 \qquad M(n)=\min_A P_n(A),\quad f(n)=M(n)/n^{3/2}.                 \tag{2}
$$
At orders zero and one set $\lambda_n=\lambda_2$ and $M(n)=0$.
By (1),
$$
 (1+2\lambda_n)\alpha_n\le f(n)\le(1+\Gamma\lambda_n)\alpha_n.
$$
Thus $f$ has the same lower and upper limits $L,H$ as $\alpha_n$.
For all sufficiently large $n$, by [CORE](../CORE.md), $f(n)<3/5$,
and every minimizer $A$ of (2) has
$\tau(A)\le\Gamma\Phi(A)<5n^{3/2}$.

## 2. Choosing the same diagonal for every comparison

Suppose $L<H$. For either $\sigma=\pm1$ and every fixed $b>0$
there are orders $n\to\infty$ with $f(n)\to L$ such that, for every
integer $k\ge0$,
$$
 M(k)\ge M(n)+p(k-n)+\gamma\frac{(k-n)^2}{\sqrt{n+k}},\qquad
 p=\frac{3M(n)}{2n}+\sigma b\lambda_n\sqrt n,\qquad
 \gamma=1/10.                                                     \tag{3}
$$
To see this, use the [selection proof of (7)](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#3-comparing-every-order-without-rescaling)
with $f$ in place of $f_K$. Minimize $f(k)+\sigma b/\log k$
between two high endpoints $u,w$ bracketing a value tending to $L$.
The second derivative estimate and the comparison for limiting ratios
different from one only use $L>0.31$ and nonnegativity. For the case
$k/n\to1$ outside the window, **do not assume monotonicity of $M$**.
At both endpoints $\alpha$ also stays above $L$ by a fixed amount.
If $k<u$, monotonicity gives $M(n)\ge m_n\ge m_u$ and $u/n\to1$,
a contradiction. If $k>w$, $M(k)\ge m_k\ge m_w$ and $w/n\to1$,
precluding a violation of (3).

Fix any attaining $A$ and **any** minimizing diagonal
$D=\operatorname{diag}(d_i)$ for $\tau(A)$. For nonnegative integers
$r_i$ let $k=\sum r_i$. Let $R$ have $r_i$ copies of the row $e_i^T$,
where $e_i$ is the $i$th coordinate vector. Write $A_r=RAR^T$.
Within each group of copies the edges are zero. Given **any** complete
signing $B$ of order $k$ let $E=B-A_r$. Then
$$
 \begin{aligned}
 \Phi(B)-\Phi(A)\ \ge\ &
 p(k-n)+\gamma\frac{(k-n)^2}{\sqrt{n+k}}\\
 &+\lambda_n\sum_i d_i-\lambda_k\left(\sum_i r_i^2d_i+\tau(E)\right).
 \end{aligned}                                                    \tag{4}
$$
Indeed $RDR^T\succeq\pm A_r$. Its block $d_i\mathbf1\mathbf1^T$
is dominated by $r_i d_i I$ by Cauchy–Schwarz. Thus
$\tau(B)\le\sum r_i^2 d_i+\tau(E)$, and (4) follows from (3).
There is no requirement that a restriction be optimal or that the
edited signs be chosen before the set of copies.

For a deletion of $t$ vertices in $S$ with no other changes,
(4) gives
$$
 0\le\Phi(A)-\Phi(A[S^c])
 \le pt-\gamma\frac{t^2}{\sqrt{2n-t}}-\lambda_n\sum_{i\in S}d_i
           +(\lambda_{n-t}-\lambda_n)\sum_{i\notin S}d_i.           \tag{5}
$$
For $1\le t\le n/2$ the final term is at most
$40 t\sqrt n/(\log n)^3$ eventually, since
$|\lambda'(u)|=2/(u\log^3 u)\le8/(n\log^3 n)$ on $[n/2,n]$.
In particular $p/\sqrt n\to3L/2\le3/4$ and (5) for each singleton
give $\lambda_n d_i\le\sqrt n$ eventually. Therefore
$\|A\|_{\rm op}\le\max d_i\le\sqrt n(\log n)^2$.
Every diagonal entry is also at least $(n-1)\lambda_n/\sqrt n$.
Indeed all are positive by the two-by-two minors. The contraction
$D^{-1/2}AD^{-1/2}$ has squared row norms at most one, so
$d_i\ge\sum_{j\ne i}1/d_j$. In fact Cauchy–Schwarz gives the
stronger common lower bound $(n-1)^2/\tau(A)$. In particular the
charge in (7) below is uniformly of order at least
$t\sqrt n/(\log n)^2$.

## 3. Consequences for the Boolean maximum

Write $p_0=3\Phi(A)/(2n)$ and fix $a>0$. All the following statements
hold eventually on the corresponding sequences.

**Same order, either bias.** Taking $r_i=1$ in (4) gives
$$
 \Phi(B)\ge\Phi(A)-\lambda_n\tau(B-A).
 \quad\text{In particular}\quad
 \tau(B-A)<2(\log n)^2\ \Longrightarrow\ \Phi(B)\ge\Phi(A).         \tag{6}
$$
The two maxima are integers congruent to $\binom n2$ modulo two.
Changing $h$ edges costs at most $4h$ in $\tau$ by (1). One can
first relabel and switch vertices or negate the entire signing
since these operations preserve both objectives.

**Deletion and edits.** Choose $\sigma=-1$ and $b>a+8+4c$
for fixed $c\ge0$. For every $1\le t\le n/2$, every $t$-set $S$ and
every $B$ obtained by changing at most $ct\sqrt n$ edges in $A[S^c]$,
$$
 \Phi(A)-\Phi(B)+\lambda_n\sum_{i\in S}d_i
     +\gamma\frac{t^2}{\sqrt{2n-t}}
 \le (p_0-a\lambda_n\sqrt n)t.                                    \tag{7}
$$
Indeed $p-p_0\le(15/2-b)\lambda_n\sqrt n$,
$\lambda_{n-t}/\lambda_n=1+o(1)$ uniformly in this range, and
(4) adds at most $4ct\sqrt n\,\lambda_{n-t}$ to the upper bound
in (5). This also applies to arbitrary edits with $\tau(E)\le4ct\sqrt n$.

**Duplication and edits.** Choose $\sigma=1$ and $b>a+30+4c$.
At least half the vertices satisfy $d_i\le10\sqrt n$ by (2).
Duplicate any $t\ge1$ distinct vertices from this set, choosing
either sign between each vertex and its copy. Allow at most $ct\sqrt n$
additional changed edges. Then
$$
 \Phi(B)-\Phi(A)
 \ge(p_0+a\lambda_n\sqrt n)t+\gamma\frac{t^2}{\sqrt{2n+t}}.         \tag{8}
$$
In (4), $\lambda_{n+t}\le\lambda_n$, the excess diagonal trace is
at most $3\sum_{i\in S}d_i\le30t\sqrt n$ and $\tau(E)\le2t+4ct\sqrt n$.
In both (7) and (8) the constants $a,c$ are fixed **before** selection.

**Remaining implication.** Even $c=0$ in (7) is useful. For example
one can aim to find a deletion with
$\Phi(A)-\Phi(A[S^c])\ge(p_0-C\lambda_n\sqrt n)t$ at each sufficiently
large order for one minimizer of (2), with fixed $C$. Taking $a>C$
would disprove oscillation. The allowance for edits makes it sufficient
to prove this for one edited restriction with a fixed $c$. A second
option is one cheap addition contradicting (8). These statements require
a common signing. The upper bound in (5) alone supplies no lower bound
on the saving. In particular the diagonal certifies the operator norm
and pays for copies, but the cost of a completely new row in (4) can
be much larger than the price of one vertex.
