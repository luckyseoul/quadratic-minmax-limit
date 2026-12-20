# Deleted rows retain information at every sufficiently low score

20 December 2026. Analytic draft. Use the notation of
[the terminal comparison](NOTE_2026-12-20_TERMINAL_EDITS.md).
We replace the hypothesis of a fourth moment deficit in (6) there
by a bound on the **actual Boolean maximum**. The constant is
implicit. Only finitely many quadratic tests are needed.

**Theorem.** Fix $0<\epsilon<2/\pi$ and $L<\infty$. There is
$\eta_\epsilon>0$ such that for all sufficiently large $n$,
on a set of $P_n$ probability at least $1-n^{-4}$, whenever
$\Phi(A)\le(2/\pi-\epsilon)n^{3/2}$,
$$
 V_n-V_{n-1}\ \ge\
  \frac1n\sum_i(W_A-W_{B_i}+T F_i)
                       +\eta_\epsilon S n.                         \tag{1}
$$
Here $B_i$ deletes $i$, $a_i$ is its removed row, and $F_i$
is the minimum in (4) with the price (5) there. Use one
prescribed reference per deletion as in that note, with cap
load at most $\min(1/4,L/n)$ per edge. This allows different
references for different values of the removed row.

In particular at the [two optimizing temperatures](NOTE_2026-12-15_COMPLETION_COSTS.md)
for fixed $K\ge1000$, the gain $\eta_\epsilon S n$ has order
$\sqrt n$. The hypothesis with $2/\pi-\epsilon=3/5$ holds with
probability at least $1-e^{-n}$ eventually by §1 there.
The credit can already be present in the unedited completion
cost. The conclusion adds it to a comparison permitting new
adaptive probabilities on overlapping groups. It does not show
that the resulting sum reaches the desired deletion price.

## 1. A finite list of tests

For $z$ in the upper half plane write
$$
 R_H(z)=(zI-H/\sqrt n)^{-1},\qquad
 r_i(z)=\frac1n(a_i^T R_{B_i}(z)a_i-\mathrm{tr} R_{B_i}(z)).
$$
There is a finite set $\mathcal Z$ of such points and a constant
$c>0$, depending only on $\epsilon$, such that for every
sufficiently large signing satisfying the hypothesis,
$$
                  \frac1n\sum_i\max_{z\in\mathcal Z}|r_i(z)|\ge c .   \tag{2}
$$

Suppose otherwise. Enumerate a countable dense set in the upper
half plane. Taking longer initial segments gives a sequence of
orders tending to infinity with average $|r_i(z)|$ tending to
zero at every fixed enumerated $z$. Set $m_n(z)=\mathrm{tr}R_A(z)/n$
in this proof only. The Schur complement gives
$$
 R_A(z)_{ii}=\left(z-\frac1n a_i^T R_{B_i}(z)a_i\right)^{-1} .
$$
The smaller normalized trace differs from $m_n$ by $O_z(1/n)$.
For example the direct sum of $B_i$ and one zero differs from
$A$ by rank at most two, so the resolvent difference has rank
at most two and norm at most $2/\mathrm{Im}\,z$. Both denominators
in the comparison with $1/(z-m_n)$ have imaginary part at least
$\mathrm{Im}\,z$. It follows that
$$
        \frac1n\sum_i |R_A(z)_{ii}-1/(z-m_n(z))|\longrightarrow0.
$$
Every subsequential limit of $m_n(z)$ solves $m=1/(z-m)$
with nonpositive imaginary part. This determines it uniquely,
since the two roots have sum $z$ and neither is real. The
solution is the Stieltjes transform of the semicircle probability
$\rho(dx)=\sqrt{4-x^2}\,\mathbf1_{|x|\le2}\,dx/(2\pi)$.
For instance substituting $x=2\cos t$ in the integral gives
$(z-\sqrt{z^2-4})/2$ with the root asymptotic to $z$ at infinity.

For every continuous real function $f$ vanishing at infinity,
$$
   \frac1n\sum_i\left|f(A/\sqrt n)_{ii}-\int f\,d\rho\right|\to0.     \tag{3}
$$
Indeed the same estimate holds for the enumerated resolvent
functions and their conjugates. Their complex linear span is
dense in $C_0(\mathbb R)$ by Stone–Weierstrass. Products of
distinct resolvents reduce by partial fractions, repeated
poles by uniform limits, and this self-conjugate algebra
separates points and vanishes nowhere.

Choose $0<\tau<\pi\epsilon$ and $f\ge0$ continuous supported
in $[2-\tau,2]$ with $\int f\,d\rho=1$. Write
$G=f(A/\sqrt n)$, $D_{ii}=1/\sqrt{\max(1,G_{ii})}$, $D$
diagonal. The matrix $H=DGD+\mathrm{diag}(1-D_{ii}^2G_{ii})$
is positive semidefinite with diagonal one, bounded operator
norm and $\|H-G\|_F=o(\sqrt n)$ by (3). For the last assertion,
$\|D-I\|_F=o(\sqrt n)$ and the diagonal correction has the same
bound by boundedness and (3). Thus
$$
 \mathrm{tr}((A/\sqrt n)H)/n=\int x f(x)\,d\rho(x)+o(1)\ge2-\tau-o(1)
$$
using $\|A/\sqrt n\|_F\le\sqrt n$ and (3) for $xf$.

As in [Gaussian rounding](NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md#2-spin-tests-from-simple-paths),
take signs of a centered Gaussian with covariance $H$.
Its sign correlations are $2\arcsin(H_{ij})/\pi$ entrywise.
Replacing arcsine by its argument in their total score costs
$O(\sum_{ij}H_{ij}^2)=O(n)$ since
$|\arcsin u-u|\le C u^2$ on $[-1,1]$. We obtain
$\Phi(A)/n^{3/2}\ge(2-\tau)/\pi-o(1)$, a contradiction.
This proves (2).

## 2. One decoder for all tests

Use all four signed real and imaginary parts of $R_D(z)$
for each $z\in\mathcal Z$, denoted $M_l(D)$, $1\le l\le p$.
These are real symmetric with norms bounded by
$K_0=\max_{\mathcal Z}1/\mathrm{Im}\,z$. For
$q_l(D,y)=y^T M_l(D)y-\mathrm{tr}M_l(D)$ and $0<\lambda<1/(8K_0)$,
the proof of (7) in the terminal comparison gives
$$
     \log \mathbb E_{y\sim U_a} e^{\lambda q_l(D,y)}
                   \le 2\lambda^2 K_0^2 n.
$$
Indeed the off-diagonal part of $-M_l$ has least eigenvalue
at least $-2K_0$ and squared Frobenius norm at most $nK_0^2$.
Take $g(y\mid D)$ to be the equal mixture of the $p$
corresponding exponential tilts of $U_a$. Thus
$$
 \log\frac{g(a_i\mid D)}{U_a(a_i)}
   \ge \lambda\max_l q_l(D,a_i)-2\lambda^2 K_0^2 n-\log p .          \tag{4}
$$
At $D=B_i$ the average of the maximum over $i$ is at least
$cn/\sqrt2$ by (2).

For every allowed selection of adaptive probabilities, let
$D$ denote the edited $B_i$ and $M$ the largest degree of the
graph of reversed edges. Then $\mathbb E M=O_L(\log n)$,
uniformly in $A,i$. In fact for the number $N_j$ of selected
groups touching $j$ the generating formula of §2 in the terminal
comparison gives $\mathbb E e^{N_j}\le\exp((e-1)L)$ by allowing
even intersecting collections in the expansion. Since
$M\le2\max_j N_j$, the estimate follows by a sum and Jensen.
Consequently the resolvent identity and the row sum bound
$\|D-B_i\|_{\rm op}\le2M$ give
$$
 \mathbb E\max_l|q_l(D,a_i)-q_l(B_i,a_i)|
        \le4K_0^2\sqrt n\,\mathbb E M=O_{\epsilon,L}(\sqrt n\log n).
$$
Choose $\lambda>0$ small enough depending only on $\epsilon$ to
make $\lambda c/\sqrt2-2\lambda^2K_0^2>0$.
Insert (4) in (2) of the terminal comparison and choose the
probabilities giving $F_i$ there. Average over all deletions.
Taking $u=5\log n$ and absorbing all lower order terms proves
(1) with any fixed $\eta_\epsilon$ smaller than this positive
difference.
