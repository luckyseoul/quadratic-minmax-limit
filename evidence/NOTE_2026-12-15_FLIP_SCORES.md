# Two-spin scores bound the spectrum at an exact pressure minimum

15 December 2026. Analytic draft for independent review.

For a complete signing $A$ put $Q_A(x)=x^TAx/2$,
$\Phi(A)=\max_x|Q_A(x)|$, $m_n=\min_A\Phi(A)$ and
$\alpha_n=m_n/n^{3/2}$. Put $L=\liminf\alpha_n$ and $H=\limsup\alpha_n$.
All spin averages defining partition functions are uniform. For a
symmetric zero-diagonal real matrix $M$ write

$$
 Z_s(M,b)=\mathbb E_x e^{s b Q_M(x)},\qquad
 a_b(M)=\tfrac12\sum_{s=\pm1}\log Z_s(M,b),\qquad
 F_b(M)=\log\frac{Z_+(M,b)+Z_-(M,b)}2 .
$$

The pressure $a$ uses the geometric mean of the two partition functions.
The pressure $F$ uses their arithmetic mean. Only the latter always
recovers the absolute maximum when divided by $b$ as $b\to\infty$.
Throughout, edge-local minimality means that changing any one edge
sign, symmetrically, cannot decrease the specified objective.

* For fixed $b>0$, even **edge-local** minima of $a_b(A/\sqrt n)$
  have $\|A\|_{\rm op}\le C_b\sqrt n$. This sharpens the
  [previous global-minimum bound](NOTE_2026-09-05_EXACT_HALFPRODUCT_SUBCRITICAL_SPECTRAL.md)
  $o(n^{3/4})$. Both phase covariances have a positive lower bound
  independent of dimension.
* For the original problem use $F_c(M)+rc\,a_{1/(rc)}(M)$ with
  $c,r\ge1$. This puts both temperatures on the **same signing**.
  At $r=c$ its edge-local minima satisfy $\|M\|_{\rm op}\le C c^2$
  if the squared row norms are at most one. With $M=A/\sqrt n$
  its normalized global minimum differs from $\alpha_n$ by at most
  $1/c$ for any $r\ge1$.
* Under oscillation one may therefore require a polylogarithmic
  operator bound **and** exact optimality in a deletion test on
  [the scale of the vertex prices](NOTE_2026-12-14_VERTEX_PRICES.md).
  At $r=8$, a matrix inequality using **every deleted pair**
  gives the stronger $\|A\|_{\rm op}\le80\sqrt n(\log n)^4$
  on the selected sequence. Section 5 includes the cost of changing
  temperatures. The deletion inequality needed to rule out oscillation
  is still to be proved.

## 1. A one-sided matrix estimate from two spins

Take an Ising law proportional to $\exp(Q_J(x)+u^Tx)$ with arbitrary
external fields $u$, real symmetric zero-diagonal $J$ and
$h_i=u_i+(Jx)_i$. Put $d=\max_i\sum_j J_{ij}^2$,
$K=\|J\|_{\rm op}$ and $B=\max_i\mathbb E|h_i|$.
For any $R>0$,

$$
 \lambda_{\max}(J)\le
       \cosh^2 R + 12 e^{4\sqrt d}d+2K\sqrt{B/R}.                  \tag{1}
$$

In particular, if estimates with common $d,B$ apply to both
$J$ and $-J$ (possibly with different fields), taking $R=16(1+B)$ gives

$$
       \|J\|_{\rm op}\le 2\cosh^2(16(1+B))+24 e^{4\sqrt d}d.        \tag{2}
$$

The constants are loose. The aim is a bound uniform in dimension.

**Proof.** The [earlier conditional residual](NOTE_2026-09-21_ACTUAL_GIBBS_COVARIANCE_FLOOR.md)
was $x_i-\tanh h_i$. Multiply it by $\cosh h_i\,g(h_i)$, where
$g(h)=\min\{\cosh h,\cosh R\}$. Thus

$$
 Y_i=x_i e^{-x_i h_i}g(h_i),\qquad f_i=g(h_i)/\cosh h_i .
$$

Given all other spins, the mean of $Y_i$ is zero and its second
moment is $g(h_i)^2$. The factor $f_i$ belongs to $[0,1]$ and
equals one unless $|h_i|>R$. The calculation below retains the
interaction in the joint law of the two spins.

For $i\ne j$ condition on the outside spins. Write
$t=J_{ij}$, $r=|t|$, $h_i=b_i+t x_j$ and $h_j=b_j+t x_i$.
Use the normalizer
$D=\mathbb E_{x_i,x_j}^{\rm unif}
  \exp(b_i x_i+b_j x_j+t x_i x_j)$.
Write $g_k^\pm=g(b_k\pm t)$,
$\bar g_k=(g_k^++g_k^-)/2$, $\Delta g_k=(g_k^+-g_k^-)/2$
for $k=i,j$. Cancelling the two linear terms in the four weights gives

$$
 D\,\mathbb E[Y_iY_j\mid x_{\rm outside}]
    =\cosh t\,\Delta g_i\Delta g_j
                       -\sinh t\,\bar g_i\bar g_j .                \tag{3}
$$

For clarity, $\log g$ is 1-Lipschitz, as is $\log\cosh$.
Write $f(b)=g(b)/\cosh b$. The function $f$ itself is 1-Lipschitz
since it is constant on $[-R,R]$ and outside has $|f'|\le f\le1$.
Also $D/(\cosh b_i\cosh b_j)\in[e^{-r},e^r]$ and
$|\Delta g_k|\le r e^r g(b_k)$. These bounds give

$$
 \left|\mathbb E[Y_iY_j\mid x_{\rm outside}]
          + t\,\mathbb E[f_i f_j\mid x_{\rm outside}]\right|
      \le 12 e^{4r} r^2 .                                        \tag{4}
$$

Indeed the first term of (3) divided by $D$ is at most
$r^2 e^{4r}$ in absolute value. For $r>0$ the coefficient
$(\sinh t/t)\bar g_i\bar g_j/D$ lies between
$e^{-4r}f(b_i)f(b_j)$ and $e^{4r}f(b_i)f(b_j)$, so replacing it by
$f(b_i)f(b_j)$ costs at most $4r e^{4r}$ before multiplication
by $r$. Replacing the latter product by $f_i f_j$ costs at most
$2r$. At $t=0$ the identity is exact.

Let $P=\operatorname{diag}(f_i)$. By (4) the off-diagonal error
matrix in
$\mathbb E YY^T=\operatorname{diag}(\mathbb E g(h_i)^2)-
\mathbb E[PJP]+E$ has absolute row sums at most $12 e^{4\sqrt d}d$
and zero diagonal. Positivity of the left side gives the same upper
bound plus $\cosh^2R$ on $\lambda_{\max}(\mathbb E[PJP])$.
For every unit vector $v$,

$$
 \mathbb E\|(I-P)v\|_2^2\le\max_i\Pr\{|h_i|>R\}\le B/R ,
 \quad
 |v^T Jv-\mathbb E[(Pv)^TJ(Pv)]|\le2K\sqrt{B/R}.
$$

The first inequality is coordinatewise. The second uses $\|P\|\le1$
and Cauchy–Schwarz. This proves (1). Use the orientation attaining
the absolute largest eigenvalue to obtain (2). A bound on just one
law would leave the opposite spectral edge in the error of (1).

## 2. How exact edge flips supply the hypotheses

Let the magnitudes $|M_{ij}|$ be fixed, with
$\max_i\sum_j M_{ij}^2\le1$. For $b>0$ define
$h_i=b(Mx)_i$ and
$e_i^s(b)=\mathbb E_{s,b} h_i\tanh h_i$, with the law from $Z_s(M,b)$.
Write $e_i^a(b)$ for the equal average and $e_i^F(b)$ for the
average with weights $Z_s/(Z_++Z_-)$. All are nonnegative.

If $M$ minimizes $\sum_\ell w_\ell P_{b_\ell}(M)$ under each single
edge flip, with positive weights and each $P$ equal to $a$ or $F$, then

$$
 \sum_\ell w_\ell e_i^{P_\ell}(b_\ell)
                 \le\sum_\ell w_\ell b_\ell^2\sum_j M_{ij}^2 .       \tag{5}
$$

Indeed, in either a single phase or the augmented law for $F$, the
log partition change on flipping $ij$ is
$\log\mathbb E \exp(-2b s M_{ij} x_i x_j)$. The linear upper
estimate with remainder is
$-2b M_{ij}\mathbb E[sx_i x_j]+2b^2 M_{ij}^2$, by the second
derivative bound one on a log moment generating function of a sign.
Average these bounds for $a$. Sum the nonnegative total changes over
$j$ and condition on all spins except $x_i$ to obtain (5).
This reuses [the edge-flip calculation](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#4-actual-pressure-minimizing-gibbs-measures-are-diffuse).

For $a_b$ alone, $e_i^s(b)\le2 b^2$ and
$\mathbb E_{s,b}|h_i|\le 1+2b^2$, since $|z|\le1+z\tanh z$.
Apply (2) with $J=bM$, $d\le b^2$ and $B\le 1+2b^2$.
This proves the asserted bound at any fixed $b>0$.
It applies also to any fixed positive mixture of $a_b$ and $F_b$
giving $a_b$ a weight bounded below. For $F_b$ alone, (5)
does not bound each phase with a uniform constant.

For example, at an edge-local minimum of $a_b$ the [actual covariance
floor, (7)](NOTE_2026-09-21_ACTUAL_GIBBS_COVARIANCE_FLOOR.md)
gives for each sign

$$
 \mathbb E_{s,b} xx^T \succeq
   \frac{e^{-4(2b^2+1)}}{1+\|bM\|_{\rm op}+2b^2}\, I .              \tag{6}
$$

This also follows for unequal magnitudes by §1 of that note.
The denominator is now bounded as $n$ grows. The same improvement
applies to (10) there for global minima with uniform magnitudes.
No upper bound on susceptibility follows from (6).

## 3. An exact matrix inequality for all deleted pairs

Before clipping, take $W_i=e^{-x_i h_i}$ and $Y_i=x_i W_i$ in the
Ising law of §1. Denote by $Z_{-S}$ the uniform-average partition
function with the vertices of $S$ removed, retaining the raw
coefficients and remaining external fields. Write $Z=Z_{-\varnothing}$,
$w=\mathbb E W$, $R=\mathbb E WW^T$, and let $K$ denote the
matrix with entries $\tanh J_{ij}$, including zero diagonal. Then

$$
\begin{aligned}
 w_i&=Z_{-i}/Z,\qquad R_{ii}=1,\qquad
 R_{ij}=\cosh(J_{ij}) Z_{-\{i,j\}}/Z\quad(i\ne j),\\
 \mathbb E YY^T&=I-K\circ R,\qquad
 \mathbb E xY^T=\operatorname{diag}(w),\\
 \begin{pmatrix}
  \operatorname{Cov}(x)&\operatorname{diag}(w)\\
  \operatorname{diag}(w)&I-K\circ R
 \end{pmatrix}&\succeq0 .
\end{aligned}                                                       \tag{7}
$$

Here $\circ$ is entrywise multiplication. The first moment cancels
the star at $i$ as in [the one-spin affinity](NOTE_2026-12-14_WALK_RESTRICTIONS.md#4-the-remaining-pressure-test-on-exact-minimizers).
The second moment of $W_i$ is one by changing $x_i$ to $-x_i$.
For two different vertices, both stars cancel and the joining edge
is left with coefficient $-J_{ij}$. Averaging the two signs gives
$\cosh J_{ij}$, or $-\sinh J_{ij}$ when multiplied by $x_i x_j$.
Conditioning on the other spins gives $\mathbb E Y_i=0$ and
$\mathbb E x_jY_i=0$ for $i\ne j$. This proves (7).

For the two laws at $J$ and $-J$, suppose in each law $w_i\ge q$
for all $i$, with $q^2>1/2$. Then

$$
                   \|K\|_{\rm op}\le(2q^2-1)^{-1}.                 \tag{8}
$$

Take the sign of $J$ so $K$ has a unit eigenvector $v$ at eigenvalue
$\lambda=\|K\|_{\rm op}$. Put $D=\operatorname{diag}(w)$, $z=D^{-1}v$.
Since $R=ww^T+\operatorname{Cov}(W)$,

$$
 \|z\|^2\ge z^T(K\circ R)z
 \ge\lambda-\lambda\sum_i(1-w_i^2)z_i^2
 =\lambda(2-\|z\|^2).
$$

Indeed the covariance term is the expected quadratic form of $K$
on $\operatorname{diag}(W-w)z$. Use $\|z\|^2\le q^{-2}$ to obtain
(8). For $J$ of constant off-diagonal magnitude, $K$ is a scalar
multiple of $J$. No independence of the two deleted rows was used.

## 4. Keeping an operator bound while approximating the absolute maximum

Let $c,r\ge1$, $b=1/(rc)$ and set

$$
            G_{c,r}(M)=F_c(M)+rc\,a_b(M).
$$

At $r=c$, at every edge-local minimum with the above squared row bound,
(5) implies $e_i^a(b)\le 1+c^{-4}\le2$. Thus (2) applies to
$bM$ with $d\le1$, $B\le5$. In particular

$$
       \|M\|_{\rm op}\le C c^2,\qquad
                  C=2\cosh^2(96)+24 e^4 .                          \tag{9}
$$

For $M=A/\sqrt n$ and any $r\ge1$ write
$T_n(A)=\sqrt n\,G_{c,r}(A/\sqrt n)/c$, allowing $c,r$ to depend
on $n$. At every signing,

$$
 \Phi(A)-n^{3/2}\frac{\log2}{c}
          \le T_n(A)\le (1+1/c)\Phi(A).                          \tag{10}
$$

In fact $F_c$ is between $c\Phi(M)-n\log2$ and $c\Phi(M)$ by
retaining a maximizing antipodal pair, and $0\le a_b(M)\le b\Phi(M)$.
Consequently by [CORE §3](../CORE.md) the normalized minima differ
by at most $1/c$. At a global minimum of $T_n$ we have also
$\Phi(A)\le m_n+2n^{3/2}/c$.

The [earlier regularization](NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md)
used an incident-edge refill to obtain small norm loss at a bounded
operator norm. A refill can lose optimality. Here every competing
signing is allowed when testing $G_{c,r}$, and (9) holds on every
minimizer at $r=c$ without changing any edges. For instance (9) holds
at every point of [the balanced path](NOTE_2026-09-05_QUARTIC_PENALIZED_PROFILE_IDENTITY.md#1-actual-pressure-profile-and-uniform-fourth-moment-bound)
when optimizing $G_{c,c}$ there, since the physical squared row norm
is at most one throughout.

## 5. A necessary test under oscillation

Use $c_n=(\log n)^4$ for $n\ge3$, $T_n$ from §4 with $c=c_n$, $r=8$,
and $f(n)=n^{-3/2}\min_A T_n(A)$. For a signing of any order put
$U_\beta(A)=F_\beta(A)/\beta$ in energy units.
If $L<H$, then for every fixed $D>0$ there are $n\to\infty$ with
$\alpha_n\to L$ such that **every** minimizer $A$ of $T_n$ satisfies

$$
 \begin{aligned}
 \Phi(A)&\le m_n+2n^{3/2}/c_n,\qquad
 \|A\|_{\rm op}\le 80\sqrt n\,(\log n)^4,\\
 U_{\beta_n}(A)-U_{\beta_n}(A[T^c])
     &\le t\sqrt n\left(\tfrac32\alpha_n-\frac{D}{(\log n)^2}\right)
       &&\text{for every }1\le t=|T|\le n/2 ,
 \end{aligned}                                                      \tag{11}
$$

where $\beta_n=c_n/\sqrt n$ is **unchanged on the restriction**.
This includes every pair and keeps all edges among deleted vertices.

**Proof.** As in [the price selection, §2](NOTE_2026-12-14_VERTEX_PRICES.md),
choose increasing triples $u<v<w$ tending to infinity with
$\alpha_u,\alpha_w\ge a_0>L$, $\alpha_v\to L$. Minimize
$f(k)-K/\log k$ over $u\le k\le w$ with $K=4(D+1)$.
By (10), at a minimizing $n$ we have $f(n),\alpha_n\to L$ and
$n$ is interior eventually. For $u\le k\le n$ we have

$$
           f(k)\ge f(n)+K(1/\log k-1/\log n)                       \tag{12}
$$

by the choice of $n$. Also $m_n\ge m_u$ forces $n/u$ bounded away
from one, since $\alpha_u\ge a_0>L$ and $\alpha_n\to L$.
Outside the window we use the strict convexity margin below.

For $n/2\le k\le n$ in the window, (12) gives
$$
 n^{3/2} f(n)-k^{3/2} f(k)
   \le (n-k)\sqrt n
      \left(\tfrac32 f(n)-\frac{K}{2^{3/2}(\log n)^2}\right).
                                                                    \tag{13}
$$
Use $1-z^{3/2}\le3(1-z)/2$ and $1/\log k-1/\log n\ge
(1-k/n)/(\log n)^2$. For $k<u$ in this range the same (13)
holds eventually since $f(k)\ge L-o(1)$ uniformly, $f(n)\to L>0$
and $z=k/n$ is bounded away from 1, giving a fixed strict margin
in the power inequality.

It remains to bound changes of scale on the *same* restricted signing
$B=A[T^c]$ of order $k=n-t$. Use $\tau_n=1/(8 c_n\sqrt n)$ and
$V_\tau=a_\tau/\tau$ so that
$T_n(A)=U_{\beta_n}(A)+c_n^{-1}V_{\tau_n}(A)$.
Both terms are nondecreasing under adding vertices at unchanged
parameters by Jensen over the new spins in each phase. Hence

$$
 U_{\beta_n}(A)-U_{\beta_n}(B)
 +c_n^{-1}\left(V_{\tau_n}(A)-V_{\tau_n}(B)\right)
 = T_n(A)-T_k(B)+
     T_k(B)-U_{\beta_n}(B)-c_n^{-1}V_{\tau_n}(B).
$$

The first difference on the right is at most (13). For the last three terms,
the derivative of $U_\beta(B)$ with respect to $1/\beta$ is minus
the Gibbs relative entropy from uniform, of magnitude at most
$(k+1)\log2$. The logarithmic derivative $\tau\,dV_\tau/d\tau$
lies between zero and $\Phi(B)$ by convexity, $V_\tau\ge0$ and the
bound on the two signed means. Also $V_\tau(B)\le\Phi(B)\le\Phi(A)
=O(n^{3/2})$. On $[n/2,n]$ logarithmic differentiation gives
$|1/\beta_k-1/\beta_n|=O(t/(\sqrt n\,c_n))$,
$|\log(\tau_k/\tau_n)|=O(t/n)$ and
$|1/c_k-1/c_n|=O(t/(n c_n))$. Thus the change of scales costs
$O(t\sqrt n/c_n)$. Replacing $f(n)$ by $\alpha_n$ costs the same
by (10). Since $K/2^{3/2}>D$, this proves the last line of (11),
even with the nonnegative $V$ difference included on the left.

Now take $t=1$. Since $\alpha_n\to L\le 1/2$, the total difference
is at most $\sqrt n$ eventually. Each phase's log partition increment
at $\tau_n$ is nonnegative, and $c_n^{-1} V_{\tau_n}=8\sqrt n\,a_{\tau_n}$.
Thus each increment is at most $1/4$. In (7) both laws with
$J=\pm\tau_n A$ have $w_i\ge e^{-1/4}$ for every $i$. As
$e^{-1/2}>3/5$, (8) implies
$\tanh(\tau_n)\|A\|_{\rm op}\le5$. Using
$\tanh t\ge t/2$ on $[0,1]$ proves the stated bound. This last step
uses the matrix for the warm law. It does not assert a lower bound
independent of $n$ on the colder deletion affinities.

**Remaining implication.** It suffices to contradict the last line
of (11) at one allowed deletion for one exact $G_{c_n,8}$ minimum at
each sufficiently large such order, with a fixed $D$. A positive
lower bound in (6) is for the pressure at the indicated temperature
only. An operator bound controls quadratic averages of the fields
but does not preclude rare spins with small fields at all deleted
vertices. The [counterexample to mean deletion](NOTE_2026-12-14_WALK_RESTRICTIONS.md#3-what-this-rules-out-for-deleting-one-vertex)
still applies to general near-minima. No conclusion about exact
absolute-norm minimizers follows from the edge-local result alone.
