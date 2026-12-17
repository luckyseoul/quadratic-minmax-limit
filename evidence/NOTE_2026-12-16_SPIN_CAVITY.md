# From the spin pressure to a spectral action at small coupling

16 December 2026. Analytic draft for independent review.

Use the notation of the
[small coupling orientation argument](NOTE_2026-12-16_SMALL_C_ORIENTATION.md).
In particular $A$ has $n$ vertices, $\beta=c/\sqrt n$,
$J=\beta A$, $m=\binom n2$, $U$ is the fair signing law and
$$
 h(J)=\log\mathbb E_x e^{x^T J x/2},
 \qquad a(A)=\tfrac12(h(J)+h(-J)).
$$
Assume throughout
$$
             0<c\le 2^{-16},\qquad 0<128 e^4\lambda c^2\le1.
$$
Write $\|\cdot\|$ for the operator norm, $\|\cdot\|_F$ for the
Frobenius norm and $\|\cdot\|_*$ for the trace norm.
On real vectors use $|\cdot|$ for the Euclidean norm. All expectations
over spins without a specified tilt are uniform.

For symmetric zero-diagonal $J$ define the spectral function
$$
 \phi(J)=\tfrac12\max_{I/2\preceq C\preceq 2I,\ \mathrm{tr} C=n}
      \big(\mathrm{tr}(JC)+\log\det C\big),
 \qquad p(A)=\tfrac12(\phi(J)+\phi(-J)).
$$
The [Gaussian comparison with unit diagonal](NOTE_2026-12-15_UNIT_VARIANCE.md)
constrains all coordinate variances. Here we constrain just their
sum and truncate the spectrum. For $\|J\|\le1/8$ the truncation
is inactive. The maximizing covariance is $R=(dI-J)^{-1}$, where
$d\in[1,1+\|J\|]$ is the unique root of
$\mathrm{tr}(dI-J)^{-1}=n$ in that interval. Indeed convexity of
$x\mapsto 1/(1-x)$ and $\mathrm{tr} J=0$ give the lower endpoint
test, and the upper endpoint test follows by the spectral bound.
The stationarity condition and strict concavity prove optimality.
In particular
$$
  \phi(J)=\tfrac12\big(n(d-1)-\log\det(dI-J)\big).              \tag{1}
$$

For a function $F$ on signings put
$G(F)=-(\lambda n^2)^{-1}\log\mathbb E_U e^{-\lambda n F}$.
Let $g$ denote a symmetric matrix with independent standard normals
above the diagonal and zero diagonal. Set
$$
 p_*(A)=\mathbb E_g p(A+g)-m\beta^2/2,
 \qquad \pi_p(A)\ \propto\ U(A)e^{-\lambda n p_*(A)}.
$$

**Theorem.** In the displayed parameter range,
$$
                       |G(a)-G(p_*)|=O(n^{-1/2}).               \tag{2}
$$
The concentration of the two orientations in the preceding note
extends (2) to $G(H)$ whenever $a\le H\le a+|b|$, including the
symmetric spin pressure. The smoothing can also be removed on
$E=\{\|A\|\le24\sqrt n\}$ at cost $O(1/n)$ in $G$, with the
expectation defining $G(p)$ restricted to $E$.
The comparison will be used under the smoothed law, for which
conditional variances are easier to estimate.

## 1. Estimates for spins in an external field

For an arbitrary strictly positive cube law $\pi$ on sign variables
$z$ let $z^i$ reverse bit $i$, let $\Delta_i f=f(z^i)-f(z)$ and
form the symmetric matrix with diagonal zero and off-diagonal entries
$$
 B_{ij}(z)=\tfrac12\log\frac{\pi(z)\pi(z^{ij})}{\pi(z^i)\pi(z^j)} .
$$
Call the hypothesis $\|B(z)\|\le1/4$ for every $z$ the four-corner
bound. It survives pinning any subset of bits, by a principal
submatrix, and adding any linear tilt, by cancellation. The
[preceding argument, §1](NOTE_2026-12-16_SMALL_C_ORIENTATION.md)
then gives
$$
 \operatorname{Var}_\pi f\le\tfrac12\mathbb E_\pi\sum_i(\Delta_i f)^2,
 \qquad \mathbb E_\pi e^{v^T(z-\mathbb E_\pi z)}\le e^{|v|^2}.   \tag{3}
$$
For the first bound average the two endpoints of each edge and
use the arithmetic and geometric means. Summing over components
gives the Euclidean vector form.

For a spin law proportional to
$e^{x^T Lx/2+w^Tx}$ with $L$ symmetric and
$\|\operatorname{off} L\|\le1/8$, (3) holds since
$B(x)=2\mathrm{diag}(x)\operatorname{off}(L)\mathrm{diag}(x)$.
Here $\operatorname{off}$ deletes the diagonal. Write $m(w)$ for
its mean and $\Sigma(w)$ for its covariance. Then
$Dm(w)=\Sigma(w)$ and $\|\Sigma(w)\|\le2$. Write $T_w$ for the
symmetric tensor of third cumulants, so $D\Sigma(w)[v]=T_w[v]$.
Uniformly over external fields and dimension,
$$
 \|T_w[v]\|_F\le10|v|,\qquad
 \|DT_w[u,v]\|\le C|u||v| .                                     \tag{4}
$$
In the second bound the matrix contracts the fourth cumulant with
$u,v$ in two slots. To prove the first put $Z=x-m(w)$. For symmetric
$N$ the difference of $Z^TNZ$ on reversing $x_i$ is
$-4x_i(NZ)_i+4N_{ii}$. Hence (3) gives
$\operatorname{Var}(Z^TNZ)\le48\|N\|_F^2$. Pairing the quadratic
with $v^TZ$ and applying Cauchy–Schwarz gives the bound by duality.
For the second, each projection onto a unit vector has uniformly
bounded fourth centered moment by (3). The fourth joint cumulant
is the centered product expectation minus the three covariance
products, so Hölder gives the claimed dimension-free bound.

Two useful odd vectors are
$$
 F_1(w)=m(w)-\Sigma(0)w,\qquad F_2(w)=m(w)-\Sigma(w)w.
$$
The oddness uses global spin reversal. Both satisfy, for $|w|\le M$,
$$
 \|DF_k(w)\|_F\le10|w|,\qquad
                |D^2 F_k(w)[u,v]|\le C_M |u||v| .                \tag{5}
$$
For $F_1$ integrate the first bound of (4) along the segment from
zero. For $F_2$ the derivative is $-T_w[w]$. Differentiating once
more and using (4) proves the second bound for each.

**Random row estimate.** Suppose $y$ consists of at most $n$ signs,
its law satisfies (3) and is invariant under $y\mapsto-y$.
For a fixed linear map $V$ with $\|V\|\le M/\sqrt n$ we have
$$
                 \mathbb E_y|F_k(Vy)|^2=O_M(1/n).                 \tag{6}
$$
Indeed the mean is zero. Taylor's formula at $w=Vy$ gives the
difference on reversing $y_j$ as $-2y_j DF_k(w)Ve_j$ plus a vector
of norm at most $2 C_M|Ve_j|^2$. All points on the segment have
norm at most $M$. Use (3), (5),
$\|DF_k(w)V\|_F\le10M\|V\|$ and
$\sum_j|Ve_j|^4\le n\|V\|^4$ to obtain (6).
Here the law of $y$ may depend on $L,V$. Only the conditional
estimates in (3) and the symmetry are used.

## 2. A covariance identity and a scalar diagonal

Consider any signing law $\pi$ invariant under vertex permutations and
switches $A\mapsto D A D$ with $D$ a diagonal sign matrix. Suppose
it satisfies the four-corner bound. Then $\pi(E^c)\le2e^{-15n}$ by
(3) and the sphere net estimate in §5 of the orientation argument,
using that each $A_{ij}$ is centered by a switch.

For each fixed $0\le t\le1$ and either sign let $Y=\pm t\beta A$,
$C=\mathbb E_Y xx^T$ under the spin law with coupling $Y$ and no
external field, and $D$ the diagonal matrix
$$
                    D_{ii}=1+(YC)_{ii}.
$$
The following exact identity works also with a nonzero diagonal in
$Y$. Delete spin $i$, put $v=Y_{-i,i}$ and use §1 with
$L=Y_{-i,-i}$. Conditioning on $x_i=1$ gives
$C_{-i,i}=m(v)$ and
$C_{-i,-i}=\Sigma(v)+m(v)m(v)^T$ by global spin reversal. Thus
$$
 ((D-Y)C-I)_{ii}=0,\qquad
                 ((D-Y)C-I)_{i,-i}=F_2(v)^T .                    \tag{7}
$$
Given every edge outside row $i$, the row is centrally symmetric
by switching $i$ and satisfies (3) by pinning. Whenever the matrix
outside the row has norm at most $24\sqrt n$ before scaling, (6)
applies to $F_2$. The event $E$ implies this condition. Summing over
rows proves
$$
        \mathbb E_\pi\mathbf 1_E\|(D-Y)C-I\|_F^2=O(1).           \tag{8}
$$

For clarity, concentration of $D_{ii}$ uses (3) on the full signing
law. Let $\eta=tc/\sqrt n$ and write $X_{ij}=x_i x_j$ for an edge
product. Reversing any edge $e$ tilts the spin law by
$e^{-2Y_e X_e}$, giving the exact difference
$$
  \Delta_e C_{ij}
    =\frac{\tanh(-2Y_e)}{1+C_e\tanh(-2Y_e)}
                       \operatorname{Cov}_Y(X_{ij},X_e).
$$
The prefactor is at most $3\eta$ in absolute value. On $E$ the
edge covariance matrix has norm at most eight by §2 of the
orientation argument, and $\|C\|\le2$. Hence
$$
 \sum_e |(Y\Delta_e C)_{ii}|^2
                 \le9\eta^2\,8^2\sum_j Y_{ij}^2=O(\eta^2).
$$
The remaining term in $\Delta_e D_{ii}$ uses the changed row acting
on $C(A^e)$. Its squared sum is at most
$4\eta^2\sum_{j\ne i}(|C_{ij}|+3\eta)^2=O(\eta^2)$.
On $E^c$ the crude bound $|D_{ii}-1|\le n\eta$ absorbs all
differences against the exponentially small tail. Therefore
$\operatorname{Var}_\pi D_{ii}=O(1/n)$ by (3).
All means coincide by permutation invariance. With
$\bar d=\mathbb E_\pi D_{ii}$ we have
$\mathbb E_\pi\|D-\bar d I\|_F^2=O(1)$. Moreover
$|\bar d-1|\le 2c+o(1)$, using the row norm of $Y$ and
$\|C\|\le2$ on $E$. Equation (8) now yields
$$
     \mathbb E_\pi\mathbf 1_E\|C-(\bar d I-Y)^{-1}\|_F^2=O(1).
$$
On $E$, replacing $\bar d$ by the root $d(Y)$ of (1) retains this
estimate. Indeed $\mathrm{tr} C=n$ and the derivative in absolute
value of $s\mapsto n^{-1}\mathrm{tr}(sI-Y)^{-1}$ is bounded below
by $1/4$ between these arguments. Thus
$\sqrt n\,|d(Y)-\bar d|\le4\|C-(\bar d I-Y)^{-1}\|_F$, and the
resolvent identity bounds the cost of replacement.

The estimates are uniform in $t$. Differentiating $h(Y)$ and
$\phi(Y)$ along $t$ pairs the same matrix $\pm\beta A/2$ with
the respective covariances. They agree in value at zero, so
integration, the Frobenius bound $\|\beta A\|_F\le c\sqrt n$ and
Cauchy–Schwarz give
$$
               \mathbb E_\pi\mathbf 1_E|a-p|=O(\sqrt n).          \tag{9}
$$
No independence of the signing edges has been assumed.

## 3. Smoothing the spectral action

The gradient of $\phi$ in upper triangular coordinates is the
off-diagonal part of its maximizing covariance $R$. Its Lipschitz
constant is at most four in those coordinates, including outside
the ball of (1). Indeed $\frac12\log\det C$ has Hessian at most
$-I/8$ in the Frobenius metric on the whole feasible set. Adding
the two first-order inequalities for optimizers at $Y,Z$ gives
$$
 \tfrac18\|R_Y-R_Z\|_F^2\le
                  \tfrac12\mathrm{tr}((Y-Z)(R_Y-R_Z)).
$$
This proves the gradient assertion by testing each optimizer at
the other argument. The smoothing argument in §4 of the orientation
note thus gives the four-corner bound for $\pi_p$. This law is
invariant under switches, permutations and $A\mapsto-A$.

We record two smoothing estimates. Uniformly on $E$,
$$
                           p_*(A)-p(A)=O(1).                     \tag{10}
$$
If $A,A'$ agree outside one row and its column, and the common
principal minor has norm at most $24\sqrt n$, then
$$
       (p_*-p)(A)-(p_*-p)(A')=O(1/n).                            \tag{11}
$$
To prove them, on the ball of (1) differentiate $R=(dI-Y)^{-1}$
using $\mathrm{tr} R=n$. In an upper triangular direction $ij$,
$\partial_{ij}d=2(R^2)_{ij}/\mathrm{tr} R^2$. The Laplacian in
these coordinates is
$$
 \begin{aligned}
 \Delta\phi(Y)
 &=\sum_{i<j}\left(R_{ii}R_{jj}+R_{ij}^2
                        -2\frac{(R^2)_{ij}^2}{\mathrm{tr} R^2}\right)\\
 &=\tfrac12\left(n^2+\mathrm{tr}R^2-2\sum_i R_{ii}^2\right)
   -\frac{\mathrm{tr}R^4-\sum_i((R^2)_{ii})^2}{\mathrm{tr} R^2}.
 \end{aligned}                                                     \tag{12}
$$
It differs from $m$ by $O(n)$. On this ball its difference between
$Y$ and $Z$ is $O(\|Y-Z\|_*)$. Indeed by the resolvent identity and
the lower derivative bound for the normalized trace,
$n|d(Y)-d(Z)|\le C\|Y-Z\|_*$, so
$\|R_Y-R_Z\|_*\le C'\|Y-Z\|_*$. Products in (12) preserve this
bound by telescoping, the sum of absolute diagonal entries of a
matrix is bounded by its trace norm, and $\mathrm{tr} R^2\ge n$.

Both arguments in (11) have norm at most $25\sqrt n$ before
scaling. On $\{\|g\|\le24\sqrt n\}$, for each $0\le t\le1$,
the matrices $\pm\beta(A+\sqrt t g)$ and $\pm\beta(A'+\sqrt t g)$
are inside the ball. Their difference has trace norm at most $4c$
by rank two and the row norm. In the Gaussian heat integral
$\mathbb E_g p(A+g)-p(A)=\frac12\int_0^1
\mathbb E_g\Delta p(A+\sqrt t g)\,dt$, (12) thus gives a difference
from $m\beta^2/2$ of $O(n\beta^2)$, varying by $O(\beta^2)$ over
the row. The exceptional Gaussian event contributes
$O(m\beta^2 e^{-15n})$ using the global gradient Lipschitz bound.
The heat identity and bounds follow also by mollifying first
as in §5 of the orientation note, since the common good event
lies in the interior of the ball. This proves (10) and (11).

## 4. Transfer of the pressure

Let $q_*,\pi_q$ be the smoothed spin minorant and its exponential
law from §§4–5 of the orientation note. Both $\pi_q,\pi_p$ have
the symmetries and four-corner bound of §2. Under either law,
(9), (10) and $0\le a-q_*\le c^2$ on $E$ give
$\mathbb E |q_*-p_*|=O(\sqrt n)$. Outside $E$ it suffices that
both functions are $O(n)$ on the whole sign cube, which follows
from their gradient Lipschitz bounds before smoothing, vanishing
value and gradient at zero before smoothing, and
$\mathbb E_g\sum_{i<j}(A+g)_{ij}^2=2m$.
Jensen applied to the ratio of normalizers in each direction gives
$$
   \mathbb E_{\pi_p}(p_*-q_*)/n\le G(p_*)-G(q_*)
                             \le \mathbb E_{\pi_q}(p_*-q_*)/n.
$$
Finally $q_*\le a$ globally and the lower bound on $E$ give
$0\le G(a)-G(q_*)\le c^2/n-\log\pi_q(E)/(\lambda n^2)$.
This proves (2). The restricted version follows from (10)
and $\pi_p(E)\to1$.

The argument leaves a spectral measure under $\pi_p$ to identify.
The row estimate (6) and the stronger smoothing estimate (11)
are useful for that step.
