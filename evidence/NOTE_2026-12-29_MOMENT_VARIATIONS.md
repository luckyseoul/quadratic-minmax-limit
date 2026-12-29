# A dimension-free entropy and pressure comparison at prescribed spin moments

29 December 2026. Analytic draft for independent review.

We prove two bounds with the same error, a sum of **individual
cubed entries**. Neither bound averages the interaction matrix
or assumes anything about its eigenvectors. We use finite
variations of the first and second moments. There is no stochastic
process in the proof.

## 1. Statements

All matrices are real. Write $\|\cdot\|$ for operator norm or
Euclidean vector norm, $\|\cdot\|_F$ for Frobenius norm,
$|B|_p=(\sum_{ij}|B_{ij}|^p)^{1/p}$ for an **entrywise** norm
and $\circ$ for entrywise multiplication. Write $[v]$ for
the diagonal matrix of a vector, $\operatorname{diag}$ for
extracting a vector and $\operatorname{off}$ for deleting the
diagonal. The pairing of matrices is the Frobenius inner product.
Implicit constants below are universal.

For a spin law let $m=\mathbb E x$, $R=\mathbb E xx^\top$,
$C=R-mm^\top$, $v_i=1-m_i^2$, $V=[v]$. Work first with
$|m_i|<1$. Write
$$
 C=V+VBV,\quad K=C^{-1},\quad T=V^{-1}-K=B(I+VB)^{-1},
 \qquad J=\operatorname{off} T.                                    \tag{1}
$$
Thus $B$ is symmetric with zero diagonal. Define
$$
 S=\sum_{ij}|B_{ij}|^3,\qquad
 H_0=\sum_i H_{\rm bin}(m_i)+\tfrac12\log\det(I+VB),                \tag{2}
$$
where $H_{\rm bin}$ is the entropy in nats of a sign of the indicated
mean. In particular the determinant term is
$\tfrac12\log(\det C/\det V)$. Let $H_*$ be maximum entropy at the
given first and second moments, and put
$$
 \begin{aligned}
 h&=\operatorname{arctanh}m-Tm,\\
 p(h,J)&=\log\sum_{x\in\{\pm1\}^n}
                 \exp(h^\top x+\tfrac12 x^\top Jx),\\
 F&=H_0+h^\top m+\tfrac12\langle J,R\rangle .
 \end{aligned}
$$
The sum here has no factor $2^{-n}$.

**Theorem.** There are universal $r_0>0$ and $A<\infty$ such that
if $\|B\|\le r_0$, these moments can be realized and
$$
 \boxed{\qquad H_*\ge H_0-A S,\qquad |p(h,J)-F|\le A S.\qquad}     \tag{3}
$$
Consequently also $H_*\le H_0+A S$ by testing $h,J$. At $m=0$
this is a deterministic comparison to the
[unit-variance Gaussian pressure](NOTE_2026-12-15_UNIT_VARIANCE.md)
at $J$ and to Gaussian entropy at the specified covariance.
The entropy lower bound is useful even for objectives quite
different from $J$. The [small-coupling spin calculation](NOTE_2026-12-16_SPIN_CAVITY.md)
uses a random conditional row instead.

### Local coordinates and realizability

In what follows $r=\|B\|$ is sufficiently small. The estimates
are uniform even as a mean approaches an endpoint. We use $B$
or $J$ as local coordinates at fixed $m$. Indeed
$J=B+O_{\rm op}(r^2)$ and the nonlinear part has derivative
of norm $O(r)$ in operator norm by the Neumann series,
$\|\operatorname{off} D\|\le2\|D\|$. Thus for $\|J\|\le\epsilon$
and all $|m_i|\le1$ the equation (1) has a unique solution
$\|B\|\le2\epsilon$ by contraction for small universal $\epsilon$.
It is smooth, including at the boundary in the extended formula
for $T$. We prove (3) on this $J$ ball and can take
$r_0=\epsilon/2$.

For realizability take a normal vector of unit marginal variances
with correlations $\sin(2\pi B_{ij})$ off diagonal. Its correlation
matrix is positive definite since the norm of the off-diagonal
part is bounded by $\sinh(2\pi r)$, by expanding the sine and
compressing tensor powers to the diagonal indices. Its coordinate
signs $z$ have pair correlations $4B_{ij}$ by the planar angle
formula (the two half-planes differ on angle fraction
$\arccos(\rho)/\pi$). Conditional on $z$ use independent signs
of means $m_i+v_i z_i/2$. Both choices of a conditional mean are
strictly inside the unit interval in absolute value. This gives
the required $m,R$ and full support.

In particular $H_*$ is smooth in the raw coordinates $m,R_{ij}$
for $i<j$. The maximizer has full support by mixing with the
full-support law and using the infinite entropy derivative at
zero. By Lagrange multipliers it has linear and pair potentials.
The derivative from those potentials to the moments is the
covariance of the sufficient statistics, positive definite by
full support and linear independence modulo constants. For a
raw tangent with first-moment increment $y$,
$$
             -D^2 H_*[\text{tangent},\text{tangent}]\ge y^\top K y.   \tag{4}
$$
Indeed the left side is the variance of the corresponding
increment of the exponent, by inverting the derivative. Its
projection onto the centered spins has variance $y^\top C^{-1}y$.

## 2. The variation that holds the interaction fixed to first order

The first derivatives of $H_0$ in the raw coordinates are $-h$
and $-J_{ij}$, by (1)–(2). For a first-order change of means $y$
and of covariance $z$, write $w=-2[m]y$, so
$\operatorname{diag}z=w$. On a straight line in **raw** coordinates
the second derivative of $C$ is $-2yy^\top$. This gives
$$
 -D^2 H_0=y^\top K y+\tfrac12\operatorname{tr}(K z K z)
                         -\tfrac12 w^\top V^{-2}w .
$$
For fixed $y$ choose
$$
 \begin{aligned}
 G&=B\circ B,\qquad P=(I+GV^2)^{-1}G,\qquad Z=I+BV,\\
 \theta&=(C\circ C)^{-1}w=V^{-2}w-Pw,\qquad z=C[\theta]C,\\
 E&=-2[m]P[m],\qquad U=(K+E)^{-1}.
 \end{aligned}                                                     \tag{5}
$$
Here $P$ is symmetric. This $z$ minimizes the quadratic form
since $KzK$ is diagonal. The minimum is $y^\top(K+E)y$. We have
$\|G\|\le r^2$, $\|P\|\le2r^2$ and $K\succeq (1+r)^{-1}I$.
The variations are
$$
 dK=-[\theta],\quad dT=-[Pw],\quad dJ=0,\quad dh=(K+E)y,\quad
 dB=N(w)=B[w]B-Z[Pw]Z^\top.                                      \tag{6}
$$
These follow by differentiating (1), or by using
$B=T(I-VT)^{-1}$. For example $dT=-V^{-2}[w]+[\theta]$.
Locally we may therefore use $(h,J)$ as coordinates. Differentiating
$F$ gives $dF=m^\top dh+\langle R,dJ\rangle/2$ and $F_{hh}=U$.

## 3. Choosing the second-order variations

For a smooth function of local coordinates write $\dot f$ for the
coefficient of $t$ in its expected change along
$$
       \text{point}+\sqrt t\,\text{tangent}+t\,\text{drift}.
$$
The tangent has a finite, mean-zero law. Thus the product rule
adds $\mathbb E(df\,dg)$ to the two drift terms. This notation
only uses a Taylor expansion at one point. Any covariance can
be achieved using independent signs and a matrix square root.

We first prescribe **zero drift** of the raw moments $m,R$. Use
(6) with $y=V\xi$, $\mathbb E\xi\xi^\top=L$, and write
$$
 W=VLV,\qquad a=-2[m]\xi,\qquad w=Va,\qquad
 H=\mathbb E[a w^\top]=4[m]L[m]V .
$$
We will take $L$ positive definite of norm $O(r)$. We want
$\dot B=-B$. From $\dot C=-W$ and $\dot v_i=-v_i^2 L_{ii}$,
the off-diagonal equations in $C_{ij}=v_i v_j B_{ij}$ are
$$
 \begin{aligned}
 L_{ij}={}& B_{ij}+(v_i L_{ii}+v_j L_{jj})B_{ij}
             -4m_i m_j L_{ij} B_{ij} -D_{ij}-D_{ji},\\
 D_{ij}={}&\mathbb E[a_i N(w)_{ij}],\qquad
 D=(H\circ B)B-((HP)\circ Z)Z^\top .
 \end{aligned}                                                     \tag{7}
$$
Set $L_{ii}=4r$. With that diagonal supplied, (7) has a unique
symmetric solution and
$$
 L=4rI+B+O_{\rm op}(r^2),\qquad
             |\operatorname{off} L|_3\le 2|B|_3.                  \tag{8}
$$
Indeed $\|M\circ N\|\le\|M\|\|N\|$ by tensor compression.
Hence $\|D\|=O(r^2\|L\|)$ and the linear part on the right
of (7) has operator norm $O(r)$ as a map in $L$. This gives
contraction, (8)'s first estimate and strict positivity when $r>0$.
For the second estimate, $H\circ B$ has absolute row and column
sums $O(r\|L\|)$ by Cauchy–Schwarz. Thus multiplying $B$ by it
costs this factor in entrywise $\ell^3$ by Hölder. For the second
product in $D$ write $Z=I+BV$. Its diagonal-times-identity term
drops out. Multiplication of $BV$ by a diagonal of $HP$ costs
$O(r^2\|L\|)$, and $(HP)\circ BV$ has the same bound times
$|B|_3$ in entrywise $\ell^3$. The remaining product
$((HP)\circ BV)VB$ uses absolute row and column sums
$O(r^3\|L\|)$ on the first factor. This gives (8) by (7). We
will always exclude $r=0$ when testing a strict failure of (3).

### Size estimates

Here are the estimates used below. The absolute row and column
sums of $G$ are at most $r^2$, and those of $P$ at most $2r^2$
by its series. We have
$$
 \|G\|_F^2\le r S,\quad \|P\|_F\le2\|G\|_F,\quad
 \|\operatorname{diag}P\|_1\le 2r S.                              \tag{9}
$$
The last follows from $P=G-GV^2P$ and Cauchy–Schwarz. Consequently
$$
 |\langle W,E\rangle|\le C_1 S,\qquad
       \|E\|_F^2\le C_1 rS .                                      \tag{10}
$$
Here and below $C_j$ are universal constants. On the diagonal
use (9). Off diagonal use (8), Hölder and
$|P|_{3/2}\le2|G|_{3/2}=2S^{2/3}$ by the absolute sum bounds.

For the zero raw drift variation,
$$
 \dot S=-3S+3\sum_{ij}|B_{ij}|\mathbb E N(w)_{ij}^2
                      =-3S+O(r^3 S).                             \tag{11}
$$
In fact $w$ has second moment matrix of norm $O(r)$. For $B[w]B$
its contribution before the factor three is bounded by
$O(r)\sum |B_{ij}|(G^2)_{ij}=O(r^3 S)$ by
$|G^2|_{3/2}\le r^2 S^{2/3}$. For $Z[Pw]Z^\top$ bound it by
$r\|Z\|^4\mathbb E\|Pw\|^2=O(r^3 S)$. Use the square of a sum
bounded by twice the sum of squares. Also for the ordinary
gradient with $J$ fixed,
$$
                       \|S_h\|^2\le C_2 r^5 S .                   \tag{12}
$$
Indeed $\|N(w)\|_F\le C_3 r^2\|w\|$ by (6), $\|w\|\le2\|U\|\|dh\|$,
and the matrix of derivatives of the cubic sum in $B$ has squared
Frobenius norm $9\|G\|_F^2$.

## 4. The entropy inequality

We need the drift of $J$ and will use the full calculation again
in §5. Write a subscript zero on the drift for zero raw drift
as above. Put
$$
 \ell=\operatorname{diag} L,\quad
 a'=V\theta=a-VPVa,\quad D'=\mathbb E[a'(a')^\top],\quad
 f_i=\frac{4m_i^2\ell_i-D'_{ii}}{v_i},\qquad
 e_i=\mathbb E[(Pw)_i y_i].
$$
Then
$$
 \dot T_0=[\ell]-KWK-B\circ D'+[f],\qquad
 \dot h_0=[\ell]m-\dot T_0 m+e.                                    \tag{13}
$$
Indeed $\dot K_0=KWK+\mathbb E([\theta]C[\theta])$ by the second
derivative of inversion. The second term has diagonal $D'_{ii}/v_i$,
and off diagonal it is $B\circ D'$. The drift of $1/v_i$ is
$\ell_i+4m_i^2\ell_i/v_i$. The drift of
$\operatorname{arctanh} m_i$ is $m_i\ell_i$, giving (13) by (6).
In particular
$$
 \|D'\|=O(r),\qquad \|f\|+\|e\|\le C_4 r\|P\|_F .                  \tag{14}
$$
For $f$ expand the difference of squares to obtain
$2\mathbb E[a_i(Pw)_i]-v_i\mathbb E[(Pw)_i^2]$. In each term take
the diagonal of a product containing $P$ and a second moment
matrix of norm $O(r)$. This proves (14) and avoids division by
a small variance. From $KV=I-TV$ we get
$$
         \dot J_0=-J+O_{\rm op}(r^2),\qquad dJ=0.                  \tag{15}
$$

On the small $J$ ball test a positive maximum of
$H_0-H_*-A S$. We explain a boundary device in §6. At an interior
maximum its drift with zero raw drift is nonpositive. But (4),
(5), (10) and (11) give
$$
        \dot H_0-\dot H_*-A\dot S
              \ge -\tfrac12\langle W,E\rangle+2A S .
$$
Take $A>C_1$ and the radius sufficiently small. The right hand
side is strictly positive for $S>0$. At $S=0$ the law is
independent at maximum entropy. This proves the entropy side of
(3) subject to the boundary check. Evaluating the exact spin sum
by the entropy variational principle at these moments gives
$p\ge F-A S$.

## 5. The pressure inequality

Use the same tangent and change just the drifts, now prescribing
them in $(h,J)$ variables by
$$
       \Lambda=(K+E)W(K+E),\qquad
       \dot J=-\operatorname{off}\Lambda,\qquad \dot h=\Lambda m .   \tag{16}
$$
Here $\Lambda$ is exactly the second moment matrix of $dh$ and
$\Lambda=4rI+B+O_{\rm op}(r^2)$ by (8) and $(K+E)V=I+O_{\rm op}(r)$.
Thus (15) holds also for this choice of drift. From
$p_{hh}=R_p-m_p m_p^\top$, with $m_p,R_p$ the actual spin
moments and $m_p=p_h$, we get the exact identity
$$
 \begin{aligned}
 \dot p-\dot F
  &=\tfrac12\langle\Lambda,C-U\rangle
                   -\tfrac12(m_p-m)^\top\Lambda(m_p-m),\\
 \langle\Lambda,C-U\rangle
  &=\langle W,E+ECE\rangle .
 \end{aligned}                                                     \tag{17}
$$
To check the first line use $dJ=0$, the first derivatives above,
and the unit diagonals of $R,R_p$. The second follows by
multiplying $C-U$ on both sides by $K+E$. The first term on the
right in the first line has magnitude at most $C_5 S$ by (10).

### Effect of the drift change on the error estimate

We claim that (16) still gives $\dot S\le-2S$ when $r$ is small.
It suffices to bound the change of $\dot B$ in Frobenius norm.
Define
$$
       Y=\Lambda-KWK-B\circ D' .
$$
Then $\|Y\|_F\le C_6\sqrt{rS}$. Indeed all terms in the difference
$KWK-\Lambda$ contain $E$ and a remaining factor of norm $O(r)$.
For $B\circ D'$ first replace $D'$ by $4[m]L[m]$. The replacement
changes $D'$ by $O(r\|P\|_F)$ in Frobenius norm. For the resulting
product use
$\sum_{i\ne j} B_{ij}^2 L_{ij}^2\le O(r)\sum_{i\ne j}
(|B_{ij}|^3+|L_{ij}|^3)$ by (8).

Let $\mu=\dot m$. For some vector $d$ we have
$\dot T=[\ell]-\Lambda+[d]$. By (13) and (16),
$$
 \dot T-\dot T_0=-Y+[d-f],\qquad
 K\mu=[m]d-e .
$$
The second identity uses the extra term $V^{-1}\mu$ from
$\operatorname{arctanh}m$ and $-T\mu$ from $-Tm$.
Taking the first differential of $B$ for this difference
of drifts (the tangents agree), then its zero diagonal, gives
$$
 \begin{aligned}
 \dot B-\dot B_0 &= Z(-Y+[d-f])Z^\top -2B[m\circ\mu]B,\\
 (I+GV^2)(d-f)&=\operatorname{diag}(ZYZ^\top)+2G[m]\mu .
 \end{aligned}                                                     \tag{18}
$$
Here $[m\circ\mu]$ has diagonal $m_i\mu_i$.
Since $\|C\|\le1+r$, $\|G\|\le r^2$ and
$\|(I+GV^2)^{-1}\|\le2$, (14) and absorption of the
$O(r^2)\|\mu\|$ term give
$$
       \|d\|+\|\mu\|+\|\dot B-\dot B_0\|_F\le C_7\sqrt{rS}.
$$
By (9) this changes (11) by at most $O(rS)$, proving the claim.

At a positive interior maximum of $p-F-A S$ we have
$m_p-m=A S_h$. Equations (12), (16) and (17) give
$$
         \dot p-\dot F-A\dot S
                 \ge (2A-C_5-C_8 A^2 r^6) S .
$$
Fix $A>C_1+C_5+1$, then shrink the universal radius. Again this
contradicts the sign at a maximum when $S>0$, and when $S=0$
the independent spin formula gives equality without a correction.

## 6. Boundaries and the maximum argument

For clarity prove each inequality separately by induction in $n$.
They hold in dimension one. The two differences $H_0-H_*$ and
$p-F$ have continuous extensions to $|m_i|\le1$. For $H_*$
use continuity of maximum entropy on the finite moment polytope.
Indeed upper semicontinuity follows by compactness. For a fixed
point of a polytope, every feasible direction extends to a
uniformly positive radius in that direction, by the finite set
of inactive facet inequalities. Mixing an optimal law at the point
with a law there at that radius gives lower semicontinuity.
At a boundary point, spins with $v_i=0$ are deterministic. The
remaining indices give principal restrictions of $B,T,J$ by (1),
since the terms in the series for $T$ with an intermediate
deterministic index vanish. The entropy terms reduce accordingly.
For $p-F$ combine the field in the exponent with $-h^\top m$
before taking the limit. Spins disagreeing with a deterministic
coordinate lose an unbounded field, and for agreeing spins
$(1-|m_i|)\operatorname{arctanh}|m_i|\to0$. The interactions
with the fixed coordinates cancel the corresponding terms in
$-Tm$ in the fields on the other spins. Thus $p-F$ also reduces
to the lower-dimensional difference. $S$ cannot increase under
restriction. This settles that boundary by induction.

On $\|J\|<\epsilon$ subtract from the proposed test function a
positive multiple $\eta$ of
$$
       \Psi(J)=\operatorname{tr}((\epsilon I-J)^{-1}
                                   +(\epsilon I+J)^{-1}) .
$$
This forces any positive maximum away from the spectral boundary.
A fixed strict failure in the interior gives positive maxima
bounded below away from zero as $\eta\downarrow0$. At those
maxima the ordinary derivative in $h$ is unchanged. The variation
of the barrier is just its first derivative on $\dot J$, since
$dJ=0$. In an eigenvector of $J$ with eigenvalue $u$, this is
the product of $(\epsilon-u)^{-2}-(\epsilon+u)^{-2}$ with
$-u+O(\epsilon^2)$ by (15) or (16). For $|u|\ge\epsilon/2$
the product is nonpositive. The sum of the other contributions
is bounded above for fixed $n,\epsilon$. Hence subtracting the
barrier costs at most $O_{n,\epsilon}(\eta)$ in the drift lower
bounds. By compactness and continuity $S$ stays bounded away
from zero at such maxima, as otherwise the positive failure
would persist at an independent law. Letting $\eta\downarrow0$
gives the contradictions in §§4–5. Extend to the closed ball by
continuity. This proves (3). $\square$
