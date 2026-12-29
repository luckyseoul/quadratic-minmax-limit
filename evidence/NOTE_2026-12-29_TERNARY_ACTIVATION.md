# Choosing active vertices after observing the fields

29 December 2026. Analytic draft for independent review. This uses
the expansion in [centered fields §§1–2](NOTE_2026-12-14_CENTERED_FIELDS.md)
and the marginal constraints of [affine allocations §3](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#3-the-finite-linear-program).
The goal here is to test an obstruction at **every** sufficiently
large order, including exact minimizers. No assertion about the
limiting Boolean score is assumed.

Write $Q_A(x)=x^TAx/2$, $\Phi(A)=\max_{x_i=\pm1}|Q_A(x)|$ and
$\tau(A)=\operatorname{tr}(A^3)/n^{5/2}$ for a complete signing of
order $n$. The one-orientation fractional packing $W_{1,s}(A)$
maximizes the sum of $sQ_A$ on ternary packets with nonnegative
weights subject to each vertex being used with total weight at most
one. Write $W_1=\max_s W_{1,s}$.

**Results.** Uniformly for $\Phi(A)\le C n^{3/2}$ with $C$ fixed,
$$
 \frac{W_1(A)}{n^{3/2}}\ge 0.47274+0.22944|\tau(A)|-o_C(1).         \tag{1}
$$
In particular, if an exact minimizing sequence approaching $L$ has
$W_*-\Phi=o(n^{3/2})$, then $L$ must be at least the coefficient of
the test in §2, which is strictly greater than $0.47274$. In the
opposite direction, a sequence with $L<0.47274$ would rule out
allocation tightness there already at width one. Neither premise has
been established. The centered ternary method has a ceiling of
$393/800=0.49125$ on its triangle-independent coefficient, even with
arbitrarily many rounds. This ceiling is on the method alone.

## 1. Pay per active vertex

On the limiting one-vertex space take a uniform seed $U$ on $[-1,1]$
and independent standard normals $Z_1,\ldots,Z_k$. Use any orthonormal
list $e_j(U,Z_{<j})$ centered over $U$ at each history. Let
$R(U,Z)\in\{-1,0,1\}$, with $R$ and each $e_j$ odd under simultaneous
reversal. Define
$$
 m=\mathbb E_U R,\quad a_j=\mathbb E[R e_j],\quad
 b_j=\mathbb E[m Z_j],\quad g=\sum_j a_j b_j,\quad
 q^2=\sum_j b_j^2,\quad \rho=\mathbb E R^2>0 .
$$
For every fixed test and either sign,
$$
 \frac{W_{1,s}(A)}{n^{3/2}}\ge
       \frac{g+s q^2\tau(A)/2}{\rho}-o_C(1).                       \tag{2}
$$

Indeed use the centered polynomial field construction and clipping
of the [fixed-orientation expansion](NOTE_2026-12-14_CENTERED_FIELDS.md#2-keeping-the-signed-triangles).
For any tolerance $\eta>0$ it gives a vector $X$ in the cube with
normalized expected oriented score at least
$g+s q^2\tau(A)/2-O_C(\eta)-o_C(1)$. At **each** coordinate
$\mathbb E|X_i|\le \rho+O(\eta)+o_C(1)$ uniformly. To see this,
at fixed polynomial approximation the seed and field moments at
one vertex converge uniformly to the determinate limiting law,
so the bounded continuous absolute clipped polynomial has convergent
expectation there. In the limiting law the $L^2$ polynomial error
also bounds the change of mean absolute value, and
$\mathbb E|R|=\rho$. Round each $X_i$ independently given $X$ to
its sign with probability $|X_i|$, and to zero otherwise. The
score is preserved in expectation by zero diagonal. Divide the
resulting probability weights by the common upper bound on the
activation probabilities, then let the order grow before $\eta$
decreases to zero. This proves (2).

In [masked fields](NOTE_2026-12-16_MASKED_FIELDS.md) an independent
mask fixes the available subset in advance. Here $R$ can spend the
budget **after** observing the fields. The factor $1/\rho$ buys a
fractional packing. It need not buy a partition or a single Boolean
play.

## 2. A twelve-threshold rule and its prefix budgets

Let $N=12$ and take the ordered thresholds
$$
 t=(0,0,0.42,0.66,0.90,1.12,1.35,1.57,1.80,2.02,2.25,2.45).
$$
Let $i$ be the index of the equal-length seed interval containing
$U$, numbered from one. Put $i^*=N+1-i$ and, with
$G=\sum_j\ell_j Z_j$ for a unit vector $\ell$,
$$
 R(U,G)=\mathbf1_{G>t_i}-\mathbf1_{G<-t_{i^*}} .
$$
This rule is odd up to null sets, and the two events are disjoint.
With $\phi$ the standard normal density and $\bar\Phi_0$ its upper
tail, direct integration gives
$$
 \rho=\frac2N\sum_i\bar\Phi_0(t_i),\quad
 \mathbb E m^2=\frac2{N^2}\sum_i(2i-1)\bar\Phi_0(t_i),\quad
 b_j=q\ell_j,\qquad q=\frac2N\sum_i\phi(t_i).
$$
For standard normals $X,X'$ of correlation $r$, independent of $U$,
define $K(r)=\mathbb E[f(U,X)f(U,X')]$ with $f=R-m$.
Its Hermite coefficients in powers of $r$ are nonnegative since they
are squares averaged over the seed. Thus it is convex and increasing
on $[0,1]$, with $K(0)>0$ by the different conditional means given
$i$, and $K(1)=\rho-\mathbb E m^2$. It is strictly increasing since
$f$ is nonconstant as a function of $X$ for some seed interval.

Let $c=1-0.37^2$, $s_0=K(c)/c$. The certificate below gives
$0<K'(c)<s_0$. We can approach
$$
 \frac g\rho=\frac q\rho\left[\sqrt{cK(c)}
                  +\int_c^1\sqrt{K'(r)}\,dr\right]                 \tag{3}
$$
arbitrarily closely with finite lists. In detail, take a partition
$0=r_0<\cdots<r_k=1$, put $\ell_j=\sqrt{r_j-r_{j-1}}$ and
$D_j=\mathbb E[f\mid U,Z_{<j}]$, $D_0=0$. Then $\|D_j\|^2=K(r_{j-1})$
by using independent suffixes with the same prefix and seed. The
normalized differences $D_j-D_{j-1}$ give admissible $e_j$, with
$a_j=\|D_j-D_{j-1}\|$. Start with $r_{j+1}=K(r_j)/s_0$ from zero.
The iterates increase to $c$ because $K(r)-s_0 r$ is positive and
strictly decreasing up to $c$. On these steps $a_j=\sqrt{s_0}\ell_j$.
Truncate, append $c$, and then subdivide $[c,1]$ uniformly. The
bridge to $c$ and first uniform step vanish in the limit. Subsequent
steps use the preceding secant slope of $K$ in a Riemann sum.
Cauchy–Schwarz bounds the contribution near one by the square root
of the interval length times $\sqrt{K(1)}$, also for the integral.
This proves (3), following the [earlier Boolean partition](NOTE_2026-12-14_TERMINAL_REGION.md#2-the-base-functions-and-the-orthogonal-coordinate).

### Certificate

For $z=\sqrt{1-r}$ put
$$
 E_{ij}(z)=\frac{\exp\left(-\frac{(t_i-t_j)^2}{4z^2}
                    -\frac{(t_i+t_j)^2}{4(2-z^2)}\right)}
                 {2\pi z\sqrt{2-z^2}},
$$
and let $E^-_{ij}$ replace $t_j$ by $-t_j$. These are bivariate
densities at the respective thresholds. Differentiating an upper
quadrant probability in the correlation gives the corner density,
by $\partial_r\phi_r=\partial_{xx'}\phi_r$ and two integrations.
Each $R$ has two upward jumps of size one. Expanding the common
seed and independent seed products therefore gives
$$
 K'(r)=\frac2{N^2}\sum_{i,j}
 \left[(N\mathbf1_{i=j}-1)E_{ij}
       +(N\mathbf1_{j=i^*}-1)E^-_{ij}\right].
$$
Let $F(z)=2z K'(1-z^2)$ with the continuous extension at zero.
Then $K(c)=K(1)-\int_0^{0.37} F(z)\,dz$ and the integral in (3)
is $\int_0^{0.37}\sqrt{2zF(z)}\,dz$.

The [checker](../scripts/ternary_activation.py) uses integer intervals
of step $10^{-22}$ and the [normal and exponential routines](../scripts/centered_fields.py)
with the error proofs in [§§5–6](NOTE_2026-12-14_TERMINAL_REGION.md#5-rational-enclosures-for-the-profile).
On each of 8192 equal panels the two terms in the exponent are
enclosed separately by monotonicity. At $z=0$ a nonzero numerator
over $z^2$ gives exponential zero in the limit. The resulting
bounds on $F$ and $\sqrt{2zF}$ hold on the entire panel.
No quadrature accuracy assumption is used. The
[receipt](ternary_activation_20261229/result.json) gives
$$
 \begin{gathered}
 0.14331<K'(c)<0.14332<0.14996<s_0<0.14997,\\
 0.4727434<\text{right side of (3)}<0.4727726,\qquad
 0.2294453<q^2/(2\rho)<0.2294454.
 \end{gathered}
$$
Take a sufficiently close finite rule in (3) and the better orientation
in (2) to prove (1).

## 3. A ceiling independent of the number of rounds

For every test in §1,
$$
                            g/\rho\le393/800.                       \tag{4}
$$
We give details because the bound applies to arbitrary choices of the
terminal function and of the predictors. The triangle contribution in
(2) is separate.

**Prefix cut.** Assume $q>0$ and put $G=\sum b_jZ_j/q$. Let
$y=\|m-qG\|_2/q$. Then
$$
 \sum a_j^2\le\mathbb E f^2=\rho-q^2(1+y^2)
$$
by Bessel, since all $e_j$ are centered over the seed. If $y\ge1/2$,
$g/\rho\le1/(2\sqrt{1+y^2})\le1/\sqrt5<393/800$ by Cauchy–Schwarz.
Assume $y<1/2$. Cut the Gaussian coordinates just after a prefix
carrying fraction $r=24/25$ of $q^2$.

This is always possible. If the cut falls inside $b_j^2$, substitute
$Z_j=\alpha Z'_j+\beta Z''_j$ with $\alpha^2+\beta^2=1$ and the
desired $\alpha^2$. Replace $e_j$ by
$\alpha e_j+\beta e_0,\ \beta e_j-\alpha e_0$.
Here $e_0$ is an independent fair sign encoded in the seed, odd
under reversal. To realize both an old uniform seed and this sign
with the correct symmetry, let the sign of a new uniform seed be
$e_0$, and multiply $2|U_{\rm new}|-1$ by $e_0$ to get the old seed.
Both predictors are available before either new normal is read.
All orthonormality and centering conditions persist. Regression
splits $b_j$ in proportions $\alpha,\beta$, as it does $a_j$ by
independence of $e_0$. Thus $g,q,\rho,y$ are unchanged.

Write $P$ for the normal prefix and $Z$ for the standardized linear
combination of the suffix, so $G=G_P+\sqrt{1-r}\,Z$.
Take independent suffixes given $P$, retaining the same seed, and use
primes for the second outcome. The prefix predictors are measurable
given $P,U$. Project $f$ onto these variables and write
$A_0=\sum_{\rm prefix}a_j^2$. We obtain
$$
 A_0\le\mathbb E[RR']-\mathbb E[mm']
 \le\rho-\tfrac12\mathbb E|m-m'|-rq^2.                              \tag{5}
$$
Indeed $(R-R')^2\ge|R-R'|$ since the outcomes are integral. Average
over the seed before taking absolute values. Also
$\mathbb E[mm']=\|\mathbb E[m\mid P]\|^2\ge rq^2$ by projection on
the prefix normals.

With $\Phi_0$ the standard normal distribution function,
$$
 \tfrac12\mathbb E|m-m'|
 \ge\tfrac12\mathbb E[(m-m')\operatorname{sgn}(Z-Z')]
 =\mathbb E[m(2\Phi_0(Z)-1)]
 \ge q\left[\sqrt{(1-r)/\pi}-y\sqrt{1/3-1/\pi}\right].              \tag{6}
$$
The rank variable $2\Phi_0(Z)-1$ is uniform on $[-1,1]$ and has
correlation moment $1/\sqrt\pi$ with $Z$ by integration by parts.
The residual $m-qG$ is orthogonal to every normal coordinate.
Consequently the last step follows from Cauchy–Schwarz after
subtracting $Z/\sqrt\pi$.

**Clipping.** Since $|m|\le1$ pointwise,
$y\ge\|(|G|-1/q)_+\|_2$. Put $T=(|G|-1.7)_+$. Projection on
$T/\|T\|_2$ gives
$$
 y\ge\frac{\mathbb E|G|T}{\|T\|_2}
      -\frac{\mathbb E T}{q\|T\|_2}
 \ge u-v/q,\qquad u=0.542,\quad v=0.223.                            \tag{7}
$$
At $x=1.7$ the moments are $\mathbb E T=2(\phi(x)-x\bar\Phi_0(x))$,
$\mathbb E T^2=2((1+x^2)\bar\Phi_0(x)-x\phi(x))$.
The checker verifies the outward constants in (7), as well as
$\sqrt{(1-r)/\pi}\ge c_0=0.1128$ and
$\sqrt{1/3-1/\pi}\le e=0.123$. In particular $c_0-ey>0$.

**Two quadratic prices.** With $p=0.9825$ on the prefix and
$h=0.651$ elsewhere, apply $2ab\le p a^2+b^2/p$ or its $h$ version.
Since $p>h$, use (5)–(7) to get
$$
 \begin{split}
 2g&\le h\sum a_j^2+(p-h) A_0+q^2(r/p+(1-r)/h)\\
 &\le p\rho+q^2\left[
    r/p+(1-r)/h-rp-(1-r)h-h y^2
         -(p-h)(c_0-ey)(u-y)/v\right].
 \end{split}
$$
In the last line we used $1/q\ge(u-y)/v$ only with the positive
factor $c_0-ey$. The bracket is a concave quadratic whose maximum
is less than $-0.00024$ by exact arithmetic in the checker. This
proves (4). $\square$

## 4. A strict separation from centered Boolean plays

For every centered test of §1 with $R=\pm1$ almost surely, we have
$$
                         g<0.46832 .                                \tag{8}
$$
This bounds the triangle-independent coefficient for **all**
[centered Boolean rules](NOTE_2026-12-14_CENTERED_FIELDS.md#1-the-fixed-orientation-formula).
It extends to bounded terminal rules $|R|\le1$ by augmenting the seed
to round to signs of conditional mean $R$. Explicitly, use the sign
of $R-V$ for an independent uniform $V$ on $[-1,1]$, with both
the old seed and $V$ reversing under the new seed reversal.
One can encode these by the binary digits of a uniform variable
on $[0,1]$, split between odd and even positions and rescaled to
$[-1,1]$. Complementing all bits realizes simultaneous reversal
off a null set. This preserves all $a_j,b_j$.

**Proof.** Assume $q>0$. Use the prefix cut of §3 at $r=0.912$ and
put $u=m-qG$, viewed as a vector in the real space of square-integrable
random variables. Let $D=2\Phi_0(Z)-1-Z/\sqrt\pi$, with
$\|D\|_2^2=1/3-1/\pi$. For Boolean inputs
$(R-R')^2=2|R-R'|$. Thus (5)–(6), with the exact correlation against
the rank variable kept, give
$$
 A_0\le 1-rq^2-2q\sqrt{(1-r)/\pi}-2\langle u,D\rangle,\qquad
 \sum a_j^2\le1-q^2-\|u\|^2.
$$
We will bound the two terms involving $u$ **jointly**.

Take $x=1.21$, $T=\operatorname{sgn}(G)(|G|-x)_+$,
$B=\Pr(|G|>x)=\mathbb E GT$, $E=\mathbb E|T|$ and $V=T-BG$.
Gaussian integration by parts gives $\|V\|^2=B-xE-B^2$.
Since $|m|\le1$ and $u\perp G$, we have
$$
 \langle u,V\rangle\le E-qB,\qquad \langle D,V\rangle\le0.          \tag{9}
$$
For the second inequality, $D$ is orthogonal to $G$ and
$\mathbb E[D\mid G=t]=2\Phi_0(\lambda t)-1-\lambda_0 t$
where $\lambda=\sqrt{1-r}/\sqrt{1+r}$ and
$\lambda_0=\sqrt{1-r}/\sqrt\pi$, by conditional normal regression.
The ratio of this conditional mean to $t$ is even and decreasing
in $|t|$ by concavity of the normal distribution function on the
positive half-line. Under the probability measure $G^2\,d\Pr$ the
ratio has mean zero, while $T/G=(1-x/|G|)_+$ increases in $|G|$.
Their covariance is nonpositive by the independent copy identity,
proving (9).

Use prices $p=0.925$ on the prefix and $h=0.546$ afterwards.
Let $d=p-h>0$. Completion of squares and (9) give
$$
 -h\|u\|^2-2d\langle u,D\rangle
 =d^2\|D\|^2/h-h\|u+dD/h\|^2
 \le d^2\|D\|^2/h-h(qB-E)_+^2/\|V\|^2.
$$
Indeed adding $dD/h$ cannot increase the inner product with $V$.
Combine this with the first line of the price calculation in §3:
$$
 \begin{split}
 2g\le {}&p+[r/p+(1-r)/h-rp-(1-r)h]q^2-2dq\sqrt{(1-r)/\pi}\\
         &+d^2(1/3-1/\pi)/h-h(qB-E)_+^2/(B-xE-B^2).
 \end{split}                                                        \tag{10}
$$
The [separate checker](../scripts/boolean_prefix_ceiling.py)
verifies $B>0.22627$, $E<0.10993$, $0<\|V\|^2<0.04208$,
$\sqrt{(1-r)/\pi}>0.16736$ and $1/3-1/\pi<0.01503$.
Substitute these outward bounds into (10). The quadratic on
$0\le q\le0.10993/0.22627$ is convex, so check the endpoints.
The quadratic on the remaining half-line is concave, so use
its unrestricted maximum. The [two rational bounds](ternary_activation_20261229/boolean.json)
are both below $0.46832$ after division by two. $\square$

**Consequence for disjoint packets.** Consider any finite family
$R_l$ of ternary terminal rules on one common predictor list with
at most one nonzero rule at each outcome. For any signs $\xi_l$ the
rule $\sum_l\xi_l R_l$ is bounded by one. Average its coefficient $g$
over independent fair signs. The coefficient is bilinear in the
correlations $a,b$, so the result is $\sum_l g_l$. By (8) this
sum is less than $0.46832$. Thus disjoint terminal rules on a common
list cannot realize the coefficient $0.47274$ from the fractional
packing, even if one uses fresh predictors at successive stages.
This does not upper bound a Boolean play on a specific signing, the
triangle term, or a rule outside the centered expansion.

## 5. Decision for the convergence problem

The [numerical upper draft](NOTE_2026-12-15_FIRST_SPLIT.md) bounds
$H$ by $0.49978$. Even optimizing all centered ternary rules cannot
overtake that benchmark from the coefficient $g/\rho$ alone. This
does not exclude a gap at lower scores, a gain using the triangle
term or a different argument. Further threshold tuning is parked.
A direct lower bound on $\Phi$ would require converting the fractional
packing into a legal play without losing the gain.

An exploratory calculation maximized the expression in (3) with an
unconstrained cut. Those values were discarded. A cut with
$K'(c)>K(c)/c$ need not admit the prefix schedule. Only the displayed
rule with the strict derivative check enters this result.
