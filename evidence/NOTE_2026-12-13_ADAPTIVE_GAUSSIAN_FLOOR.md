# Adaptive Gaussian rounding for the quadratic signing problem

13 December 2026. Research proof for independent review. The original MO
limit is OPEN. The argument is independent of both December 12 Paley
claims. It gives a uniform lower bound and a comparison of actual minima.

For a symmetric signing $A$ of order $n$ with zero diagonal, write
$$
 Q_A(x)=x^TAx/2,\quad P_s(A)=\max_{x\in\{\pm1\}^n}sQ_A(x),\quad
 \Phi(A)=\max_{s=\pm1}P_s(A),\quad \alpha(A)=\Phi(A)/n^{3/2}.
$$
Let $m_n=\min_A\Phi(A)$ and $\alpha_n=m_n/n^{3/2}$. Use $m_0=0$.

**Theorem.** There is an explicit integral $g>0.407162113429$ such that
$$
 \liminf_{n\to\infty}\alpha_n\ge g.                               \tag{1}
$$
For integers $N\ge t\to\infty$, uniformly in the two sizes,
$$
 m_N-m_{N-t}\ \ge\
 t^{3/2}\left[g-(t/N)^{3/2}(\alpha_N-g)-o(1)\right].              \tag{2}
$$
In particular the coefficient is at least $g-o(1)$ whenever $t=o(N)$.
There is no operator norm or limiting spectral law hypothesis.

We also obtain a bound for **every** signing, including ones with
$\alpha(A)\to\infty$. With $K=\pi^{-1}\int_0^1(1-t^2)^{-1/4}\,dt$,
$
 P_+(A)P_-(A)\ \ge\ (K^2-o(1))n^3,\qquad K^2\approx0.145451 .
$
Section 7 proves this independently of the numerical certificate.
It improves the asymptotic coefficient $1/(9\pi)$ in the
[September equipartition bound](NOTE_2026-09-24_EQUIPARTITION_AVERAGED_PRODUCT.md).
That finite bound still applies at small orders.

The proof uses new Gaussian randomness in several rounds. Each spin
uses some of its own noise and receives a weighted sum of the other
spins' noises through $A$. The weights depend on local histories. For
a fixed number of rounds only two off-diagonal terms survive at the
scale of the objective. The direct terms add in the two orientations.
The shared-noise terms are proportional to the signed triangle sum
and cancel on averaging. Keeping that term also yields (2).

The [September tilted phases](NOTE_2026-09-23_TILTED_PAIRED_FIELD_LOWER.md)
used a fixed covariance followed by Boolean updates. Here the covariance
changes before rounding. We reuse the September cubic moment estimate
and the disjoint-block inequality. The numerical certificate in Section 5
only bounds a one-dimensional integral.

## 1. Setup and moment bound

Put $M=A/\sqrt n$, $T=M^2$, and $\tau(A)=\operatorname{tr}(M^3)/n$.
Through Section 5 work uniformly over $\alpha(A)\le C$ for fixed $C$.
This includes all minimizers for a sufficiently large fixed $C$ by
[CORE, Section 3](../CORE.md). The
[cubic bootstrap, (8)](NOTE_2026-09-05_ORIGINAL_PHASE_MOMENT_BOOTSTRAP.md)
gives $\operatorname{tr}|M|^3=O_C(n)$.

For completeness, the order estimate also follows by applying
[the vector inequality (6)](NOTE_2026-09-05_NORM_CAP_FIELD_RESPONSE.md)
to the rows of $M$ and $|M|=(M^2)^{1/2}$. Their norms are at most one
and they may be padded in mutually orthogonal spaces. The resulting
vector sum with coefficients $M_{ij}$ is $\operatorname{tr}|M|^3$.
Its scalar bilinear bound is $O(\Phi(M))$ by polarization on the cube.
In particular
$$
 |\tau|=O_C(1),\qquad \|M\|_{\rm op}=O_C(n^{1/3}),\qquad
 \|T\|_F^2=\operatorname{tr} M^4=O_C(n^{4/3}).                      \tag{3}
$$
We will use the same squared Frobenius estimate for $M D M$ whenever
$0\le D\le cI$, by $0\le MDM\le cT$ and eigenvalue monotonicity.

## 2. Finite rounds and the correlation expansion

Fix an integer $d$ and a sign $s$. At round $r=1,\ldots,d$, let
$H_i$ denote the history of the first $r-1$ innovations at vertex $i$.
Start with empty histories. Let $a,b,w$ be deterministic bounded smooth
functions of a single history, with bounded derivatives of every order,
even under simultaneous reversal of that history. They can vary by round.
Require $a^2+b^2=1$, $w\ge\epsilon>0$ and $\mathbb E w^2=1$ under the
standard product normal law. Subscripts denote evaluation at $H_i$.
Take fresh independent standard normals $G_i$ and append to $H_i$ the value
$$
 Z_{ir}=a_iG_i+s b_i\,\frac{\sum_j M_{ij} w_jG_j}{\lambda_i},
 \qquad \lambda_i^2=\sum_j M_{ij}^2 w_j^2.                               \tag{4}
$$
Use $n\ge2$. Conditional on the past, each innovation is standard
normal since $M_{ii}=0$. Thus every single history has the standard
product law. For $i\ne j$ the conditional correlation is
$$
 R_{ij}=sM_{ij}\left(\frac{a_iw_i b_j}{\lambda_j}
                +\frac{a_jw_j b_i}{\lambda_i}\right)
      +\frac{b_i b_j}{\lambda_i \lambda_j}(M\operatorname{diag}(w^2)M)_{ij}.      \tag{5}
$$

Use $Z$ without a vertex index for an independent standard normal vector
of the appropriate history length. Define on one history
$$
 U_r(F)=\mathbb E[F(Z) Z_r a_r(Z_{<r}) w_r(Z_{<r})],\qquad
 V_r(F)=\mathbb E[F(Z) Z_r b_r(Z_{<r})].
$$
Here $a_r,b_r,w_r$ mean the functions chosen for round $r$.
For histories through round $l$ set
$$
 K_l(F,G)=\sum_{r\le l}\big(U_r(F)V_r(G)+V_r(F)U_r(G)\big),
 \qquad L_l(F,G)=\sum_{r\le l}V_r(F)V_r(G).
$$

**Expansion lemma.** Fix any number $p$ of distinct vertices $i_1,\ldots,i_p$
and bounded smooth tests $F_1,\ldots,F_p$ of individual length-$l$
histories, with all derivatives bounded. Write $\mu_u=\mathbb E F_u(Z)$.
Then
$$
 \mathbb E\prod_u F_u(H_{i_u})=
 \prod_u\mu_u+
 \sum_{u<v}\left[s M_{i_u i_v}K_l(F_u,F_v)+T_{i_u i_v}L_l(F_u,F_v)\right]
 \prod_{e\ne u,v}\mu_e+\mathcal E_{\boldsymbol i}.                   \tag{6}
$$
The mean of $|\mathcal E_{\boldsymbol i}|$ over ordered distinct tuples
is $O(n^{-2/3})$. Constants can depend on $C$, the fixed rounds,
functions and $p$. There is no entrywise smallness assumption on $T$.

**Proof.** Induct on $l$ simultaneously for every fixed $p$. At zero
rounds the formula is exact. For the next round let
$\bar F(h)=\mathbb E_z F(h,z)$ and $\dot F(h)=\mathbb E_z z F(h,z)$
for a single standard normal $z$.

First control the denominators. By the previous formula with the two
tests $w^2$, both linear coefficients vanish, since $w^2$ is even and
$Z_r a_rw_r,Z_r b_r$ are odd. Consequently
$$
 \mathbb E\left(n^{-1}\sum_i w_i^2-1\right)^2=O(n^{-2/3}).
$$
Each $\lambda_i^2$ is this empirical second moment before centering, less
$w_i^2/n$, and $\lambda_i\ge\epsilon/\sqrt2$. Write $\widehat R$ for (5)
with the denominators replaced by one. Both $R$ and $\widehat R$ have
off-diagonal mean square $O(n^{-2/3})$ in every realization by (3).
Cauchy--Schwarz gives
$$
 \frac1{n(n-1)}\sum_{i\ne j}\mathbb E|R_{ij}-\widehat R_{ij}|
      = O(n^{-2/3}).                                               \tag{7}
$$
Indeed the common maximal error of the inverse factors has $L^2$
norm $O(n^{-1/3})$, and the mean absolute size of the unnormalized
terms is $O(n^{-1/3})$.

Interpolate the conditional covariance of the $p$ latest innovations
from the identity to its actual value along the line segment. For a
smooth product, differentiation of the Gaussian density and integration
by parts give one mixed derivative per unordered pair times its
off-diagonal correlation. The second derivative is bounded by a constant
times the sum of their squares, using bounded fourth derivatives and
fixed $p$. This calculation holds up to a possibly singular endpoint
by continuity. Taylor expansion at independence and (7) therefore
give the conditional product, up to the stated error after averaging,
as
$$
 \prod_u\bar F_u(H_{i_u})+
 \sum_{u<v}\widehat R_{i_u i_v}
       \dot F_u(H_{i_u})\dot F_v(H_{i_v})\prod_{e\ne u,v}\bar F_e(H_{i_e}).
                                                                    \tag{8}
$$
The first term gives all earlier rounds of (6) by induction, since
integrating the last innovation preserves their coefficients.

For one pair $i,j$ in (8), absorb all single-site factors into tests
on old histories. The part with $sM_{ij}$ needs only their product of
means. The old first-order terms have mean absolute size $O(n^{-1/3})$
by (3), and $|M_{ij}|=n^{-1/2}$. This gives the new term of $K_l$.

For the other part the needed expression has the form
$$
 \sum_z M_{iz}M_{jz}\,
       \mathbb E\left[w_z^2\prod_u D_u(H_{i_u})\right],              \tag{9}
$$
where the two marked tests include $b_i,b_j$. The $p$ possible index
collisions cost $O(1/n)$. Apply the induction hypothesis to $p+1$
distinct sites. The absolute error still averages to $O(n^{-2/3})$
after summation, since $|M_{iz}M_{jz}|\le1/n$. No old pair involving
$z$ contributes, by evenness of $w^2$. All other terms are independent
of the label $z$, with $\mathbb E w_z^2=1$. Restore the omitted indices
at cost $O(1/n)$ and sum the signed weights to $T_{ij}$. Each old pair
term now has a product of two matrix entries, one $T_{ij}$ and one
$M_{ab}$ or $T_{ab}$. Even for overlapping or identical pairs its
mean absolute size is $O(n^{-2/3})$ by (3) and Cauchy--Schwarz. The
product of means is exactly the new term of $L_l$. This proves (6).
$\square$

### Consequence for the two one-sided maxima

For any smooth odd $F$ with bounded derivatives and $|F|\le1$, use $F(H_i)$ as spin means and
round independently, conditionally on the histories. The diagonal
vanishes. Apply (6) at $p=2$, multiply by $s M_{ij}/(2n)$ and sum.
The total error is $O(n^{-1/6})$, and $\operatorname{tr} M^2=n-1$.
It follows that
$$
 \frac{P_s(A)}{n^{3/2}}\ \ge\
 \sum_{r=1}^d U_r(F)V_r(F)+\frac{s\tau(A)}2\sum_{r=1}^d V_r(F)^2-o(1).
                                                                    \tag{10}
$$
In (10) one can use measurable odd $F$ with $|F|\le1$ and bounded measurable
even $a,b,w$ with $a,b\ge0$, $a^2+b^2=1$, $w\ge0$, $\mathbb E w^2=1$.
Indeed smooth the angle in $[0,\pi/2]$ giving $a,b$, and smooth $F,w$
by Gaussian convolution with variance tending to zero. Add a positive
constant tending to zero to the smoothed $w$ and renormalize its second
moment. These operations preserve the required parity. Bounded
convergence at Lebesgue points gives convergence of every coefficient.
Take $n\to\infty$ before removing the smoothing. The boundedness of
$\tau$ makes (10) uniform for fixed tests in the asymptotic sense.

One round with $F=\operatorname{sgn}Z_1$, $a=b=1/\sqrt2$, $w=1$
gives $U=V=1/\sqrt\pi$. Averaging the two signs recovers $1/\pi$
as a check on the normalization.

## 3. Reducing the finite rounds to a scalar martingale

Here is a convenient choice of the three weights. Let $F$ be a
bounded odd terminal function as in (10) and suppose
$$
 d_r=\mathbb E[F Z_r\mid Z_{<r}]\ge0 .
$$
For deterministic $c_r\ge0$ choose
$b_r d_r=\min(d_r,c_r)$, $a_r=\sqrt{1-b_r^2}$ and $w_r$ proportional
to $a_r d_r$, with the normalization in (4). Use $b_r=0$ where $d_r=0$,
and $w_r=1$ if $a_r d_r=0$ almost surely. These are bounded even
functions since $d_r\le\mathbb E|Z_r|$. Thus
$$
 U_r=\sqrt{\mathbb E(d_r^2-c_r^2)_+},\qquad
 V_r=\mathbb E\min(d_r,c_r).                                       \tag{11}
$$

On a scalar Brownian motion $B$ solve
$$
 dX_t=(1-|X_t|)_+\,dB_t,\qquad X_0=0,\qquad D_t=1-|X_t|.
$$
The coefficient is globally Lipschitz. Pathwise uniqueness and
absorption at the endpoints keep $X$ in $[-1,1]$. In particular $X$
is a bounded martingale. It is odd under path reversal of sign.

Fix a finite horizon $T_0$ and any nonnegative bounded step function
$c(t)$ with finitely many jumps. Define
$$
 A(t,c)=\mathbb E(D_t^2-c^2)_+,\qquad B(t,c)=\mathbb E\min(D_t,c),
$$
where $B(t,c)$ is a deterministic function, distinguished by its
arguments from the Brownian motion. Set
$$
 g=\int_0^{T_0}\sqrt{A(t,c(t))}\,B(t,c(t))\,dt,\quad
 h=\frac12\int_0^{T_0} B(t,c(t))^2\,dt.
$$
We claim
$$
             P_s(A)/n^{3/2}\ge g+s h\,\tau(A)-o_C(1).             \tag{12}
$$

Take a dyadic partition of $[0,T_0]$ with mesh $\Delta$. The $Z_r$
are its normalized Brownian increments. Use
$F=\mathbb E[X_{T_0}\mid Z_1,\ldots,Z_d]$ in (11).
For $I_r=(t_{r-1},t_r]$, the conditional stochastic integral isometry
and the martingale property give
$$
 d_r=\sqrt\Delta\, D^{(d)}_r,\qquad
 D^{(d)}_r=\mathbb E\left[\Delta^{-1}\int_{I_r}D_t\,dt
                     \,\middle|\,Z_{<r}\right].
$$
This conditions only on the earlier grid increments. These step
processes converge to $D$ in $L^2(dt\,d\mathbb P)$. Indeed they are
orthogonal projections onto nested subspaces of step processes
measurable from the preceding grid. For a coarse dyadic partition,
left-endpoint samples of $D$ approximate it by continuity. Each such
sample can be approximated in $L^2$ by conditioning on finer dyadic
increments up to that endpoint, since those generate the Brownian past.

Take $c_r=\sqrt\Delta\,c(t_{r-1})$. Substitution into (11) and bounded
convergence in the integrals (or $|\sqrt x-\sqrt y|\le\sqrt{|x-y|}$)
give the two coefficients in (12). For each fixed partition take
$n\to\infty$ first. No estimate uniform in the number of rounds is
required. In particular
$$
 \alpha(A)\ge g+h|\tau(A)|-o_C(1),\qquad
 \min_s P_s(A)/n^{3/2}\ge g-h|\tau(A)|-o_C(1).                     \tag{13}
$$

## 4. Scalar law and the explicit threshold

For $t>0$, put $R_t=-\log(1-|X_t|)$. Its law is that of
$\max_{0\le u\le t}(B_u+u/2)$. Here are details. Up to any fixed
level of $R$, Itô--Tanaka gives
$$
 R_t=W_t+t/2+L_t^0(X),\quad W_t=\int_0^t\operatorname{sgn}(X_v)\,dB_v .
$$
Use either unit sign at zero. The time spent at zero is null by
the occupation formula, since the volatility there is one. Thus
$W$ is Brownian by the quadratic variation characterization. The
local time is continuous, nondecreasing and increases only at $R=0$.
It is therefore $-\min_{u\le t}(W_u+u/2)$, by reflection at zero.
This representation is bounded on compact time intervals, so the
stopping levels can tend to infinity. Reversing Brownian increments
at fixed time proves the law. In particular $D_t=e^{-R_t}$ is
stochastically decreasing, which will determine the direction of the
numerical bounds.

Write $\mathcal N,\varphi$ for the standard normal CDF and density.
With $s=\sqrt t$ (only in Sections 4--5), $r>0$, $a=r/s-s/2$,
$b=-r/s-s/2$, the reflection principle gives
$$
 \Pr(R_t\le r)=\mathcal N(a)-e^r\mathcal N(b).
$$
Indeed for drift zero the endpoint density below $r$ on paths that
hit $r$ is the normal density at the reflected endpoint $2r-x$.
Multiply by $\exp(x/2-t/8)$ to add drift $1/2$ and integrate up to $r$.
The multiplier follows by the normal density ratio on finite time
grids and continuity. For background see the
[Brownian reflection notes](https://sites.math.rutgers.edu/~tmp140/courses/Spring2014/622%20-%20Lecture5b.pdf).

Taking $c=e^{-r}$ and integrating the density
$2\varphi(a)/s-e^r\mathcal N(b)$ gives
$$
 \begin{aligned}
 A(t,c)&=3e^t[\mathcal N(-3s/2)-\mathcal N(-3s/2-r/s)]
         -\mathcal N(-s/2)+2c\mathcal N(b)-c^2\mathcal N(a),\\
 B(t,c)&=c\mathcal N(a)+(1+r+t/2)\mathcal N(b)-s\varphi(b).
 \end{aligned}                                                     \tag{14}
$$
For instance, in the first integral the Gaussian term with weight
$e^{-2z}$ completes the square to $e^t\varphi(z/s+3s/2)$.
Integrating the term $e^{-z}\mathcal N(-z/s-s/2)$ by parts gives
the third copy of the same normal difference. For $B$ use
$c\Pr(R_t\le r)+\mathbb E[e^{-R_t}1_{\{R_t>r\}}]$.

Take $T_0=36$, $J=4096$, $s_i=i/J$, $t_i=s_i^2$ for
$0\le i\le6J$. On $[t_{i-1},t_i)$ use
$$
 r_i=\frac{341+1396s_i+847s_i^2}{1000+1403s_i+471s_i^2},\qquad
 c(t)=c_i=e^{-r_i}.
$$
This rational choice of $r_i$ was selected by exploratory numerical
optimization. No optimality property is used. It fixes the constants
$g,h$ of (12) for the rest of the proof. At fixed $c$ both factors in
the integrand for $g$ are nonincreasing in $t$. Consequently
$$
 g\ge\frac1{J^2}\sum_{i=1}^{6J}(2i-1)\sqrt{A(t_i,c_i)}\,B(t_i,c_i).
                                                                    \tag{15}
$$

## 5. Integer certificate

Run `python3 scripts/adaptive_gaussian_floor.py` from the repository root.
The [checker](../scripts/adaptive_gaussian_floor.py) encloses (14) at
the 24,576 right endpoints. It uses exact fractions for the arguments,
and integer intervals in units of $10^{-64}$ with outward rounding.
The normalizing constant is enclosed by Machin's identity using the
64- and 65-term arctangent sums. For $0\le y<12$ use
$$
 \mathcal N(y)-\tfrac12=\varphi(y)y
                  \sum_{k\ge0}\frac{(y^2)^k}{(2k+1)!!}.
$$
This follows by differentiating the right side and checking the value
at zero. Both this positive series and the exponential series have
decreasing term ratios. The checker stops only when the first omitted
term has ratio at most $1/2$ to its predecessor and a small upper
endpoint, and charges twice its upper endpoint. For $y\ge12$ both
the density and upper tail are at most $e^{-72}<10^{-30}$ by the
elementary normal tail bound. All product factors are nonnegative.
For the square root it uses the lower endpoint and integer square root.
The resulting lower bound on (15) has denominator $4096^2\cdot 10^{64}$
and numerator

```text
68310467240301220744569417764719738233173414865509291550180538962094551
```

The ratio is strictly greater than $0.407162113429$.
This establishes (1) using (13). Only the scalar evaluation is computer
assisted. The procedure requires no search over signings.

## 6. A uniform comparison across orders

Write $A$ for an order-$N$ signing with $\alpha(A)\le C$ and $U$
for a uniformly random $t$-set, $t\le N$. We need two sampling facts
even when $t/N\to0$.

**Size of the restriction.** Uniformly in $N,t$,
$$
                   \mathbb E\Phi(A[U])=O_C(t^{3/2}).                \tag{16}
$$
Write $\beta$ for the bilinear sign norm. It dominates $2\Phi$ on
symmetric matrices, is monotone under row and column deletion, and
$\beta(A)\le4\Phi(A)$ by polarization. The last statement follows
by taking $(x\pm y)/2$ in the continuous cube, where independent
rounding preserves the quadratic form in expectation.

For an $a$ by $b$ matrix $K$ of entries in $[-1,1]$, retain each
row independently with probability $p$ to obtain $K'$. Then
$$
 \mathbb E\beta(K')\le p\beta(K)+b\sqrt{2pa}.                       \tag{17}
$$
Indeed write $\beta(K')=\max_y\sum_i \xi_i|(Ky)_i|$ for the row
indicators $\xi_i$. Subtract the mean weights and symmetrize with
an independent copy $\xi'$ by Jensen. Conditional on $|\xi-\xi'|$
the active signs are independent and fair. Contraction removes the
absolute values inside the signed sum. To see this one coordinate
at a time, the two maxima for the two signs sum to
$\max_{y,z}(L_y+L_z+|u_y|-|u_z|)$, where $L$ holds the other
terms fixed. Bound the difference by $|u_y-u_z|$ and exchange
$y,z$ if needed. The result is at most the sum of the maxima with
$u$ in place of $|u|$. With $k$ active rows the resulting expected
column absolute sum is at most $b\sqrt k$ by Cauchy--Schwarz.
Use $\mathbb E k\le2pa$.

Let $V$ be a Bernoulli $p$-subset with $p=\min(1,2t/N)$. Independently
partition the indices into two sides by fair coins. The expected score
from retained rows on the left and retained columns on the right, at
any fixed optimizing pair for $A[V]$, is $\beta(A[V])/4$, conditional
on $V$, since diagonal entries vanish. So the expected rectangular
norm bounds a quarter of the expected square norm. Given the sides,
the row and column restrictions are independent. Apply (17) to rows
first conditional on retained columns, then to columns. This gives
$$
 \mathbb E\beta(A[V])\le4[p^2\beta(A)+2pN\sqrt{2pN}]=O_C(t^{3/2}).
$$
Now $|V|\ge t$ with probability tending to one as $t\to\infty$
by the variance bound, and conditional on its size $V$ is uniform.
Monotonicity proves (16), adjusting the constant for bounded $t$.

**Triangle sampling.** Put $u=t/N$. Then
$$
       \mathbb E|\tau(A[U])-u^{3/2}\tau(A)|=o_C(1)                 \tag{18}
$$
uniformly as $t\to\infty$. Indeed $\operatorname{tr}A^3$ is six times
the signed triangle sum. Each triangle survives with probability
$p_3=(t)_3/(N)_3$ in falling factorial notation, giving the stated
mean up to $O_C(1/t)$ by (3). For the variance, group the ordered pairs
of unordered triangles by their intersection size $j$. The covariance
of their inclusion indicators is $p_{6-j}-p_3^2$, of size $O(u^6/t)$
for $j=0$ and $O(u^{6-j})$ otherwise.

The signed pair sums at $j=3,2$ are bounded in absolute value by
$O(N^3)$ and $O(N^4)$ by counting. For $j=1$, sum the squared signed
triangle totals through each vertex and correct the more highly
overlapping pairs. The total through $i$ is $(A^3)_{ii}/2$, bounded
by $N^2$ in absolute value, and the sum of the absolute totals is
at most $\operatorname{tr}|A|^3/2=O_C(N^{5/2})$ by (3). Thus the
$j=1$ sum is $O_C(N^{9/2})$. Subtracting overlaps from the squared
full sum bounds the $j=0$ sum by $O_C(N^5)$. After dividing by $t^5$,
the variance is $O_C(1/t+1/\sqrt N)$. This gives (18).

**Putting the estimates together.** With $P_s$ as above we have
$$
 \Phi(A)\ge \Phi(A[U^c])+\min_s P_s(A[U]).
$$
This is the [strict restriction argument](NOTE_2026-09-24_STRICT_PRINCIPAL_RESTRICTION.md).
Take the sign maximizing on the complement and flip the entire
$t$-block if its cross term is unfavorable.

Fix a cutoff $D$. By (16), the probability that $\alpha(A[U])>D$ is $O_C(1/D)$.
On the other sets apply the second part of (13) at cap $D$. Use
nonnegativity on the exceptional sets and (18) to conclude
$$
 \frac{\mathbb E\min_s P_s(A[U])}{t^{3/2}}
 \ge g-hu^{3/2}|\tau(A)|-O_C(1/D)-o_{C,D}(1).
$$
Take $t\to\infty$ before $D\to\infty$. By the first part of (13)
on the host this gives the stronger averaged comparison
$$
 \Phi(A)-\mathbb E\Phi(A[U^c])
 \ge t^{3/2}\left[g-u^{3/2}(\alpha(A)-g)-o_C(1)\right].
$$
Taking a minimizing host proves (2). $\square$

## 7. A product bound for both signs

Write $p_s=P_s(A)/n^{3/2}$. We prove uniformly over all signings that
$$
 p_+p_-\ \ge\ K^2-o(1),\qquad
 K=\frac1\pi\int_0^1(1-t^2)^{-1/4}\,dt
   =\frac{\mathrm B(1/2,3/4)}{2\pi}.                               \tag{19}
$$
Here $\mathrm B$ denotes the beta function. It suffices to consider
sequences with bounded $\alpha(A)$ and sequences with $\alpha(A)\to\infty$,
by taking subsequences.

### 7.1. Bounded normalized maximum

Use a different terminal function. On a uniform partition of $[0,1]$
of mesh $\Delta=1/d$ put $F=\operatorname{sgn} B_1$ and again let $Z_r$
be normalized Brownian increments. At $t=(r-1)\Delta$, conditioning
on $B_1-B_t$ given the past and integrating the normal density gives
$$
 d_r=\mathbb E[F Z_r\mid Z_{<r}]
     =\frac{2\sqrt\Delta}{\sqrt{1-t}}\,
            \varphi\left(\frac{B_t}{\sqrt{1-t}}\right).
$$
Indeed the regression coefficient of $Z_r$ on the remaining increment
is $\sqrt\Delta/(1-t)$. Write $v_r=\mathbb E d_r$ and
$u_r=(\mathbb E d_r^2)^{1/2}$. Since $B_t$ has variance $t$,
$$
 v_r=\sqrt{2\Delta/\pi},\qquad
 u_r=v_r(1-t^2)^{-1/4}.                                           \tag{20}
$$
In particular $\sum v_r^2=2/\pi$, $\sum u_rv_r\to2K$ and
$\sum u_r^2\to1$. The two limits are left sums of increasing integrable
functions, as is seen by first truncating away from one.

Set $w_r=d_r/u_r$. Use constant $a,b\ge0$ with $a^2+b^2=1$.
Now $U_r=a u_r$ and $V_r=b v_r$. By (10), taking the large-order
limit before sending the mesh to zero, the lower bound for $p_s$ is
$$
 2Kab+s(\tau/\pi)b^2-o_C(1).
$$
Optimize separately for each sign. This is the largest eigenvalue
of the symmetric two by two matrix with diagonal $0,s\tau/\pi$
and off-diagonal $K$, since its leading eigenvector can be chosen
nonnegative. Optimization is justified by a finite net on the arc
and bounded $\tau$, or by taking a subsequence where $\tau$ converges.
Thus
$$
 p_s\ge\frac{\sqrt{(\tau/\pi)^2+4K^2}+s\tau/\pi}{2}-o_C(1).
$$
The product of the two main terms is exactly $K^2$.

### 7.2. Diverging normalized maximum

Negate $A$ if necessary and write $L=p_+=\alpha(A)\to\infty$.
It suffices to treat $Lp_-$ bounded. In this regime we first show
$$
                         \tau/L\le\pi+o(1).                       \tag{21}
$$
For any matrix $H$ set $\ell(H)=\operatorname{tr}(MH)/(2nL)$.
The vector inequality of Section 1 gives $|\ell(H)|=O(1)$ uniformly on correlation matrices. Take such an $H$.
For $0<\theta\le1$, taking signs of a centered Gaussian with covariance
$(1-\theta)I+\theta H$ gives
$$
 -p_-/L\le (2/\pi)\ell(\arcsin[\theta H])\le1
$$
by the [Gaussian sign identity](../CORE.md#4-a-uniform-gaussian-lower-bound).
The arcsine acts entrywise and the diagonal does not contribute.
All positive integer entrywise powers of $H$ are correlation matrices
by tensor products. Therefore the terms after the linear one contribute
$O(\theta^3)$ for $\theta\le1/2$. Dividing by $\theta$ and taking
$n\to\infty$ before $\theta\downarrow0$ gives $\ell(H)\ge-o(1)$
uniformly. Now take $\theta=1$. Since the positive coefficients of the
arcsine series sum to $\pi/2$, all higher terms together contribute
at least $-o(1)$. Hence $\ell(H)\le\pi/2+o(1)$. Use $H=M^2+I/n$
to get (21).

We need (10) on the smaller scale $1/L$. For fixed nonnegative
constants $b_r$ per round, use $b_r/L$ in (4) and
$a_r=\sqrt{1-b_r^2/L^2}$. Keep $\lambda_i$ unchanged. With
$V_r$ defined using the **unscaled** $b_r$ we have
$$
 Lp_s\ge\sum_r U_rV_r+\frac{s\tau}{2L}\sum_r V_r^2-o(1).          \tag{22}
$$
Here is the error check. The correlations in (5) now use $J=M/L$
in place of $M$, with the original denominators and unscaled $b_r$.
Set $\eta=1/(L\sqrt n)$. The vector estimate in Section 1 gives
$\operatorname{tr}|M|^3=O(nL)$, whence
$$
 |J_{ij}|\le\eta,\qquad
 n^{-2}\operatorname{tr}J^4=O(n^{-2/3}L^{-8/3})=O(\eta^{4/3}).
$$
Run the induction of (6) with $J,J^2$ as its two matrices and
$O(e_n)$ as its mean absolute error, where
$e_n=\eta^{4/3}+n^{-1/2}\eta^{2/3}$. In the denominator estimate the
diagonal terms of the empirical variance still cost $O(1/n)$. Thus
the common inverse denominator error in $L^2$ is
$O(\sqrt{e_n+1/n})=O(\eta^{2/3}+n^{-1/2})$. Multiplying by the
mean absolute correlation size $O(\eta^{2/3})$ costs $O(e_n)$.
The Taylor and old-pair product errors are $O(\eta^{4/3})$.
In (9) collisions cost $O(\eta^2)$ and the total absolute weight
is at most $n\eta^2=1/L^2\le1$. All smooth test constants stay
bounded since $a_r$ are scalars. After summation against $sLM_{ij}/(2n)$
the total error is $O(\eta^{1/3}+n^{-1/2}\eta^{-1/3})=o(1)$,
since $L\le\sqrt n/2$ by counting edges. The factor $1-1/n$ on
the direct term costs $O(1/n)$. This proves (22) for smooth tests.
Smoothing as after (10) works at this scale since $|\tau|/L=O(1)$
and the unscaled $b_r$ are fixed for each partition.

Use (20) again with $w_r=d_r/u_r$ and $b_r=u_r/(\pi v_r)$.
For fixed $d$, $a_r\to1$. Equations (21) and (22) give
$$
 Lp_-\ge \sum_r\left(\frac{u_r^2}{\pi}
                -\frac{\pi}{2}\frac{u_r^2}{\pi^2}\right)-o(1).
$$
Letting $d\to\infty$ gives $\liminf Lp_-\ge1/(2\pi)>K^2$,
the last inequality by strict Cauchy--Schwarz in (19).
This proves (19) in both regimes. $\square$

**Consequence for arbitrary deletions.** For any host $A$ and every
$t$-set $U$ with $t\to\infty$, the same disjoint-block argument gives
$$
 \Phi(A)-\Phi(A[U^c])\ge\min_s P_s(A[U])
 \ge \frac{(K^2-o(1))t^3}{\min(\Phi(A),\binom t2)} .
$$
This version has no sampling or host norm hypothesis. The error
depends only on $t$. Equation (2) gives a larger guarantee for the
difference of minima when $t=o(N)$.

**What is still missing.** For $t=o(N)$, a constant normalized value
$\alpha$ would give a change of order $t\sqrt N$. The term proved here
has order $t^{3/2}$, smaller by a factor of order $\sqrt{t/N}$. Moreover
(2) is a lower bound on growth. It does not give the uniform upper
comparison of actual minima required by the November 4 criterion.
