# A single Gaussian path for all centered field tests

29 December 2026. Analytic draft for independent review.

This gives an optimization **without a round count or a prescribed
direction**, including the Boolean problem. It determines the
best triangle-independent coefficient of the
[centered field expansion](NOTE_2026-12-14_CENTERED_FIELDS.md).
At the quadratic end of the moment game it gives a variational
formula for the first-order loss of this entire method.

## 1. Which value is being computed?

Take a uniform seed $U$ on $[-1,1]$ and independent standard normals
$Z_1,\ldots,Z_l$. Allow a list of orthonormal predictors
$e_j=e_j(U,Z_{<j})$ with mean zero over $U$ at each history.
A real terminal variable $R=R(U,Z)$ has $\|R\|_p\le1$,
$2\le p\le\infty$. The predictors and $R$ must be odd under joint
sign reversal, up to null sets. Use
$$
 a_j=\mathbb E[R e_j],\quad b_j=\mathbb E[R Z_j],\qquad
 G_p=\sup_{l,R,e} a\cdot b .                                      \tag{1}
$$
Each such list of predictors together with the normals is orthonormal,
so $2a\cdot b\le\|a\|^2+\|b\|^2\le1$.

Set $t=1-2/p$ with $t=1$ at infinity. In the notation of
[contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md),
$$
 \liminf_{n\to\infty} n^{-3/2}\min_A F_t(A)\ge G_p .                \tag{2}
$$
In particular $L\ge G_\infty$. Indeed one can replace $R$ by bounded
odd truncations converging in $L^2$ without increasing its $p$-norm.
For a bounded rule use the [polynomial expansion and clipping,
§§1–2](NOTE_2026-12-14_CENTERED_FIELDS.md), scaling the clipping
interval with the bound. At each vertex its clipped output converges
in law, up to the arbitrarily small polynomial approximation error,
to the bounded rule. This follows from moment convergence at one
vertex uniformly over the vertex, as in the
[activation proof](NOTE_2026-12-29_TERNARY_ACTIVATION.md#1-pay-per-active-vertex).
For finite $p$, the $p$th absolute moment on this bounded interval
is Lipschitz in the value. Dividing all outputs by the maximum of
one and their largest $L^p$ norm thus costs arbitrarily little. At
infinity clipping already suffices. For either orientation $s$ the
limiting coefficient is $a\cdot b+s\|b\|^2\tau(A)/2$ with
$\tau(A)=\operatorname{tr}(A^3)/n^{5/2}$. Choose the better sign.
The expansion applies under $\Phi(A)=O(n^{3/2})$, automatic for
minimizers of $F_t$ by $\Phi\le F_t\le F_0$ and the conference upper
bound on the minimum of $F_0$. Each test and bound on $R$ is fixed
before taking the order limit. Nothing here interchanges the two.

## 2. The path problem

Let $B_r$, $0\le r\le1$, be a standard Brownian motion independent of
$U$. Allow any odd $R(U,B)$ in the same unit $L^p$ ball. Put
$$
 m(B)=\mathbb E_U R,\quad f=R-m,\quad q=\mathbb E[R B_1],\qquad
 T_r=\|\mathbb E[f\mid U,B_{[0,r]}]\|_2^2 .
$$
The predictor projections $T_r$ increase weakly and $T_1=\|f\|_2^2$.
For $k\ge1$ define $G_{p,k}^{\rm eq}$ by (1) with exactly $k$
predictors and $a_j$ all equal to the same nonnegative constant.

**Theorem 1.** For every $2\le p\le\infty$,
$$
 \begin{aligned}
 G_p&=\sup\{c q:\ c,q\ge0,\ R\text{ as above},\
                   T_r\ge r c^2\ (0\le r\le1)\},                   \tag{3}\\
 (1+1/k)^{-3/2}G_p&\le G_{p,k}^{\rm eq}\le G_p .                   \tag{4}
 \end{aligned}
$$
At $p=\infty$ either optimization can require $R\in\{-1,1\}$.

**Finite prefix fact.** For a given finite terminal $R$, with
$f=R-\mathbb E_U R$, a real list $a$ can be realized exactly if and only if
$$
 \sum_{i\le j} a_i^2\le
 \|\mathbb E[f\mid U,Z_{<j}]\|_2^2 \qquad(1\le j\le l).             \tag{5}
$$
Indeed the odd functions centered in the seed in these successive
sigma fields form nested infinite-dimensional subspaces. The displayed
conditional expectations are the orthogonal projections. Apply Bessel,
then construct each new unit vector orthogonal to the preceding ones
with the required inner product, using a perpendicular vector for the
unused norm. This is the [nested construction](NOTE_2026-12-14_CENTERED_FIELDS.md#3-optimizing-the-tests-exactly-at-fixed-mean)
with $R$ held fixed.

**From finite tests to (3).** It suffices to consider positive
objectives. Reflect $Z_j$ and the sign of its predictor together
where needed to make $a_j\ge0$. Predictors with $a_j=0$ can be
dropped. Their normals can be supplied as extra independent seed
variables, retaining the other predictors and their inner products.
Centering over the old seed given the full normal history implies
centering over the enlarged seed given just the remaining history.

In these changes and below, a uniform seed may encode independent
uniforms, fair signs and Gaussian paths with sign reversal acting on
every component. For a symmetric law on the desired product, sample
from $|U|$ and multiply the result by $\operatorname{sgn} U$. The
law is unchanged. Independent uniforms can be read from disjoint
subsequences of binary digits and the path is determined by countably
many increments at dyadic times. A symmetric discrete choice left
unchanged under reversal can be encoded separately from the same
absolute seed.

Set $c=\|a\|$ and put normal $Z_j$ on the standardized Brownian
increment of length $a_j^2/c^2$, in the original order. Then
$cB_1=\sum a_j Z_j$ and the reward is $cq$. At the left end of this
interval $T_r$ already covers the prefix through $j$ by (5), so the
whole interval satisfies (3). This proves one inequality.

**From (3) to equally weighted predictors.** Reveal just the $k$
standardized increments over intervals of length $1/k$. Put all
independent Brownian bridges inside these intervals into the seed.
Indeed subtracting linear interpolation gives centered Gaussian
bridges independent of the increments by zero covariance. Call the
new projection on the right of (5) at $j$ the squared norm $T'_j$.
Then $T'_j\ge T_{(j-1)/k}$. The old conditioning variables up to
$(j-1)/k$ are present, while centering $R$ over the enlarged seed
adds to $f$ only a function independent of the original seed.
The latter is orthogonal to every test centered over that seed,
including the old projection.

To cover the delay of one step, with probability $\nu=1/(k+1)$
chosen in the seed replace the terminal by an independent fair sign,
and otherwise keep it. This preserves the $p$-moment bound and
oddness. Its new squared prefix norm is at least
$(1-\nu)T'_j+\nu$, by projecting separately on the branch indicators
times the centered old tests and the fresh sign. This is at least
$(1-\nu)c^2 j/k$ since $c^2\le1$. Thus (5) realizes every
$a_j=\sqrt{1-\nu}\,c/\sqrt k$. The new correlation with $B_1$ is
$(1-\nu)q$, so the value is $(1-\nu)^{3/2}cq$. This proves
(3)–(4). The Boolean assertion follows below. $\square$

## 3. Convex optimization and a finite Boolean error bound

We may optimize over the conditional law $\mu_B$ of $R$ given the
whole path. Require reflection of the law under $B\mapsto -B$,
and use $U$ as a common quantile variable, evaluating at $(1+U)/2$.
This construction is odd almost surely since reflection reverses
the quantile order. For two paths $B,B'$ identical through $r$ and
with independent continuations, it gives
$$
 T_r=\mathbb E\!\int_0^1 Q_{\mu_B}(v)Q_{\mu_{B'}}(v)\,dv
       -\|\mathbb E[m\mid B_{[0,r]}]\|_2^2                         \tag{6}
$$
where $Q_\mu$ denotes the quantile of $\mu$. It simultaneously
maximizes all $T_r$ given the laws. Indeed the largest product
expectation between two real laws is obtained at common quantiles.
For bounded variables this follows by shifting to nonnegative values
and integrating the bound on the joint upper tail by the smaller
of the two individual tails. Truncation and Cauchy–Schwarz extend
it to finite second moments. This maximum is jointly concave in
the two laws since mixing two couplings is a coupling of the mixtures.
Consequently (6) is concave in the kernel $B\mapsto\mu_B$.
The same holds on any finite grid for the right sides of (5).

At infinity we can replace the terminal law at each path by a sign
of mean $m(B)$. This attains the largest possible first term in
(6), namely $1-\mathbb E|m(B)-m(B')|$, since for
$|x|,|y|\le1$ we have $xy\le1-|x-y|$. It leaves $q$ fixed.
This proves the last assertion of Theorem 1. At all exponents
the objective can equivalently maximize the geometric mean
$\sqrt{cq}$, a concave function on the nonnegative quadrant,
subject to convex constraints.

Here is a quantitative discretization at the Boolean end. Partition
each of the $k$ normals into finitely many intervals symmetrically,
let $Z_j^\circ$ be its bin mean and set
$\epsilon=\|Z_j-Z_j^\circ\|_2$ for the same partition at each step.
Put $G^\circ=k^{-1/2}\sum_j Z_j^\circ$. Optimize over nonnegative
$c,q$ and an odd function $m$ of the $k$ bin labels valued in
$[-1,1]$, using
$$
 \begin{split}
 q&=\mathbb E[m G^\circ],\\
 (j/k)c^2+\mathbb E|m-m'|
             +\|\mathbb E[m\mid\text{first }j-1\text{ labels}]\|_2^2
 &\le1\qquad (j=1,\ldots,k),                                      \tag{7}
 \end{split}
$$
where $m'$ uses new independent labels from $j$ on. For $P_{k,\epsilon}$
the maximum of $cq$, this gives
$$
 P_{k,\epsilon}\le G_\infty
 \le(1+1/k)^{3/2}(P_{k,\epsilon}+\epsilon).                        \tag{8}
$$
The constraints in (7) can be written with absolute value inequalities
and second-order cones. No asymptotic assumption about the optimizer
of the Boolean game is used.

**Proof.** For the lower bound use the bin function directly in (5)
with the sign quantile, setting $a_j=c/\sqrt k$. For the upper
bound start with any test for $G_{\infty,k}^{\rm eq}$. Inside each
bin sample the actual normal by its conditional quantile using new
independent uniforms encoded in the seed. These uniforms are shared
by the two suffixes, with independent **bin labels** in the suffix.
This preserves all prefix budget inequalities. As in the bridge step,
the previous full prefix and the old seed are available, so the old
projection is a permissible centered test against the new terminal.
The seed mean conditional on the bin sequence is the binned function
$m$. Replacing the terminal by its common sign quantile only increases
the available budgets. The new field of interest is $G^\circ$.
The original total normal $k^{-1/2}\sum Z_j$ differs from it by
$\epsilon$ in $L^2$ by independence and centering. Thus the change
in $q$ is at most $\epsilon$, and $c\le1$. A negative new correlation
can be reflected or the zero value used. Now apply (4).

For an explicit mesh take bins of length at most $\Delta$ on
$[-H,H]$, and one bin on each outer tail. Comparing the conditional
mean to clipping and rounding gives
$\epsilon^2\le\Delta^2+2\int_H^\infty(z-H)^2\phi(z)\,dz$
for standard normal density $\phi$. Both errors in (8) can therefore
be made arbitrarily small. The number of paths can grow exponentially
with $k$. This is a uniform approximation result and does not promise
a practical high-accuracy enumeration. $\square$

## 4. First-order behavior at the quadratic end

Let $\varphi(x)=x^2\log x^2$ with $\varphi(0)=0$. On the Brownian
space of §2 take conditional laws with the common quantile convention
of §3. Define the following single constant:
$$
 \begin{split}
 \mathcal K=\min\ &\mathbb E\varphi(R)\\
 \text{subject to }\quad &m(B)=B_1/\sqrt2,\qquad
          \mathbb E R^2=1,\qquad T_r\ge r/2\quad(0\le r\le1).
 \end{split}                                                       \tag{9}
$$
Use the same odd symmetry as before. This is a convex problem in the
conditional laws. Feasibility follows by taking
$R=(B_1+D)/\sqrt2$ with $D$ a fair sign independent of $B$.
Equality at $G_2=1/2$ in (3) is equivalent to the constraints in (9)
with $c=q=1/\sqrt2$. Indeed
$$
 2cq\le c^2+q^2\le T_1+\|m\|_2^2=\mathbb E R^2\le1 .
$$
The equality $q^2=\|m\|_2^2$ identifies $m$.

**Theorem 2.** With $p=2/(1-t)$, as $t\downarrow0$,
$$
 \log(2G_p)=-\mathcal K t+o(t),\qquad
 0<\mathcal K<
      \mathbb E\varphi((B_1+D)/\sqrt2).                            \tag{10}
$$
In particular, for either order envelope
$\mathcal L=\limsup$ or $\liminf$, also along arbitrary subsequences,
$$
 \limsup_{t\downarrow0}
 \frac{\log(1/2)-\mathcal L_{n\to\infty} f_n(t)}{t}\le\mathcal K,
 \qquad f_n(t)=\log(\min_A F_t(A)/n^{3/2}).                         \tag{11}
$$
There is no claimed reverse inequality in (11).

**Compactness detail.** Consider any sequence of kernels on the fixed
Brownian space with $\sup\mathbb E\varphi(R)<\infty$. The squared
variables are uniformly integrable since the integrand is bounded
below and grows faster than $x^2$. The laws of $(B,R)$ are tight on
the product of continuous path space and the real line, so pass to
a weak limit. It has the required Brownian marginal, reflection
symmetry and limiting second moment. Disintegrate to get the limiting
kernel. The entropy is lower semicontinuous by truncation from above.
Expectations of $RB_1$ pass to the limit by Cauchy–Schwarz and tail
bounds, as do integrals of $R$ against bounded continuous functions of
the path. The latter suffice to pass fixed conditional means to the
limit.

The inequalities on $T_r$ pass to this limit in the needed direction.
Here are details to address the shared prefix. For each bounded
continuous scalar test function $\psi$, the functions
$B\mapsto\int\psi\,d\mu_B$ along the sequence converge weakly in
$L^2$ of Wiener measure, by testing continuous bounded functions of
the path and density. Take a countable determining list of bounded
tests of norm at most one. For each $j$ choose a finite convex
combination of kernels from index $j$ onwards with the first $j$
integrals within $2^{-j}$ in $L^2$ of their limits. This follows
by separating the closed convex hull in the product Hilbert space
if it misses the limit. These mixtures converge weakly as laws at
almost every path, by summability for each test. Their common quantile
realizations converge in probability on the product with the seed:
for almost every path, weak convergence implies quantile convergence
at every continuity point of the limiting quantile, except possibly
the two endpoints. The latter fact follows by bracketing the
quantile between continuity points of the distribution function.
Uniform integrability gives convergence in $L^2$. Therefore every
$T_r$ of the mixtures converges by continuity of projections, and
by concavity is at least the corresponding average of the original
values. In particular all bounds $T_r\ge r c_j^2$ with $c_j\to c$
pass to the limit. There is no need to approximate the shared
prefix by independent paths.

This proves attainment in (9). Jensen gives nonnegative cost.
Zero would force $R^2=1$ almost surely, impossible with the
unbounded prescribed conditional mean.

**Upper bound on $G_p$.** For a candidate in (3), let $v=\mathbb E R^2$.
For $t>0$ we have
$$
 1\ge\mathbb E|R|^p\ge v+\frac{t}{1-t}\mathbb E\varphi(R),\qquad
 2cq\le v\le1.                                                    \tag{12}
$$
The example with $D$ normalized in $L^p$ has $2cq=1-O(t)$ by
differentiation under its Gaussian tails. Choose candidates within
$t^2$ of the supremum as $t\downarrow0$. Their entropies are
bounded by (12), $v\to1$, and $c,q\to1/\sqrt2$. Any subsequential
limit as above meets (9) by equality in the chain for $G_2$.
Lower semicontinuity and (12) give
$\liminf_{t\downarrow0}(1-2G_p)/t\ge\mathcal K$.

**Lower bound on $G_p$.** Start with a minimizer in (9).
Let $M=\exp(1/t)$, truncate $R$ by clipping to $[-M,M]$, and call
the result $Y$. Then
$$
 \delta_t=\mathbb E[R^2\mathbf1_{\{|R|>M\}}]=o(t),\qquad
 \mathbb E|Y|^p=1+t\mathcal K+o(t).                               \tag{13}
$$
Indeed the first assertion follows from the tail of the integrable
entropy. In the second, $(|Y|^p-Y^2)/t$ converges to $\varphi(R)$.
For $|R|\ge1$ and $t\le1/2$ the exponential
$|Y|^{2t/(1-t)}$ is at most $e^4$, so the quotient is dominated by
a constant times the positive entropy. On $|R|<1$ use
$1-e^{-u}\le u$.

Clipping changes $T_r$ by at most $4\delta_t$ uniformly. Both
terms in (6) are product expectations of two variables with the
same law, with shared or independent seeds respectively. Truncation
changes a product only if the larger absolute value exceeds $M$,
and the absolute change is at most the square of that larger value.
For the correlation with $B_1$, use $B_1=\sqrt2\,\mathbb E_U R$ and
the same argument with a second independent seed to bound its change
by $2\sqrt2\,\delta_t$. These linear tail estimates avoid requiring
higher moments of an optimizer of (9).

As in §2 mix in an independent fair sign at probability
$\nu=4\delta_t/(1+4\delta_t)$. The mixed squared prefix norms are
at least $(1-\nu)r/2$. Its correlation is $1/\sqrt2+o(t)$.
The squared $L^p$ norm is $1+t\mathcal K+o(t)$ by (13).
Normalizing the terminal by that norm in $L^p$ scales $c$ and $q$
by the same factor. Thus $2G_p\ge1-t\mathcal K+o(t)$. This proves
the expansion. Equation (2) proves (11) with the order limit first.

## 5. A strict advantage from observing part of the path

First the fair sign in (10) is optimal among single-round tests
attaining the full quadratic score. By equality in Bessel such a
test has $R=(Z+D)/\sqrt2$ with $D$ a seed variable independent of
the standard normal $Z$ and $\mathbb E D^2=1$. The function
$$
 u\longmapsto\mathbb E\varphi((Z+\sqrt u)/\sqrt2),\quad u\ge0,
$$
is strictly convex. To see this, $(Z+\sqrt u)^2/2$ is a mixture of
gamma variables of shape $1/2+j$ and rate one with weights
$e^{-u/2}(u/2)^j/j!$. This follows by adding the two Gaussian
densities at opposite square roots and expanding the hyperbolic
cosine. The expectations of $y\log y$ at these gamma laws have
strictly positive second differences in $j$. Indeed generate the
successive gamma variables by adding independent mean-one exponential
increments. For any positive increments $a,b$ the mixed forward
difference of $y\log y$ is positive by strict convexity. Averaging
proves the assertion. Twice differentiating the Poisson mixture
gives one fourth the same mixture of second differences, with
termwise differentiation justified by the quadratic moment bound
on each gamma law. Jensen proves the single-round minimum.

Now choose $r_0=1/2$ and an even bounded function $h$ with
$\mathbb E h(B_{r_0})=0$. For small real $\epsilon$ use
$$
 R_\epsilon=\frac{B_1+D\sqrt{1+\epsilon h(B_{r_0})}}{\sqrt2}.
$$
Here $D$ is the sign of the seed. The mean and second-moment
constraints of (9) are unchanged. At $r\ge r_0$, $T_r=1/2$.
At $r<r_0$, $T_r\ge(\mathbb E\sqrt{1+\epsilon h(B_{r_0})})^2/2$
by projecting on $D$ alone. This exceeds $r_0/2$ for sufficiently
small $\epsilon$.

The derivative of the cost at zero is
$\mathbb E[h(B_{r_0})\,w(B_{r_0})]$, where
$$
 w(x)=\frac1{4\sqrt2}\mathbb E\left[
 \varphi'((x+Z/\sqrt2+1)/\sqrt2)
 -\varphi'((x+Z/\sqrt2-1)/\sqrt2)\right].
$$
Differentiation is justified by continuity of $\varphi'$ including
at zero and its at most quadratic growth. The function $w$ is even,
continuous and unbounded above. Indeed the difference inside the
expectation tends to infinity as $|x+Z/\sqrt2|\to\infty$, since
$\varphi''(y)=2\log(y^2)+6$ away from zero. It is bounded below
by continuity and this growth. Take
$h(x)=\mathbb E\arctan w(B_{r_0})-\arctan w(x)$. The derivative
is strictly negative by strict increase of the arctangent and
nonconstancy of $w(B_{r_0})$. This proves the strict upper inequality
in (10). $\square$

**Endpoint convention.** The right derivative at zero of a fixed
finite minimum of functions tied there is the minimum of the active
right derivatives. In particular for expansions $b-tK_A+o(t)$
the coefficient of the **loss** is the maximum of the $K_A$ over
the ties. This reverses the corresponding minimum stated in
Theorem 2(3) of the separate fixed-order endpoint capacities draft.
Equality of all active slopes would of course remove the distinction.
No fixed-order derivative formula is used in (9)–(11).

**What remains.** The test value in (1) is a lower bound on the
optimized signing game. At infinity the [prefix ceiling](NOTE_2026-12-29_TERNARY_ACTIVATION.md#4-a-strict-separation-from-centered-boolean-plays)
limits this method. Even determining $G_p$ exactly for each $p$
would leave a comparison with the actual optimum. In particular the
expansion at zero is not an order-interchange theorem for minimizing
signings.
