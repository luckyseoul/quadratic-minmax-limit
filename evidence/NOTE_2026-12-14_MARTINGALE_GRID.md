# A martingale lower bound from a table of probabilities

14 December 2026. Draft for independent review. Convergence remains open.

Use the notation of the [adaptive Gaussian proof](NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md).
We improve its (1) to
$$
             \liminf_n m_n/n^{3/2}\ \ge G>0.4153 .
$$
Its comparison (2) also holds with $G$ in place of $g$. We reuse
only the finite-round expansion through (10) and the sampling proof
in §6. No optimality of the table is needed.

## 1. From densities to finite rounds

Let $\mu_t$ be even probability measures on $[-1,1]$, continuous and
piecewise affine in time on a finite interval, consisting of continuous
densities $p_t$ and possible atoms at the two endpoints. On each time
piece suppose the nonnegative continuous even function $a(x)$ supported
in $[-1,1]$ satisfies $\partial_t\mu_t=a''/2$ in distributions on the
whole line. It may change between pieces. Choose continuous even
$0\le e_t\le a$, piecewise affine in time within each piece. Set
$$
 U_t=\sqrt{\int (a-e_t)\,dx},\quad V_t=\int\sqrt{p_t e_t}\,dx,
 \quad G=\int U_tV_t\,dt,\qquad H=\tfrac12\int V_t^2\,dt.
$$
Then for signings of bounded normalized score, with
$\tau=\operatorname{tr}((A/\sqrt n)^3)/n$,
$$
                 P_s(A)/n^{3/2}\ge G+sH\tau-o(1).                  \tag{1}
$$

Here are realization details to avoid presuming existence of a diffusion
with specified marginals. First work with smooth spatial data in
$[-R,R]$, $R>1$, without atoms and with $\sigma_t=\sqrt{a/p_t}$
smooth and uniformly bounded with bounded derivatives, zero near the
boundary. Use a fine uniform subdivision of each time piece, splitting
also at knots of $e$. On a single independent normal history use a
preliminary normal to sample the initial density by its quantile,
odd under reversal, with Gaussian expansion coefficient $b=0$ in
this round. For a step of length $d$ use a fresh normal $Z$ and put
$$
             X_{t+d}=X_t+\sqrt d\,\sigma_t(X_t)\psi(Z).
$$
Here $\psi$ is an odd bounded truncation of the identity normalized
to second moment one. Take $d$ small so the update stays inside
$[-R,R]$. This is a martingale.

The law at every knot differs from the prescribed density in $L^1$
by $O(\sqrt{\max d})$. Indeed pushing density $p$ by $x+u\sigma(x)$
gives $p-u(p\sigma)'+u^2(p\sigma^2)''/2+O(|u|^3)$ in $L^1$.
For small $u$ the derivative of this map is at least $1/2$.
The inverse density formula has three uniformly bounded $u$ derivatives
on one compact set by implicit differentiation. Its first two Taylor
coefficients follow by testing against smooth functions and integrating
by parts. Average at $u=\sqrt d\,\psi(Z)$. The first two surviving
terms give exactly $p_t+d a''/2=p_{t+d}$. Markov transitions contract
total variation, so the local errors sum.

Use terminal test $X_{\rm end}/R$. Its conditional coefficient against
$Z$ given the preceding normals is
$\sqrt d\,\rho\,\sigma_t(X_t)/R$, $\rho=\mathbb E[Z\psi(Z)]$,
by the martingale property. In (10) of the linked proof take
$b=\sqrt{e_t/a}$ (zero when $a=0$), the complementary coefficient
$\sqrt{1-b^2}$ and weight proportional to $\sigma_t\sqrt{1-b^2}$
normalized in $L^2$ under the actual one-history law. Use weight one
if its norm vanishes. The rules are bounded and even at each fixed
mesh and the terminal test is odd. Thus the two coefficients of that
step are $\sqrt d\,\rho/R$ times
$$
 \sqrt{\mathbb E[\sigma_t^2(1-b^2)]},\qquad \mathbb E[\sigma_t b].
$$
Under the prescribed density these factors are $U_t,V_t$. The uniform
law error and boundedness suffice to replace the actual expectations
in the sums, including at a vanishing square root. Take the order
large first, refine the mesh, then let $\rho\to1$ by removing the
truncation. This yields (1) with both main terms divided by $R^2$.

For the promised smooth approximation convolve the original measure,
$a,e$ in space with the same smooth even compactly supported probability
kernel of sufficiently small radius, keeping all supports strictly
inside $(-R,R)$. Mix these data in proportion $1-\epsilon$ with
background data of weight $\epsilon$. Choose an even smooth compactly
supported bump $v$ positive on a neighborhood of the convolved supports,
and a smooth even probability density $q$ strictly positive on a
neighborhood of $\operatorname{supp}v$, all inside $(-R,R)$. Use
background variance $\lambda v^2$, density $q+t\lambda(v^2)''/2$
and control zero. For small fixed $\lambda>0$ the density stays
positive on that neighborhood after shrinking it slightly. The
mixed variance is positive on the convolved supports and outside
them its square root is a constant times $v$. Thus $\sigma$ extends
smoothly by zero with uniform spatial bounds at fixed regularization.
The differential identity is preserved. Send $\epsilon$ and then the
kernel radius to zero. The integrals converge by $L^1$ convergence
and $|\sqrt u-\sqrt v|^2\le|u-v|$ for densities and controls.
The extra contribution of smoothed endpoint atoms to $V$ tends to
zero by Cauchy–Schwarz on their shrinking neighborhoods since $e$
is uniformly bounded. Finally let $R\downarrow1$. Bounded $\tau$
justifies all coefficient limits. This proves (1).

Take the larger of the two bounds in (1) to obtain $G+H|\tau|-o(1)$
and bound the smaller oriented score below by $G-H|\tau|-o(1)$.
These are exactly the two inputs to §6 of the linked proof. Therefore
for $N\ge t\to\infty$,
$$
 m_N-m_{N-t}\ge t^{3/2}[G-(t/N)^{3/2}(\alpha_N-G)-o(1)].
$$

## 2. An integer certificate

The [table](martingale_grid_20261214/tails.txt) has 481 rows at unit
time steps and $N=384$ columns. Divide entries by $M=10^{10}$ to
obtain $T_i=\Pr(|X|>i/N)$ for $0\le i<N$ on the symmetric grid
$j/N$, $|j|\le N$. These are nonincreasing in space and nondecreasing
in time. Write $h=1/N$, $m_0=1-T_0$, $m_i=(T_{i-1}-T_i)/2$ for
$0<i<N$, $m_N=T_{N-1}/2$, and $m_{-i}=m_i$ for the masses of this
auxiliary law. Replace every interior atom by the density
$m_i L_i/h$, $L_i(x)=(1-|x-ih|/h)_+$. Keep the two endpoint
atoms. Interpolate the resulting measures linearly in time.

On each unit time interval write $\Delta$ for right minus left.
Let $a(x)=2\Delta\int(y-x)_+\,d\mu(y)$. It is even, supported
on the interval in space, and satisfies the required distributional
identity. For the auxiliary atomic laws the corresponding $a_0$
is linear between knots and $a_0(ih)=h B_i$ for $0\le i\le N$,
$B_i=\sum_{j=i}^{N-1}\Delta T_j$. This follows by summing tails.
Direct integration of a triangular density gives
$$
 a=a_0+\tfrac h3\sum_{|i|<N}\Delta m_i\,L_i^3
 \ge \sum_{|i|<N}h(B_{|i|}+\min(0,\Delta m_i)/3)L_i .
$$
The checker verifies that all lower coefficients are nonnegative.
The total variance $D=\int a$ equals the increase in the second
moment by the differential identity. Each spread adds $h^2/6$
to the conditional second moment, so
$$
 D=h^2\left(2\sum_{i=0}^{N-1}B_i-B_0-\Delta T_{N-1}/6\right).
$$

At each of the left, middle and right times take the corresponding
[cut](martingale_grid_20261214/cuts.txt) divided by $M$ as $c$.
Choose $e=\sum_{|i|<N}E_i L_i/h$ with
$$
 E_i=\min\{h^2(B_{|i|}+\min(0,\Delta m_i)/3),\ c^2m_i(t)\}.
$$
Interpolate $e$ in time between these choices. Then $0\le e\le a$.
At each of the three times,
$$
 U=\sqrt{D-\sum E_i},\qquad V\ge\sum\sqrt{m_i(t) E_i}
$$
by concavity of the geometric mean, with sums over signed interior
knots. In time both $U,V$ are concave on each half interval by
the same reasoning. Their nonnegative lower chords have integral
of their product $[U_0(2V_0+V_1)+U_1(V_0+2V_1)]/12$ on that half.

The [checker](../scripts/martingale_grid.py) uses scale
$S=12M^3 N^2$ so all operands before roots are exact. It rounds
each root down at scale $S$ and sums the chord numerators with
denominator $12S^2$. It checks the second moments independently
from the masses. Run `python3 scripts/martingale_grid.py --workers 12`.
The V100 search on Soulkiller supplied only the two integer tables.
No floating-point search output is used in the proof. The finite
calculation verifies the lower integral estimate. The all-orders
argument in §1 and the earlier expansion still require independent
review. Neither the integral nor the deletion comparison controls
upward growth at the neutral scale.
