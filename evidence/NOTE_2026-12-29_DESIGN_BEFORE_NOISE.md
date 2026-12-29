# Choosing a signing before a Gaussian change of law

29 December 2026. Analytic draft for review.

Keep the original complete signing as the decision. To each
coefficient add independent Gaussian noise and give lower pressures
more weight, then optimize the initial signs. This is different
from [optimizing after observing the noise](NOTE_2026-09-05_OPTIMIZED_GAUSSIAN_SWITCH_MEASURE.md).
The [ordinary Gaussian refill](NOTE_2026-09-05_QUENCHED_BIASED_COEFFICIENT_REFILL.md)
takes an expectation of the log. Here we take the log of a
negative moment, allowing the power to grow with the order.

## 1. A comparison at fixed power

Use unordered edges $e$ of the complete graph on $n$ vertices.
Set $T_e=s x_i x_j$ for independent fair signs $s,x_i$,
$L(j)=\log\mathbb E\exp(j\cdot T)$, and for $p>0$ put
$$
 F_p(j,v)=-p^{-1}\log\mathbb E_g\exp(-pL(j+g)),
                    \qquad g_e\sim N(0,v_e)\quad\text{independent}.
$$
A variance zero means a zero coordinate. Put $F_0=\mathbb E_g L$.
Let $w_e$ be the positive or zero original amplitudes **including**
the fixed factor $b$. We use either $b/\sqrt n$ or the balanced
profile $b\sqrt{(2-u)/n}$ inside two equal blocks and $b\sqrt{u/n}$
across, $0\le u\le1$. For any fraction $0\le t\le1$ put
$$
 f_n(t,p)=\frac1n\min_{A_e=\pm1} F_p(j,v),\qquad
       j_e=\sqrt{1-t}\,w_e A_e,\qquad v_e=t w_e^2 .
$$
For $p=0$ the notation has the expected meaning. For $b=0$ all
values are zero. Write $P(b)$ for the ordinary random spin
pressure per vertex, using the fair spin prior.

**Proposition 1.** For $0\le t_1\le t_2\le1$, uniformly in the profile,
$$
 -C_b\frac{1+p}{\sqrt n}(t_2-t_1)
 \le f_n(t_2,p)-f_n(t_1,p)
 \le\frac1{2n}\sum_e w_e^2\,(t_2-t_1).                             \tag{1}
$$
For $p=o(\sqrt n)$ the curve is therefore nondecreasing up to a
vanishing error, with a uniform upper Lipschitz bound. The initial
endpoint is exactly the spin pressure minimized over signings and
the last one tends to $P(b)$ by
[Theorem 2](NOTE_2026-12-29_RANDOM_PRESSURE.md#1-statements).
In fact the latter endpoint works through $p=o(n)$.

### Differentiation with respect to a mean

Let $\mathbb E_*$ use the Gaussian law tilted by $\exp(-pL(j+g))$.
Write $\Gamma_e=\partial_e L(j+g)$ for the conditional signed
correlation, $r_e=\mathbb E_*\Gamma_e$, and $H$ for the mean
Hessian $\nabla_j^2 F_p$. Then
$$
 \partial_{j_e}F_p=r_e,\qquad
 H_{ee}=\mathbb E_*(1-\Gamma_e^2)-p\operatorname{Var}_*(\Gamma_e)
                 \in[0,1],\qquad
 2\partial_{v_e} F_p=H_{ee}-p r_e^2 .                              \tag{2}
$$
The last equality follows by the Gaussian heat equation, also by
a right derivative at zero. Derivatives at fixed dimension are
justified by bounded coordinate derivatives of $L$ of every fixed
positive order and $L\ge0$.

For the lower bound on $H$, the integrand including the Gaussian
density is log concave jointly in $j,g$ after suppressing zero
coordinates. Here is the needed marginal fact. For two fixed
points in all the other coordinates, let $a,b_1$ denote the
positive one-variable slices, with integrals $A,B$. Transport
$a/A$ to $b_1/B$ by the increasing quantile map $T$. At an
intermediate point with proportion $\theta$, integrate the slice
by substituting $y=(1-\theta)x+\theta T(x)$. The integrand is
at least $a(x)^{1-\theta} b_1(T(x))^\theta$ and the Jacobian is at
least $T'(x)^\theta$. Using $b_1(T)T'=Ba/A$ gives a lower bound
$A^{1-\theta}B^\theta$ on its integral. Our successive integrals
are finite, continuous and strictly positive, so this argument
applies one coordinate at a time. For $p=0$ use convexity of $L$
directly.

For a scalar increment $h$ in coordinate $e$ we have
$$
 \mathbb E_*\exp(-ph(\Gamma_e-r_e))
      \le\exp(ph^2/2+p h r_e-p(F_p(j+h\mathbf e_e,v)-F_p(j,v)))
      \le\exp(ph^2/2).
$$
The first step uses $\partial_e^2 L\le1$, the second convexity.
Thus $\mathbb E_*|\Gamma_e-r_e|^3=O(p^{-3/2})$ for $p\ge1$
by integrating the two exponential tail bounds. Differentiating
(2) gives
$$
 \partial_{j_e}^3 F_p
  =\mathbb E_*[-2\Gamma_e(1-\Gamma_e^2)]
       -3p\operatorname{Cov}_*(\Gamma_e,1-\Gamma_e^2)
       +p^2\mathbb E_*(\Gamma_e-r_e)^3 .
$$
The covariance is at most twice the variance in absolute value,
by taking independent copies. Hence
$$
                 |\partial_{j_e}^3 F_p|\le C\sqrt{1+p}.             \tag{3}
$$
The uncentered third moment would give no such estimate.

### At an optimizing signing

Put $a_e=\sqrt{1-t}\,w_e$. At a minimizing signing the single-edge
test applied to $F_p$ yields
$$
    A_e r_e\le a_e,\qquad
    A_e r_e\le a_e H_{ee}+C a_e^2\sqrt{1+p}\quad(a_e>0).           \tag{4}
$$
Indeed the value cannot decrease at displacement $-2a_e A_e$.
Use $H_{ee}\le1$ and then the Taylor formula with (3).
Scale the entire mean toward zero. The function is convex and
even along this line by $s$ reversal and Gaussian symmetry.
Thus $\sum_e a_e A_e r_e\ge0$ and
$$
               \sum_e a_e|r_e|\le 2\sum_e a_e^2.                  \tag{5}
$$
This also holds separately for internal edges taken together
and for cross edges. Reversal of one spin block changes just
the cross signs, and composition with $s$ reversal changes just
the internal signs. This is the symmetry of the
[September calculation](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#5-uniform-control-on-the-balanced-two-block-path).
The noise is symmetric for either operation.

For almost every interior $t$, differentiating any active branch
gives
$$
 \partial_t f_n(t,p)=\frac1{2n}\sum_{w_e>0}w_e^2
                  \left(H_{ee}-\frac{A_e r_e}{a_e}-p r_e^2\right). \tag{6}
$$
At fixed $n,p$ the finite branches are absolutely continuous,
as is their minimum, with equal derivatives at all joint
differentiability points at which they touch. Integrability
at $t=1$ follows already from $|r_e|\le1$. For the upper bound
in (1) use the radial sign and $H_{ee}\le1$. For the lower
bound use (4) and
$\sum w_e^2 r_e^2\le2\sqrt{1-t}\max w_e\sum w_e^2$ by (5).
Since $\max w_e\le b\sqrt{2/n}$ this proves (1).

## 2. An entropy correction that works at larger powers

Let $D$ be the relative entropy of the tilted Gaussian law
from its original law. The Gaussian mean shift and the derivative
in $p$ at fixed signing are
$$
 \mathbb E_*g_e=-p v_e r_e,\qquad
 D\ge \tfrac12 p^2\sum_e v_e r_e^2,\qquad
                      \partial_p F_p=-D/p^2 .                      \tag{7}
$$
Integrate by parts for the mean. The inequality follows on
subtracting the relative entropy to the normal with the same
covariance as the **original** law and the new mean. In particular
the excess $D_0=D-p^2\sum v_e r_e^2/2$ is exactly this latter
relative entropy.

Fix $k>0$ and set $p=k/t$. The $p$ derivative now contributes
the entire last term of (6) with the opposite sign, plus a
nonnegative remainder. Precisely,
$$
 \frac{d}{dt} f_n(t,k/t)=
 \frac1{2n}\sum_{w_e>0} w_e^2\left(H_{ee}-\frac{A_e r_e}{a_e}\right)
                   +\frac{D_0}{nk} .                              \tag{8}
$$
Use an active branch at $t$, as for (6).

**Proposition 2.** Define
$$
 E_n(k)=\frac1n\min_{A,y}\left\{ L(w A+y)+
                         \sum_{w_e>0}\frac{y_e^2}{2k w_e^2}\right\}
$$
with $y_e=0$ on zero weights and products of arrays entrywise.
For $0\le t_1\le t_2\le1$, interpreting $f_n(0,k/0)$ as $E_n(k)$,
$$
 f_n(t_2,k/t_2)-f_n(t_1,k/t_1)
 \ge\int_{t_1}^{t_2}\frac{D_0}{nk}\,dt
     -\frac{C_b}{\sqrt n}
       (t_2-t_1+2\sqrt k(\sqrt{t_2}-\sqrt{t_1})).                 \tag{9}
$$
Choose for example the first active branch in a fixed ordering
in the integral. This works with $k=o(n)$ for a vanishing error.
By (4), (8) integrates to (9) away from zero. At zero the
finite-dimensional identity
$$
       0\le f_n(t,k/t)-E_n(k; \sqrt{1-t})
                    \le \frac{t}{2n}\sum_e w_e^2                   \tag{10}
$$
suffices, where $E_n(k;z)$ uses $z w A$ in place of $w A$.
Indeed use the entropy variational identity for the negative
moment, Jensen for $L$ and the entropy cost of the mean in (7).
Conversely test a Gaussian of the original covariance translated
by the proposed $y$ and bound the cost of adding the noise to
$L$ by the coordinate second derivatives. The minimum on the
right is continuous in $z$ since $L$ is Lipschitz in each entry.
Monotone convergence in the nonnegative integral proves (9).
At fixed $k$ this also shows exactly what is lost in identifying
the endpoint with the unedited signing.

## 3. What the quadratic edit permits

Use the fixed-scale calculation in
[unique correlations](NOTE_2026-12-16_UNIQUE_CORRELATIONS.md#2-the-unique-correlations)
in Hamiltonian units. Write $\pi$ for the uniform spin law including
$s$, $z_e=\mathbb E_\mu T_e$ for a candidate spin law $\mu$.
Then
$$
 E_n(k)=\frac1n\min_A\max_\mu
   \left\{\sum_e w_e A_e z_e -\frac k2\sum_e w_e^2 z_e^2
                                      - D(\mu\Vert\pi)\right\}.    \tag{11}
$$
Indeed at the unique optimum in $y$ for given $A$ the Gibbs law
of $w A+y$ gives $y_e=-k w_e^2 z_e$ and a saddle pair. At a joint
minimum the sign $A_e$ agrees with $w_e A_e+y_e$ whenever the
latter is nonzero, since the closest of the two signs minimizes the
edit fee.

In particular, for $\eta=k\max w_e\le1$ we have
$$
           0\le f_n(0,0)-E_n(k)\le C_b\eta .                      \tag{12}
$$
To see this, $|y_e|\le \eta w_e$. Round $(wA+y)/(1+\eta)$ to
independent values $\pm w_e$ with these means. The sum of the
variances is at most $4\eta\sum w_e^2$. Taylor expansion in one
edge at a time, with $\partial_e^2 L\le1$, bounds the expected
pressure by $L(wA+y)+2\eta\sum w_e^2$ using convexity along the
radius. This proves (12) and identifies the original endpoint
when $k=o(\sqrt n)$.

The same proof gives a sharper sufficient hypothesis for larger
$k$. Define the relative **increase** in magnitude by
$h_e=(|w_e A_e+y_e|/w_e-1)_+$ on positive weights, and zero
otherwise. Let $d_i=\max_{j\ne i} h_{ij}$. Then
$$
 0\le f_n(0,0)-E_n(k)\le
   \frac1n\sum_{i}\min(1,d_i)\sum_{j\ne i}w_{ij}^2
        +\frac1n\sum_e w_e |y_e|
 \le \frac{b^2}{n}\sum_i\min(1,d_i)+C_b\sqrt{k/n}.                \tag{13}
$$
Multiply each edited entry by $u_i u_j$ with
$u_i=(1+d_i)^{-1/2}$. This brings every entry inside its interval
and cannot increase the pressure, since the resulting board is
the average over independent spin reversals of means $u_i$.
For each edge half the rounding variance is at most
$w_e^2(1-u_i u_j)+w_e |y_e|$ by factoring the difference of
squares. Use $1-u_i u_j\le\min(1,d_i)+\min(1,d_j)$.
For the final bound, $E_n(k)\le\sum_e w_e^2/(2n)$ by fair rounding
at zero. Thus $\sum_{w_e>0}(y_e/w_e)^2\le k\sum w_e^2$ and
Cauchy–Schwarz proves (13).

The first term in (13) can more generally use any $d_i\ge0$
satisfying $(1+d_i)(1+d_j)\ge(1+h_{ij})^2$. Thus a vanishing
fraction of vertices can cover all large enlargements.
The mean-square bound on $y_e/w_e$ alone cannot give this cover.
One edge of a perfect matching incident to every vertex could
have $h_e=1$ at total squared relative cost $n/2$. That example
concerns the cover alone. Nor does entrywise clipping preserve
all scores to leading order on this mean-square premise. For
$n=m^2$ and $w=b/\sqrt n$, let all entries inside $m$ disjoint
groups of size $m$ increase from $w$ to $2w$, the other entries
unchanged. Clipping changes the all-plus score by
$b(n-\sqrt n)/2$ although the average squared relative change
vanishes. Neither example purports to minimize (11).

## 4. Forcing the edge means to stay put

There is an alternative with the exact unedited endpoint, even at
large $p$. It has its own correction, a positive matrix of linear
predictions.

For positive variances write $V=\operatorname{diag}(v_e)$ and
$\gamma=N(0,V)$. Suppress zero variance and zero amplitude
coordinates. Define
$$
 B_p(j,v)=\min_{\mathbb E_Q g=0}
       \left\{\mathbb E_Q L(j+g)+D(Q\Vert\gamma)/p\right\}.
$$
The constraint is imposed on every entry. In particular
$L(j)\le B_p(j,v)\le L(j)+\tfrac12\operatorname{tr}V$ by Jensen
and the test law $\gamma$. For all $p>0$,
$$
 B_p(j,v)=\max_z\left\{F_p(j+pVz,v)-\tfrac p2 z^T V z\right\}.    \tag{14}
$$
The expression maximized is $-p^{-1}$ times the log integral of
$\exp(-pL(j+g)+p z\cdot g)$ against $\gamma$, by translation.
Its growth at infinity is at most linear minus a positive
quadratic, since $F_p$ is coordinatewise Lipschitz. Its Hessian
in $z$ is $-p\operatorname{Cov}_Q(g)$ under this last tilt,
strictly negative since the density is everywhere positive.
At the unique maximum the gradient $-\mathbb E_Q g$ vanishes.
The entropy inequality with this test potential therefore gives
(14) and the unique minimizing law. All relevant derivatives are
smooth for positive variances by Gaussian domination on compact
parameter sets and the implicit function theorem.

In the rest of this section take $Q$ at the maximum and let
$r=\mathbb E_Q\Gamma$ for $\Gamma=\nabla L(j+g)$. Then $z=r$,
by integration by parts. Put $C=\operatorname{Cov}_Q(g)$,
$K=\nabla_j^2 B_p$, and evaluate $H=\nabla_j^2 F_p$ at $j+pVr$.
With projections in $L^2(Q)$ onto the span of the coordinates of
$g$, put $\widehat\Gamma=\operatorname{Cov}_Q(\Gamma,g)C^{-1}g$.
Then
$$
 \begin{aligned}
    \nabla_j B_p&=r,&
             2\partial_{v_e}B_p&=H_{ee},\\
    K&=H+p\mathbb E_Q\widehat\Gamma\widehat\Gamma^T,&
    H&=K^{1/2}(I+pK^{1/2}VK^{1/2})^{-1}K^{1/2},\\
    \widehat\Gamma&=K g,&
                   0\preceq H&\preceq K\preceq\mathbb E_Q\nabla^2 L .
 \end{aligned}                                                       \tag{15}
$$
Indeed differentiate (14) holding its maximizer fixed for
first derivatives and use (2). Differentiating the zero-mean
condition gives $C K=\operatorname{Cov}_Q(g,\Gamma)$. The
derivative of $r$ is consequently
$$
 K=\mathbb E_Q\nabla^2 L
                 -p\operatorname{Cov}_Q(\Gamma-\widehat\Gamma).
$$
Subtract $H=\mathbb E_Q\nabla^2 L-p\operatorname{Cov}_Q(\Gamma)$
to get the projection term and the matrix inequalities.
Differentiating $r=\nabla_j F_p(j+pVr,v)$ gives
$K=H(I+p V K)$, equivalent to the displayed formula even for
singular $K$.

The same bound (3) holds for $B_p$. To verify this let
$R=\Gamma_e-\widehat\Gamma_e$. In differentiating along the
maximizing $z$ the score of $Q$ is $-p(R-r_e)$. In the derivative
of $\operatorname{Var}_Q R$ the change of the projection
coefficient makes no contribution by orthogonality. This gives
$$
 \partial_{j_e}^3B_p=\mathbb E_Q \partial_e^3 L
   -3p\operatorname{Cov}_Q(R,\partial_e^2 L)
   +p^2\mathbb E_Q(R-r_e)^3 .
$$
The centered $\Gamma_e$ has third absolute moment $O(p^{-3/2})$
under $Q$ by the earlier estimate at the shifted mean. The
projection has variance at most $1/p$. Its scalar law is log
concave, by the marginal argument in §1 after a rotation. Thus
its third absolute moment is $O(p^{-3/2})$ too. For detail, if
the standard deviation is $\sigma>0$, the survival probability
is log concave by the same marginal argument (or first approximate
the indicator of a half-line by $\exp(-k x_+)$). Its values at
$-2\sigma,2\sigma$ are at least $3/4$ and at most $1/4$
respectively, giving geometric decay in steps of $4\sigma$ on
the right. Apply this also to the negative variable. For $p<1$
use variance at most one in both estimates. Finally the covariance
in the third derivative is $O(1/p)$ since
$\partial_e^2 L=1-\Gamma_e^2$ and projection reduces variance.
This proves the asserted bound.

Write $\bar f_n(t,p)$ for the minimum with $B_p$ replacing $F_p$
and $W=\operatorname{diag}(w_e^2)$. At $t=0$ it takes the
unedited signing value. At $t=1$ it agrees with $f_n(1,p)$ by
evenness under global sign reversal. In between (15), (4) applied
to $B_p$ and radial positivity imply, for almost every $t$,
$$
 -\frac p{2n}\sum_e w_e^2\,\mathbb E_Q\widehat\Gamma_e^2
       -C_b\sqrt{(1+p)/n}
 \le \partial_t\bar f_n(t,p)
 \le \frac1{2n}\operatorname{tr} W .                               \tag{16}
$$
Indeed the derivative is (6) **without** $-p r_e^2$, while the
flip test uses $K_{ee}$ in place of $H_{ee}$. Absolute continuity
up to the endpoints follows from the bounded diagonal entries in
(15), the bound on $r$ and the estimate following the definition
of $B_p$ at zero variance.

With $X= W^{1/2} K W^{1/2}$ the nonnegative correction in (16)
before division by $2n$ is exactly
$$
    p\sum_e w_e^2\,\mathbb E_Q\widehat\Gamma_e^2
              =\operatorname{tr}\frac{pt X^2}{I+pt X}.             \tag{17}
$$
For example $p\int_0^1\operatorname{tr}(X^2)\,dt=o(n)$ would
dispose of it. The entrywise diagonal bound controls
$\operatorname{tr} X$ by $O_b(n)$ and does not give this conclusion.
No control on the fourth moment of a spin overlap is assumed.

At fixed $n$, replacing the Gaussian integral with a mean-constrained
one is equivalent to maximizing over the shift in (14).
It is **not** justified to let the designer choose the signing
after that shift, or to replace the minimum of the maxima with
the maximum of the minima.
