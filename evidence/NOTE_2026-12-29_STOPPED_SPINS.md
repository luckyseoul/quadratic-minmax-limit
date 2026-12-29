# A stopped spin with the full pressure, including the entropy

29 December 2026. Analytic draft for independent review. The scalar
ingredient in the [random-edge lower tail](NOTE_2026-12-29_RANDOM_PRESSURE.md).

For $b>0$ define
$$
 P(b)=\lim_{n\to\infty}\frac1n\mathbb E_G
   \log\mathbb E_x\exp\left(\frac b{\sqrt n}
              \sum_{i<j}G_{ij}x_i x_j\right)
$$
where the $G_{ij}$ are independent standard normals and the $x_i$
are independent fair signs. All logs are natural. In this note
$h(m)$ is the entropy of one sign of mean $m$, including $h(\pm1)=0$.

## 1. What the test must do

A finite scalar test has independent standard normals $Z_0,\ldots,Z_k$,
an extra independent vector $D$ of standard normals, and an independent
seed $V$. An additional independent uniform
$U$ on $[-1,1]$ will **not** be used until the rounding step.
A stage $j=j(V)\in\{0,\ldots,k\}$ and a mean
$M=M(V,D,Z_0,\ldots,Z_j)\in[-1,1]$ prescribe
$$
                  X=\operatorname{sgn}(M-U).
$$
For $0\le l<k$ let $f_l$ be an orthonormal list in the joint
$L^2$ with $f_l$ using only $V,D,Z_0,\ldots,Z_l$ and, **only when**
$j\le l$, the rounding seed $U$. The functions $M,X,f_l$ are odd
under simultaneous reversal of $D$, the $Z$'s and $U$ with $V$ fixed.
Define
$$
 H=\sum_{l=0}^{k-1}\mathbb E[X f_l]\,\mathbb E[X Z_{l+1}].            \tag{1}
$$

**Proposition.** For any $\epsilon>0$ there is such a test with
$$
                 bH+\mathbb E h(M)-\log2>P(b)-\epsilon.            \tag{2}
$$
We may take $V$ finite, write $U=2\Psi(W)-1$ for a standard
normal $W$ using the normal distribution function $\Psi$, and
take the $f_l$ polynomial in the available normals on each value
of $V$. We may also take $M$ smooth in the available $D,Z$ with
bounded first and second derivatives. Our use of smoothness in
the finite graph argument will include a further approximation
of $X$ that keeps track of the entropy.

The shifted product (1) is the one in the
[15 December test](NOTE_2026-12-15_ITERATED_LOWER_TAIL.md#1-the-general-statement-and-the-spin-test).
At zero temperature the [finite Gaussian coefficients](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Full-support-of-the-zero-temperature-Sherrington-Kirkpatrick-order-parameter-September-27-2026/build/consequences.tex)
in the September full-support paper already give its limiting
energy. We first work at **positive** temperature. The
[positive-temperature appendix](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/QAOA-attains-the-SK-ground-state-energy-in-the-thermodynamic-first-limit-September-25-2026/build/sections/07-positive-temperature.tex)
uses the diffusion below up to the last support point $q$ to
approximate the ground state. Stopping and revealing spins **after**
$q$ will give precisely the part of the pressure lost by taking
independent spins at $q$. No quantum algorithm is used.

## 2. Scalar inputs and units

We use the Parisi formula in the normalization of
[Lopatto, v4, (1.1)–(1.3)](https://arxiv.org/pdf/2607.11756v4#page=1),
with the following inputs from that preprint. For the minimizing
probability law $\mu$, its support is $[0,q]$ with $q<1$ by
Theorem 1.1 for $b>1$, and $q=0$, $\mu=\delta_0$ for $b\le1$.
Write $\alpha(t)=\mu([0,t])$. Let $u$ solve
$$
 u_t=-\tfrac{b^2}2\big(u_{xx}+\alpha u_x^2\big),\qquad
 u(1,x)=\log\cosh x,\qquad
 P(b)=u(0,0)-\tfrac{b^2}2\int_0^1 t\alpha(t)\,dt .                   \tag{3}
$$
The uniform spin prior removes $\log2$ from the free energy with
counting measure. In a standard Brownian motion $B$ set
$$
 dY_t=b\,dB_t+b^2\alpha(t)m_t\,dt,\quad Y_0=0,\quad
 m_t=u_x(t,Y_t),\quad a_t=b u_{xx}(t,Y_t).
$$
By Proposition 2.1 and Lemmas 2.4–2.6 there, $u$ is even, its
positive-order spatial derivatives are bounded and continuous,
$|m_t|\le1$, $dm_t=a_t\,dB_t$,
$$
 \mathbb E m_t^2=t\quad(0\le t\le q),\qquad
 u(t,x)=\log\cosh x+b^2(1-t)/2\quad(q\le t\le1).                   \tag{4}
$$
In particular $m_t=\tanh Y_t$ and $a_t=b(1-m_t^2)$ on $[q,1]$.
All external inputs concern the scalar minimizer and the ordinary
independent Gaussian pressure. There is no such input for the
optimized signing problem.

Itô's formula for $Y_t m_t$ and $u(t,Y_t)$ through time $q$
gives, writing $I=\int_0^q t\alpha(t)\,dt$,
$$
 \mathbb E[Y_q m_q]=b\int_0^q\mathbb E a_t\,dt+b^2 I,\qquad
 \mathbb E u(q,Y_q)=u(0,0)+b^2 I/2 .
$$
Apply the formula up to $q$ from the left, using continuity at
the endpoint. The equalities include $q=0$. The identity
$h(\tanh y)=\log(2\cosh y)-y\tanh y$ and (3) now give
$$
 P(b)= b\int_0^q\mathbb E a_t\,dt
          +\mathbb E h(m_q)-\log2+\frac{b^2}{4}(1-q)^2.             \tag{5}
$$

## 3. A probability of remaining undecided

For $t\in[q,1]$ put $v_t=1-m_t^2$ and $r(t)=\mathbb E v_t$.
The key is that
$$
 S(t)=\frac{1-t}{r(t)}
 \quad\text{decreases from one to zero on }[q,1].                   \tag{6}
$$
Here $r(t)>0$ even at one, since the diffusion is finite.
We supply the monotonicity proof.

For every $t>q$ the law of $Y_t$ has a density
$\cosh(y) w_t(y)$ for an even nonnegative function $w_t$
nonincreasing on $[0,\infty)$. To see this, first approximate
$\mu$ by finitely supported measures supported on $[0,q]$.
On an interval with constant cumulative mass $c$ the transition
density from $x$ at $l$ to $y$ at $r$ is the heat kernel of
variance $b^2(r-l)$ times
$\exp(cu(r,y)-cu(l,x))$, using the corresponding solution $u$.
This is Lemma 2.4 of the cited paper, or follows by the backward
heat equation for $\exp(cu)$ and the change of drift. Thus after
dividing out the factor $\exp(cu)$ the density is simply convolved
with that heat kernel. At an upward jump of size $a$ multiply
the divided density by $\exp(-a u)$ at the jump time. Both
operations preserve symmetric decrease. For convolution, write
each function by layers of centered intervals and use that the
intersection length decreases with the separation of their centers.
The jump factor uses convexity and evenness of $u$. Starting
with the atom at zero causes no difficulty after the first
positive interval. At $t>q$ the factor divided out is proportional
to $\cosh$. This proves the assertion at finite support, including
an initial jump at zero.

In fact we only need the following consequence. Under the law
weighted by $v_t^2$, the density is proportional to
$w_t(y)\operatorname{sech}^3 y$. Since the extra factor and
$\operatorname{sech}^2 y$ are both decreasing in $|y|$,
$$
 \mathbb E v_t^3\ge\frac34\mathbb E v_t^2.                           \tag{7}
$$
Indeed their covariance under density proportional to
$\operatorname{sech}^3 y$ is nonnegative by taking two independent
copies. The ratio of the integrals of the fifth and third powers
of $\operatorname{sech}$ is $3/4$ by integrating the derivative of
$\tanh(y)\operatorname{sech}^3 y$. Pass (7) to the actual
diffusion using bounded continuity and Lemma 2.3 of the paper,
then to $t=q$ by continuity. Equivalently the divided density
assertion passes for fixed $t>q$ by the last positive heat
convolution from $q$, since the distribution at $q$ converges
weakly and the divisor there is a fixed positive multiple of
$\cosh$.

For $t>q$, Itô's formula gives
$$
 r'(t)=-b^2\mathbb E v_t^2,\qquad
 (\mathbb E v_t^2)'=b^2\mathbb E(4v_t^2-6v_t^3)
                        \le-\tfrac12 b^2\mathbb E v_t^2 .
$$
At $q$, $b^2\mathbb E v_q^2\le1$ by optimality, also immediate
from (4) by taking the left derivative if $q>0$. Hence $-r'\le1$,
$r(t)\ge1-t$ and
$r(t)^2 S'(t)=-r(t)-(1-t)r'(t)\le0$. This proves (6).

## 4. Paying for the spin only at its reveal

Take an independent time $\tau$ with survival $S$ on $[q,1]$
and a fresh independent uniform $U$ on $[-1,1]$. Let
$X=\operatorname{sgn}(m_\tau-U)$. Reveal $\tau$ at time zero,
the Brownian motion progressively, and $U$ at $\tau$. Then the
conditional mean $R_t$ of $X$ is $m_t$ up to $\tau$, and $X$
thereafter. In particular
$$
              \mathbb E R_t^2=t\qquad(0\le t\le1).                 \tag{8}
$$
For $t\le q$ use (4). Afterwards $1-\mathbb E R_t^2=S(t)r(t)$.
All assertions about conditional means use independence of the
time from the entire Brownian path.

The energy coefficient is
$$
 \mathbb E XB_1=\int_0^q\mathbb E a_t\,dt
        +b\int_q^1 S(t) r(t)\,dt
       =\int_0^q\mathbb E a_t\,dt+\frac b2(1-q)^2.                 \tag{9}
$$
Indeed average first over $U$ and use the covariance of stochastic
integrals at each fixed $\tau$. For the entropy,
$h''(m)=-1/(1-m^2)$ gives
$$
 \mathbb E h(m_\tau)=\mathbb E h(m_q)
                      -\frac{b^2}{2}\int_q^1 S(t)r(t)\,dt
                    =\mathbb E h(m_q)-\frac{b^2}{4}(1-q)^2.        \tag{10}
$$
The stochastic integrand on this interval is $-bY_t v_t$, bounded.
Using (5), (9) and (10) gives the exact scalar identity
$$
               b\,\mathbb E XB_1+\mathbb E h(m_\tau)-\log2=P(b).     \tag{11}
$$
For instance at $b\le1$ we start at $q=0$. The two terms beyond
the fair prior give $b^2/2-b^2/4=b^2/4$.

## 5. Finite tests retaining the reveal order

Divide $[0,1]$ into $k+1$ intervals of length $\delta=1/(k+1)$.
Write $t_l=l\delta$, $Z_l=(B_{t_{l+1}}-B_{t_l})/\sqrt\delta$
for $0\le l\le k$, and take $j$ to be the interval of $\tau$
(ties have probability zero). For the moment allow the whole time
$\tau$ and the Brownian path up through $t_{l+1}$ in each $f_l$.
Set
$$
            f_l=(R_{t_{l+1}}-R_{t_l})/\sqrt\delta,\quad l<k.
$$
These are odd, have the required delay for $U$, and are orthonormal
by the martingale property and (8). Also $\mathbb E X f_l=\sqrt\delta$.
Hence (1) is precisely $\mathbb E X(B_1-B_\delta)$, within
$\sqrt\delta$ of (9). This is why using the next Gaussian
coordinate in (1) costs nothing in the limit.

Choose $k$ first. In each interval a countable independent normal
list for the Brownian bridge, independent of the increments,
generates the remaining path information. For instance take the
standardized midpoint errors from successive dyadic subdivisions.
Their independence follows from the Gaussian covariances and the
values on the resulting dense set determine the path. Give the
bridges as additional initial seed coordinates. None is a future
increment. Approximate $\tau$ by finite partitions refining the
interval index and these extra coordinates by finite sublists.
Conditional expectations on these increasing sigma fields converge
in $L^2$. For the terminal mean use only the increments through $j$
on that event and no $U$. Approximate further by smooth bounded
functions with values in $[-1,1]$ and bounded first and second
derivatives, for example by convolution after bounded spatial
truncation. Take odd parts. This gives the claimed $M$ with
arbitrarily small $L^2$ error. Its threshold sign using the same
$U$ differs in probability by half the mean absolute error. Its
mean entropy approaches (10) by uniform continuity.

Approximate the increments $f_l$ by polynomials on each time cell
using only the allowed arguments including $W$ in place of $U$
when $j\le l$. Odd parts and successive Gram–Schmidt preserve all
the argument restrictions, since the allowed information increases
with $l$. Polynomial density in finite-dimensional Gaussian $L^2$
and continuity of Gram–Schmidt at an orthonormal list give arbitrary
accuracy. All approximations are made **after** fixing $k$, so (1)
and the entropy can be kept arbitrarily close. This proves (2).
$\square$

The reveal restriction is essential. A scalar spin rounded from a
martingale only at time one has no terminal entropy, even when
the energy approximation is good. And an update using the future
rounding seed would invalidate the entropy accounting in the
finite graph.
