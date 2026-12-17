# Removing one vertex while the other edges respond

17 December 2026. Draft for independent review.

Use [the unique correlation model](NOTE_2026-12-16_UNIQUE_CORRELATIONS.md)
with strictly positive $T$. The question in (8) there is an **upper**
bound on how much the spin law can gain by changing its marginal
when a vertex is removed. Here are two evaluations of this cost.
One integrates a variance after fitting a quadratic function of the
remaining spins. The other is a convex optimization under just the
original law. The second formula applies also to fixed edge magnitudes
if one allows only the zero correction.

## 1. A row with continuously varying weight

Use (1) and the notation of the linked note. Hold the scales
$T,\lambda$ and the signing $A$ fixed, and let $h^*$ be the
optimizer on the full board, $C_e=A_e(1-h^*_e)$. Fix vertex $i$.
On the other vertices take the uniform law $u_0$ on the
orientation $s$ and spins $x=x_{-i}$. Write
$$
 Y_e=s A_e x_j x_k\quad(e=jk,\ j,k\ne i),\qquad
 H=T\log\cosh\left(\sum_{j\ne i} C_{ij}x_j/T\right),\qquad
 l(h)=\lambda^{-1}\sum_{e\not\ni i} k(h_e).
$$
Keep the removed row at its **full** optimizer in $H$. Vary
a multiplier on the entire log cosh and reoptimize only the
other edges. For $0\le t\le1$ set
$$
 U(t)=\min_h\left\{l(h)+T\log
       \mathbb E_{u_0}\exp\big(((1-h)\cdot Y+tH)/T\big)\right\}.       \tag{1}
$$
The vector $1$ denotes all ones and $h$ now runs over surviving
edges. Write $h(t)$ for the minimizer and $\rho_t$ for its
exponential spin law. At $t=1$ this is the full marginal
$\rho_i$ by summing $x_i$, with $h(1)=h^*|_{E^{-i}}$.
At $t=0$ it is the readjusted law $\nu_i$. In particular
$U(1)-U(0)=J(A)-J(A^{-i})-p_i$.

The costs $R_i^-,R_i^+$ in (4)–(5) of the linked note satisfy
$$
 \begin{aligned}
 R_i^-&=\int_0^1 t\,Q_i(t)\,dt,\qquad
 R_i^+=\int_0^1(1-t)\,Q_i(t)\,dt,\\
 Q_i(t)&=\min_v\left\{
    \frac{\operatorname{Var}_{\rho_t}(H-v\cdot Y)}{T}
                             +v^T\nabla^2 l(h(t))v\right\}.
 \end{aligned}                                                      \tag{2}
$$
All coefficients of the quadratic fit may change together. The
penalty per coefficient is $1/\lambda$ if $0\le h_e(t)\le2$
and everywhere in the fixed scale model. At a negative argument
in the variable scale model the penalty is
$1/[\lambda(1+h_e(t)/\delta)^2]$. In particular fitting on the
negative entries can become arbitrarily expensive.

**Proof.** The penalty is twice continuously differentiable on
its open domain with Hessian bounded below by $I/\lambda$.
A minimum exists in the interior by coercivity. Stationarity
is $\nabla l(h(t))=\mathbb E_{\rho_t}Y$. The implicit function
theorem gives a continuously differentiable optimizer with
$$
   (\operatorname{Cov}_{\rho_t}(Y)+T\nabla^2 l(h(t)))h'(t)
                     =\operatorname{Cov}_{\rho_t}(Y,H).
$$
The first derivative of the value is $\mathbb E_{\rho_t}H$.
The second is the minimized expression in (2), by differentiation
and substitution of $v=h'(t)$. Formula (5) of the linked note
identifies the two costs as
$U'(1)-U(1)+U(0)$ and $U(1)-U(0)-U'(0)$. Integration by parts
proves (2). One can also recover the full variation of the law,
$$
 Q_i(t)=T\mathbb E_{\rho_t}(\partial_t\log\rho_t)^2
                             +h'(t)^T\nabla^2 l(h(t))h'(t).
$$

## 2. A test under just the full law

Put $\rho=\rho_1$, $r=\mathbb E_\rho Y$, and use the Bregman
divergence
$$
 B_l(h,h_1)=l(h)-l(h_1)-\nabla l(h_1)\cdot(h-h_1),\qquad h_1=h(1).
$$
The value in terms of the full law is
$$
 \boxed{\displaystyle
 R_i^-=\min_v\left\{B_l(h_1+v,h_1)
 +T\log\mathbb E_{\rho}
   \exp\left(-\frac{H-\mathbb E_\rho H+v\cdot(Y-r)}T\right)\right\}}.  \tag{3}
$$
The minimizing vector is $h(0)-h_1$. To see this, insert $h_1+v$
at $t=0$ and divide the partition function by that at $t=1$.
Use stationarity at $t=1$ to center $Y$, and add $U'(1)$ to
the value difference. This also proves the following useful bound
for **any** feasible $v$. Write $L=H+v\cdot Y$. If
$L-\mathbb E_\rho L\ge-M T$ pointwise for some $M\ge0$, then
$$
 R_i^-\le B_l(h_1+v,h_1)+
      \frac{e^M-1-M}{M^2 T}\operatorname{Var}_{\rho}L .              \tag{4}
$$
Use the continuous value $1/2$ for the coefficient at $M=0$
before division by $T$. Indeed the second-order remainder of
$e^z$ divided by $z^2$ is increasing by its integral formula.
Apply this up to $M$, take expectations and use $\log(1+x)\le x$.
At $v=0$ one can take $M=\mathbb E_\rho H/T$. A quadratic fit
may reduce the variance but (4) also tracks its lower tail.

## 3. What a signed quadratic fit can see

Fix $t$, and let $m(x)=\tanh(\sum_e(1-h_e(t))A_e x_jx_k/T)$,
where the sum is over the surviving edges $e=jk$. In this
paragraph $\mathbb E$ denotes expectation under $\rho_t$.
For $q_v(x)=\sum_e v_e A_e x_jx_k$ and any real $b$,
$$
 \mathbb E(H-b-v\cdot Y)^2
   =\mathbb E\left[(1-m^2)(H-b)^2+(q_v-m(H-b))^2\right].             \tag{5}
$$
Condition on $x$ and use $\mathbb E[s\mid x]=m(x)$.
Minimizing in $b$ gives the variance. In particular even
allowing arbitrary functions $q_v$ leaves the first term.
For instance taking $v_{jk}=2 A_{jk} C_{ij}C_{ik}/\sqrt n$
produces the statistic $s((Cx)_i^2-\sum_{j\ne i}C_{ij}^2)/\sqrt n$.
The factor $s$ matters whenever both orientations contribute.

## 4. Permitting new signs too

Continue at fixed $T,\lambda>0$ and assume now that the full
$A$ minimizes $J$ over all signings. Define for $a\ge0$
$$
 g(a)=k(1-a)/\lambda,\quad f(a)=T\log\cosh(a/T),\quad
 a_0=\arg\min_{a\ge0}(g(a)+f(a)).
$$
The minimizer is unique, in $(0,1)$, since the sum is strictly
convex, with derivative negative at zero and positive at one.
It satisfies $(1-a_0)/\lambda=\tanh(a_0/T)$ for both penalties.
Extend $f$ evenly, and put
$$
 G(b)=g(\max(a_0,|b|))+f(\max(a_0,|b|))-f(b).
$$
The minimum of (1) at $t=0$ **over all survivor signings** equals
$$
       \min_b\left\{T\log\mathbb E_{u_0}\exp(b\cdot Y/T)
                            +\sum_{e}G(b_e)\right\}.                \tag{6}
$$
Here the $Y_e$ still use the old signing. This continuous
objective is generally nonconvex. Its penalty has strictly
negative second derivative on $(-a_0,a_0)$.

**Proof.** For an arbitrary list $b$ of finite cost, choose
$a_e\ge |b_e|$ of finite cost and independent random signs
$\xi_e$ of means $\tanh(b_e/T)/\tanh(a_e/T)$, with arbitrary
mean at $a_e=0$. As in the [earlier rounding formula](NOTE_2026-12-15_DELETION_REPAIR.md#2-computing-the-bound-and-obtaining-a-complete-signing),
for either value of $Y_e$,
$$
 \mathbb E_{\xi_e}\exp(a_e\xi_e Y_e/T)=
       \exp((b_e Y_e+f(a_e)-f(b_e))/T).
$$
Some realization gives a log partition function at most the
logarithm of the expected partition function. Adding $\sum_e
g(a_e)$ and optimizing the $a_e$ gives (6) as an upper bound.
Conversely any actual optimizer over survivor signings uses
nonnegative magnitudes $a_e$, and the signed choices $b_e=\pm a_e$
give $G(b_e)\le g(a_e)$. This proves equality. The same proof on
the full board shows that at **any** global optimum its magnitudes
are at least $a_0$, since $G(b)<g(|b|)$ if $|b|<a_0$.

A minimizing $b$ in the central interval also has an elementary
interpretation. The exponential of the objective divided by $T$
is affine in $\tanh(b_e/T)$ when $|b_e|\le a_0$ and all other
coordinates are fixed. This follows by cancellation of $\cosh$
in $G$. An endpoint can always be used there. In the original
variables the flip inequality $r_e\le\tanh((1-h_{1,e})/T)$
and stationarity already imply the same lower bound on magnitudes.

Define $\widehat R_i^-$ by replacing $J(A^{-i})$ in $R_i^-$
with $\min_{A'}J(A')$ at order $n-1$, leaving the marginal
term unchanged. Using $a=1-h_1$, we have
$$
 \begin{aligned}
 \widehat R_i^-=\min_v\bigg\{&
  \sum_e\left[G(a_e-v_e)-G(a_e)-r_e v_e\right]\\
     &+T\log\mathbb E_{\rho}
   \exp\left(-\frac{H-\mathbb E_\rho H+v\cdot(Y-r)}T\right)\bigg\}.
 \end{aligned}                                                       \tag{7}
$$
Indeed $G(a_e)=g(a_e)$ and $G'(a_e)=-r_e$ at the old optimum.
Substitute $b=a-v$ in (6) and divide as in (3). The first
line can now be negative. For example changing a single entry
from $a_e$ to $-a_e$ costs $-2a_e r_e$ on that line.

Any feasible list of corrections, one per deletion, gives
upper bounds in (7). The [sufficient inequality (8)](NOTE_2026-12-16_UNIQUE_CORRELATIONS.md#3-the-two-directions-of-deletion)
continues to suffice with such upper bounds in place of
$R_i^-$. This follows from the same second line of (5) there,
using the better survivor. Using the exact minimum in (7)
already involves the whole next order. The issue is to exhibit
good corrections from the full board or to control the residual
in (2) or (3) without knowing a smaller optimum.
