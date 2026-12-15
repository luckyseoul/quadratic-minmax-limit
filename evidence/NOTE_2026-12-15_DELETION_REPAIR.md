# A common spin law after deletion and a bound on the cost of changing edges

15 December 2026. Supporting analytic draft for independent review.

Use the [common temperature comparison](NOTE_2026-12-15_CUBIC_TEMPERATURE.md).
A restriction of a minimizing signing need not minimize the pressure.
We bound how much can be saved by changing its edges. The bound has
a dual form with one law for **all** the surviving edges. It retains
the cost of making the removed spins independent. The main estimate
is (7). Section 4 distinguishes the convex optimization from the full
discrete problem.

## 1. A deletion as a constraint on the spin law

Fix a complete signing $A$ on $n$ vertices and $\beta>0$. Put
$$
 F_A=\log Z_A=\log\mathbb E_{s,x}\exp(\beta s Q_A(x)),\qquad
 Q_A(x)=\sum_{i<j} A_{ij}x_i x_j .
$$
The reference signs, including $s$, are independent and uniform.
Write $\mu_A$ for the corresponding Gibbs law. Use $S$ for a set
of $t$ deleted vertices, $B=A[S^c]$, $E$ for the surviving edges,
$y_e=sB_{ij}x_ix_j$ on $e=ij\in E$, and $p_B=F_A-F_B$.
For any law $\nu$ on the surviving spins and $s$, let $\bar\nu$
add independent fair signs on $S$, and $r_e(\nu)=\mathbb E_\nu y_e$.
With $D$ denoting relative entropy in nats,
$$
 D(\bar\nu\Vert\mu_A)=p_B+D(\nu\Vert\mu_B).                          \tag{1}
$$
Indeed all terms touching $S$ have zero mean under $\bar\nu$.
In particular $p_B$ is the exact minimum of this relative entropy.
For a single deletion, $p_B$ is also the
[negative log affinity](NOTE_2026-12-14_WALK_RESTRICTIONS.md#4-the-remaining-pressure-test-on-exact-minimizers)
of $\mu_A$ with its spin flip.

Let $u=\tanh\beta$. At an edge-local pressure minimum the
[flip inequality (10)](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md)
requires $r_e\le u$. Define the following cost of imposing the
deletion and charging for violations of this inequality together:
$$
 \mathcal R(S)=\min_\nu\left\{
      D(\bar\nu\Vert\mu_A)+2\beta\sum_{e\in E}(r_e(\nu)-u)_+
                    \right\}.                                     \tag{2}
$$
The orientation is part of the law. This controls signed correlations.
It does not assert a bound on the covariance of each orientation.

## 2. Computing the bound and obtaining a complete signing

For $0\le h_e\le2\beta$ use the perturbed law
$d\nu_h/d\mu_B=\exp(-h\cdot y)/\mathbb E_{\mu_B}\exp(-h\cdot y)$.
Then
$$
 \mathcal R(S)=p_B+\max_{h\in[0,2\beta]^E}
       \left\{-\log\mathbb E_{\mu_B}\exp(-h\cdot y)-u\sum_e h_e\right\}.
                                                                    \tag{3}
$$
The maximization is concave, though evaluating the expectations can
still take exponential time. For any $h$, nonnegativity of
$D(\nu\Vert\nu_h)$ and (1) give the lower bound on (2) by the
expression on the right at $h$. At a maximum $h^*$ the partial
derivative $r_e(\nu_{h^*})-u$ is nonpositive at zero, zero in the
interior, and nonnegative at $2\beta$. Thus
$h_e^*(r_e-u)=2\beta(r_e-u)_+$, giving equality at $\nu_{h^*}$.
The Hessian is minus the covariance of $y$. This covariance is
positive definite when $E$ is nonempty, since the distinct functions
$y_e$ are orthogonal and centered under the uniform measure and the
perturbed law has full support. In particular the optimum is unique.
This also shows that $\mathcal R(S)=p_B$ exactly when $\mu_B$ passes
all the flip tests.

To make the strengths integral, choose independent signs $\epsilon_e$
with means $\tanh(\beta-h_e)/u$ and put $C_e=B_e\epsilon_e$.
Write $\ell(z)=\log\cosh z$ and
$$
 q(h)=\sum_e[\ell(\beta-h_e)-\ell(\beta)+u h_e].
$$
For each $y_e=\pm1$, the expectation of $\exp(\beta\epsilon_e y_e)$
is $\exp((\beta-h_e)y_e+\ell(\beta)-\ell(\beta-h_e))$. Consequently
$$
 F_A-\log\mathbb E Z_C
  = p_B-\log\mathbb E_{\mu_B} e^{-h\cdot y}-u\sum_e h_e+q(h),
 \qquad
 q(h)\ge\tfrac12(1-u^2)\|h\|_2^2 .                                 \tag{4}
$$
The last inequality uses $\ell''(z)\ge1-u^2$ on $[-\beta,\beta]$.
At $h=h^*$ some **complete** signing $C$ of order $n-t$ satisfies
$$
                     F_A-F_C\ge\mathcal R(S)+q(h^*).                 \tag{5}
$$
It can be chosen by successive conditional expectations of $Z_C$.
This is a comparison of the pressure at one common raw temperature.
There is no independent rounding of the maximizing spin for each edge.

## 3. Consequences at the selected orders

Use the notation of [equations (5) and (8) of the temperature note](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#3-comparing-every-order-without-rescaling).
Suppose $L<H$, take $K\ge100$ with $2(\log 2)^{3/2}/(3K)<H-L$,
$b>0$, and use the sequence for the negative bias. Thus $A$ minimizes
the cubic objective, $\beta=1/T_A$, $K\le c_A=\beta\sqrt n\le20K$,
$\bar e_A=2\beta\mathbb E_{\mu_A}sQ_A/n$ and
$d_A=D(\mu_A\Vert\mathrm{unif})/n$. Put
$$
 P_S=t\left(\tfrac34\bar e_A-d_A-\frac{bc_A}{(\log n)^2}\right)
            -\frac{\beta}{10}\frac{t^2}{\sqrt{2n-t}} .             \tag{6}
$$
For every deletion $S$ there is one law $\nu_*=\nu_{h^*}$ satisfying
$$
 \begin{aligned}
 p_B+D(\nu_*\Vert\mu_B)
   +2\beta\sum_{e\in E}(r_e(\nu_*)-u)_+
   +\tfrac12(1-u^2)\|h^*\|_2^2
 &\le \mathcal R(S)+q(h^*)\\
 &\le P_S .
 \end{aligned}                                                      \tag{7}
$$
Indeed (8) of the cited note gives $F_A-F_C\le P_S$ for **every**
complete $C$ at order $n-t$, after dropping its nonnegative
temperature remainder. Use (1)–(5). One can keep that remainder
for the signing obtained in (5).

Since $\Phi(A)\le(3/5)n^{3/2}$ eventually, $P_S\le c_A t$. Thus
$\sum(r_e(\nu_*)-u)_+\le t\sqrt n/2$. Any strict violation requires
$h_e^*=2\beta$, so, eventually for fixed $K$,
$$
 \#\{e:r_e(\nu_*)>u\}
 \le\frac{P_S-p_B}{2(1-u^2)\beta^2}\le tn/K.                         \tag{8}
$$
This uses $1-u^2\ge1/2$ and $c_A\ge K$. The same law satisfies
$\sum_e |r_e(\nu_*)|\le2|E|u+t\sqrt n$. In fact
$\sum(\beta-h_e^*)r_e\ge0$ by convexity of the log partition
function along its radial parameter and centering under the uniform
law. Also $h_e^*>0$ requires $r_e\ge u>0$. Hence $\sum r_e\ge0$,
as needed. These are bounds on the perturbed law. Replacing it
by $\mu_B$ in (7) or (8) would require another argument.

**A sufficient test.** In the criterion (9) from the temperature
note one can now use $\mathcal R(S)+q(h^*)$ in place of $p_B$,
dropping the old temperature remainder. For example, a lower bound
$$
 \big(\mathcal R(S)+q(h^*)\big)/t+\beta t/(10\sqrt{2n-t})
    \ge\tfrac34\bar e_A-d_A-C_K/(\log n)^2
$$
for one nonempty $S$ at one minimizing $A$ at every sufficiently
large order for arbitrarily large fixed $K$ would suffice.
Choose $b>C_K/K$ in (6). The missing estimate is a **lower**
bound at such a deletion. Multiple favorable flips by themselves
do not give it.

## 4. Scope of the optimization

**The exact discrete problem.** The affine estimate in (3) is
anchored at $h=0$. For another anchor $a\in[0,2\beta]^E$, let
$u_e(a)=\tanh(\beta-a_e)$ and put
$$
 C(h)=\sum_e(\ell(\beta)-\ell(\beta-h_e)),\qquad
 L(a)= C(a)-a\cdot u(a).
$$
The concave function $C(h)$ is at most $L(a)+h\cdot u(a)$.
The same proof as for (3) gives the identity
$$
 F_A-\min_{|B'|=n-t} F_{B'}
 =
 \max_{a\in[0,2\beta]^E}
 \left[
 \min_\nu\left\{D(\bar\nu\Vert\mu_A)+
         2\beta\sum_e(r_e(\nu)-u_e(a))_+\right\}-L(a)
 \right].                                                         \tag{9}
$$
Indeed for fixed $h$ the best anchor is $a=h$ by tangency. The
two maxima, over $h$ and $a$, commute. Equation (4) then gives
$F_A-\log\mathbb E Z_C$ optimized over $h$. Averages cannot beat
the best signing, which is realized at a corner. This recovers the
box optimization behind [the weighted code comparison](NOTE_2026-12-15_WEIGHTED_CUT_CODE.md).
The outer optimization in (9) has no claimed convexity. The single
anchor in (7) avoids it.

**A strict example and interference between flips.** Take $B$ the
all-positive signing on four vertices and $\beta>0$. Switching and
global negation preserve $Z$. The four triangle products have product
one, and they determine the switching class by fixing the first row.
Up to global negation and permutations, there are two possibilities,
represented by $B$ and a single flip. Counting spins gives
$$
 Z_0=\frac{\cosh(6\beta)+4+3\cosh(2\beta)}8,\qquad
 Z_1=\frac{\cosh(4\beta)+2\cosh(2\beta)+1}4 .
$$
Their difference is $(v-1)^2(v+1)/2>0$ with $v=\cosh(2\beta)$.
Every one of the six edge flips attains the global minimum, whereas
doing all six at once returns to $Z_0$. Uniqueness and symmetry
in (3) force a common $h_e^*$. The derivative in the all-ones
direction is positive at zero by the flip test and negative at
$h_e=\beta$ by centering, so $0<h_e^*<\beta$. All signings occur
with positive probability in (4). Consequently
$$
 0<\mathcal R(S)-p_B<\mathcal R(S)+q(h^*)-p_B<\log(Z_0/Z_1).
$$
This example concerns a possible base. It makes no claim that this
base occurs at the selected orders.
