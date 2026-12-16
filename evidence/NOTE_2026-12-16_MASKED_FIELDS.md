# How often does a random restriction give a good signing?

16 December 2026. Analytic draft for independent review. The integer
checks in §4 address the constants alone.

Write $Q_A(x)=x^TAx/2$ for a complete symmetric signing of order $N$
with diagonal zero. Optimize over spins in $\{\pm1\}^N$ and put
$$
 P_s(A)=\max_x sQ_A(x),\quad \Phi(A)=\max_{s=\pm1}P_s(A),\quad
 m_N=\min_A\Phi(A),\quad \tau(A)=\operatorname{tr}(A^3)/N^{5/2}.
$$
Let $S$ be a uniform set of $t$ vertices. All conclusions concern
$t\to\infty$.

* **Any host, even one with a very high score.** If $t\le0.763N$,
  the probability of $\Phi(A[S])\le t^{3/2}/2$ is at most
  $\exp(-ct)$ for an absolute $c>0$ and all sufficiently large $t$.
  If $t=o(N)$, we can replace $1/2$ by any fixed number below
  $K=(2/\pi)\int_0^1(1-x^2)^{-1/4}\,dx>0.76275$, with a corresponding
  change of $c$. The candidate sets may be dependent. A union bound
  applies to any $\exp(o(t))$ choices with uniform marginals.
* **Across orders.** For $t=o(N)$,
  $m_N-m_{N-t}\ge(K-o(1))t^{3/2}$. The
  [walk argument, (8)](NOTE_2026-12-14_WALK_RESTRICTIONS.md#2-consequences-for-actual-minima-and-random-sampling)
  gave coefficient $2\sqrt{2/\pi}/3$, about $0.532$. Its explicit
  finite probability estimate remains useful. This larger coefficient
  belongs to a difference of minima. It gives no such lower bound on
  $m_N/N^{3/2}$.

The idea is to make the vertex inclusion bit part of the random seed
in a spin test on the whole host. A zero outside the sample is compulsory.
The maximizer can still use the host when deciding how to play inside.
The high score of a typical sample obstructs random thinning. A
deliberately chosen exceptional set could still work.

## 1. Putting the random set inside the spin test

First suppose $\Phi(A)\le C N^{3/2}$ and use independent Bernoulli
inclusions of fixed probability $0<p<1$, giving a set $T$.
Use [the fixed orientation expansion, §§1–2](NOTE_2026-12-14_CENTERED_FIELDS.md)
of the [Gaussian field test of Rob Sneiderman with Astra 6.3](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/strict_bounds.tex).
On the limiting one-vertex space take a uniform seed $U$ on $[-1,1]$
and independent standard normals $Z_1,\ldots,Z_k$. Encode in $U$ the
bit $\delta=\mathbf1_{\{|U|\le p\}}$ and an independent standard
normal $g_0$. For instance rescale $|U|$ linearly to $[0,1]$ within
each part, apply the half-normal quantile and give it the sign of $U$.
Reversing $U$ preserves the bit and negates $g_0$ almost surely.

Take orthonormal $e_j(U,Z_{<j})$, centered over $U$ at each history
almost surely. Take $R(U,Z)$ with $|R|\le\delta$. Require each $e_j$
and $R$ odd under simultaneous reversal. Put
$a_j=\mathbb E[R e_j]$, $b_j=\mathbb E[R Z_j]$. Then
$$
 \frac{\mathbb E P_s(A[T])}{N^{3/2}}
 \ge \sum_j a_j b_j + \frac{s\tau(A)}2\sum_j b_j^2-o_C(1).       \tag{1}
$$
The error is uniform at fixed test and cap. Here and below $P_s$
of the empty set is zero.

**Why the support constraint survives.** In the linked proof the
polynomial approximants use fields
$Y_j(i)=s\sum_w A_{iw} e_j(U_w,Y_{<j}(w))/\sqrt N$ with independent
seeds at the vertices and the polynomial versions of $e_j$. For a
polynomial terminal approximation $r$, that proof evaluates the
expected quadratic score **before** clipping. Replace its final
clipping by projection onto $[-\delta_i,\delta_i]$ at each vertex.
In the limiting law the distance to this interval is bounded by
$|r-R|$. The squared distance is continuous off $U=\pm p$ and bounded
by $r^2$. Uniform one-vertex moment convergence, determinacy and
the fourth moment bound therefore give maximal coordinate $L^2$
cost at most $\|r-R\|_2+o(1)$. The diagonal inequality in §3 bounds
the resulting change of expected score by $O_C(\epsilon(2+\epsilon))$
in normalized units when this cost is at most $\epsilon$. Indeed apply
it to the difference and sum, then Cauchy–Schwarz in expectation.
Independent rounding on the retained coordinates preserves the
quadratic score in expectation. Thus the projected score in orientation
$s$ is at most $P_s(A[T])$. Take the size limit before removing the
polynomial errors, exactly as in the fixed orientation expansion.
This proves (1).

## 2. Splitting the randomness between the bit and the seed

Fix $0<v<1$, put
$$
 D(x)=\arcsin(1-v+x)-p\arcsin x,\quad 0\le x\le v,
 \qquad B(x)=(1-x^2)^{-1/2}.
$$
Then $D(0)>0$ and $D'(x)=B(1-v+x)-pB(x)$ is positive and increasing
because $B'$ increases on $[0,1)$. Choose $0<z<v$ with $zD'(z)<D(z)$.
We claim
$$
 \frac{\mathbb E P_s(A[T])}{(pN)^{3/2}}\ge
 F(p,v,z)+\frac{s v\sqrt p}{\pi}\tau(A)-o_C(1),\qquad
 F(p,v,z)=\frac2\pi\left(\sqrt{zD(z)}+\int_z^v\sqrt{D'(x)}\,dx\right).
                                                                    \tag{2}
$$

For a partition $0=x_0<\dots<x_k=v$ write $\ell_j=\sqrt{x_j-x_{j-1}}$.
Use
$$
 R=\delta\,\operatorname{sgn}\left(\sqrt{1-v}\,g_0+\sum_j\ell_jZ_j\right),
 \quad f=R-\mathbb E_U R,\quad
 H_j=\mathbb E[f\mid U,Z_{<j}],\qquad H_0=0 .
$$
The squared norm $t_j=\mathbb E H_j^2$ for $j\ge1$ is the same-seed
product expectation of two terminals sharing the prefix, minus the
product expectation with independent seeds and the same shared prefix.
Suffixes are independent in both terms. The bit factors are $p,p^2$.
The normal sums have correlations $1-v+x_{j-1},x_{j-1}$ respectively.
By the planar Gaussian sign identity and regression,
$$
 t_j=(2p/\pi)D(x_{j-1}),\quad t_0=0,\qquad b_j=p\sqrt{2/\pi}\,\ell_j .
$$
The normalized increments $e_j=(H_j-H_{j-1})/\sqrt{t_j-t_{j-1}}$
are admissible. The tower property gives orthogonality and zero seed
mean, and $a_j=\sqrt{t_j-t_{j-1}}$. Also $\sum_j b_j^2=2p^2v/\pi$.

For clarity, use the partition argument of
[the terminal decision, §2](NOTE_2026-12-14_TERMINAL_REGION.md#2-the-base-functions-and-the-orthogonal-coordinate).
Write $d=D(z)/z$. Iterate $x_{j+1}=D(x_j)/d$ up to $x_J$ from zero,
append $z$ and then equal intervals to $v$. On $[0,z]$ the map is
increasing with $\sup_{[0,z]}D'/d<1$. It fixes $z$, so the iterates increase to $z$.
For $1\le j\le J$ we have $t_j=(2p/\pi)d x_j$. Thus the initial sum
of $a_j b_j/p^{3/2}$ tends to $(2/\pi)\sqrt{zD(z)}$.
After $z$, omit the first equal interval and all other nonnegative
transition terms. Each subsequent interval of length $h$ contributes
$2h/\pi$ times the square root of the **preceding** interval's
average derivative. These sums approach the required integral from
the left on compact subintervals of $[z,v)$. Let the endpoint tend to
$v$, using $\sqrt{D'(x)}\le(v-x)^{-1/4}$. For each tolerance fix the
finite test first, then apply (1) at large $N$. This gives (2).

One more admissible pair of coefficients is
$$
                    F=K\sqrt{1-p},\qquad v=1.                       \tag{3}
$$
Indeed take $v\uparrow1$ and choose $z\downarrow0$ satisfying the
strict condition, possible by $D(0)>0$ at each step. On each compact
subinterval of $(0,1)$ the integrand tends to
$\sqrt{1-p}(1-x^2)^{-1/4}$. Positivity allows exhaustion from inside.
The uniform bound $|\tau(A)|\le2C$ follows by testing each row of $A$
in the continuous cube. The value of $K$ uses the
[split integral certificate, (8)](NOTE_2026-12-15_ITERATED_LOWER_TAIL.md#4-choosing-the-updates).

## 3. An exponential lower tail

At fixed $p$ let $(F,v)$ be any pair from (2) or (3). For each
$\epsilon>0$ and all large $N$, a Bernoulli sample $S$ of density $p$
satisfies the following bounds with positive $c$ depending only on
the fixed parameters, including $C$ in the second line.
$$
\begin{aligned}
 \Pr\{\Phi(A[S])/(pN)^{3/2}\le F-\epsilon\}
     &\le e^{-cN} &&\text{for every host},\\
 \Pr\{P_s(A[S])/(pN)^{3/2}\le
 F+s v\sqrt p\,\tau(A)/\pi-\epsilon\}
     &\le e^{-cN} &&\text{if }\Phi(A)\le C N^{3/2}.                \tag{4}
\end{aligned}
$$

**Proof.** Failure would give a sequence on which the indicated
event has probability $\exp(-o(N))$. Draw $S$ conditionally on that
event. Its relative entropy $I$ from the product law is minus the
log probability, hence $o(N)$. Generate its bits in order using fresh
uniform random variables and the successive conditional probabilities
$p_i$. Threshold the same uniforms at $p$ to give an ordinary product
sample $T$. If $d_i$ is the unconditional probability of a mismatch
at $i$ in this coupling, then
$$
 \sum_i d_i^2=\sum_i(\mathbb E|p_i-p|)^2
 \le\sum_i\mathbb E(p_i-p)^2\le I/2.
$$
The last inequality is the entropy chain rule and the binary entropy
bound, obtained by the second derivative $1/[x(1-x)]\ge4$ of binary
relative entropy with reference $p$.

Remove the deterministic set of indices where $d_i>\eta$ with
$\eta=((1+I)/N)^{1/4}$. The remaining set $G$ has $M=N-o(N)$
vertices. Write $W=A[G]$ and $X$ for the functional in the event,
either $\Phi$ or $P_s$. By the
[diagonal inequality, (1)](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost)
there is a nonnegative diagonal $D_*$ with $D_*\succeq\pm W$ and
trace $b\le8\Phi(W)$. In particular
$|x^TWy|\le\sqrt{x^TD_*x}\sqrt{y^TD_*y}$ by diagonal conjugation
and regularization.

Take an optimizing spin $x$ on $T\cap G$, zero elsewhere in $G$,
and set to zero the coordinates outside $S$, obtaining $y$.
The loss in either orientation is at most
$\sqrt{b(x-y)^TD_*(x-y)}$ by factoring the quadratic difference.
Here $\mathbb E[(x-y)^TD_*(x-y)]\le b\eta$ even for spins depending
on the sample. Extend by zeros and round, which also proves monotonicity
of $X$ under enlarging the set. It follows that
$$
 \mathbb E X(A[S])\ \ge\
 \mathbb E X(A[T\cap G])-8\sqrt\eta\,\Phi(W).                      \tag{5}
$$

In the absolute case, testing a fixed maximizing spin of $W$ gives
$\mathbb E\Phi(A[T\cap G])\ge p^2\Phi(W)$. Since the conditional
event bounds the left side of (5) by $O(N^{3/2})$, we get
$\Phi(W)=O_p(N^{3/2})$. This is where we dispense with a host cap.
In the oriented case monotonicity already bounds $\Phi(W)$, and
$\tau(W)=\tau(A)+o(1)$. Indeed removing one vertex $i$ from a current
principal matrix $B_0$ changes the trace of its cube by
$3(B_0^3)_{ii}$, of magnitude at most $6\Phi(A)$ by testing its
$i$th row. Sum over $o(N)$ vertices and use $M/N\to1$.

Thus the error in (5) is $o(N^{3/2})$. Apply (2) or (3) to $W$
and its ordinary product sample $T\cap G$. In the absolute case
choose the sign giving a nonnegative triangle term. In the oriented
case keep the prescribed sign. Either lower bound contradicts the
conditional event with fixed slack $\epsilon$. This proves (4).

**Fixed size.** For $t/N\to p$ the probability of exactly $t$
inclusions is at least $\exp[-N\,\mathrm{kl}(t/N\Vert p)]/(N+1)$.
Indeed $t$ is a mode at parameter $t/N$, and the likelihood ratio
is constant on that layer. The cost of conditioning is $\exp(o(N))$.
Slightly decrease $\epsilon$ in (4) to absorb the normalization
change from $pN$ to $t$. Both conclusions now hold for a uniform
$t$-set with a possibly smaller positive exponent.

In the absolute case the same threshold applies uniformly to all
$t\le pN$. First choose a uniform intermediate host of order
$\lceil t/p\rceil\le N$, then a uniform $t$-set inside it. The
conditional bound is uniform in that host and gives $\exp(-ct)$.
For $t=o(N)$, choose a small **fixed** $p$ in (3) for each desired
threshold below $K$ and apply this argument. No test whose depth
depends on $N$ is required.

## 4. Constants and the comparison between orders

The [integer calculation](../scripts/masked_fields.py) gives the
following strict lower bounds on $F(p,v,z)-b v\sqrt p/\pi$.
The choices are witnesses, with no optimality claim.

| $p$ | $v$ | $z$ | $b$ | Lower bound |
| ---: | ---: | ---: | ---: | ---: |
| 0.500 | 0.857 | 0.590 | 0 | 0.5715 |
| 0.750 | 0.710 | 0.560 | 0 | 0.5030 |
| 0.763 | 0.703 | 0.555 | 0 | 0.50005 |
| 0.580 | 0.764 | 0.570 | 0.236 | 0.5020 |

Use $2^{17}$ intervals for each sum. Bound $D(z)$ from below by
integrating $B$ from zero to $1-v$ and $D'$ from zero to $z$ with
uniform left sums. Compare this with an upper bound on $zD'(z)$.
For the final integral, use left sums on the increasing integrand
$\sqrt{D'}$ with nodes $v-(v-z)(j/2^{17})^4$ in reverse index
order. Each radical is rounded outwards by integer square roots at
scale $10^{12}$, rounding a subtracted quantity up. The common
numerator is positive. Use $\pi<355/113$ as in the split integral
certificate. The third row and the fixed size argument give the
first claim of this note. The exponent is unspecified.

For an order-$N$ minimizer $A$ the bounds for a fixed sign in (4)
hold together outside the union of two exceptional events. The
complement of $S$ scores at least $m_{N-t}$ in some orientation.
Optimize on $S$ in that orientation and reverse all spins there
if needed to make the cross term favorable. Therefore as $t/N\to p$
with $0<p<1$,
$$
 \frac{m_N-m_{N-t}}{t^{3/2}}
 \ \ge\ \max_{|S|=t}\frac{\min_s P_s(A[S])}{t^{3/2}}
 \ \ge\ F-\frac{v\sqrt p}{\pi}|\tau(A)|-o(1).                     \tag{6}
$$
For example, with the additional
[terminal decision draft, §1](NOTE_2026-12-14_TERMINAL_REGION.md#1-input-and-claim)
and the [reviewed upper bound](../CORE.md), minimizers have
$|\tau(A)|\le(0.5-0.4552)/0.19+o(1)<0.236$ eventually.
The fourth row then gives coefficient $0.5020$ for $t/N\to0.58$.
The other rows concern the absolute score and do not pay for a
prescribed sign.

For $t=o(N)$ fix any small $p>0$. Inside the minimizer choose a
principal host of order $M=\lceil t/p\rceil$ with score at most
$C_0 M^{3/2}$ by the
[uniform sampling bound, (16)](NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md#6-a-uniform-comparison-across-orders).
Here $C_0$ is independent of $p$, since $\Phi(A)\le N^{3/2}$.
The intermediate host has triangle parameter at most $2C_0$ in
magnitude. Apply (3) and the oriented fixed size bound there to
find a $t$-set with both normalized scores at least
$K\sqrt{1-p}-2C_0\sqrt p/\pi-o(1)$. Use that set in the original
host in the first inequality of (6), then let $p$ decrease to zero.
This proves the second claim.

**Stopping point.** The comparison uses only the ability to make
the cross term nonnegative. When $t=o(N)$ the ratio of $t^{3/2}$
to the needed scale $t\sqrt N$ tends to zero. A continuation along
this route would have to recover a contribution on that larger scale
while preserving the complementary score. The
[one-vertex comparison](../GOAL.md#one-deletion-that-would-suffice)
is another sufficient route. Neither follows from the sampling bound.
