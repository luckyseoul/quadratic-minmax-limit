# A smaller exceptional set when edge noise is sparse

16 December 2026. Analytic draft for independent review.

With the notation and hypotheses of [the two-row proof](NOTE_2026-12-16_COMMON_COORDINATES.md),
for $n\ge6$, $0\lt q\le1/2$ and $D\ge0$,
$$
 \Pr\{\text{two contenders differ on a specified spin product}\}
     \le \frac{C(D+1)}{\sqrt n\,q},\qquad
             \mathbb E b_D\le C(D+1)\frac{\sqrt n}{q}.                \tag{1}
$$
Here $b_D$ is the fewest vertices to discard for **all** spins of
deficit at most $D$ to agree up to reversal on the remaining set.
This improves the factor $q^{-3/2}$ for any fixed template and no
score cap. The proof below gives a common set even for growing
$D=o(\sqrt n\,q)$ if $nq^2\to\infty$. For deficit below four,
[the earlier bound for the size of the set](NOTE_2026-12-15_SPIN_AGREEMENT.md#2-a-common-restriction-including-the-two-orientations)
is still stronger in $q$.

## 1. An independent sparse row at small amplitude

Let $m=n-2$. Take the old board $B_0$ with independent flips of
rate $q$, a fixed orientation $s$, and
$f(x)=sQ_{B_0}(x)+V(x)$ for even $V$ independent of $B_0$ with
$\|V\|_\infty\le C_0m$. Let $a_i$ independently take values
$1,-1,0$ with probabilities $p/2,p/2,1-p$, independent of $f$.
For $c=5/4$ we claim
$$
 \mathbb E[\max_x(f(x)+c\,a\cdot x)-\max_x f(x)]
     \le C_{C_0}\big(\sqrt{mp}+p\sqrt{m/q}\big).                      \tag{2}
$$
We give details because both the short length of the edge process
and a uniform constant strictly above one in the amplitude matter.

Condition first on $f$ and the number $k$ of nonzero entries, so the
support is a uniform $k$-subset. At $k=0$ the increase vanishes.
For $1\le k\le m/2$ set $R=2^{22}$, $d(x)=\max f-f(x)$ and
$$
 Z_x=2\sum_{l=1}^{Rk}\eta_l x_{I_l}x_{J_l},\qquad
 W=\mathbb E\max_x(Z_x-d(x)).
$$
Use independent uniform ordered pairs in $[m]^2$ and independent
fair signs. In particular $W\ge0$. We first prove
$$
             \mathbb E_a\max_x(c\,a\cdot x-d(x))\le W+C\sqrt k         \tag{3}
$$
for this conditional law.

**Inside a ball.** The chance $\rho$ to see at least $k$ different
first indices among the $Rk$ samples is at least $0.99$. The mean
waiting time for that many is at most $2k$, since before then the
success probability is at least $1/2$. Apply Markov. On success
keep just the first occurrence of each of the first $k$ distinct
indices. Drop all other terms by conditional Jensen. On failure
drop all terms. Given success the support is uniform by permutation
symmetry. The retained signs and second indices remain independent.
Give failure a fresh copy of that support, signs and second indices.
Averaging over the success indicator inside the maximum gives
$$
 W\ge\mathbb E\max_x\left(2\rho\sum_{i\in K}\eta_i x_i x_{J_i}
                                  -d(x)\right)
$$
where $K$ is a uniform $k$-subset.

For $S$ contained in a Hamming ball of radius $m/8$, each pair
$x,y\in S$ agrees on at least $3m/4$ coordinates. For one index
$i\in K$ and arbitrary fixed scores $v_x$ on $S$,
$$
 \mathbb E_\eta\max_{x\in S}(v_x+t\eta x_i)
     =\tfrac12\max_{x,y\in S}(v_x+v_y+t|x_i-y_i|)
$$
for $t\ge0$. Using $x_i x_{J_i}$ on the left with $t=2\rho$,
then taking the expectation over $J_i$ inside the maximum on the
right for a lower bound, dominates the display at $t=7/5$,
since $2\rho(3/4)\ge7/5$. Replace all $k$ terms conditionally,
one at a time. With $\theta=c/(7/5)=25/28$ we get
$$
       \mathbb E_a\max_{x\in S}(c\,a\cdot x-d(x))
                  \le\theta W-(1-\theta)\min_{x\in S}d(x).            \tag{4}
$$

**Between balls.** Choose centers of least remaining deficit,
removing after each choice both radius-$m/8$ balls around the center
and its reversal. This partitions the cube into pieces $S_j,-S_j$
with common least deficit $d_j$. If $2\le j\le\lfloor e^k\rfloor$,
$$
                         W+d_j\ge80\sqrt{k\log j}.                  \tag{5}
$$
Indeed each two of the first $j$ centers have different products on
a random ordered pair with probability at least $7/32$. As in
[the full-row comparison (4)](NOTE_2026-12-15_EDGE_ROW_COMPARISON.md#counting-the-balls-with-small-deficit),
the chance some two differ on fewer than $Rk/10$ tests is at most
$e^{2k}\exp(-2Rk(7/32-1/10)^2)\le1/2$. Conditional on separation,
their product vectors have squared distance at least $H=2Rk/5$.
Apply [the separated sign estimate (10)](NOTE_2026-12-15_NOISY_EXTENSION.md#4-a-sharper-test-on-separated-contenders).
The factor two in $Z$ cancels the probability factor $1/2$, giving
$W+d_j\ge\min(H/64,\sqrt{H\log j/256})$. For the stated $R$ this
last bound is at least $80\sqrt{k\log j}$.

Expose the $k$ signed indices in random order. Two choices for the
next index and sign can be coupled by transposing the indices in
the remaining list, with the same future signs. The maximum on a
piece changes by at most $4c=5$ since at most two terms change.
Thus its conditional-expectation martingale has conditional ranges
of length at most five. The log moment bound for a centered variable
of range five is $25t^2/8$ by integrating the tilted variance.
The tail above its mean at $v$ is at most $\exp(-2v^2/(25k))$.
By (4) and (5) that mean is below $W$ by at least
$(3/28)80\sqrt{k\log j}$ for $j$ up to $\lfloor e^k\rfloor$,
including $j=1$ with zero lower bound. For larger $j$ the maximum
on the piece is pointwise at most $ck-d_j\le W$, using (5) at
$\lfloor e^k\rfloor$ and $\log\lfloor e^k\rfloor\ge k/2$.
Thus the union tail at $W+z$ for $z\gt0$ is bounded by
$2e^{-2z^2/(25k)}\sum_{j\ge1}j^{-5}$. Integration proves (3).

**Cost of the tests.** Average over the old board. The [potential
estimate](NOTE_2026-12-16_COMMON_COORDINATES.md#1-a-row-in-the-presence-of-a-potential)
bounds the mean increase at test $l+1$ by
$O_{C_0}(1/\sqrt{mq}+l/m^2+1/m)$ after conditioning on all earlier
tests. Summing for $l\lt Rk$ gives $O_{C_0}(k/\sqrt{mq})$, since
$R$ is absolute and $k\le m$. When $k\gt m/2$, round the zero
coordinates to independent fair signs by convexity. The full-row
result with amplitude $c$ costs $O_{C_0}(\sqrt{m/q})$, also
$O_{C_0}(k/\sqrt{mq})$ in this range. Average over $k$ with
$\mathbb E k=mp$ and $\mathbb E\sqrt k\le\sqrt{mp}$ to get (2).

## 2. Two independent sparse rows can cover a rare large jump

For $q\le1/4$ set $p=2\sqrt q$. A centered sign $Z=B-\mathbb E B$
from flipping a fixed sign at rate $q$ has magnitude $2(1-q)$
with probability $q$ and $2q$ otherwise. For every real convex $g$,
$$
           \mathbb E g((9/8)Z)\le\mathbb E g(c(a_1+a_2)),             \tag{6}
$$
where the two variables on the right are independent with the law
in (2). Indeed $Y=c(a_1+a_2)$ equals $2c$ with the sign of the rare
value of $Z$ with probability $p^2/4=q$. Condition on this event
or its complement. The two conditional means of $Y$ have the law
of $cZ/(1-q)$. This scale exceeds $9/8$. Use conditional Jensen,
then convexity along the ray of multiples of a centered variable.

Apply (6) entry by entry to both centered rows in
[the pinned pair representation](NOTE_2026-12-16_COMMON_COORDINATES.md#2-constrain-the-product-of-a-specified-pair).
Let $Z$ now be their signed sum, $f_0(x)=sQ_{B_0}(x)+w\cdot x$
and $M(t)=\max_x(f_0(x)+tZ\cdot x)$. The increase from $M(0)$
to $M(9/8)$ has expectation $O(\sqrt m)$ by four applications
of (2), since $p=2\sqrt q$. For each application, condition on the
previous independent rows. With the current linear field $v$, replace
$v\cdot x$ by $|v\cdot x|$. This preserves the current maximum by
reversal and dominates the score after adding the next row. The
even potential is independent of the board with norm at most
$(2+4c)m$. Using two smaller rows on a **shared** support would
invalidate this argument. At $q\gt1/4$ use the full-row bound
directly, which is already $O(\sqrt m)$ there.

For a maximizer $x_h$ at $t=1$, convexity gives
$Z\cdot x_h\le8(M(9/8)-M(1))$. Also $\mathbb E M(1)\ge\mathbb E M(0)$
and $Z\cdot x_h\ge Z\cdot x_0$ for a maximizer at zero independent of
$Z$. The latter linear form has second moment $8mq(1-q)$. Hence
$\mathbb E|Z\cdot x_h|=O(\sqrt m)$. Substituting this estimate for
(3) in [the two-row generator calculation](NOTE_2026-12-16_COMMON_COORDINATES.md#3-refresh-only-the-two-rows)
divides the resulting $O((D+1)\sqrt m)$ by $mq$, proving (1).
The probability cost of allowing both orientations is already
$O((D+1)/\sqrt{nq})$.

## 3. Remaining scale

The multiplier $9/8$ exceeds one. Rare entries may therefore have
magnitude above two. A single amplitude-two product test per active
coordinate cannot dominate these entries by the same convex comparison.
Getting $O(\sqrt{mq})$ in the last step would yield the stronger
$O((D+1)/\sqrt{nq})$ pair bound. That step remains open. At fixed
$q$ even this sharper bound would still leave deficits of order
$\sqrt n$ outside the range of sublinear exceptional sets.
