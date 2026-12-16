# Counting near-winners by exposing the edges they determine

16 December 2026. Analytic draft for independent review.

**Result.** Flip the edges of any complete signing independently at
a fixed rate $0\lt q\le1/2$. The logarithm of the **expected number**
of winning signed spins is $O_q(\log^2 n)$. At deficit $D=\sqrt n$
it is $O_q(n^{1/3}\log n)$. The estimates hold for every initial
board. In particular we can smooth the maximum by a log sum over
spins, even at a temperature growing as $n^{1/7}$, and pay
$o_q(\sqrt n/\log^2 n)$ per board. This error fits inside a
**single** [deletion comparison](../GOAL.md).

The [earlier dimension bound](NOTE_2026-12-15_NOISY_EXTENSION.md#3-how-many-spins-remain-near-the-maximum)
uses the cost of a new random row to bound the logarithm of the
count in expectation. The [entropy argument](NOTE_2026-12-15_NOISY_ENTROPY.md)
controls disagreements under a Gibbs law. Here we expose all edges
except those within a proposed set of freely prescribable coordinates.
At zero deficit, the outside scores then determine *every* inside sign
if every prescription is to win. Positive deficit allows a small ball
in the quadratic norm. This argument uses independence of the edges.
It gives no such estimate at $q=0$.

## 1. The probability that all prescriptions work

Let $B$ have independent upper triangular signs with both probabilities
at least $q$, a zero diagonal and symmetric lower triangle. Write
$Q_B(x)=\sum_{i\lt j}B_{ij}x_ix_j$ for spins $x\in\{\pm1\}^n$.
For $s=\pm1$ allow a fixed potential $U(s,x)$ independent of $B$.
For a random such potential condition on it throughout. Define
$$
 Y(s,x)=sQ_B(x)+U(s,x),\qquad F=\max_{s,x}Y(s,x),\qquad
 N_D=\#\{(s,x):Y(s,x)\ge F-D\},\qquad D\ge0.
$$
The two orientations will be counted separately. For a fixed $s$,
call a set $I$ of size $k$ shattered when **every** assignment $z$
on $I$ has an extension with that same $s$ scoring at least $F-D$.

Condition on all edges other than those internal to $I$. The best
extension score as a function of $z$ is
$$
                  s Q_b(z)+g(z),\qquad b=B[I],
$$
where $g$ is now fixed. Shattering implies that this function has
range of length at most $D$. If no internal assignment works the
conditional probability is zero. Otherwise fix an assignment $b_0$
that works, using only the conditioning data. For every other
successful $b$, the difference has range of length at most $2D$.
Its uniform spin average is zero. Thus, with $\Phi(C)=\max_z|Q_C(z)|$,
$$
                         \Phi(b-b_0)\le 2D.                          \tag{1}
$$
In particular at $D=0$ each coefficient is determined by multiplying
by $z_i z_j$ and averaging. The conditional probability is at most
$(1-q)^{\binom{k}{2}}$.

For $k\ge2$ and $\sqrt q\, k^{3/2}\gt100D$ we claim the general bound
$$
          \Pr(I\text{ shattered for }s)
          \le 2^k\exp(-q k^2/96).                                    \tag{2}
$$
For any symmetric zero-diagonal $C$, and an independent fair spin $w$,
$$
              4\Phi(C)\ge\mathbb E_w\|Cw\|_1
                     \ge\frac1{\sqrt3}\sum_i\|C_{i,*}\|_2.            \tag{3}
$$
Indeed $u^TCw=2[Q_C((u+w)/2)-Q_C((u-w)/2)]$. The quadratic stays
between its extreme cube values on the full box by multilinearity.
Choose $u$ as the signs of $Cw$. For each row the second moment of
the linear form is the squared length and its fourth moment is at
most three times the fourth power of the length, by expansion.
Use $\mathbb E X^2\le(\mathbb E|X|)^{2/3}(\mathbb E X^4)^{1/3}$.

Split $I$ into sets of sizes $l=\lfloor k/2\rfloor$ and $r=k-l$.
For each of the $l$ rows, count the differences between $b$ and
$b_0$ on its $r$ cross edges. These row counts are independent, each
dominating a binomial with parameters $r,q$. The chance of a count
below $qr/2$ is at most $e^{-qr/8}$ by applying Markov to $2^{-X}$
and using $(1-q/2)^r\le e^{-qr/2}$. Except on an event of probability
at most $2^l e^{-qrl/16}$, at least $l/2$ of the rows have length
at least $2\sqrt{qr/2}$ in $b-b_0$. On this event of large row lengths,
$$
 \Phi(b-b_0)\ge (l/4)\sqrt{qr/6}\ge\frac{\sqrt q\, k^{3/2}}{12\sqrt{12}}
 \gt 2D .
$$
This contradicts (1). Use $l\ge k/3$ and $r\ge k/2$ to get (2).

## 2. Count the sets, then the spins

For any family of binary vectors its cardinality is at most the
number of sets it shatters. To see this, split into the two slices
at the last coordinate. Their union and intersection on the remaining
coordinates have cardinalities adding to the original count. Every
set shattered by the union is shattered in the original family.
Every set shattered by the intersection can also be prescribed with
the last coordinate added. Induct starting with zero coordinates,
where the empty family shatters nothing.

Apply this separately for each $s$ and take expectations. Write
$L_n=\log(2en)$ and
$$
 k_0=\left\lceil 192 L_n/q+(100 D/\sqrt q)^{2/3}\right\rceil .
$$
For $k\gt k_0$, the sum of (2) over all $k$-sets is at most
$\exp(-kL_n)$ since $\binom nk 2^k\le e^{kL_n}$. The tail sums
to less than one. For $k\le k_0$, the sum of the numbers of sets
is at most $(n+1)^{k_0}$ by listing their elements in order and
padding with a sentinel. Consequently
$$
 \begin{aligned}
 \mathbb E N_D
    &\le 2\left(1+(n+1)^{k_0}\right),\\
 \log\mathbb E N_D
    &\le a+bD^{2/3},\qquad
 a=\log4+(1+192 L_n/q)L_n,\quad
 b=100^{2/3}L_n q^{-1/3}.                                           \tag{4}
 \end{aligned}
$$
No selection of a random winning spin or its distribution is required.
The proof covers a single fixed orientation as well. At $D=0$ the
sharper direct upper bound is
$2\sum_{k=0}^n\binom nk(1-q)^{\binom{k}{2}}$.

## 3. Smoothing at the scale of one deletion

For $T\gt0$ define the unnormalized log sum
$F_T=T\log\sum_{s,x}\exp(Y(s,x)/T)$. Then
$$
 \begin{aligned}
 0\le\mathbb E(F_T-F)
 &\le T\log\mathbb E\sum_{s,x}e^{-(F-Y(s,x))/T}\\
 &=T\log\int_0^\infty \mathbb E N_D\,e^{-D/T}\,\frac{dD}T\\
 &\le T(a+\log2)+\frac{16}{27} b^3 T^3 .                            \tag{5}
 \end{aligned}
$$
The equality integrates from each actual deficit to infinity.
For the last step maximize $bD^{2/3}-D/(2T)$ at
$D=(4bT/3)^3$ and integrate the remaining exponential. This gives
$O((T\log^2(2n)+T^3\log^3(2n))/q)$ uniformly. A log of a **uniform
average** over spins differs from $F_T$ by $(n+1)T\log 2$, which
must be restored before applying (5).

Set $U=0$ and let $B$ be the independent flips of $A$.
Write $P_q(A)=\mathbb E F$ and $P_{q,T}(A)=\mathbb E F_T$, and use
$M_q(n)$ and $M_{q,T}(n)$ for the respective minima over all order-$n$
templates. If $\epsilon(n,q,T)$ denotes the right side of (5), then
$$
        0\le M_{q,T}(n)-M_q(n)\le\epsilon(n,q,T).                    \tag{6}
$$
For fixed $q$ and $T=n^{1/7}$ the error is
$o_q(\sqrt n/\log^2 n)$ both at $n$ and at $n-1$ using that same
$T$. The bound also applies on a deterministic restriction or an
edited survivor chosen before the noise. In particular for **any**
such order-$(n-1)$ template $C$, if $A$ minimizes $P_{q,T}$,
$$
 M_q(n)-M_q(n-1)
 \ge P_{q,T}(A)-P_{q,T}(C)-\epsilon(n,q,T).                         \tag{7}
$$
Only the error at the larger order is needed, since
$M_q(n-1)\le P_{q,T}(C)$. The smooth minimizer can be selected
separately at each $n$.

**Remaining comparison.** It would suffice for arbitrarily small
fixed $q$ to obtain a saving in (7) of at least
$3P_{q,T}(A)/(2n)-O_q(\sqrt n/\log^2 n)$ for all sufficiently large
$n$. Apply [the summable error argument](../GOAL.md) to $M_q$.
The smoothing estimate proves no lower bound on this saving.
It removes the cost of smoothing the hard maximum at this scale.
