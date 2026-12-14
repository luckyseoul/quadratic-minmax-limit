# A symmetric upper bound from directed shuffles

14 December 2026. Research draft for independent review. The original
limit remains open. Write $\Phi(A)=\max_{x\in\{\pm1\}^N}|x^TAx|/2$
for symmetric zero-diagonal complete signings, $\alpha_N=\min_A
\Phi(A)/N^{3/2}$ and $H=\limsup_N\alpha_N$.

**Theorem.**
$$
                            H<0.499886.                              \tag{1}
$$

We use the orthogonal shuffle and fixed-depth orbit counts from
[December 12](NOTE_2026-12-12_STRICT_UPPER.md) and the smoothed
entropy argument from [December 13](NOTE_2026-12-13_GAUSSIAN_SHUFFLE_BOUND.md).
The earlier symmetric estimate was $H\le0.499999$.

Each vertex pair chooses to send or receive. Give each group of
pairs one outgoing piece per neighbor it sends to. Pool the arrivals
and shuffle them together at each receiving group. This has two
advantages. The complementary support of a receiving vector is known
from the sending vector. Also, edges between different pairs in a
group contribute only when some pairs send and others receive. We use a single
exponential sum for both effects. Its bound is uniform over all
spins, including those with energy concentrated on very few branches.

## 1. A complete signing

Take $K=2^{10}=1024$, $g=2K+1=2049$. Orient the complete graph on
$g$ groups so each group sends to the next $K$ cyclically. Each group
has $L$ pairs of vertices. Write $M=gL$ and $N=2M$. At a pair use
$$
        a_i=(x_{i1}+x_{i2})/2,\qquad b_i=(x_{i1}-x_{i2})/2 .
$$
The pair $(a_i,b_i)$ runs bijectively through $(\pm1,0),(0,\pm1)$.
Let $p_u$ be the nonzero fraction of $a$ in group $u$. Put
$\bar p=g^{-1}\sum_u p_u$, $v=g^{-1}\sum_u p_u(1-p_u)$.

Here is an orthogonal map $R$ on $M$ coordinates from the sending
side to the receiving side. A split uses a uniform signed permutation
followed by the normalized sums and differences of corresponding
positions in the two halves. All random choices are independent.

* In each group split to depth 10. Send one of the $K$ resulting
  pieces to each outgoing neighbor in a fixed order.
* In each receiving group concatenate the $K$ arrivals into a vector
  of length $L$. Apply the December 12 shuffle of depth $k$, comprising
  $k$ further levels of splits followed at each leaf by a fresh uniform
  signed permutation and an orthogonal matrix of order $m=L/2^k$.
  We will take $k\ge10$ fixed, then $m$ large.
* Apply a final independent uniform permutation within each receiving
  group.

Use $m=q+1$ with $q\equiv1\bmod4$ prime and the normalized conference
leaves of [December 12, §2](NOTE_2026-12-12_STRICT_UPPER.md#2-nearly-flat-entries-and-a-small-corner).
The block of $R$ from $u$ to $w$ is zero unless $u\to w$.
In each routed piece before the receiving shuffle the $L/K$
coordinates have disjoint supports of size $K$ partitioning their
source group. At a given receiver all $L$ of these supports are
therefore disjoint. They stay disjoint within each receiving leaf
before the conference matrix, now of size $K2^k$ per coordinate,
partitioning the $KL$ eligible source positions. Thus each eligible
entry is zero or $\pm1/\sqrt{K(L-2^k)}$. In the eligible rectangles
there are $K2^k$ zeros per row and per column. Indeed each input
column visits $K$ receivers, one coordinate in each of their $2^k$
leaves, giving one zero per leaf. Fill the eligible zeros with $+1$
and replace the other eligible entries by their signs. This matrix
$B$ satisfies
$$
 \left\|B/\sqrt{KL}-R\right\|_{\rm op}
 \le 1-\sqrt{1-2^k/L}+K2^k/\sqrt{KL}=o(1)                           \tag{2}
$$
by the row and column sum estimate at fixed depth. Ineligible entries
stay zero.

For a pair $i$ sending to a pair $j$ in another group use the
$2\times2$ block $B_{ji}(1,1)^T(1,-1)$ from vertices of $i$ (rows)
to vertices of $j$ (columns). Use its transpose for the reverse block.
Inside each group choose an orientation on the pairs as below.
Give each directed edge between pairs an independent fair sign $\xi$.
Use the same block rule with $\xi$ in the chosen direction. Assign
a positive edge inside each pair. This completes the signing $A$.
In particular
$$
 \tfrac12 x^TAx = 4 b^T B a + 4S(a,b) + E,\qquad
 S(a,b)=\sum_{\text{internal }i\to j}\xi_{ij}a_i b_j,\quad |E|\le M .
                                                                    \tag{3}
$$

Use a fixed orientation inside each group with directed cut counts
within $O(L^{3/2})$ of half the cut size for every cut. Such
orientations exist since with independent fair directions a prescribed
directed cut count is binomial with at most $L^2/4$ trials. Apply
Hoeffding and a union bound over the $g2^L$ choices. Fix these
orientations before drawing the signs. For every $(a,b)$ the number
of nonzero summands in $S$ is at most $MLv/2+O(M\sqrt L)$. The
internal signs remain independent of the shuffles and of one another.

Let $\tau=157/4$. Define the exponential sum
$$
 Z=\sum_{a,b}\exp\left(-\tau\|Ra-b\|^2+
                         \frac{2\tau}{\sqrt{KL}}S(a,b)\right),       \tag{4}
$$
over all the complementary ternary pairs above. Since the change
$b\mapsto-b$ negates both main terms of (3), $\|a\|^2+\|b\|^2=M$
and $R$ is orthogonal, the exponent is
$-\tau M+2\tau(b^T R a+S/\sqrt{KL})$. By (2) and (3) we have
$$
 \frac{\Phi(A)}{N^{3/2}}\le
   \sqrt{\frac{2K}{g}}\left(\frac12+\frac{\log Z}{2\tau M}\right)+o(1).
                                                                    \tag{5}
$$
The internal signs in each summand cost at most
$\exp[M(\tau^2 v/K+o(1))]$ in expectation, by $\cosh u\le e^{u^2/2}$.
The rest of the proof saves this cost using the support information.

## 2. A bound at the receiving shuffle

Write $I_s(P)=I(X;\sqrt s X+G)$ in nats for $X\sim P$ and independent
standard normal $G$. We use
$$
 s=289/25,\quad t=391/10,\quad \tau-t=3/20,\quad \epsilon=10^{-6}.
$$
For $0<c,b'\le1$, $c+2b'=13/5$, define
$$
 f(z)=c e^{-t z^2}+b'\left(e^{-t(z-1)^2}+e^{-t(z+1)^2}\right).
$$
The letters $c,b'$ are scalar weights. They can vary by group.

**Gaussian estimate.** For $z\in\mathbb R$, $a\ge0$,
$$
       \mathbb E f(z+\sqrt a G)\le e^\epsilon(1+s a)^{-1/2}.         \tag{6}
$$
Indeed put $y=1+2ta$ and $A_0=s/(2t)$. After multiplication by
$\sqrt{1+sa}$ the left side is
$\sqrt{A_0+(1-A_0)/y}$ times the weighted sum of the three
exponentials with parameter $t/y$. The three distances in increasing
order are at least $0,1/2,1$. To upper bound the sum one may assign
weights $1,1,3/5$ in that order. If $1\le y\le3/2$ and the nearest
distance is at most $1/5$, the two others are at least $4/5$, giving
an upper bound $1+2\exp(-32t/75)<1+\epsilon$. Otherwise in that
range even $1/5,1/2,1$ give a sum below one. For $y\ge3/2$ use
$e^{-u}\le1/(1+u)$. With $D=(y+t/4)(y+t)$ it suffices that
$$
 yD^2-(A_0 y+1-A_0)
       [D+y(y+t)+(3/5)y(y+t/4)]^2\ge0.
$$
All six coefficients in powers of $y-3/2$ are positive, as verified
by the [rational checks](../tests/test_directed_shuffles.py).

**Shuffle estimate.** Let $Q$ be the receiving shuffle on $L=2^k m$
positions of one group, with arbitrary fixed orthogonal leaves.
Given any $\eta>0$, for all sufficiently large fixed $k$ and then
all sufficiently large $m$, for any fixed input $z$ with coordinates
in the finite alphabet
$\{j/\sqrt K:j\in\mathbb Z,\ |j|\le K\}$,
$$
 \mathbb E_Q\prod_{\ell=1}^L f((Qz)_\ell)
     \le \exp\big(L[\epsilon+\eta-I_s(P_z)]\big),                    \tag{7}
$$
where $P_z$ is the empirical law with each coordinate given a fresh
fair sign. This is uniform in $z$, the weights and the leaves.

We give details of (7) to explain the use of exponential weights in
place of a distance event in [the smoothed argument, §§2–3](NOTE_2026-12-13_GAUSSIAN_SHUFFLE_BOUND.md).
At every node use the same symmetrized empirical law $P$. For a
split from paired inputs $(X,Y)$ to normalized sum and difference
$(U,V)$ record the joint empirical type. Put
$$
 a_v=D_{\rm KL}(P_{XY}\Vert P\otimes P),\qquad
 b_v=D_{\rm KL}(P_{UV}\Vert P_1\otimes P_2)
$$
with $P_1,P_2$ the symmetrized child laws. Let $F_j$ sum the level
averages of $a_v/2$ over the first $j$ splits, and $I_{s,j}$ be the
average of $I_s(P)$ at level $j$. The prefix probability of the types
is at most $\exp(-LF_j+O_k(\log L))$, by the signed orbit count.
Adding independent normal noise of variance $1/s$ to the inputs
preserves the two independent noises under rotation. Comparing the
entropy sums before and after, and using data processing on $a_v$,
gives
$$
 F_j+I_{s,j}\ \text{nondecreasing},\qquad
 \sum_{i<k}\mathbb E_{|v|=i} b_{v,s}/2
       \le F_k+\tfrac12\log(1+sK).                                 \tag{8}
$$
Here $b_{v,s}$ uses the smoothed laws. In detail the increment of
$I_{s,j}$ is the level average of $(b_{v,s}-a_{v,s})/2$, and the
level mean of second moments is at most $K$.

Suppose (7) fails at increasing depths for arbitrarily large $m$.
At each fixed depth choose $m$ so large that the type count, polynomial
in $L$ at fixed depth, and the orbit errors cost $o(1)$ after taking
logarithms and dividing by $L$ along this sequence. Some full type
record contributes at least the putative violating exponent minus
$o(1)$ in those units. Since $f\le3$ and
$I_s(P_z)\le\frac12\log(1+sK)$, the prefix bound gives $F_k=O(1)$
on these records. At any cut $j<k$ keep the prefix, drop all
subsequent type constraints and expose the shuffles **below** this
level. The fresh permutations and signs at the cut give a product
law $\mu$ of uniform signed orbits. What remains is a block diagonal
orthogonal map $W$ on the nodes.

For a node law $P$ write $X_R=X\mathbf1_{\{|X|\le R\}}$,
$\pi_R=\Pr(|X|>R)$, $d_P=\mathbb E X_R^2+\lambda^2$, for $\lambda>0$.
Let
$$
 E(P)=H_2(\pi_R)+D_{\rm KL}\big(\mathcal L(X_R+\lambda G)
                                     \Vert N(0,d_P)\big)
$$
with binary entropy $H_2$. The logarithm of the expectation of
$\prod_\ell f((WZ)_\ell)$ for $Z\sim\mu$, divided by $L$, is at most
$$
 \epsilon+t\lambda^2-
 \mathbb E_{|v|=j}\{\tfrac12\log(1+s d_{P_v})-E(P_v)\}
       +O_k(\log L/L).                                              \tag{9}
$$

To see this, tilt $\mu$ by the product, obtaining $\nu$. The log
expectation is the expectation under $\nu$ of the sum of the logs
minus $D_{\rm KL}(\nu\Vert\mu)$. Against the product of independent
node marginals the latter divergence increases by $O_k(\log L)$,
by the polynomial inverse probability of each orbit. Record the
tail vector $S=Z-Z_R$ and add fresh independent normal noise to obtain
$Y=Z_R+\lambda G$ coordinatewise. By data processing and the chain
rule the divergence dominates that of $Y$ conditional on $S$, averaged
under the tilted law. Replace this conditional product reference by
independent $N(0,d_P)$ at the respective nodes at cost at most
$\sum_v |v|_{\rm len}E(P_v)$, where $|v|_{\rm len}$ counts positions.
Indeed the conditional densities in the reference are dominated by
the unconditional smoothed density divided by the probability of
the given tail flag. On a tail the clipped value is zero regardless
of the exact magnitude. The flag counts are fixed. The log ratio of
the unconditional smoothed density to the Gaussian is even, so its
sum in expectation over the fresh noise depends only on the fixed
absolute histogram. This proves the cost also for the tilted law.

Under this Gaussian reference, given $S$, $W(Y+S)$ has independent
Gaussian coordinates of variances $d_P$ and arbitrary means. Apply
the entropy inequality with test function $\sum_\ell\log f$ after
this map and use (6). Under $\nu$ the added noise decreases the
expected sum of logs by at most $t\lambda^2 L$, since $\log f(z)+t z^2$
is convex (a log sum of exponentials of affine functions). These
bounds give (9).

Finally choose a level $j<k$ with the average of $a_v+b_{v,s}$ tending
to zero, possible by (8). The average in braces in (9) is at least
$I_{s,j}-o(1)$ in the successive limits of increasing depths and
then $R\to\infty$, at each fixed $\lambda>0$. We spell out the
compactness justification.

* Among laws of second moment at most $C$ with both costs tending
  to zero, any weak subsequential limit is Gaussian, allowing zero
  variance. Indeed the unsmoothed paired inputs become independent
  with the same symmetric law by Pinsker. The smoothed outputs become
  independent too. Deconvolving the Gaussian shows independence of
  the unsmoothed sum and difference. The common characteristic function
  obeys $\psi(2u)=\psi(u)^4$, hence is Gaussian by iteration towards
  zero and the second moment bound.
* At fixed $R>0$ the clipping points have zero mass for such a limit.
  Clipped moments and probabilities converge. Both smoothed entropies
  are continuous here. The smoothed densities are uniformly bounded
  and converge pointwise. A tail of mass $u$ contributes at most
  $-u\log u+(u/2)\log(2\pi e C'/u)$ to differential entropy by
  conditioning and the moment bound, with negative part also controlled
  by the density bound. For Gaussian limits of variance $w\le C$,
  as $R\to\infty$, $E(P)\to0$ and the log term tends to
  $\frac12\log(1+s(w+\lambda^2))\ge I_s(P)$, uniformly by compactness.
  This argument tolerates loss of second moment in the weak limit.
* The bounded-moment nodes with costs above any fixed positive threshold
  have vanishing proportion. For moment $w>C$ use
  $I_s(P)+E(P)\le\frac12\log(1+s w)+\log2+\frac12\log(1+w/\lambda^2)$
  and average moment at most $K$. The tail of this bound vanishes
  uniformly as $C\to\infty$.

Thus one may first fix small $\lambda$, then large $C,R$ and finally
take the depths large. Combining (9) with the prefix cost and
$F_j+I_{s,j}\ge I_s(P_z)$ contradicts the fixed excess $\eta$ as
$\lambda\downarrow0$. This proves (7).

## 3. Counting the sending and receiving choices together

Fix $a$, so that all supports of $b$ are fixed. First set aside
$(\tau-t)\|Ra-b\|^2$, which is at least
$$
           2(\tau-t)M(\bar p-1/2)^2                                \tag{10}
$$
by the reverse triangle inequality and
$(\sqrt{\bar p}+\sqrt{1-\bar p})^2\le2$.

Conditional on all maps before the final permutations, in a group
of sending fraction $p$ write $w$ for the output before that last
permutation. The expectation over this permutation of the sum over
its allowed $b$ of $e^{-t\|\operatorname{perm}(w)-b\|^2}$ is
$$
  \le \binom{L}{pL}^{-1} c^{-pL}(b')^{-(1-p)L}
                     \prod_{i=1}^L f(w_i).                         \tag{11}
$$
Indeed the zero set of the transported target is uniform among
the $pL$-sets, and the signs on the complement are summed freely.
Expand the product and keep only the terms with $pL$ zero targets.
One may choose $c,b'$ separately for each $p$.

The histogram feeding each receiving shuffle is the equal mixture of
the $K$ routed histograms it receives. Conditional on the sending
splits, apply (7) in each group. The average of $I_s$ on these input
laws is at least the average on the routed pieces by concavity in
the input law (entropy of the noisy output minus a constant).
All pieces have equal length and each is used once. Sum over the
polynomially many type records for the depth-10 sending splits.
Their prefix costs and (8) show that, including both stages,
$$
 \mathbb E\prod_{u,i} f_u(w_{ui})\le
   \exp\left(M\left[\epsilon+\eta+o(1)-
            \frac1g\sum_u I_s(P_{p_u})\right]\right),              \tag{12}
$$
where $P_p$ gives mass $1-p$ to zero and $p/2$ to each sign. Here
the $o(1)$ is uniform as $m\to\infty$ at the chosen fixed depth.
No independence of the different pieces from one sender is required.

There are $\binom{L}{pL}2^{pL}$ choices of $a$ at this support size,
cancelling the binomial denominator in (11). Write
$J_s(p)=I(\mathbf1_{\{X\ne0\}};\sqrt s X+G)$ under $P_p$.
The chain rule gives
$$
 p\log2-I_s(P_p)=-J_s(p)+p h_s,\qquad
 h_s=H(\sigma\mid\sqrt s\,\sigma+G)
   \le \sqrt{\frac{\pi}{2s}}\,e^{-s/2}<0.00114=:h                   \tag{13}
$$
for a fair sign $\sigma$. Indeed
$h_s=\mathbb E\log(1+\exp(-2s-2\sqrt s G))$.
In the integral put $z=s+\sqrt s G$, discard $e^{-z^2/(2s)}$ and
use $\int_{\mathbb R}e^z\log(1+e^{-2z})\,dz=\pi$ by parts.

We use the following scalar inequality for every $0\le p\le1$,
with admissible weights depending on $p$,
$$
        J_s(p)+p\log c+(1-p)\log b'\ge
                        \frac{\tau^2}{K}p(1-p).                    \tag{14}
$$
The next section gives a rational certificate. Combining (10)–(14)
and the internal sign average in §1, with only $(L+1)^g$ possible
support sizes, gives
$$
 \frac{\log\mathbb E Z}{M}\le
    \epsilon+\eta+o(1)+\max_{r\in[0,1]}
       \{rh-2(\tau-t)(r-1/2)^2\}
 \le\epsilon+\eta+o(1)+\frac h2+\frac{h^2}{8(\tau-t)}.              \tag{15}
$$
There are choices with $Z\le\mathbb E Z$. Apply (5). At fixed
depth the orders $2g2^k(q+1)$ have consecutive ratios tending to
one by the prime number theorem in the fixed progression. Restrict
from the next such order as in [CORE §5](../CORE.md). Letting
$\eta\downarrow0$ proves
$$
 H\le\sqrt{2048/2049}\left(\tfrac12+
    \frac{\epsilon+h/2+h^2/(8(\tau-t))}{2\tau}\right)<0.499886 .     \tag{16}
$$
In particular the choice of $k$ need not be effective for (1).

## 4. Rational certificate for the one-dimensional inequality

The [exact checks](../tests/test_directed_shuffles.py) use only
rational arithmetic for (6), (13), (14) and (16). We give the
procedure so that the finite calculation can be reproduced separately.

Quantize $|\sqrt s X+G|$ using positive cutoffs $j/4$, $1\le j\le20$.
Let $Q_0,Q_1$ be the bin probabilities conditional on $X=0$ and
$|X|=1$, respectively. Their cumulative probabilities at $u$ are
$2\Phi_0(u)-1$ and $\Phi_0(u-17/5)-\Phi_0(-u-17/5)$, where $\Phi_0$
is the standard normal distribution function. Data processing yields
$$
 J_s(p)\ge J(p):=H((1-p)Q_0+pQ_1)-(1-p)H(Q_0)-pH(Q_1).
$$
$J$ is concave on $[0,1]$. On each interval $[i/100,(i+1)/100]$
choose $c$ by projecting $13(i+1/2)/500$ onto $[3/5,1]$, and take
$b'=(13/5-c)/2$. Use the chord through lower bounds for $J$ at the
endpoints, zero exactly at $0,1$. Use lower bounds for both logs
(taking $\log1=0$). Subtract the right side of (14). The resulting
convex quadratic has nonnegative minimum on each interval, checking
also its vertex whenever internal. This verifies the continuum claim.

The normal CDF bounds integrate the even and odd Taylor bounds for
$e^{-x^2/2}$ through terms 200 and 201, reflecting negative arguments.
The checker bounds $\pi$ by the alternating arctangent formula and
bounds logarithms by the series for $2\operatorname{arctanh}$ on
$[0,1/3]$ with a geometric tail. Bin probabilities are enclosed
before taking entropies. For $0<l\le x\le u\le1$ it suffices to use
$l\log(1/u)\le-x\log x\le u\log(1/l)$.

**Scope.** This gives a construction for the upper endpoint. It
does not preserve an arbitrary low-score source, identify a limit or
prove convergence. The directed edges specify which group sends to
which other group. This is distinct from reversing half of each cut
in a prescribed old signing in the [September orientation identity](NOTE_2026-09-02_ORIENTATION_STRUCTURE_AUDIT.md).
The [November pair identity](NOTE_2026-11-15_RANDOM_MATCHING_CRYSTALS.md#5-the-symmetric-side-why-it-does-not-transfer)
explains inheritance in the two-group construction. Here every pair
has both roles available and the internal edges depend on the same
support choice. The [affine comparison](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md)
remains a separate approach to comparing different orders.
