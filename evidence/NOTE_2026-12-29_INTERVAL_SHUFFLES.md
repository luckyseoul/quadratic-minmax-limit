# A strict gap for fractional packing at every fixed width

29 December 2026. Analytic draft for independent review. The order
of limits matters.

For a complete symmetric signing $A$ of order $N$ with zero diagonal,
write $Q_A(x)=x^TAx/2$. Let $W_w(A)$ be the larger oriented value
of the [allocation program](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#3-the-finite-linear-program)
at width $w$, and put $M_w(N)=\min_A W_w(A)$.

**Theorem.** For every fixed positive integer $w$,
$$
                  \limsup_{N\to\infty} M_w(N)/N^{3/2}<1/2.          \tag{1}
$$
Already at $w=1$ this includes arbitrary fractional packings of
principal subsets. More precisely, for arbitrarily large fixed $K$
specified below we obtain boards on a sequence of orders with
successive ratios tending to one, satisfying
$$
 2|Q_A(x)|\le(1-1/(8K))\sqrt N\,\|x\|^2
                  \qquad(x\in\{-1,0,1\}^N).                       \tag{2}
$$
We also give the correction for general coefficients in §6.
The constants in (1) may shrink with $w$. In particular (1) alone
does not bound $\limsup_N\min_A W_*(A)/N^{3/2}$ strictly below
one half, where $W_*=\sup_w W_w$. It does not decide convergence.

The [directed construction](NOTE_2026-12-14_DIRECTED_SHUFFLES.md)
used complementary sending and receiving supports. In (2) both
may be zero or both may have magnitude $1/2$. We give the internal
edges to the **sending** coordinates alone, and insert a permutation
pool between two stages of sending. This implements an intermediate
mixing idea in the [15 December exploratory record](../RESEARCH_LOG.md).
Its role is to charge a sender with a large outgoing stream even if
the stream can concentrate further. The new comparison is between
the number of streams mixed and the total receiving capacity of
their common destinations.

## 1. A complete signing with intermediate pools

Let $K=2^{4h}$, $D=2^{3h}$, $B=2^h$, so $K=DB$.
Use $g=2K+1$ groups indexed cyclically. Each contains $L$ vertex
pairs. Put $M=gL$, $N=2M$. As in the directed construction write
$$
        a_i=(x_{i1}+x_{i2})/2,\qquad b_i=(x_{i1}-x_{i2})/2 .
$$
The squared norms sum to $\|x\|^2/2$. Each group sends to its next
$K$ neighbors. We define an orthogonal map $R$ of order $M$ from
$a$ to the receiving positions. Every split applies an independent
uniform signed permutation of all coordinates at that node, followed
by normalized pair sums and differences into two equal pieces.

1. In each group $u$ split to $D$ streams of length $L/D$. Assign
   stream $j$, $0\le j<D$, to the interval of $B$ destinations
   starting at $u+1+jB$.
2. For each possible starting point $v$, concatenate its $D$ streams
   from the distinct senders $v-1-jB$. Split these $L$ coordinates
   to $B$ pieces of length $L/B$, one for each destination of this
   interval. In particular the first permutation mixes the entire
   pool.
3. Each destination receives $B$ pieces. Concatenate and apply the
   [receiving shuffle](NOTE_2026-12-14_DIRECTED_SHUFFLES.md#2-a-bound-at-the-receiving-shuffle)
   of fixed depth $k\ge4h$ to these $L$ coordinates, with independent
   choices. Use the normalized conference leaves of
   [12 December, §2](NOTE_2026-12-12_STRICT_UPPER.md#2-nearly-flat-entries-and-a-small-corner),
   with $L=2^k m$, $m=q+1$ and $q$ a prime congruent to 1 modulo 4.

Every eligible sender and destination have exactly one common
route. In one stream the supports of its coordinates partition
the sender into sets of size $D$. In each piece from a pool the
supports partition its $D$ senders into sets of size $K$, since
each split preserves a partition in each child. At a destination
these sets therefore partition all $KL$ eligible positions.
The proof of [(2) in the directed construction](NOTE_2026-12-14_DIRECTED_SHUFFLES.md#1-a-complete-signing)
now applies. The eligible entries have magnitude
$1/\sqrt{K(L-2^k)}$ except for $K2^k$ zeros per row and per column.
Let $C$ take their signs with eligible zeros filled by $+1$ and
ineligible entries zero. Then
$$
                     \|C/\sqrt{KL}-R\|_{\rm op}=o_L(1).            \tag{3}
$$
Here and below first choose $K$, then the receiving depth, then
let $m$ grow. The error holds on all vectors in relative norm.

Between groups use the block $C_{ji}(1,1)^T(1,-1)$ from sending
pair $i$ to receiving pair $j$ and its transpose in reverse.
Within each group use the block $\xi_{ij}(1,1)^T(1,1)$ for distinct
pairs $i<j$, with independent fair signs independent of all shuffles.
Write $\Xi$ for their symmetric matrix with diagonal zero, block
diagonal over groups. Inside each pair assign the positive edge. Thus
$$
 Q_A(x)=4 b^T C a+4S(a)+E,\qquad S(a)=\tfrac12a^T\Xi a,\qquad
 |E|\le\|x\|^2/2 .                                                  \tag{4}
$$
For an orientation $\sigma=\pm1$ put $d=\|Ra-\sigma b\|^2$ and
$T=\|a\|^2+\|b\|^2$. Then
$$
 \sigma Q_A(x)/(2\sqrt{KL})\le
      (1+o_L(1))T-d+2\sigma S(a)/\sqrt{KL}.                         \tag{5}
$$
The target in units of $T$ is $\sqrt{1+1/(2K)}$.

## 2. What the receiving estimate counts

For now allow **arbitrary** $a,b$ in $\mathcal A^M$,
$\mathcal A=\{0,\pm1/2,\pm1\}$. In group $u$ put
$p_u=\|a_u\|^2/L$. We use the smoothed information
$I_s(P)=I(X;\sqrt s X+G)$ for $X\sim P$ and independent standard
normal $G$. All logarithms are natural. Fix the width $w$ and use
$$
       s=10^8\,4^w\log K,\qquad t=25s/2,\qquad
       \tau=2t,\qquad \lambda=400\tau .
$$
The large constants simplify tail estimates. Only sufficiently large
$K$ are used.

For $f(z)=\sum_{b\in\mathcal A}\exp(-t(z-b)^2)$,
$$
 \mathbb E f(z+\sqrt r G)\le \exp(K^{-30})(1+sr)^{-1/2}
                       \qquad(r\ge0,\ z\in\mathbb R).              \tag{6}
$$
Indeed, writing $y=1+2tr$, the nearest term costs at most $1/\sqrt y$
and the others at most $e^{-t/(16y)}/\sqrt y$ each. At $1\le y\le2$
use $4e^{-t/32}<K^{-30}$. For $y\ge2$ use
$(1+4e^{-b/y})^2\le1+24y/(y+b)\le25y/(y+24)$ with $b=t/16\ge50$.
The last fraction is $y/(1+sr)$.

We invoke [the proof of the receiving estimate (7)](NOTE_2026-12-14_DIRECTED_SHUFFLES.md#2-a-bound-at-the-receiving-shuffle).
For every sufficiently large fixed $K$, choose $k$ so large that,
for the final
receiving shuffle $Q$ of each group and any fixed arrival $z$,
$$
 \mathbb E_Q\prod_i f((Qz)_i)\le
         \exp\left[L\left(2K^{-30}-I_s(P_z)\right)\right],         \tag{7}
$$
where $P_z$ samples a uniform coordinate and multiplies by a fresh
fair sign. The proof there requires a fixed finite bounded
input alphabet, the translated Gaussian bound, a finite upper bound
on $f$ and convexity of $\log f(x)+tx^2$. These hold here since the
arrivals are half-integer multiples of $1/\sqrt K$ bounded by
$\sqrt K$, (6) holds, $f\le5$ and the convex function is a log sum
of exponentials of affine functions. Thus the same orbit and smoothing
argument applies with both errors at most $K^{-30}$ apiece.
The left side is the expected sum over **all** receivers in the
alphabet weighted by the exponential of minus $t$ times the squared
error. This applies to either orientation by symmetry of the alphabet.

## 3. The two costs retained before the receivers

Record the absolute input histogram in each group and the joint
type of each signed pair in all splits **before** stage 3. There
are only polynomially many records in $L$ for fixed $K$. At a split
write $P$ for the symmetrized parent law and $P_1,P_2$ for its
symmetrized output laws. If $X,Y$ are the two input coordinates
of a uniform pair after the signed permutation, use
$$
 f_v=D_{\rm KL}(\mathcal L(X,Y)\Vert P\otimes P).
$$
Use $b_{v,s}$ for the relative entropy of the rotated pair against
$P_1\otimes P_2$ **after** adding independent Gaussian noise of
variance $1/s$ to both coordinates on both sides. In a sending
tree of group $u$ put
$$
      J_u=\sum_{v\ {\rm internal}}2^{-\operatorname{depth}(v)-1}b_{v,s}.
$$
For its stream $j$ let $P_{uj}$ be its symmetrized law. For a pool
$v$ let $\bar P_v$ be the equal mixture of the $D$ arriving laws.
Write $P^{(s)}$ for convolution with $N(0,1/s)$. Define
$$
 H_{uj}=D_{\rm KL}\left(P_{uj}^{(s)}\Vert\bar P_{u+1+jB}^{(s)}\right),
 \qquad
 \mathcal C=\sum_u J_u+D^{-1}\sum_{u,j}H_{uj}.                      \tag{8}
$$

For a fixed record $\mathcal R$, the expected sum of $e^{-td}$
over $a,b\in\mathcal A^M$ giving that record satisfies
$$
 \mathbb E\sum_{a,b:\mathcal R}e^{-td}
 \le\exp\left\{L\left(3gK^{-30}-\mathcal C\right)+O_K(\log L)\right\}.
                                                                        \tag{9}
$$
To verify this, the number of possible inputs in a group is at
most $\exp(L H(P_u))$, with $H$ discrete entropy and $P_u$ the
symmetrized input law. At a split of length $2l$ the signed orbit
count gives probability at most $\exp(-l f_v+O_K(\log L))$
for its type, conditionally on previous ones. The smoothed identity
[(8) in the directed proof](NOTE_2026-12-14_DIRECTED_SHUFFLES.md#2-a-bound-at-the-receiving-shuffle)
gives
$$
 l f_v+l I_s(P_1)+l I_s(P_2)
                 \ge 2l I_s(P)+l b_{v,s}.
$$
Indeed rotation preserves the Gaussian noise, and smoothing can
only lower the input relative entropy. At a pool of streams the
increase in the sum of length times $I_s$ is exactly
$(L/D)\sum H_{uj}$ over its streams, by the entropy of a mixture.
Use just nonnegativity at the final concatenations. Telescoping
and (7) give (9), since $H(P_u)-I_s(P_u)\le K^{-30}$ for large $K$.
For this last inequality, estimate the symbol from its noisy value
by nearest neighbor. Its error probability is at most $2e^{-s/32}$,
so the conditional entropy is at most the binary entropy of that
bound plus $2e^{-s/32}\log4$.

## 4. An energetic sender pays for a large stream

For any fixed $c_0>0$ and sufficiently large $K$, we claim that
for every realized record and match
$$
 \sum_{u:p_u\ge c_0/\tau} p_u^{10}
              \le C_0 D\,(\mathcal C+d/L) .                         \tag{10}
$$
The constant can be absolute, with the cutoff for $K$ depending
on $c_0$. Here $d$ is for this match, not an expectation.

### 4.1. Within one sending tree

Write $p'=p_u\ge c_0/\tau$. We couple the **noisy** streams
directly, adapting [13 December, §4.3](NOTE_2026-12-13_GAUSSIAN_SHUFFLE_BOUND.md#43-ternary-inputs-with-0796le-rle106).
At a split add independent $N(0,1/s)$ noise to the empirical input
pair and randomize it by interchange and simultaneous sign reversal.
Both input marginals equal the smoothed symmetrized parent law.
These randomizations give independent sign flips of the two outputs.
Their marginals are the two smoothed child laws, and their mutual
information is at most $b_{v,s}$ by convexity and symmetry.
Starting with the noisy root, draw the second **noisy** input
conditionally on the current first noisy input, independently at
distinct nodes given the current generation. Descend on both outputs.
The first input is exactly the normalized sum of the outputs. Thus
the final stream variables $V_j$ have laws $P_{uj}^{(s)}$ and
$$
 \sum_j V_j/\sqrt D\sim P_u^{(s)},\qquad
 D_{\rm KL}\left(\mathcal L((V_j)_j)\Vert
           \bigotimes_j P_{uj}^{(s)}\right)
       \le\sum_v b_{v,s}\le D J_u .                                \tag{11}
$$
Indeed applying independent kernels to the different coordinates
cannot increase divergence against independent copies of their
marginals. Replacing the product of output pair laws by the product
of all output marginals then adds just the sum of the within-pair
mutual informations. The largest reciprocal weight in $J_u$ is $D$.

We show that either $D J_u\ge c(p')^{10}$ or some stream has
$$
              m_j=D^{-1}\mathbb E_{P_{uj}} Z^2\ge c p'             \tag{12}
$$
for an absolute $c>0$. Use the product law in (11), and let $Y_j$
be independent with laws $P_{uj}$ scaled by $1/\sqrt D$, **before**
noise. Each is symmetric, $|Y_j|\le1$, $\sum_j m_j=p'$ by energy
conservation. The noisy sum under that product law is distributed
as $\sum_jY_j+G/\sqrt s$ with $G$ independent standard normal.
If $D J_u<c(p')^{10}$, expectations of tests of absolute value at
most one differ from the noisy root by at most $\sqrt{2c}(p')^5$
by Pinsker. Test with $\cos(4\pi x)$ and cancel the common Gaussian
factor, which exceeds $1/2$ for large $K$. Since $P_u$ is supported
on half-integers,
$$
              \prod_j \mathbb E\cos(4\pi Y_j)
                    \ge 1-2\sqrt{2c}(p')^5 .                      \tag{13}
$$
If some factor is nonpositive, $1-\cos z\le z^2/2$ gives
$m_j\ge1/(8\pi^2)$, enough. Otherwise, summing one minus the
factors and using the negative log of their product shows
$$
             \sum_j\mathbb E[Y_j^2\,\mathbf1_{\{|Y_j|\le1/4\}}]
                     \le C\sqrt c\,(p')^5.
$$
Here $1-\cos(4\pi y)\ge32y^2$ on this interval. Choose $c$ small.
For $r_j=\Pr(Y_j>1/4)$ it follows that $\sum_j r_j\ge p'/4$.
If $m_j<c p'$ for all $j$, then $r_j\le16c p'$. Greedily form
five disjoint lists of indices with $\sum r_j\ge p'/40$ in each,
using at most $p'/20$ per list. This is possible for sufficiently
small $c$.

In each list the probability of at least one such positive jump
is at least $1-e^{-p'/40}$. To avoid conditioning the other terms
on absence of a positive jump, reveal the first **absolute** jump
larger than $1/4$ in each list, when present. The five existence
events are independent, and conditionally their selected signs
are independent and fair. All remaining terms together with the
noise have a symmetric sum given these choices and positive signs.
Hence the product noisy sum exceeds $5/4$ with probability at
least $c_1(p')^5$ for an absolute $c_1>0$. The noisy root has
probability at most $e^{-s/32}$ of this event, since it starts
in $[-1,1]$. For $p'\ge c_0/\tau$ this contradicts the preceding
Pinsker bound on choosing $c$ sufficiently small and then $K$ large.
This proves the alternative.

### 4.2. Through a common interval

For every sender above the cutoff that does not already pay
$D J_u\ge c p_u^{10}$, choose one stream as in (12). At its pool
$v$, write $e_v$ for the total squared norm of the pooled vector
divided by $L$, so the smoothed mixture has second moment $e_v+1/s$.
The selected smoothed stream has probability at least $c_2p_u$
of magnitude exceeding $\sqrt{cDp_u/2}$ for an absolute $c_2>0$.
Indeed before noise its square is bounded by $D$ with mean at least
$cDp_u$, and noise agrees with its sign half the time.

If $e_v\le 4B$, the mixture has probability at most
$2(4B+1/s)/(cDp_u)$ of this event by Markov. Since
$B/D=K^{-1/2}$ and $p_u\ge c_0/\tau$, this is at most
$c_2p_u/2$ for large $K$. Thus $H_{uj}\ge c_3p_u^2$ by Pinsker,
enough in (10).

If $e_v>4B$, use the image under stages 2 and 3 of just this
pool's coordinate space. These image spaces are mutually
orthogonal, each supported on the $BL$ coordinates of its interval.
The projection of $\sigma b$ onto that space has norm at most
$\sqrt{BL}$, whereas the projection of $Ra$ has norm
$\sqrt{Le_v}$. Hence the sum of $e_v$ over these overloaded pools
is at most $4d/L$. In each pool $\sum_j m_j$ over its arriving
streams, with the sender included in each index, equals $e_v$.
Thus the sum of $p_u^{10}$ for senders selected here is at most
$4d/(cL)$. The three charges prove (10).

## 5. The score including the internal random signs

Consider the grid $\mathcal G_w=2^{-w}\mathbb Z\cap[-1,1]$. We
prove that with probability tending to one, for every
$x\in\mathcal G_w^N$ with nearest ternary vector $z$ (ties fixed),
$$
 \frac{2\sigma S(a_x)}{\sqrt{KL}}
 \le d_x+\frac3{100}E_x+\frac{T_x}{64K},\qquad
 E_x=\|x-z\|^2/2.                                                   \tag{14}
$$
Here $T_x,d_x,a_x,b_x$ denote the quantities from (5) for $x$,
and similarly for $z$. For a given $x$ put $p_u=\|a_{z,u}\|^2/L$
and $p_{x,u}=\|a_{x,u}\|^2/L$. We have
$$
 d_z\le2d_x+4E_x,\qquad
 \|a_z\|^2\le2T_x+2E_x,\qquad
 L\sum_u p_{x,u}^2\le8L\sum_u p_u^2+8E_x.                          \tag{15}
$$
The first uses $\|(R,-\sigma I)\|_{\rm op}=\sqrt2$. For the last
one $p_{x,u}\le2p_u+2E_{x,u}/L$ with $E_{x,u}\le L$.

We use $\lambda=400\tau$ in the exponential test. By (15),
$$
 d_x+0.03 E_x+T_x/(64K)\ge
      d_z/400+0.015 E_x+\|a_z\|^2/(256K)+T_x/(128K) .              \tag{16}
$$
Indeed the right consumes at most $0.005d_x$ and
$(0.025+1/(128K))E_x$, as well as the indicated $T_x$ budget,
for sufficiently large $K$. Conditional on all shuffles, the
logarithm of the moment generating function of the left side of
(14) with coefficient $\lambda$ is at most
$$
         \frac{\lambda^2 L}{K}\sum_u p_{x,u}^2
       \le\frac{8\lambda^2}{K}\left(L\sum_u p_u^2+E_x\right),       \tag{17}
$$
since $\log\cosh r\le r^2/2$ and
$\sum_{i<j\text{ in }u} a_i^2 a_j^2\le L^2 p_{x,u}^2/2$.

Apply the exponential bound for failure of (14), first with
$T_x\ge K^{-5}L$. In the negative exponent furnished by (16)
we can use $0.005\lambda E_x$ to cover the last term of (17)
since $\lambda/K\to0$ at fixed $w$. For each fixed $z$ the sum
over $x$ of the remaining $\exp(-0.01\lambda E_x)$ factors is
at most
$$
        (1+2^{w+1}e^{-0.005\lambda\,4^{-w}})^N
                   \le\exp(N K^{-30}) .                           \tag{18}
$$
This is the only sum over the fractional changes. We may now
sum over arbitrary $a_z,b_z\in\mathcal A^M$ since each original
pair is determined by these two symbols.

For $p_u<1/(4096\lambda)$, the term
$8\lambda^2 L p_u^2/K$ is covered by $\lambda Lp_u/(256K)$.
For larger $p_u$ use (10), with $c_0=1/(4096\cdot400)$.
Their combined cost is at most
$$
 C \lambda^{10}\frac D K (L\mathcal C+d_z)
                          \le \tfrac12 (L\mathcal C+d_z) .         \tag{19}
$$
Indeed $p_u^2\le(4096\lambda)^8p_u^{10}$ on that range, and
$D/K=K^{-1/4}$. The $d_z$ term is covered by the extra $t d_z$
in $\lambda d_z/400=2t d_z$. The bound (9) absorbs the
$L\mathcal C/2$ upon taking the shuffle expectation. Taking both
orientations and all polynomially many records, the probability
of any such failure is at most
$$
 \exp\left\{5gLK^{-30}-\lambda L/(128K^6)+O_K(\log L)\right\}
                          =o_L(1).                                \tag{20}
$$

For $0<T_x<K^{-5}L$, the support of $a_x$ has size at most
$4^{w+1}K^{-5}L$. With probability tending to one every principal
submatrix of each internal block of $\Xi$ on at most this many
positions has norm at most $\sqrt L/K$. To see this, for each
fixed unit vector $v$, $\Pr(|v^T\Xi v|>r)\le2e^{-r^2/4}$ by the
same hyperbolic cosine bound. For each support of size
$m'=\lceil4^{w+1}K^{-5}L\rceil$ use a $1/4$-net of the unit sphere
of size at most $9^{m'}$ by volume comparison. For a symmetric
matrix this controls the norm by twice the maximum absolute form
on the net by approximation of a maximizing unit vector.
At $r=\sqrt L/(2K)$ the union bound costs at most
$2g(9eL/m')^{m'}e^{-L/(16K^2)}=o_L(1)$ for large fixed $K$.
Consequently $2|S(a_x)|/\sqrt{KL}\le T_x/K^{3/2}$, sufficient.
The zero vector is automatic. This completes (14).

## 6. Spending a unit of Fourier coefficients

With a realization as above, (5) and (14) imply for all grid packets
$$
 2|Q_A(x)|\le 2\sqrt{KL}\left[
       (1+1/(64K)+o_L(1))\|x\|^2+0.03\|x-z\|^2\right] .           \tag{21}
$$
The normalization factor $2\sqrt{KL}/\sqrt N=(1+1/(2K))^{-1/2}$
gives (2) for all sufficiently large $L$.

For each vertex a unit is divided among odd Boolean functions of
$w$ independent signs. Their absolute first coefficients
$r_j=|\mathbb E f(\varepsilon)\varepsilon_j|$ are on the grid.
For $\ell=\sum_j r_j^2$ the
[first-level bound (6)](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#5-a-bound-uniform-in-the-number-of-arguments)
gives $\sum_j\operatorname{dist}(r_j,\{0,1\})^2\le15(1-\ell)$,
since rounding to the nearest entry can only improve on choosing
a single unit. Thus in the measure of packets, at each vertex the
integral of $x_i^2+0.03(x_i-z_i)^2$ is at most
$\ell+0.45(1-\ell)\le1$ averaged over its functions. Integrating
(21) proves
$$
                W_w(A)\le(1-1/(8K))N^{3/2}/2 .                    \tag{22}
$$
If some vertices are deleted, extend all packets by zeros in (21)
and sum just the retained vertex budgets. The same proof gives
$(1-1/(8K))n\sqrt N/2$ for the remaining $n$ vertices. The
prime number theorem in the fixed progression gives successive
ratios of $N$ tending to one, as in the directed construction.
Restriction from the next such order proves (1). $\square$

**Scope.** The estimates (18) and (19) compete. The present choice
of $\lambda$ covers all grid changes, and then (19) needs $K$
large depending on the width. Taking a supremum of the fixed-width
conclusions does not preserve a strict gap. Even the
[uniform compression bound](NOTE_2026-12-29_AFFINE_COMPRESSION.md)
would need its error smaller than the saving in (22).
