# Numerical upper bounds from signed shuffles

13 December 2026. Proof for independent review. The original
MathOverflow limit is OPEN.

For complete symmetric zero-diagonal signings let
$m_n=\min_A\max_{x\in\{\pm1\}^n}|x^TAx|/2$ and $\alpha_n=m_n/n^{3/2}$.
For unrestricted square sign matrices let
$F(n)=\min_B\max_{x,y\in\{\pm1\}^n}x^TBy$ with both signs chosen
independently.

**Theorem.** The following estimates hold over all orders.
$$
 \limsup_n\alpha_n\le 0.499999,\qquad
 \limsup_n F(n)/n^{3/2}\le 0.995 .                                  \tag{1}
$$

The [December 12 construction](NOTE_2026-12-12_STRICT_UPPER.md)
gave unspecified strict gaps. Here we keep its orthogonal transforms
and its conversion to symmetric signs. The new step is to bound the
distance to the target cube numerically, uniformly over the orthogonal
maps at the leaves. The bilinear estimate concerns the question in
[Dumitrescu, Section 5.3](https://arxiv.org/pdf/2412.16994#page=12).
It is independent of the symmetric estimate. Neither uses the December 13
lower bound. The depth and the first order where the construction works
remain nonexplicit.

## 1. The two distance estimates

Use the binary tree in Section 1 of the December 12 proof. For clarity,
at a node of even length apply a uniform signed permutation to the
whole vector, pair the first and second halves, and send the normalized
sums and differences to separate children. At depth $k$ apply a fresh
uniform signed permutation in each leaf followed by an arbitrary fixed
orthogonal map on that leaf. All shuffles are independent. Write $Q$
for the resulting orthogonal map on $L=2^k m$ coordinates, $m$ per leaf.

Put $\mathcal T=\{-1,0,1\}$, $\mathcal S=\{-1,1\}$ and
$$
 p=\|x\|^2/L,\quad q=\|y\|^2/L,\quad R=p+q,\quad d=\|Qx-y\|^2/L.
$$
For each of the next two assertions there exists a fixed $k$ such that
for every sufficiently large $m$ and every choice of leaf maps, some
shuffles give the asserted bound simultaneously for all indicated pairs.
The two assertions may use different depths.

* For $x,y\in\mathcal T^L$,
  $$
      d\ge D(R),\qquad D(R)=10^{-6}\big(5.1+25(R-1)\big).           \tag{2}
  $$
* For $x,y\in\mathcal S^L$, $d\ge 0.01$.

It is enough to exclude the following situation for each assertion.
For arbitrarily large fixed depths there are arbitrarily large $m$
and prescribed leaf maps such that every choice of shuffles admits
a violating pair. We work first at fixed depth letting $m\to\infty$,
then along such depths letting $k\to\infty$.

Throughout, entropy is in nats. $H$ denotes discrete entropy, $h$
differential entropy and $\mathrm{KL}$ relative entropy. All node
averages at a given level are uniform over its nodes.

## 2. What a violation would require

A node has a symmetric empirical law $P$ formed from the absolute
histogram by assigning fair signs. At a split let $(X,Y)$ have the
empirical joint law of the two inputs in each pair, and let
$U=(X+Y)/\sqrt2$, $V=(X-Y)/\sqrt2$. The symmetric averages of the
laws of $X,Y$ together give $P$. The child laws $P_1,P_2$ are the
symmetrizations of $U,V$. Write
$$
 f=2H(P)-H(X,Y),\qquad b=H(P_1)+H(P_2)-H(U,V).
$$
These are the relative entropies against $P\otimes P$ and $P_1\otimes P_2$
respectively. In particular both are nonnegative. Let $F_j,B_j$ be
the sums through levels $0,\ldots,j-1$ of the level averages of
$f/2,b/2$, respectively. Write $h_0=H(P_{\rm root})$. Then
$$
             \mathbb E_{|v|=j} H(P_v)=h_0+B_j-F_j.                 \tag{3}
$$
The alphabet at level $j$ lies in $2^{-j/2}\mathbb Z$ between
$\pm2^{j/2}$. The average second moment at each level is $p\le1$.

At fixed $k$ the joint types at all nodes, the two root support counts
and the two alphabets give only polynomially many choices in $L$. For
a violating pair, record these types and counts. Fix a record whose
probability of occurrence for at least one such pair is at least
inverse polynomial. Taking subsequences gives limiting types and $p,q$.
Below $d_*$ denotes the limit of the allowed squared error per coordinate,
either $D(R)$ or $0.01$. Necessarily $d_*\ge0$. By orthogonality,
$$
 |\sqrt p-\sqrt q|\le\sqrt{d_*},\qquad
 \mathbb E_{P_v} Z^2\le(1+\sqrt{2^j d_*})^2\quad (|v|=j).          \tag{4}
$$
Indeed the subvector of the target below that node has norm at most
$\sqrt{L/2^j}$, and the rest of the computation there is orthogonal.

For a fixed input the probability of the prescribed splits strictly
above level $j$ is at most $\exp(-L F_j+O_k(\log L))$, using the
empirical values before taking limits. This follows by dividing the
joint type count at each node by its input orbit size as in (5) of
the December 12 proof. There are at most $\exp(Lh_0)$ root inputs.
In particular $F_k\le h_0$ in the limit.

We will also use a bound at a cut through level $j$. Expose the
shuffles above the cut, then all shuffles **below** it, leaving the
signed permutations at level $j$ fresh. The remaining map after
those permutations is a fixed orthogonal map on each node. We can
drop every type constraint from level $j$ onwards when bounding the
probability of hitting the target within the allowed distance.
The prefix estimate still charges $F_j$. Thus, if the conditional
probability for every such hit is bounded by
$\exp(-L c_j+O_k(\log L))$, we must have
$$
                       F_j+c_j\le h_0                             \tag{5}
$$
in the limit. We next derive the required cost, with no count of
target vectors in (5).

## 3. Entropy at two noise levels

For a law $P$ write
$$
 I_s(P)=h(Z+G/\sqrt s)-h(G/\sqrt s),\qquad Z\sim P,
$$
where $G$ is an independent standard normal. This is nonnegative
and at most $\tfrac12\log(1+s\mathbb E Z^2)$. Let $I_{s,j}$ denote
its average at level $j$. Add independent Gaussian noise of variance
$1/s$ to the two inputs at a split. The rotation takes the noise to
independent noise of the same variance. The smoothed relative entropies
$f_s,b_s$ obey the same entropy identity as $f,b$ and are at most
$f,b$ by data processing. It follows that
$$
 F_j+I_{s,j}\ \text{is nondecreasing in }j,\qquad
 \sum_{j<k}\mathbb E_{|v|=j} b_s(v)/2
     \le\tfrac12\log(1+s)+h_0.                                   \tag{6}
$$
The second bound follows by telescoping and Jensen's inequality.

We need the following consequence for any fixed earlier depth $r$.
Use one of the following pairs $(s,t)$ according to the target alphabet.
$$
 \begin{array}{c|cc}
  \text{target}&s&t\\ \hline
  \mathcal T&64\cdot 2^r&9s/2\\
  \mathcal S&12&24
 \end{array}
$$
Along a sequence of the limiting trees of increasing depth with
violations we have
$$
             F_r+I_{s,r}\le h_0+t d_*+10^{-5}+o(1).              \tag{7}
$$
The error tends to zero as the depth grows. The key is that a typical
node at a suitable later level has an approximately Gaussian distribution
at fixed resolution. It may still carry appreciable energy on very few
coordinates. We account for those coordinates by allowing an arbitrary
translation of the target.

### 3.1. Distance to a translated alphabet

For either target $\mathcal A$ above, any real $z$ and $a\ge0$,
$$
 \mathbb E\exp\{-t\,\mathrm{dist}(z+\sqrt a G,\mathcal A)^2\}
          \le e^{10^{-5}}(1+s a)^{-1/2}.                         \tag{8}
$$
To see this, bound a maximum of exponential terms by the sum and
integrate each Gaussian. Put $y=1+2ta$. The nearest center costs at
most $1/\sqrt y$. Each other center is at distance at least $1/2$
for $\mathcal T$ or $1$ for $\mathcal S$. Thus the bound before
simplifying is $(1+c e^{-b/y})/\sqrt y$, with
$(c,b)=(2,t/4)$ or $(1,t)$. For $1\le y\le2$, $c e^{-b/y}<10^{-5}$.
For $y\ge2$ put $A=(1+c)^2=2t/s$. Then
$$
 (1+c e^{-b/y})^2\le1+(A-1)y/(y+b)
                \le Ay/(y+A-1),
$$
using $e^{-u}\le1/(1+u)$ and $b\ge 2A$. This proves (8).

### 3.2. A bound for one cut, including large coordinates

Fix $\lambda>0$ and a cutoff $M>0$. For a node law $P$ define
$$
 Z_M=Z\,\mathbf1_{\{|Z|\le M\}},\quad P_M=\mathcal L(Z_M),\quad
 a=\mathbb E Z_M^2+\lambda^2,\qquad \pi_M=\Pr(|Z|> M).
$$
Use $H_2$ for binary entropy. Define the nonnegative quantity
$$
 E(P)=H_2(\pi_M)+\tfrac12\log(2\pi e a)-h(Z_M+\lambda G).
$$
The last difference is the relative entropy to the centered Gaussian
of variance $a$.

At level $j$, write $a_v$ for these variances. The cost usable in (5)
is
$$
 c_j=\mathbb E_{|v|=j}
       [\tfrac12\log(1+s a_v)-E(P_v)]
       -10^{-5}-t(d_*+\lambda^2).                                \tag{9}
$$

Here are details of the probability calculation. Work at finite $m$
with the empirical laws and finite error threshold. Let $W$ be the
block diagonal orthogonal map after the fresh shuffles. Under their
product law the vector $Z$ at the cut is uniform on the corresponding
product of absolute-histogram orbits. Condition on the event of a hit,
meaning $\mathrm{dist}(WZ,\mathcal A^L)^2\le Ld_*$, of probability
$P_{\rm hit}>0$. The relative entropy of this conditional law with
respect to independent draws from the symmetric node laws is
$$
                  -\log P_{\rm hit}+O_k(\log L).
$$
Indeed those independent draws give each orbit probability at least
inverse polynomial and are uniform on it.

In both laws record the tail vector $S=Z-Z_M$ coordinatewise and
generate $Y=Z_M+\lambda G$ with independent standard Gaussian vector
$G$. By data processing and the chain rule the preceding relative
entropy dominates the conditional relative entropy of $Y$ given $S$
against the independent reference given $S$, averaged under the hit.
In this conditional reference each coordinate density is bounded by
the unconditional smoothed density $g_v$ of $P_{v,M}$, divided by
$\pi_M$ on tail positions or $1-\pi_M$ elsewhere. On a tail position
the clipped coordinate is exactly zero regardless of its previous
magnitude. Only positive-probability cases need be used.

Replacing these densities by $g_v$ thus costs at most the sum of
the binary entropies over coordinates, because the tail counts are
fixed by the types. Replacing $g_v$ in turn by the centered Gaussian
density $\phi_{a_v}$ costs exactly the corresponding sum of
$\mathrm{KL}(g_v\Vert\phi_{a_v})$ in expectation. In fact
$\log(g_v/\phi_{a_v})$ is even, and after averaging the fresh noise
its sum depends only on the prescribed absolute histogram. Together
the two costs are $L\mathbb E_{|v|=j}E(P_v)$.

Under the resulting Gaussian reference, conditional on any $S$, the
coordinates of $W(Y+S)$ are independent Gaussians of variances $a_v$
and arbitrary means. Apply the entropy inequality
$\mathrm{KL}(\nu\Vert\mu)\ge\mathbb E_\nu f-\log\mathbb E_\mu e^f$
with $f=-t\,\mathrm{dist}(W(Y+S),\mathcal A^L)^2$ and use (8).
Under the conditional hit law the expected squared distance is at most
$L(d_*+\lambda^2)$ by testing the original nearest target before adding
noise. This gives $-\log P_{\rm hit}\ge Lc_j-O_k(\log L)$ as claimed.
All terms pass to limiting types at fixed depth since the alphabets
are fixed. The estimate is uniform in the later maps $W$.

### 3.3. A level with small entropy error

At each increasing depth choose $j\ge r$ with the level average of
$f+b_s$ tending to zero. This is possible by (6) and $F_k\le h_0$.
Among nodes with second moment bounded by a fixed $C$, any sequence
with $f+b_s\to0$ has a subsequence whose parent laws converge weakly
to a centered Gaussian, allowing variance zero.

Indeed the second moments give tightness. By Pinsker's inequality the
limiting unsmoothed inputs are independent with the same symmetric law.
The two rotated outputs with the added independent Gaussian noises
are independent by the same inequality applied to $b_s$. The Gaussian
characteristic functions never vanish, so the unsmoothed outputs are
independent too. If $\psi$ is the common input characteristic function,
independence of the sum and difference gives $\psi(2z)=\psi(z)^4$.
Iteration toward zero using the finite second moment proves the assertion.
The limiting variance can be smaller than the limit of the second moments.

For fixed $\lambda,M,C$, on this subsequence the clipped moments,
tail probabilities and smoothed clipped entropies converge, as do
$I_s(P)$ for the original laws. The limiting Gaussian has no mass
at $\pm M$. For entropy continuity, convolution gives uniformly
bounded densities converging pointwise. A set in the tails of mass
$u$ contributes at most
$-u\log u+(u/2)\log(2\pi e C'/u)$ to the entropy under a common
second moment bound $C'$, by the Gaussian entropy bound after
conditioning. The uniform density bound controls the negative part.
This also proves entropy continuity as $M$ increases.

For limiting Gaussians of variance $v\le C$, letting $M\to\infty$
gives $E(P)\to0$ and
$$
 \tfrac12\log(1+s a)\to\tfrac12\log(1+s(v+\lambda^2))
                            \ge I_s(P).
$$
These statements are uniform over $v\in[0,C]$ by compactness and
the same continuity argument. Therefore for large fixed $M$, all
nodes with bounded moment and sufficiently small $f+b_s$ obey
$\tfrac12\log(1+s a)-E(P)\ge I_s(P)-\varepsilon$.
Otherwise the subsequence just considered gives a contradiction.

The omitted nodes with moment at most $C$ have vanishing proportion
and bounded errors. Nodes with moment $w>C$ have proportion at most
$1/C$ and contribute uniformly little as $C\to\infty$ for fixed
$\lambda$, since
$$
 I_s(P)+E(P)\le
 \tfrac12\log(1+s w)+\log2+\tfrac12\log(1+w/\lambda^2)
$$
and the average of $w$ is at most one. Here the smoothed entropy is
at least that of the added noise by conditioning. Thus in (5), (9)
we can first fix $\lambda$, choose $C$ and $M$ large, and let the
depth grow. Applying (6) and finally letting $\lambda\downarrow0$
gives (7).

## 4. The first three splits force a cost

At a fixed early level $r$, the difference $H(P)-I_s(P)$ is the
conditional entropy of the input given its Gaussian observation.
Nearest-point decoding on an alphabet of spacing $\ell$ and size
at most $J$ gives an upper bound
$$
 H_2(e)+e\log(J-1),\qquad e=2\Pr(G\ge\ell\sqrt s/2),
$$
when $e\le1/2$, by recording the error indicator and, in case of
error, the correct symbol. For ternary inputs use $r=1,3$,
$\ell=2^{-r/2}$, $J\le17$, $s=64\cdot2^r$. The tail bound
$\Pr(G\ge z)\le e^{-z^2/2}/(z\sqrt{2\pi})$ gives $e<0.000068$.
The entropy loss is below $0.00092$. Thus (3) and (7) give, for
sufficiently large depths,
$$
 B_1\le0.001+576d_*,\qquad B_3\le0.001+2304d_* .                 \tag{10}
$$

### 4.1. Full sign inputs and targets

In the binary case the first split puts one nonzero entry of modulus
$\sqrt2$ on precisely one side of each pair. Let $a$ be the fraction
going left. The squared-distance bound against a full sign target
gives
$$
 (\sqrt a-\sqrt{1/2})^2+(\sqrt{1-a}-\sqrt{1/2})^2\le0.01 .
$$
Hence $|a-1/2|\le0.1$ by Cauchy–Schwarz on the differences of squares.
The nonzero indicators are complementary, so $B_1\ge H_2(a)/2>0.336$.
The alphabet after this split has spacing $\sqrt2$ and size three.
With $s=12$ the same tail bound gives $e<0.0163$, hence entropy loss
below $0.095$. But (7) and (3) give
$B_1\le0.095+24(0.01)+10^{-5}+o(1)$, a contradiction.
This proves the binary assertion.

### 4.2. Ternary inputs with $1.06\le R\le2$

By (4), $p\ge R/2-\sqrt{d_*}$ since $\sqrt p+\sqrt q\le2$.
At the root write $a_1,a_2$ for the two probabilities of an output
of modulus $\sqrt2$. Let $z$ be the probability of exactly one
nonzero input in the pair. Both outputs have modulus $1/\sqrt2$
on this event, and only then. The two extreme events are disjoint.
Consequently
$$
 a_1+a_2=p-z/2,\qquad
 b_{\rm root}\ge H_2(z),\qquad
 b_{\rm root}\ge-\log(1-a_1a_2)\ge a_1a_2.
$$
The last bound compares the disjointness event with its probability
under the product of the marginal laws. Also $z\le 2(1-p)$.

If $1.06\le R\le1.2$, then $d_*\le10.1\cdot10^{-6}$, and
$b_{\rm root}=2B_1<0.01364$ by (10). Thus $z<0.002$ using
$H_2(0.002)>0.01364$ and $p\ge R/2-0.0032$ to exclude the other
end. Each $a_i\le0.505$ by (4). For two numbers bounded by $c$,
their product is at least $c$ times their sum minus $c^2$. We obtain
$$
 b_{\rm root}\ge0.505(R/2-0.0042-0.505)>0.002+1152 D(R),
$$
where the strict inequality holds at $1.06$ and the left slope
is larger. This contradicts (10).

If $1.2\le R\le2$, then $d_*\le30.1\cdot10^{-6}$ and
$b_{\rm root}<0.03668$. Now $p\ge0.6-0.0055$, $z<0.007$ and
$a_i\le0.508$ by the same estimates. Hence
$b_{\rm root}\ge0.508(0.591-0.508)>0.03668$, again impossible.

### 4.3. Ternary inputs with $0.796\le R\le1.06$

Here $d_*\le6.6\cdot10^{-6}$ and $8B_3<0.13$ by (10). We use
the lattice relation between a root coordinate and eight descendants.
Put
$$
            g(x)=x+(1-x)\log(1-x),\qquad g(1)=1 .
$$
We will prove
$$
 8B_3\ge g(l)-0.074l,\qquad l=R/2-0.0027 .                       \tag{11}
$$

To couple the eight laws, symmetrize each input pair by random
interchange and simultaneous sign reversal. Both input marginals
then equal the parent law. The outputs have the prescribed symmetric
child laws and their joint relative entropy against the product of
those laws is at most the original $b$, by entropy concavity. Start
with a root sample, draw the symmetrized pair conditional on its first
input being that sample and pass its two outputs on. Repeat at each
child independently given its value, to depth three.

Let $Z_1,\ldots,Z_8$ be the resulting leaf variables. Their joint
relative entropy $J$ against the product of their own marginals
satisfies
$$
             J\le\sum_{|v|<3} b_v\le8B_3<0.13 .
$$
Indeed at each generation the input variables are recoverable from
the two outputs at their nodes, and the conditional draws at distinct
nodes are independent. The increase in the sum of marginal entropies
minus joint entropy equals the sum of the within-pair mutual
informations. The second inequality uses the weights in (3).

Write $T_i=Z_i/\sqrt8$. Each $T_i$ lies in
$\{-8,-7,\ldots,8\}/8$, their sum is the original root sample, and
$\sum_i\mathbb E T_i^2=p$. By (4) each second moment is at most
$(1+\sqrt{8d_*})^2/8<0.127$. Write
$$
 u_i=\Pr(|T_i|=1),\quad r_i=\Pr(T_i\notin\mathbb Z),\quad
 e=\sum_i u_i .
$$
The extreme events are mutually disjoint. An extreme child forces
both inputs to its split to be of maximal possible magnitude and its
sibling to be zero. Two extreme descendants would therefore force
both children at their first common ancestor to be maximal, which
is impossible.

Each residue $T_i\bmod1$ is determined by the others. Its entropy
is bounded by $J$, since the mutual information of one coordinate
with the rest is at most $J$. It has an atom larger than $0.97$.
Indeed a largest atom at most $1/2$ gives entropy at least $\log2$,
and between $1/2$ and $0.97$ grouping the rest gives at least
$H_2(0.03)>0.13$. Symmetry allows this large atom only at zero or
$1/2$, and the second moment excludes $1/2$. Thus $r_i<0.03$.

First record the indicators of the extreme events. Their relative
entropy against independent indicators is exactly
$g(e)-\sum_i g(u_i)$ by disjointness. Conditional on this pattern,
under the product reference the nonintegral indicators are independent
with probabilities $w_i=r_i/(1-u_i)$ on nonextreme positions and zero
elsewhere. Their sum of probabilities is below
$8(0.03)/(1-0.127)<0.28$. The probability of exactly one nonintegral
position is at least $0.72$ times that sum, by the union bound on the
other positions. This event is forbidden by the integer sum. Hence
the conditional relative entropy is at least that probability, by
$-\log(1-x)\ge x$. Averaging over the actual pattern and using the
chain rule gives
$$
 J\ge g(e)-\sum_i g(u_i)+0.72\sum_i r_i
      \ge g(e)-0.074e+0.72(p-e).                                 \tag{12}
$$
Here $g(u)\le u^2/(2(1-u))$ and $p\le e+\sum_i r_i$.

We have $p\ge l$ by (4). The function $g(x)-0.074x$ has derivative
$-\log(1-x)-0.074$, positive for $x\ge l$ and at most $0.72$ on
$[0,0.53]$. If $e\ge l$ use monotonicity and $p\ge e$ in (12).
If $e<l$ use the derivative upper bound from $e$ to $l$. This gives
(11). But throughout the indicated interval
$$
 g(l)-0.074l>8(0.001+2304 D(R)).
$$
At $R=1.06$ the left side exceeds $0.134$ while the right side is
below $0.13$. The derivative in $R$ of the left side is at most
$0.36$, less than the right slope $0.4608$. This contradicts (10).
For $R<0.796$ the requested distance in (2) is negative. This finishes
the proof of both distance estimates.

## 5. Returning to actual signings

Use the [leaf construction and corner selection](NOTE_2026-12-12_STRICT_UPPER.md#2-nearly-flat-entries-and-a-small-corner)
at the respective fixed depths. Taking $m=q+1$ with $q$ prime,
$q\equiv1\bmod4$, the normalized conference leaves give a square
sign matrix $B$ with $\|B/\sqrt L-Q\|_{\rm op}=o(1)$ by (8) there.
Indeed each leaf partitions the inputs into disjoint supports of
size $2^k$, leaving just $2^k$ zero positions per row and column
before filling. For binary signs, testing both target orientations
now gives $|y^TBx|\le (1-0.01/2+o(1))L^{3/2}$. This proves the
second estimate of (1) along these orders.

For ternary signs, (2) gives
$$
        2|y^TBx|\le L^{3/2}(R-D(R)+o(1)).
$$
Use the [three-group signing](NOTE_2026-12-12_STRICT_UPPER.md#3-passing-to-a-symmetric-signing)
with $r=\lfloor L/20000\rfloor$, $t=r/L$, $a=L-r$ and
$N=4a+2r$. Here $t,r$ are the parameters of that construction,
independent of the entropy notation. In the notation of (11)–(13)
there, the two ternary vectors are $(v,c),(w,d)$ and
$R=u+t$ with $u=(\|v\|^2+\|w\|^2)/L$. The same small corner bound,
the two internal blocks and the replacement of the third block give
for every Boolean state $x$
$$
 \frac{|x^TAx|}{4L^{3/2}}
 \le (2-2t-u)\sqrt{1-t}+u+t-D(u+t)+3t^{3/2}+o(1).
$$
Subtract the right hand side from $N^{3/2}/(4L^{3/2})$.
The tangents in (13) of that proof leave at least
$$
             (1-u)t/2-t^2+D(u+t)-3t^{3/2}-o(1).
$$
The slope $25\cdot10^{-6}$ in (2) was chosen so that the $u$ terms
cancel in the limit. With $t_0=1/20000$ and $0\le u\le2$ the margin
is at least
$$
  5.1\cdot10^{-6}-t_0^2-3t_0^{3/2}-o(1)>4\cdot10^{-6}
$$
for all sufficiently large orders of the construction. Since $N\le4L$,
the saving on $\Phi(A)/N^{3/2}$ is at least a quarter of this margin.
The prime number theorem in the fixed progression makes the consecutive
order ratios tend to one in each construction. Restriction by averaging
the omitted signs proves (1) over all orders. $\square$

**Scope of verification.** The [arithmetic checks](../tests/test_gaussian_shuffle_bound.py)
use rational enclosures for the scalar inequalities. They do not verify
the limiting argument. In particular no construction at a prescribed
finite order is claimed. The remaining convergence issue is that the
upper estimate is independent of the values of $\alpha_n$ at smaller
orders. It would imply convergence if the liminf matched it, and no
such equality has been shown.
