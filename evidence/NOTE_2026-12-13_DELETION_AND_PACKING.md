# Vertex deletion forces separated near-maximizers and independent field patterns

December 13, 2026. Proof for independent review. The original limit remains open.

## 1. Statement

Let $A$ be a symmetric zero-diagonal complete signing of order $N$ and put
$$
 Q_A(x)=x^TAx/2,\quad F=\Phi(A)=\max_{x\in\{\pm1\}^N}|Q_A(x)|,
 \quad \alpha=F/N^{3/2}.
$$
Write $m_N=\min_A\Phi(A)$, $\alpha_N=m_N/N^{3/2}$,
$H_G=\{x\in\{\pm1\}^N: |Q_A(x)|\ge G\}$ and
$v_i(x)=|(Ax)_i|/\sqrt N$. Use the distance
$d_\pm(x,y)=\min(d_H(x,y),d_H(x,-y))$ up to global sign.
All logarithms are natural.

**Theorem.** Fix $3/2<b<2$. There are positive $c,\gamma,\eta,t_0$
depending only on $b$ such that for $0.3\le\alpha\le1$,
$t_0\le t\le\eta N$ integral, the hypothesis
$$
 \min_{|S|=N-t}\Phi(A[S])\ \ge G\ \ge (1-bt/N)F                       \tag{1}
$$
has both of the following consequences.

1. There are at least $\exp(ct)$ elements of $H_G$ with pairwise
   $d_\pm$ at least $c\sqrt{Nt/\log(eN/t)}$.
2. There is a set $I$ of at least $ct$ vertices with thresholds $u_i$
   such that for **every** $P\subseteq I$ some $x\in H_G$ satisfies
   $v_i(x)\ge u_i+\gamma$ on $P$ and $v_i(x)\le u_i-\gamma$
   on $I\setminus P$.

The first family can also be chosen so that for every witness $x$
and every sign vector $y$,
$$
 |Q_A(y)|-|Q_A(x)|\le C_b\sqrt{t\log(eN/t)}\,d_\pm(x,y).              \tag{*}
$$
For $t=o(N)$ this bounds improvement by $o(\sqrt N)$ per flip,
even for collective moves, while the separation is much greater than
$t$. Both families use full Boolean vectors. They can differ.

**Cross-order implication.** For an exact minimizer of large order $N$,
test either conclusion at $G=(1-bt/N)m_N$. If even one fails, some actual
restriction has score below $G$, so
$$
 \alpha_{N-t}<\alpha_N\frac{1-bt/N}{(1-t/N)^{3/2}}
 \le \alpha_N(1-(b-3/2)t/N).                                          \tag{2}
$$
The second inequality uses $(1-r)^{3/2}\ge1-3r/2$ for $r=t/N$ small.
The coefficient $b$ can be arbitrarily close to 2 for fixed $b$,
with no uniformity in the constants as $b$ increases to 2.

## 2. Orders at which richness is unavoidable

Consider the weak record lows
$$
 \mathcal R_b=\{N\ge2:m_N/N^b=R_N\},\qquad
 R_N=\min_{2\le j\le N}m_j/j^b.
$$
At **every sufficiently large record**, every exact minimizer has
both conclusions with $G=m_{N-t}$, simultaneously for every integer
$t$ in the theorem's window. The witnesses can depend on $t$.
Indeed $m_{N-t}\ge (1-t/N)^b m_N\ge(1-bt/N)m_N$, and every
restriction scores at least $m_{N-t}$.

The [reviewed bounds and restriction monotonicity](../CORE.md) suffice
throughout. In particular $1/\pi-o(1)\le\alpha_N\le1/2+o(1)$.
With $d=b-3/2>0$ we have
$$
 (1/\pi-o(1))N^{-d}\le R_N\le(1/2+o(1))N^{-d}.
$$
For the lower estimate, the bounded initial segment has positive minimum.
Since $m_j\ge m_{j-1}$, a drop in $\log R_j$ occurs only at a record
and has magnitude at most $b\log(j/(j-1))$. Summing from 3 to $N$ gives
$$
 \liminf_{N\to\infty}\frac1{\log N}
       \sum_{j\in\mathcal R_b,\ j\le N}\frac1j\ \ge\ \frac d b .
$$
In fact each drop on $(N,4N]$ is at most $b/N$, hence
$$
 |\mathcal R_b\cap(N,4N]|\ge
 \frac N b\left(d\log 4-\log(\pi/2)-o(1)\right).                      \tag{3}
$$
For $b=19/10$ the logarithmic lower density is at least $4/19$ and
the last count exceeds $N/20$ eventually. For the latter inequality
use $\pi/2<11/7$ and $16(1-19/200)^5>(11/7)^5$.
This argument requires neither of the other December 13 estimates.

There is a further consequence specific to possible oscillation.
For any $a$ strictly between the liminf and limsup, take arbitrarily
large $h$ with $\alpha_h\ge a+\lambda$ for a fixed $\lambda>0$ and
the first subsequent $N$ with $\alpha_N\le a$. Then
$$
 N/h\ge ((a+\lambda)/a)^{2/3},\qquad
 a(1-1/N)^{3/2}<\alpha_N\le a
$$
by raw monotonicity. Every minimizer at $N$ satisfies (1) with
$G=a(N-t)^{3/2}$ for $t\le N-h$ in the theorem's window, since
$\alpha_{N-t}>a$. Thus oscillation would require these families
at **each** intermediate height, up to a positive fraction of $N$.

In fact **a positive fraction of orders near each crossing** have the
two properties inside the band $(a,a+\lambda)$. Replace $h$ by the
last index before $N$ with $\alpha_h\ge a+\lambda$. This preserves
the ratio bound. Fix $q$ strictly between $(a/(a+\lambda))^{2/3}$
and 1 and set $H=\lceil qN\rceil$. Run the minimum defining $R_j$
starting at $H$ instead of 2. The total logarithmic drop through
$N$ is at least $d\log(N/H)$ since $\alpha_H>a\ge\alpha_N$.
Each step drops at most $b/H$, so for large $N$ there are at least
$\mu N$ local records after $H$, with $\mu=qd\log(1/q)/(2b)>0$.
Discard the first $\lfloor\mu N/2\rfloor$ indices after $H$ and
the endpoint $N$. At least $\mu N/3$ records $j$ remain.
Every minimizer there satisfies (1) at its own order with $G=m_{j-t}$
for $t_0\le t\le\min(\eta j,\mu N/2)$, since $j-t\ge H$.
We have no incompatibility between such families at different heights.

## 3. Sampling a weighted principal block

For a rectangular matrix $M$ write $\beta(M)=\max_{x,y}x^TMy$
over sign vectors. The same maximum holds on the two solid cubes.
By polarization, $2F\le\beta(A)\le4F$ since $Q_A$ is multiaffine
and $x^TAy=Q_A((x+y)/2)-Q_A((x-y)/2)$.

Let $W$ be diagonal with independent entries in $[0,1]$ of common
mean $p$, allowing different distributions. We need
$$
 \mathbb E\beta(WAW)\le4[p^2\beta(A)+2pN\sqrt{2pN}]
                    \le28(pN)^{3/2}.                                 \tag{4}
$$
Here and below $F\le N^{3/2}$. This extends the row estimate in
[the adaptive Gaussian note, §6](NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md).
The short proof is included for the unequal sampling probabilities.

For a matrix $M$ with at most $N$ rows and columns and entries bounded
by 1 in absolute value, fix column weights $0\le a_j\le1$ and
$U=\operatorname{diag}(a)$. On the row indices take $W$ as above. Then
$$
 \mathbb E\beta(WMU)
 \le p\beta(MU)+\left(\sum_j a_j\right)\sqrt{2pN}.                     \tag{5}
$$
Indeed, maximize $\sum_i W_{ii}|(MUy)_i|$ over $y$. After taking out
the mean term, replace the subtracted means by an independent copy
$W'$ inside the supremum by Jensen. The differences $D_i=W_{ii}-W'_{ii}$
are independently symmetric. Insert independent fair signs and contract
the absolute values inside the expected supremum. The remainder is at
most $\sum_j a_j\mathbb E|\sum_i D_i M_{ij}|$, bounded as stated by
$\sum_i\mathbb E D_i^2\le2pN$.

For clarity, the contraction used here and below follows by conditioning
on all signs except one. Twice the conditional mean of
$\sup_x[r_x+\epsilon f(z_x)]$ is
$\sup_{x,y}(r_x+r_y+f(z_x)-f(z_y))$. For a 1-Lipschitz $f$ this is at
most the expression with $|z_x-z_y|$, which equals that with $z_x-z_y$
by swapping $x,y$. Iterate over coordinates. For a negative coefficient
of an absolute value use $f(z)=-|z|$.

Split the vertices independently into two fair parts $L,R$. Conditional
on $W$, the expectation of the rectangular block norm from $L$ to $R$
is at least $\beta(WAW)/4$, by restricting a maximizing pair and using
the zero diagonal. Conditional on the parts, apply (5) to the rows of
$A[L,R]$ given the column weights, then to its transpose with unit
weights for the mean term. The expected column weight sum is at most
$pN$, and the unweighted block norm is at most $\beta(A)$ by zero
extension. This proves (4), since $16+8\sqrt2<28$.

## 4. A weighted deletion experiment on the original signing

Set $\delta=2-b$, $\varepsilon=\delta/16$, $L=15$, $K=L/\varepsilon$.
Use only the [diagonal majorizer, equations (4)–(5)](NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md).
It supplies a diagonal $D$ with $D\pm A\succeq0$ and
$\operatorname{tr}D\le 4\pi F/\log(1+\sqrt2)<L N^{3/2}$.
Every diagonal entry is positive by the two-by-two principal minors.
With $d_i=D_{ii}/\sqrt N$, the contraction
$\|D^{-1/2}AD^{-1/2}\|_{\rm op}\le1$ gives
$$
 \sum_i d_i\le LN,\qquad
 \sum_i v_i(x)^2/d_i\le LN\qquad (x\in\{\pm1\}^N).                    \tag{6}
$$
In particular this needs no operator norm hypothesis on $A$.

Choose a fixed $B\ge1$ with $KL/(4B)\le0.3\delta/8$. Put
$$
 p=(1-2\varepsilon)t/N,\qquad \pi_i=\min(1,p(1+d_i/K)),\qquad
 w_i=p/\pi_i.
$$
Independently choose $\xi_i$ Bernoulli with probabilities $\pi_i$.
Let $T=\{i:\xi_i=1\}$ and $W_{ii}=\xi_i w_i$. Then $0<w_i\le1$,
$\mathbb EW_{ii}=p$, and $\mathbb E|T|\le(1-2\varepsilon)(1+\varepsilon)t
\le(1-\varepsilon)t$. In particular
$\Pr(|T|>t)\le1/(\varepsilon^2t)$ as the variance is at most $t$.

Use $f_i(x)=\min(B,w_i v_i(x))$ for $\pi_i<1$ and $f_i(x)=w_i v_i(x)$
otherwise. The latter coordinates vanish in centered sums. For $x\in H_G$,
$$
 \sum_i\pi_i f_i(x)\ge p\left(2G/\sqrt N-KLN/(4B)\right).            \tag{7}
$$
Indeed $\sum_i v_i(x)\ge2G/\sqrt N$. On a random coordinate the clipping
loss is $p(v_i-B(1+d_i/K))_+\le pKv_i^2/(4Bd_i)$, so (6) applies.
The higher sampling probabilities on large diagonal entries allow
uniform clipping while preserving the expected untruncated sum.

## 5. Completing a restricted maximizer

For any realization with $|T|\le t$, put $S=T^c$. Choose signs $x$ on
$S$ and $\sigma=\pm1$ with $\sigma Q_{A[S]}(x)=\Phi(A[S])\ge G$.
Here (1) applies also to larger $S$ by monotonicity under restriction.
Write $h=A[T,S]x$ and $C=A[T]$. Complete fractionally by
$y_i=w_i\operatorname{sgn}(\sigma h_i)$, taking either sign at zero.
Multiaffinity bounds $\sigma Q_A(x,y)$ by $F$, giving
$$
 \sum_{i\in T}w_i |h_i|\le F-G+\tfrac12\beta(WAW).                    \tag{8}
$$

We also need a Boolean completion with small internal fields. Let $Y$
be uniform signs on $T$ and $Z=\sigma Q_C(Y)$. If $Z$ is nonzero,
the [degree-two estimate (4)](NOTE_2026-09-24_HYPERCONTRACTIVE_RESTRICTION_LOSS.md)
gives $\mathbb E Z_+\ge\|Z\|_2/(2e^2)\ge\|Z\|_2/18$. By Cauchy–Schwarz,
$\Pr(Z\ge0)\ge1/324$, also true when $Z$ vanishes. Moreover
$$
 \mathbb E\left(\sum_{i\in T} w_i |(CY)_i|\right)^2\le t^3
$$
by Cauchy–Schwarz and the row second moments. Conditional on $Z\ge0$
the mean of this sum is at most $18t^{3/2}$. Select such a realization
with cost at most this mean bound, then flip all its signs if necessary
to make $\sigma h^TY\ge0$. This preserves $Z$ and the cost. Hence
$x^*=(x,Y)\in H_G$ and by (8)
$$
 \sum_i\xi_i f_i(x^*)\le b\alpha t+
             \frac{\beta(WAW)}{2\sqrt N}+18t\sqrt{t/N}.               \tag{9}
$$
The two completions have separate purposes. Using the fractional one
as a point of $H_G$ would not suffice.

## 6. A fixed set of rows with large signed sums

Let $\mathcal X=H_G\cup\{0\}$, where the extra zero vector makes all
suprema nonnegative. Define
$$
 U=\sup_{x\in\mathcal X}\sum_i(\pi_i-\xi_i)f_i(x).
$$
By (7) and (9), on $|T|\le t$, with $r=t/N$,
$$
 U\ge t\left[(1-2\varepsilon)(2\alpha(1-br)-0.3\delta/8)
                     -b\alpha-18\sqrt r\right]
                     -\beta(WAW)/(2\sqrt N).                           \tag{10}
$$
At $r=0$ the bracket is at least
$\alpha(\delta-4\varepsilon)-0.3\delta/8\ge3\delta/16$.
Take $\eta$ small enough that $4\eta+32\sqrt\eta\le\delta/16$.
The bracket loses at most $4r+18\sqrt r$, and the expected last
cost is at most $14t\sqrt r$ by (4). Taking $t_0$ large enough
that $\Pr(|T|\le t)\ge 3/4$ gives $\mathbb EU\ge c_0 t$
with $c_0=\delta/16$.

Replace $\pi_i$ by an independent copy of $\xi_i$ inside the supremum,
insert independent fair signs $\epsilon_i$ on the symmetric differences
and split the two sums. This gives
$$
 c_0t/2\le\mathbb E_{\xi,\epsilon}
     \sup_{x\in\mathcal X}\sum_{i\in J}\epsilon_i f_i(x),
 \qquad J=\{i:\pi_i<1,\ \xi_i=1\}.
$$
For $m=|J|$ we have $\mathbb Em,\operatorname{Var}m\le t$. Thus
$\mathbb E[m\,{\bf1}_{m>2t}]\le2$ by Chebyshev and Cauchy–Schwarz
applied to $m-\mathbb Em$. The cost of discarding those samples is
at most $2B$. Increasing $t_0$ gives a **fixed** $J$ with
$$
 \kappa t/B\le m\le2t,\qquad
 \mathbb E_\epsilon\sup_{x\in\mathcal X}
     \sum_{i\in J}\epsilon_i f_i(x)\ge\kappa t,\qquad
 \kappa=c_0/4.                                                        \tag{11}
$$
The lower bound on $m$ follows from the supremum bound itself.

## 7. Distance between witnesses

Cover $H_G$ by $k$ balls of radius $s$ in $d_\pm$, centered at sign
vectors. Together with the origin this gives at most $2k+1$ ordinary
pieces. On one nonempty piece in a Hamming ball about $z$, contract
the functions $u\mapsto\min(B,w_i|u|)$ as in §3, then subtract the
mean-zero linear sum for $z$. The expected supremum on the piece is
at most twice the expected sum of the $s$ largest of
$$
 |g_j|=\left|\sum_{i\in J}\epsilon_i A_{ij}/\sqrt N\right|.
$$
No independence across $j$ is needed. For $\lambda>0$ the top-$s$
sum is at most $(s/\lambda)\log(s^{-1}\sum_j e^{\lambda|g_j|})$.
Jensen and $\mathbb E e^{\lambda|g_j|}\le2e^{\lambda^2m/(2N)}$
bound the expected sum by $s\sqrt{(2m/N)\log(2N/s)}$ after optimization.

Changing one sign changes each piece supremum by at most $2B$.
The bounded differences exponential estimate (apply Hoeffding's lemma
to each revealed sign's martingale increment of conditional range at
most $2B$) gives a centered moment bound $e^{\lambda^2mB^2/2}$.
Bounding the maximum over pieces by the exponential sum gives
$$
 \kappa t\le2s\sqrt{(2m/N)\log(2N/s)}
                 + B\sqrt{2m\log(2k+1)}.                              \tag{12}
$$
Take $s=\lfloor\rho\sqrt{Nt/\ell}\rfloor$, $\ell=\log(eN/t)$.
Increase $t_0$ so the floor retains at least half the argument,
possible since $\ell\le N/t$. Then
$\log(2N/s)\le(\log(4/\rho)+1)\ell$.
The first term in (12) is at most
$4\rho\sqrt{\log(4/\rho)+1}\,t\le\kappa t/2$ for fixed small $\rho>0$.
It follows that $k\ge\exp(c_1t)$ for some $c_1>0$ and all sufficiently
large $t$. A maximal subset with pairwise distance greater than $s$
gives such a cover.

To get (*) as well, for each point $z$ of this packing choose $x$
maximizing $|Q_A(x)|-L_*d_\pm(z,x)$, where
$L_*=(16b/\rho)\sqrt{t\ell}$. Comparing with $z$ shows $x\in H_G$ and
$$
 d_\pm(z,x)\le(F-G)/L_*\le(\rho/16)\sqrt{Nt/\ell}\le s/8 .
$$
Thus we keep the cardinality and at least $3s/4$ separation.
Comparing the penalized maximum with arbitrary $y$ and using the
triangle inequality gives (*). This does not assert exact one-spin
stability.

## 8. Independent choices of large and small local fields

Take a maximal $\ell_1$-packing of the vectors
$(f_i(x))_{i\in J}$ for $x\in\mathcal X$, with mutual distance
greater than $\kappa t/2$. Its size $M$ satisfies
$$
 \kappa t\le\kappa t/2+B\sqrt{2m\log M}.
$$
Indeed the packing is a net and each representative has the indicated
subgaussian estimate for its signed sum. Discarding the possible
representative from the extra origin leaves at least $\exp(c_2 t)$
vectors from $H_G$ for a fixed $c_2>0$ and large $t$.

Use a grid of step $q=\kappa/8$ in each coordinate, with independent
uniform offsets in $[0,q)$. Discard a vector if any coordinate is
within $\gamma$ of a grid boundary. Choose $0<\gamma<q/4$ small
enough that $(1-2\gamma/q)^{2t}\ge\exp(-c_2t/2)$. By expectation
some offsets leave at least $\exp(c_2t/2)$ vectors. They occupy
distinct cells because $mq\le\kappa t/4$.

Encode each retained vector by the bits indicating which boundaries
in $(0,B)$ it exceeds, one bit per pair (coordinate, boundary).
There are at most $D_0t$ bits for a fixed $D_0$. This binary family
realizes all patterns on at least $c_3t$ bits for some $c_3>0$.
Indeed a family on $D$ bits realizing all patterns on at most $j$
bits has size at most $\sum_{k=0}^j\binom Dk$ by the Sauer–Shelah
lemma. To see this, take the union and intersection of the two slices
at the last bit. Their sizes add to the original size and their
respective dimensions are at most $j$ and $j-1$, giving the binomial
recursion. For $1\le j\le D$ the sum is at most $(eD/j)^j$,
so take $c_3$ small with $c_3\log(eD_0/c_3)<c_2/2$.

Two boundaries on the same coordinate cannot both occur among those
bits, since their comparisons are nested. For each selected boundary
$a_i$ both outcomes occur at distance at least $\gamma$, hence
$\gamma\le a_i\le B-\gamma$. The lower outcome forces $w_i v_i(x)
\le a_i-\gamma$ even before clipping, and the upper outcome forces
$w_i v_i(x)\ge a_i+\gamma$. Set $u_i=a_i/w_i$. Since $w_i\le1$ the
margin is at least $\gamma$. Reducing $c$ to cover both conclusions
and increasing $t_0$ as above finishes the theorem.

## 9. A separate finite count without a separation claim

For any threshold $h$, with empty blocks assigned score zero,
$$
 |H_h|\ \ge\
 \#\{T\subseteq[N]: 2\Phi(A[T^c])-F-2\Phi(A[T])\ge h\}.              \tag{13}
$$
For each such $T$ fix a maximizing signed assignment on $T^c$
with orientation $\sigma$. The sum of the two oriented scores for
opposite completions $y,-y$ is
$2\Phi(A[T^c])+2\sigma Q_{A[T]}(y)$. Each score is at most $F$,
so the entire face lies in $H_h$. Multiply its indicator by the
Walsh character $\prod_{i\in T}x_i$. The expansion has a nonzero
coefficient at $T$ and otherwise only strict supersets. These
functions are independent by triangularity and supported on $H_h$,
which proves (13) even for overlapping faces.

For $F\le N^{3/2}$ and $1\le t<N$ this gives, for instance,
$$
 |H_{2m_{N-t}-F-320t^{3/2}}|\ \ge\ \tfrac12\sum_{k=0}^t\binom Nk .
$$
For $4\le k\le t$ sample a Bernoulli set of mean size $\min(2k,N)$.
Its size is at least $k$ with probability at least $1/2$ by Chebyshev
(or certainty). Given this event, a uniform $k$-subset of it is uniform
among all $k$-sets. By monotonicity and (4) the expected $\Phi$ for a
uniform $k$-set is at most $28(2k)^{3/2}\le80k^{3/2}$. Smaller $k$
satisfy the same inequality trivially. At least half the sets at
each level have score at most $160t^{3/2}$, proving the claim.
This count uses a lower threshold than the theorem and gives no
control of clustering.
