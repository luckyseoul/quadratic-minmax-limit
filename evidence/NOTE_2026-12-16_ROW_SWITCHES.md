# Measuring recovery by following one vertex down to zero

16 December 2026. Analytic draft for independent review.

A losing response can take over when just a small fraction of a row is
removed. The [weighted games](deletion_game_20261215/README.md#where-the-points-come-back)
measure this directly. Here are identities behind the measurement,
a reduction for a different law of vertex weights, and an obstruction
to solving the problem by the choice of that law alone.

## 1. The two costs of a switch

Start with a symmetric signing $B$ with zero diagonal. It may already
include random flips. Give the vertices positive weights $w_j$, so the
new edge coefficients are $w_jw_k B_{jk}$. Denote the resulting maximum
absolute score by $F$. For vertex $i$ and spins $x$ off $i$, define
$$
 a_x=\left|\sum_{j\lt k,\ j,k\ne i}w_jw_k B_{jk}x_jx_k\right|,
 \qquad b_x=\left|\sum_{j\ne i}w_j B_{ij}x_j\right|,
 \qquad G_i(v)=\max_x(a_x+v b_x).
$$
This is the exact score with $w_i$ replaced by $v\ge0$. The two
extensions of each $x$ give the two signs inside the absolute value.
In particular $G_i(w_i)=F$ and $G_i(0)$ is the best surviving score.

Put $w=w_i$, $d_i=F-G_i(0)$ and $h_i^*=wG'_{i,-}(w)$. The latter
is the **least** incident contribution at $i$ among winning full spins,
with the orientation chosen to make their score positive. At zero the
right derivative is the greatest $b_x$ among surviving winners.
Consequently
$$
 D_i=d_i-wG'_{i,+}(0)
$$
is the smallest full score deficit among extensions of surviving winners.
Write the upper envelope **in the variable $t$** as
$$
 G_i(tw)=G_i(0)+twG'_{i,+}(0)+
       \sum_{0\lt u\lt1}J_u(t-u)_+,\qquad 0\le t\le1 .
$$
There are finitely many positive slope jumps $J_u$ where the winning
line changes. Using one-sided derivatives excludes switches at the
endpoints. Hence
$$
 \boxed{\quad h_i^*-d_i=\sum_u uJ_u,\qquad
         D_i=\sum_u(1-u)J_u.\quad}                                    \tag{1}
$$
Both vanish together. Their ratio for a single switch is $u/(1-u)$.
Even a small deficit can accompany a large recovery.

For any single full winner its incident contributions sum to $2F$.
Use a bar for the average over $i$. The complete decomposition is
$$
           2F/n-\bar d=(2F/n-\overline{h^*})+
                         \overline{\sum_u uJ_u}.                     \tag{2}
$$
The first term measures the choice between full winners and is
nonnegative after averaging. The second measures switches after the
weight begins to fall. For independent continuously distributed positive
weights the first term vanishes almost surely. Indeed, distinct signed
edge product vectors give distinct quadratic polynomials, and a
nonzero polynomial vanishes with probability zero by induction on
the independent atomless coordinates. For $n\ge3$ the signed products
determine the orientation by a triangle and then the spins up to reversal.
The finite experiments used a **discrete** grid, so they counted ties.

## 2. An exact average over a random amplitude

Now use independent identically distributed atomless weights $W_i$
of mean one, independent of $B$. Condition on $B$ and all other
weights. The breakpoints $s$ and slope jumps $j_s$ of $G_i(v)$ in
the unscaled variable $v\gt0$ are fixed by this conditioning. Define
$S(s)=\Pr(W_i\gt s)$ and $K(s)=\mathbb E(W_i-s)_+$. Then (1) gives
$$
 \begin{aligned}
 \mathbb E_i(h_i^*-d_i)&=\sum_s s S(s) j_s,\\
 \mathbb E_i D_i&=\sum_s K(s) j_s,\\
 \mathbb E_i d_i&=G'_{i,+}(0)+\sum_s K(s)j_s .
 \end{aligned}                                                       \tag{3}
$$
Here $\mathbb E_i$ integrates only $W_i$. When $w\gt s$ we have
$u=s/w$ and $J_u=w j_s$. For a bounded continuous uniform law on
$[1-\eta,1+\eta]$, at a breakpoint inside the interval the ratio
$s S(s)/K(s)$ is $2s/(1+\eta-s)$. It has no finite upper bound there.

For comparison take $r\gt1$, $a=(r-1)/r$ and a Pareto law with
$S(s)=\min(1,(a/s)^r)$ for $s\gt0$. Then $K(s)=1-s$ up to $a$,
and $K(s)=sS(s)/(r-1)$ above $a$. Substitution gives
$$
 \begin{aligned}
 \mathbb E_i(h_i^*-d_i)
   &=(r-1)\mathbb E_iD_i-r\sum_s(a-s)_+j_s,\\
 \mathbb E_i h_i^*&=r\mathbb E_i[G_i(W_i)-G_i(a)] .
 \end{aligned}                                                       \tag{4}
$$
For the second line integrate $vG_i'(v)$ against the Pareto density,
or include the initial slope in the first line. The endpoint term at
infinity vanishes since $G_i$ is eventually linear and $r\gt1$.

Let $P(A)=\mathbb E F$ for a template $A$ with independent flip rate
$q\in[0,1/2]$ and these weights. Write $P(A^{-i})$ for the same law on
the survivors. Averaging (4) gives an equality
$$
  P(A)-\frac1n\sum_i P(A^{-i})
  =\frac{2P(A)}{rn}+
   \frac1n\sum_i\mathbb E[G_i(a)-G_i(0)].                            \tag{5}
$$
There is a direct sampling interpretation. Delete the vertex of
**smallest** Pareto weight. Its index is uniform. Conditional on its
index $i$ and weight $w$, the other weights are independent with
law $(w/a)W$. The conditional full and surviving scores thus scale
as $(w/a)^2$ times the respective scores with $i$ fixed at $a$ and
the others independent. Since $\Pr(\min_i W_i\gt az)=z^{-nr}$
for $z\ge1$, the mean scale is $nr/(nr-2)$ for $n\ge3$. With
$G_i(a)$ for the full score this again yields (5). Arbitrarily
selecting the deletion after observing the entire board has no such
justification.

## 3. Which laws approach the original question?

For $r\gt2$ let $\sigma^2=1/[r(r-2)]$, the weight variance.
Let $P_q(A)=\mathbb E_B\Phi(B)$ denote the score without weights.
Uniformly in the template and order,
$$
 P_q(A)\le P(A)\le
 [1+\Gamma(\sigma+\sigma^2/2)]P_q(A),\qquad \Gamma\lt8 .              \tag{6}
$$
The lower bound is Jensen on the random matrix, whose conditional
mean is $B$. For the upper bound use [the diagonal inequality (1)](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost)
to get a diagonal $D\succeq\pm B$ with trace $\tau\le\Gamma\Phi(B)$.
It gives $|x^TBy|\le\sqrt{x^TDx}\sqrt{y^TDy}$ by conjugating by
$D^{-1/2}$, using a positive regularization if needed. For a spin $x$
put $z_j=x_j(W_j-1)$. The change in its quadratic score is
$x^TBz+z^TBz/2$. Uniformly in $x$ its absolute value is at most
$\sqrt{\tau Z}+Z/2$ with $Z=\sum_j D_{jj}(W_j-1)^2$.
Now $\mathbb E[Z\mid B]=\tau\sigma^2$. This proves (6).

**One sufficient inequality.** For arbitrarily large fixed $r$,
even with $q=0$, take an exact minimizing template $A$ of $P$ at
each sufficiently large order. It suffices to prove
$$
 \frac1n\sum_i\mathbb E[G_i(a)-G_i(0)]
 \ \ge\ \left(\frac32-\frac2r\right)\frac{P(A)}n
                    -C_r\frac{\sqrt n}{\log^2 n}.                    \tag{7}
$$
Indeed all surviving expected scores are at least the minimum at
$n-1$. Apply (5) and [the summable error argument](../GOAL.md).
For each such $r$ the normalized minima converge. Then (6) and the
boundedness of $\alpha_n$ let $r$ tend to infinity last. One may
also use fixed $q\gt0$ tending to zero along this list of $r$,
by [the uniform flip error](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders).
The remaining floor comparison (7) is open. Taking
$G_i(a)-G_i(0)\ge aG'_{i,+}(0)$ gives a stronger sufficient condition
involving just the incident field of the surviving winner.

## 4. Why a bound on each switch separately runs out of room

To bound the mean recovery by one third of the mean saving using only
(3) and nonnegativity of the initial slope, it would suffice to have
$sS(s)\le K(s)/3$ for every positive $s$. This gives the desired
coefficient since $2P(A)/n$ is the sum of the two means. The Pareto
choice $r=4/3$ does just that. But the normalized weighted minima then
**diverge**. In fact the same obstruction applies to every atomless
positive mean-one law satisfying this pointwise comparison.

To see it, $K'(s)=-S(s)$, so $s^{1/3}K(s)$ is nondecreasing.
Take $s_0=1/2$, so $K(s_0)\ge1/2$. Then $K(s)\ge 2^{-4/3}s^{-1/3}$ for
$s\ge s_0$. For $k$ independent copies set $s=k^{3/4}$.
If $kS(s)\ge1$, their maximum exceeds $s$ with probability at least
$1-e^{-1}$. Otherwise
$$
 \mathbb E\max_{i\le k}W_i
 \ \ge\ \int_s^\infty [1-(1-S(v))^k]\,dv
 \ \ge\ (k/2) K(s).
$$
Indeed $k S(v)\le1$ for $v\ge s$ in the second case and
$1-e^{-x}\ge x/2$ for $0\le x\le1$. In both cases the mean maximum
is at least a positive constant times $k^{3/4}$ for large $k$.
Choose the largest weight among the first $\lfloor n/2\rfloor$
vertices. By aligning its incident edges and then choosing its spin,
the absolute maximum is at least that weight times the sum of the
weights in the other half. Their independence gives
$P(A)\ge c' n^{7/4}$ uniformly in $A$, with an absolute constant
even if the weight law varies with $n$. More generally a pointwise
bound $sS(s)\le b K(s)$ for fixed $0\lt b\lt1$ gives the same
argument with $s^bK(s)$ and $s=k^{1/(1+b)}$. The exponent becomes
$1+1/(1+b)\gt3/2$.

Thus a proof through (3) with weights close to one needs information
about **which switches occur** or the initial slopes. The experiments
show why eliminating literal ties leaves that issue in place. They
use fixed stored signings, so they cannot test (7) at exact minima.
