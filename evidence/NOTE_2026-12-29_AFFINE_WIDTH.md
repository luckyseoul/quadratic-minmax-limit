# How long can an affine allocation stay equal to the Boolean score?

29 December 2026. Analytic draft for independent review.

Use the [unpriced allocation programs](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#3-the-finite-linear-program)
$W_{k,s}$, $W_k=\max_s W_{k,s}$ and $W_*=\sup_k W_k$.
Take an even $m$ and a column $a\in\{-1,1\}^m$ with $\sum_i a_i=0$.
Consider the complete signing of order $m+1$
$$
 A_m=\begin{pmatrix}J_m-I_m&a\\a^T&0\end{pmatrix},\qquad
 Q(x,t)=\tfrac12[(\sum_i x_i)^2-\|x\|_2^2]+t a^Tx.
$$
There is a clique and one more vertex with half of its edges negative.
Set $M=m(m-1)/2$.

**Theorem.** For every even $m\ge32768$,
$$
 \Phi(A_m)=W_1(A_m)=\cdots=W_{m-2}(A_m)=M,\qquad
 W_{m-1}(A_m)\ge M+\binom{m/2}{2}2^{6-2m}>M.                       \tag{1}
$$
Moreover, as $m$ tends to infinity through even integers,
$$
 W_*(A_m)=M+\frac1\pi+o(1).                                       \tag{2}
$$
A fixed number of unchanged answers cannot certify exact stabilization.
The example has a vanishing **relative** gap and lies above the
minimizing scale. Section 3 gives a general price inequality for
arbitrary signings. The size cutoff in (1) is only a convenient
sufficient bound.

For clarity, at each vertex a unit of capacity may be split among
odd Boolean functions on $k$ independent fair signs. A function
supplies one entry per nonzero first coefficient, of magnitude
$b_j=|\mathbb E f(\varepsilon)\varepsilon_j|$. Each packet takes at
most one entry per vertex. Only the totals at each vertex and
magnitude have to match. Signs can be chosen separately. Thus if
a nonnegative cost $c$ with $c(0)=0$ has $\sum_j c(b_j)\le1$ for
every function used, each vertex pays at most one in that cost over
all packets.

## 1. No gain through width $m-2$

For $m\ge4$ the negative orientation on any packet satisfies
$-Q(x,t)\le\|x\|_2^2/2+|t|\sum_i|x_i|$. Under any allocation
each column has squared norm at most one in the packet measure by
Parseval. Integrating and using Cauchy–Schwarz gives at most
$3m/2\le M$ in this orientation. The all-ones play scores $M$.

For $m\ge8$ and $|x_i|,|t|\le1$, put
$g(r)=\min(r,1-r)$ on $[0,1]$. We have
$$
 Q(x,t)\le \tfrac{m-1}2\|x\|_2^2+\sum_i g(|x_i|).                  \tag{3}
$$
Indeed subtracting the first term on the right gives
$t a^Tx-\tfrac12\sum_{i<j}(x_i-x_j)^2$. Express $a^Tx$ as $2/m$
times the sum of $x_i-x_j$ over pairs with $a_i=1,a_j=-1$.
For $z=|x_i-x_j|$,
$$
 z-\tfrac m4 z^2\le g(|x_i|)+g(|x_j|).
$$
For $z\ge1/2$ the left side is nonpositive. Otherwise the right side
bounds the distance of $x_i-x_j$ to the integers, which equals $z$.
Sum this inequality over those pairs with factor $2/m$.

We show for every function on $k\le m-2$ inputs that
$$
 \sum_j g(b_j)\le\tfrac{m-1}2(1-L),\qquad L=\sum_j b_j^2 .          \tag{4}
$$
Switch signs and permute to make the correlations nonnegative and
$b_1=\max b_j$. Write $\delta=1-b_1$, $R=\sum_{j>1} b_j^2$.
The function differs from $\varepsilon_1$ with probability
$\delta/2$. Hence $b_j\le\delta$ for $j>1$, and for $\delta>0$,
$$
 R\le 2\delta^2\log(2/\delta).                                     \tag{5}
$$
In fact $R=\mathbb E(f-\varepsilon_1)\sum_{j>1}b_j\varepsilon_j$.
On the disagreement event the first factor equals $-2\varepsilon_1$.
The variable $Z=-\varepsilon_1\sum_{j>1}b_j\varepsilon_j$ satisfies
$\mathbb E e^{uZ}\le e^{u^2 R/2}$ by independence and
$\cosh v\le e^{v^2/2}$. Apply Jensen conditional on disagreement to
obtain $uR/\delta\le\log(2/\delta)+u^2R/2$ and take $u=1/\delta$.

If $\delta\le1/m^2$, use $1-L\ge2\delta-k\delta^2$ and
$\sum g(b_j)\le k\delta$. This proves (4) since
$(m-1)(1-k/(2m^2))\ge m-2$. Otherwise
[the first-level estimate (6)](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#5-a-bound-uniform-in-the-number-of-arguments)
gives $2\delta\le16(1-L)$. By (5),
$$
 \sum_j g(b_j)\le\delta+\sqrt{kR}
 \le8(1-L)(1+\sqrt{2m\log(2m^2)})\le\tfrac{m-1}2(1-L).
$$
For the last step use $\log(2m^2)\le m/1024$ for $m\ge32768$
by evaluation at $32768$ and differentiation, and
$1/\sqrt{512}<1/20$. This proves (4). Consequently
$c(r)=r^2+2g(r)/(m-1)$ is affordable and (3) sums to $M$.
This proves the equalities in (1).

## 2. The first strict gain

Take $k=m-1$ and $\delta=2^{2-k}$. The odd Boolean function equal
to $\varepsilon_1$ except when every other input is $-\varepsilon_1$,
where it returns $-\varepsilon_1$, has first coefficients
$(1-\delta,\delta,\ldots,\delta)$. The exception has probability
$2^{1-k}$. At each of the $r=m/2$ positive neighbors of the extra
vertex use this function on fraction $1/k$ of the capacity and a
dictator on the rest. Use a dictator everywhere else. Here are the
packets, with constant entries on each of the two halves.

| Weight | Positive half | Negative half | Extra vertex |
|---|---|---|---|
| $1-1/k$ | $1$ | $1$ | $0$ |
| $1/k$ | $1-\delta$ | $1$ | $-1$ |
| $1-1/k$ | $\delta$ | $0$ | $1$ |

Each column has the specified supplies. In particular the extra
vertex supplies a total weight of exactly one. The first score is
$M$, the second $M-r(m-2)\delta+\binom r2\delta^2$ and the third
$r\delta+\binom r2\delta^2$. The linear terms cancel and the total
is $M+\binom r2\delta^2$, proving (1).

## 3. A simultaneous charge on large and small coefficients

Here is a price valid for all widths, including widths growing
arbitrarily quickly. For every $\epsilon>0$ there exists $\rho>0$
such that every Boolean function of any finite number of independent
fair signs satisfies
$$
 \boxed{\ \sum_{b_j>\rho} b_j^2+
           (\pi/2-\epsilon)\sum_{b_j\le\rho} b_j^2\le1\ }.          \tag{6}
$$
Consequently, in any affine allocation on **any** board, at each
vertex the integral of this cost over packets is at most one.
The constant cannot be increased by [odd majorities](NOTE_2026-12-29_AFFINE_FIELD_PRICES.md#1-simultaneous-prices-at-all-amplitudes).
This is a joint bound, allowing a bin to contain both sizes.

**Proof.** We may take $0<\epsilon<\pi/2-1$. Write $K=\pi/2$,
$H=\sum_{b_j>\rho} b_j^2$, $S=\sum_{b_j\le\rho}b_j^2$.
As before flip inputs to make the correlations nonnegative.
First we prove uniformly as $\rho\downarrow0$ that
$$
 H+KS\le\sqrt{H+KS}+o(1).                                          \tag{7}
$$
In fact, write $U,V$ for the Rademacher sums with coefficients $b_j$
on the large and small sets respectively. Then
$$
 H+KS=\mathbb E[f(\varepsilon)\,(U+KV)]\le\mathbb E|U+KV|
   =\mathbb E|U+K\sqrt S G|+o(1)
$$
for an independent standard normal $G$. In this formula $f$ multiplies
the sum. To see uniformity, smooth $|x|$ by $\sqrt{x^2+\eta^2}$
at error at most $\eta$. Its third derivative is bounded by
$3/\eta^2$. Replace the small summands independently one at a time
by centered Gaussian variables of matching variance. Conditional
Taylor expansion cancels the first two moments and gives total
error $O(\eta^{-2}\sum_{b_j\le\rho}b_j^3)=O(\rho/\eta^2)$ by Parseval.
Use $\eta=\rho^{1/3}$.

For fixed $\sigma\ge0$ put $h(x)=\mathbb E|x+\sigma G|$.
We use $h(x)^2\le x^2+2\sigma^2/\pi$. For $\sigma>0$, $x\ge0$,
the conditional mean of $\operatorname{sgn}(x+\sigma G)$ given
$|x+\sigma G|=r$ equals $\tanh(xr/\sigma^2)$, increasing in $r$.
Its covariance with $r$ is nonnegative by the independent copy
identity. Hence $h(x)h'(x)\le x$. Integrate from zero, use evenness
and handle $\sigma=0$ directly. Applying this with $\sigma=K\sqrt S$
and then Jensen gives (7) since $\mathbb E U^2=H$ and $2K^2/\pi=K$.

If (6) failed for a sequence $\rho\to0$, (7) would force $S\to0$
and $H\to1$. By the first-level estimate used above,
$\delta=1-\max b_j\le8(1-H-S)\to0$. For large indices the largest
coefficient exceeds $\rho$, so (5) gives $S\le2\delta^2\log(2/\delta)$
when $\delta>0$. Consequently $(K-1)S=o(\delta)$, whereas
$1-H-S\ge\delta/8$. The case $\delta=0$ satisfies (6) identically.
This contradiction proves (6). $\square$

## 4. Exact limiting excess

For a lower bound take an odd $k\sim\pi m^2/2$, and use majority on
$k$ inputs on fraction $1/k$ of each clique vertex, a dictator on the
remainder, and a dictator at the extra vertex. Write $b$ for the
common majority correlation. Use a packet of weight $1-1/k$ with
all clique entries one and extra coordinate zero. Use a second packet
of weight one with vector $(ba,1)$. Thus
$$
 W_*(A_m)-M\ge mb-\tfrac12 m b^2-M/k\longrightarrow1/\pi,
$$
since $b\sim\sqrt{2/(\pi k)}$.

For the upper bound, fix $0<\epsilon<(K-1)/2$ and choose
$0<\rho<1$ by (6). For all sufficiently large $m$ the cost
$$
 c_m(r)=r^2+(K-1-2\epsilon)r^2\mathbf1_{r\le\rho}
               +\frac2{m-1}g(r)\mathbf1_{r>\rho/2}                 \tag{8}
$$
is affordable. Indeed, at most $4/\rho^2$ coefficients exceed
$\rho/2$. Each has $g(b_j)\le\delta$ by the bound on nondominant
coefficients in §1, including $g(b_1)\le\delta$. Thus the sum of
the last terms is at most $64(1-L)/((m-1)\rho^2)$. By (6) the
unused mass after the first two terms is at least
$\epsilon(1-L)/(K-1-\epsilon)$, proving affordability.

Consider a packet $(x,t)$. If all $|x_i|>\rho/2$, (3) bounds
$Q(x,t)$ by $(m-1)\sum_i c_m(|x_i|)/2$. If some $|x_i|>\rho$
and some $|x_j|\le\rho/2$, put $z=x-\bar x\mathbf1$. Then
$\|z\|_2\ge\rho/(2\sqrt2)$ and
$$
 Q(x,t)-\tfrac{m-1}2\|x\|_2^2
 =t a^Tz-\tfrac m2\|z\|_2^2\le0
$$
for large $m$. It remains to bound packets with all $|x_i|\le\rho$.
Use $C=K-2\epsilon>1$. Subtracting the charge on the clique gives
$$
 \begin{split}
 Q(x,t)-\tfrac{m-1}2\sum_i c_m(|x_i|)
 &\le t a^Tz-\tfrac{1+(m-1)C}2\|z\|_2^2\\
 &\le \frac{m t^2}{2(1+(m-1)C)} .
 \end{split}
$$
The discarded coefficient of $\bar x^2$ is nonpositive because
$C>1$. Sum the charges over packets, using the total squared
amplitude at the extra vertex at most one. This bounds the excess
by $m/[2(1+(m-1)C)]$. Let $m$ tend to infinity and then
$\epsilon$ to zero. The upper bound $1/(2K)=1/\pi$ proves (2).

**Scope.** The example resolves exact bounded-width detection in the
negative. The distinct question of a *uniform relative approximation*
by finite width on the minimizing scale requires an argument about
many packets interacting with one another. The price in (6) applies
before any choice of board or orientation. It does not by itself
decide the existence of the normalized minimum limit.
