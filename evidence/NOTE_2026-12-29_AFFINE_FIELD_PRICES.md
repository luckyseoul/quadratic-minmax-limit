# Majority prices, winning fields and moment budgets

29 December 2026. Analytic draft for independent review.

The [allocation program (3)](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#3-the-finite-linear-program)
lets a player spend the first Fourier coefficients of a Boolean function
on different copies of the same quadratic form. We show that this
forces a **quadratic price at small amplitudes**. Two plays in one
orientation can spend that price on their disagreement. This tests the
[December 25 question](NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md#4-scope)
on exact minimizers even when the width-one packing test gives equality.

Let $A$ be symmetric with zero diagonal, $Q(x)=x^TAx/2$,
$P_s=\max_{x\in\{-1,1\}^n}sQ(x)$, $\Phi=\max_s P_s>0$.
Write $W_s=\sup_k W_{k,s}(0)$ and $W=\max_s W_s$. We use the
unpriced programs. Their values bound the corresponding Boolean
scores from above. For complete signings each is a lower bound on the
associated asymptotic affine construction in the units of the source
board, by [the placement theorem (4)](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths).

## 1. Simultaneous prices at all amplitudes

For odd $k=2j+1$ put $b_k=\binom{2j}{j}/4^j$. Let $c$ be the
continuous polygonal function joining $(0,0)$ and the points
$(b_k,1/k)$ in order of amplitude. Put $K=\pi/2$. Then
$$
 c(r)\le K r^2\quad(0\le r\le1),\qquad
 c(r)=\tfrac43 r-\tfrac13\quad(1/2\le r\le1).                     \tag{1}
$$
For **each** orientation there are weights $w_i^s\ge0$ summing to
$W_s$ such that simultaneously
$$
 sQ(y)\le\sum_i w_i^s c(|y_i|)\quad (y\in[-1,1]^n),
 \qquad sA\preceq\pi\operatorname{diag}(w^s).                     \tag{2}
$$

**Proof.** At a vertex spend a fraction of a unit on the majority
of $k$ independent fair signs. Each of its $k$ correlations is $b_k$
by conditioning on a tie of the other $k-1$ signs. A fraction $1/k$
therefore supplies one unit of demand for an entry of size $b_k$.
A triple product has all first coefficients zero and can absorb
unspent capacity. The arguments work also at width three with the
one-input function padded by unused signs.

Fix a finite list of odd widths including 1 and 3. Pack all nonzero
vectors of magnitudes drawn from zero and the associated knots, with
reward the best signed score of orientation $s$ and cost $1/k$ at
each vertex using $b_k$. This is a finite linear program with unit
vertex capacities. Any packing is feasible for the largest width
by the preceding fractional purchases. Its dual has nonnegative
vertex prices, total at most $W_s$, dominating every packet reward
at these costs. Increase a price if necessary to bring the total to
$W_s$. Take a convergent subsequence of prices along growing initial
lists. Each knot constraint eventually occurs in every list. For any
$y$ round each magnitude independently between adjacent knots with
its original mean, preserving its sign and keeping zeros fixed.
The score is unchanged in expectation since $A_{ii}=0$, and the
mean cost is exactly $c$. This gives the first inequality of (2).

For $b=b_k$ we have $b_{k+2}=kb/(k+1)$. On $[b_{k+2},b]$ the line
has slope $2(k+1)/(k(k+2)b)$ and intercept $-1/(k+2)$. Thus
$c(r)/r^2$ is nonincreasing there, with zero derivative at the left
endpoint. At successive knots $1/(k b_k^2)$ tends to $\pi/2$ by the
central binomial asymptotic. This proves (1), including sharpness
of $K$ for this polygon. Applying (1) and scaling a vector into the
cube proves the second assertion of (2). $\square$

For example, if $V_s=\max_{G\succeq0,\ G_{ii}=1}s\,\operatorname{tr}(AG)/2$,
then $W_s\ge(2/\pi)V_s$ by tracing (2) against $G$. The
[small-coefficient construction](NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md#2-variational-lower-bound-on-the-small-coefficient-residual)
gives that term on a different part of the lift. Here it is already
in the supremum of finite allocations. The two lower bounds cannot
simply be added.

## 2. A pair of plays with fourth-moment budgets

For arbitrary real $x,y$, use $(x+y)/2$ and $(x-y)/2$ as two packets.
At each coordinate put $u=\max(|x_i+y_i|,|x_i-y_i|)/2$ and
$v=\min(|x_i+y_i|,|x_i-y_i|)/2$. We claim that
$$
 (|x_i|^4+|y_i|^4)/2\le1\quad\Longrightarrow\quad
 c(u)+c(v)\le1 .                                                    \tag{3}
$$
Consequently, if all coordinates meet this budget,
$$
 \tfrac12 s(Q(x)+Q(y))\le W_s .                                    \tag{4}
$$
This is stronger than a bound on two Boolean plays, since either
one can exceed one in amplitude. A common orientation is essential
to this polarization argument.

Indeed $u^4+6u^2v^2+v^4\le1$. If $u\le1/2$, both costs are at most
$1/3$. If $v\ge1/2$, then $u+v\le2^{1/4}<5/4$, and the two linear
costs sum to at most one. In the mixed case $u\ge1/2\ge v$, we have
$v^2\le(5/6)(1-u)$. For $u\le2/3$ this follows from $v^2\le1/4$.
Otherwise, substituting $(5/6)(1-u)$ for $v^2$ makes the quartic
at least one, since
$$
 36\left[5u^2+\tfrac{25}{36}(1-u)-(1+u+u^2+u^3)\right]
 =-11-61u+144u^2-36u^3>0
$$
on $[2/3,1]$ (positive at the left endpoint and increasing).
Now $K(5/6)<4/3$ and (1) proves (3). Sum (2) on the two packets
to obtain (4).

## 3. How far can the fields of two plays differ?

Let $f_i(x)=s x_i(Ax)_i$ for a Boolean play of orientation $s$.
Put $h=w^++w^-$ and $B=\pi\operatorname{diag}(h)$, so $B\succeq\pm A$.
For a complete signing with $n\ge2$ each $h_i>0$ by the two-by-two
minors. For Boolean $x,y$ put
$$
 D_s(x,y)=W_s-\tfrac12 s(Q(x)+Q(y)),\qquad
 g_i=\tfrac12|f_i(x)-f_i(y)|.
$$
Then for all $0\le r_i\le1$,
$$
 \sum_i(g_i r_i-K h_i r_i^2)\le D_s(x,y).                          \tag{5}
$$
In particular, writing $T=\sum_i h_i=W_++W_-\le2W$ gives
$$
 \boxed{\ \|f(x)-f(y)\|_1^2\le 8\pi T D_s(x,y)\ }.                 \tag{6}
$$

**Proof.** The two packets $u=(x+y)/2$ and $v=(x-y)/2$ partition
the vertices by their nonzero coordinates. Where $u_i=0$,
$|(Au)_i|=g_i$, and where $v_i=0$, $|(Av)_i|=g_i$.
In each empty slot insert magnitude $r_i$ with sign agreeing with
the oriented field of that packet. Denote the two inserted vectors
by $a,b$. Their linear gain is $\sum_i g_i r_i$. By (2) for $-s$
we have $s(Q(a)+Q(b))\ge-K\sum_i w_i^{-s}r_i^2$.
On the other hand (2) for $s$ gives
$$
 s(Q(u+a)+Q(v+b))\le W_s+K\sum_i w_i^s r_i^2.
$$
Subtract the base value $s(Q(u)+Q(v))=s(Q(x)+Q(y))/2$ to get (5).
It holds for every choice of the $r_i$ with the **same** prices.
For example, optimizing one coordinate at a time gives a sum of
$g_i^2/(4Kh_i)$ where $g_i\le2Kh_i$ and $g_i-Kh_i$ elsewhere.

With all $r_i=1$, the cross term $|a^TAu|$ is at most $\Phi$ by
comparing $Q(u+a)$ and $Q(u-a)$, and likewise for $v,b$. Hence
$G=\sum_i g_i\le2\Phi$ and $G/(2KT)\le2/\pi$. Take every $r_i$
equal to this last ratio $G/(2KT)$ in (5). Then
$G^2\le4KTD_s(x,y)$, proving (6). $\square$

**Two consequences.** On any sequence with $W/\Phi\to1$, all plays
of a given orientation with deficit $o(\Phi)$ have the same fields
up to $o(\Phi)$ in $\ell^1$, uniformly over these plays. In the
opposite direction two plays with $sQ\ge(1-\epsilon)\Phi$ and
$\|f(x)-f(y)\|_1\ge\delta\Phi$ force
$$
 \frac{W}{\Phi}\ge
 \frac{1-\epsilon+\sqrt{(1-\epsilon)^2+\delta^2/(4\pi)}}2 .         \tag{7}
$$
This is a strict gain if $\delta^2>16\pi\epsilon$.

For a Boolean maximizer $sQ(x)=\Phi$ on a complete signing, flip
only coordinate $j$ to obtain $y$. Then $g_i=1$ at every $i\ne j$,
$g_j=f_j(x)\ge0$ and $D_s(x,y)=W_s-\Phi+f_j(x)$. Thus
$$
 W_s-\Phi+f_j(x)\ge\frac{(n-1+f_j(x))^2}{2\pi T}.                   \tag{8}
$$
If $W=\Phi=O(n^{3/2})$, every winning field is $\Omega(\sqrt n)$.
If $W-\Phi=o(n^{3/2})$ only, (8) alone does not force such a floor.

## 4. Arbitrary mixtures in one orientation

Write $F_{p,s}$ for the supremum of $\mathbb E\,sQ(X)$ with **fixed**
$s$ and $\mathbb E|X_i|^p\le1$ for every $i$. Denote by $F_p$ the
same supremum allowing arbitrary joint laws of $(s,X)$. Thus $F_p$
here means $F_t(A)$ of [contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md)
at $t=1-2/p$. No stationarity or uniqueness of the optimal law is
needed. In this notation $T=W_++W_-$.

For $p\ge4$ the following bounds are uniform in dimension:
$$
 \begin{split}
 F_{p,s}&\le W_s+E_p,\qquad
 E_p=\pi T\left[\frac{5}{p^2}+(2/3)^{p/2-1}\right],\\
 F_p&\le 2^{2/p}(W+E_p).                                          \tag{9}
 \end{split}
$$
In particular for $W_s=P_s$ the one-orientation gain is
$O(W/p^2)$. The factor $2^{2/p}$ in the unrestricted result is
retained.

**Proof.** Whenever coordinates have second moments bounded by
$a^2,b^2$, respectively, (2) implies
$$
 |\mathbb E\,s U^T A V|\le \pi T ab,\qquad
 |\mathbb E\,s Q(U)|\le K T a^2.                                   \tag{10}
$$
Indeed $B\succeq\pm A$ bounds the pointwise bilinear form by
$\sqrt{(U^TBU)(V^TBV)}$. The sign can depend on the vectors.

Clip $X$ to $Y$ at magnitude $3/2$. The lost score is at most
$\pi T(2/3)^{p/2-1}$ by applying (10) to $(X+Y)/2$ and $X-Y$,
whose coordinate $L^2$ norms are at most one and $(2/3)^{p/2-1}$.
Put $a_i=\max(|Y_i|,1-1/p)$ and $e_i=a_i-1$. Then
$$
 |e_i|\le1/2,\qquad
 \mathbb E e_i\le0,\qquad \mathbb E e_i^2\le2/p^2.                \tag{11}
$$
Indeed $a_i\le1+(|Y_i|^p-1)/p$ by the tangent line. The negative
part has magnitude at most $1/p$ and the positive part satisfies
$(r-1)^2\le r^p/p^2$ for $r\ge1$: the largest ratio occurs at
$r=p/(p-2)$, with $p^2(r-1)^2/r^p=4(1-2/p)^{p-2}\le1$.
The last expression decreases from one for $p\ge4$ by
$\log(1-u)\le-u$.

Given $Y$, draw independent signs $x_i$ of means $Y_i/a_i$.
Then $sQ(Y)$ is the conditional expectation of
$$
 sQ(x)+\sum_i e_i f_i(x)+sQ(e\odot x),
$$
where $\odot$ denotes coordinatewise multiplication. Fix an
orientation-$s$ winner $y$, so $f_i(y)\ge0$ by single-spin flips.
Use (5) with $r_i=2|e_i|$ to obtain
$$
 \sum_i e_i(f_i(x)-f_i(y))
 \le W_s-\tfrac12(sQ(x)+P_s)+4K\sum_i h_i e_i^2 .
$$
The term with $f(y)$ has nonpositive mean by (11). Adding $sQ(x)$
to the right leaves at most $W_s$ before the quadratic error since
$sQ(x)\le P_s$. The two quadratic errors together are bounded by
$5K\sum_i h_i\mathbb E e_i^2\le5\pi T/p^2$ by (2). This proves the
first line of (9). If the sign probabilities are $q_s$, scale
$X$ given $s$ by $q_s^{1/p}$ to obtain a feasible one-orientation
law whenever $q_s>0$. Now sum with factors $q_s^{1-2/p}$ and use
concavity. $\square$

## 5. One play per orientation captures the first-order gain

Let $J_p$ be the same real moment problem as $F_p$ but restricted
to laws supported on at most **one** vector per sign. Set
$\gamma=(W-\Phi)/W$. For $p\ge4$ and $1\le l\le p/2$, put
$d=l/p$, $u=(1+d)^{1-p/2}/p$ and $D_0=\gamma+2\pi(u+d+d^2/2)$.
Then
$$
 0\le \frac{F_p-J_p}{W}
 \le 2\pi(u+d^2)+4\sqrt{\pi}\,d\sqrt{D_0}
       +\frac{2\pi e^{-l}}p .                                     \tag{12}
$$
Thus as $W/\Phi\to1$ and $p\to\infty$, with **no relative rate**
required, $F_p-J_p=o(\Phi/p)$. Multiply (12) by $p$, first fix $l$
and then let it grow, using $pu\to e^{-l/2}$. Exhibiting a gap of
order $\Phi/p$ beyond $J_p$ along such exponents would rule out
affine tightness on that sequence.

**Proof.** Take a feasible law of score at least $\Phi-\eta$
and let $\eta\downarrow0$ along maximizing laws. Use $Y,a_i,e_i,x$
from §4 with ceiling $1+d$ and floor $1-d$. Then $|e_i|\le d$,
$\mathbb E a_i^p\le1+e^{-l}$ and $\|X_i-Y_i\|_2\le u$, the last
by applying $(r-1)^2\le r^p/p^2$ to $r=|X_i|/(1+d)\ge1$ on the
clipped part. Put $D=W-\mathbb E\,sQ(x)$. The clipping error,
(10) and the uniform bound on $|e_i|$ give
$$
 0\le D\le W-\Phi+\eta+\pi T(u+d+d^2/2)\le W D_0+\eta.
$$
Keep the distribution of $(s,x)$ but replace the amplitudes by
$1+\bar e_i(s)$, where $\bar e_i(s)=\mathbb E(e_i\mid s)$. Write
$Z=(1+\bar e(s))\odot x$. The two quadratic errors together cost
at most $\pi T d^2$ by (10). For the difference of linear terms
take independent copies $(x,e),(x',e')$ **given the same sign**.
Conditional covariance gives
$$
 \mathbb E\sum_i(e_i-\bar e_i(s)) f_i(x)
 =\tfrac12\mathbb E\sum_i(e_i-e_i')(f_i(x)-f_i(x'))
 \le d\sqrt{8\pi TD}
$$
by (6) and Cauchy–Schwarz, as $\mathbb E D_s(x,x')\le D$.
Jensen gives $\mathbb E(1+\bar e_i(s))^p\le1+e^{-l}$. Select, for
each sign of positive probability, one best Boolean $x$ with these
amplitudes and then divide both vectors by $(1+e^{-l})^{1/p}$.
This proves $\mathbb E\,sQ(Z)\le(1+e^{-l})^{2/p}J_p$.
By (10), $J_p\le\pi T/2\le\pi W$, so the extra term is bounded by
$2\pi W e^{-l}/p$. Combining these estimates, letting $\eta$ tend
to zero and using $T\le2W$ proves (12). $\square$

**Why keep the two signs?** Take two blocks of equal even order $m$
with off-diagonal entries $+1$ and $-1$ respectively. Give the cross
block a sign matrix of operator norm $o(m)$. Such matrices exist
because for a random $m$ by $m$ sign matrix $C$,
$\mathbb E\operatorname{tr}(CC^T)^2=2m^3-m^2$, by summing squares
of row inner products. The cross contribution is $o(m^2)$ even
on vector plays by Frobenius Cauchy–Schwarz. In either orientation
one block contributes at most $m(m-1)/2$ and the other at most
$m/2$ on unit vectors, by expanding the squared norm of their sum.
Thus $W\le m^2/2+o(m^2)$, while $\Phi\ge m(m-1)/2$ by restriction.
Use each sign half the time, playing $2^{1/p}$ on its good block
and zero elsewhere. This gives $J_p\ge2^{2/p}m(m-1)/2$.
Taking $m\to\infty$ first and using (9) shows that the coefficient
$2\log 2$ of $1/p$ in this general upper estimate is sharp. These
boards have score of order $m^2$, outside the minimizing scale.

**Scope.** The implication is one-way. The field tests give reasons
why an affine lift can fail on a particular source. Having the same
winning fields does not itself certify an upper bound on $W$ or on
the lift. No step establishes the needed estimates on a sequence
of exact minimizers, or compares the actual normalized minima at
two arbitrary orders.
