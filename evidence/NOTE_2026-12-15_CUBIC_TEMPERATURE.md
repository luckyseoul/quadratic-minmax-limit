# One temperature for all comparisons at a selected order

15 December 2026. Supporting analytic draft for independent review.
This uses the [vertex price argument](NOTE_2026-12-14_VERTEX_PRICES.md)
with a different objective. The motivation is the choice of a common
stage before the next test in [the new preprints](NOTE_2026-12-15_PREPRINT_DELTA.md#5-what-mixed-readings-restore).
No preprint theorem is needed here.

**Result.** If the normalized minima oscillate, there are exact
minima of the ordinary symmetric pressure at which a single raw
temperature works against **all** competitors of every order. The
normalized inverse temperatures stay between $K$ and $20K$ for a
fixed sufficiently large $K$. The threshold for deleting one vertex
includes a subtraction of the Gibbs relative entropy per vertex,
bounded away from zero. There is another nonnegative term for the
change in the preferred temperature of a restriction. The key inequality
is (8). A comparison with an uncontrolled vanishing bias occurs even
without assuming oscillation. Thus its sign and rate matter.

## 1. A penalty independent of the order

Use complete symmetric signings, $Q_A(x)=x^TAx/2$,
$\Phi(A)=\max_x|Q_A(x)|$, $m_n=\min_A\Phi(A)$ and
$\alpha_n=m_n/n^{3/2}$. Let $L,H$ be the lower and upper limits of
$\alpha_n$. The reference law $u$ on $(s,x)$ makes all the signs
independent and uniform, including $s$. Set $Y_A=sQ_A(x)$ and
$$
 F_A(\beta)=\log\mathbb E_u e^{\beta Y_A},\qquad
 U_A(T)=T F_A(1/T),\qquad U_A(0)=\Phi(A).
$$
Use natural logs. Write $\mu_{A,T}$ for the Gibbs law at temperature
$T>0$ and $D_A(T)=D(\mu_{A,T}\Vert u)$ for relative entropy.

For a fixed $K\ge100$ put
$$
 j_A(T)=U_A(T)+K^2 T^3/3,\qquad
 J_K(A)=\min_{T\ge0}j_A(T),\qquad
 M_K(n)=\min_{|A|=n}J_K(A),\qquad f_K(n)=M_K(n)/n^{3/2}.             \tag{1}
$$
Here $|A|$ denotes the order. A cubic in the **raw** temperature
has the same scaling as the target energy when $T$ is proportional
to $\sqrt n$. Its value at any one temperature is independent of
the order. It cancels exactly in comparisons.

For $n\ge2$ the minimizing $T_A$ is unique and positive. Indeed
$U_A'=-D_A$ and $U_A''=\mathrm{Var}_{\mu_{A,T}}(Y_A)/T^3$.
As $T\downarrow0$, $D_A$ tends to the negative log of the uniform
mass of the maximizing set, strictly positive since $Y_A$ is
nonconstant. Hence at $T_A$, writing $\mu_A^*=\mu_{A,T_A}$,
$D_A^*=D_A(T_A)$ and $E_A=\mathbb E_{\mu_A^*}Y_A$, we have
$$
 D_A^*=K^2T_A^2,\qquad
 J_K(A)=E_A-\tfrac23 T_A D_A^*
       =\max_\nu\left\{\mathbb E_\nu Y_A-
                  \frac{2}{3K}D(\nu\Vert u)^{3/2}\right\}.           \tag{2}
$$
For the last equality, $U_A(T)\ge\mathbb E_\nu Y_A-TD(\nu\Vert u)$
by nonnegativity of relative entropy to the Gibbs law. Minimize the
right side plus the cubic over $T\ge0$. Equality holds at $\mu_A^*$.
At orders zero and one take $T_A=0$, $\mu_A^*=u$ and $J_K(A)=0$.

The maximizing set contains an antipodal pair. Apply (2) to the
uniform distribution on this pair to get, with $a=2(\log2)^{3/2}/3$,
$$
 \Phi(A)-a n^{3/2}/K\le J_K(A)\le\Phi(A),\qquad
 0\le\alpha_n-f_K(n)\le a/K.                                      \tag{3}
$$
Also $D_A^*\le n\log2$, since the Gibbs density is at most $2^n$
by the same pair. At any fixed $T$ adding vertices cannot lower $U_A$
by Jensen over the new spins, so $M_K(n)$ is nondecreasing.

For every competitor $B$, at every $T>0$ there is an exact remainder
$$
 \begin{aligned}
 R_B(T)&=\frac{j_B(T)-J_K(B)}{T}\\
 &= D(\mu_B^*\Vert\mu_{B,T})+
       \frac{K^2}{3}(T-T_B)^2(1+2T_B/T)\ge0 .                     \tag{4}
 \end{aligned}
$$
Indeed $U_B(T)=E_B-TD_B^*+T D(\mu_B^*\Vert\mu_{B,T})$.
The rest follows from (2) and factoring the difference of cubics.
In particular $R_A(T_A)=0$.

## 2. A dimension-independent temperature range

For every sufficiently large $n$, uniformly over $K\ge100$ and
$A$ attaining $M_K(n)$,
$$
 \frac1{400}\le d_A:=D_A^*/n\le\log2,\qquad
             K\le c_A:=\sqrt n/T_A=K/\sqrt{d_A}\le20K.             \tag{5}
$$
The [stronger counting estimates](NOTE_2026-12-14_PREDICTABLE_SPINS.md)
concern a vanishing relative deficit. Here the deficit can be a fixed
small fraction. We give a direct estimate using sequential predictions
and a random replacement.

By (3) and [CORE §6](../CORE.md), $\Phi(A)\le (3/5)n^{3/2}$
eventually and $\Phi(A)-E_A\le a n^{3/2}/K<n^{3/2}/100$.
For any law $\nu$ on $(s,x)$ put $\delta=D(\nu\Vert u)/n$.
Reveal $s$ first and then the spins in a fixed order. Let
$m_i=\mathbb E_\nu[x_i\mid s,x_1,\ldots,x_{i-1}]$ and
$\epsilon_i=x_i-m_i$. The entropy chain rule gives
$\mathbb E\sum_i m_i^2\le2n\delta$ since the relative entropy of
a sign of mean $z$ from a fair sign is at least $z^2/2$ by two
derivatives. For $i>j$ the part involving $\epsilon_i x_j$
has zero expectation. Orthogonality of the martingale differences
and $\mathbb E\epsilon_i^2\le1$ give
$$
 \mathbb E_\nu Y_A-\mathbb E_\nu sQ_A(m)
 =\mathbb E_\nu\sum_i s m_i\sum_{j<i} A_{ij}\epsilon_j
 \le \sqrt{2n\delta\binom n2}\le n^{3/2}\sqrt\delta.                \tag{6}
$$

For fixed $s,m$ activate each vertex independently with probability
$1-|m_i|$. On inactive vertices use the sign of $m_i$, breaking
ties arbitrarily. On the active set $V$ use a maximizer of
$sQ_{A[V]}$ times a common fair sign. In expectation the inactive
pairs give $sQ_A(m)$ and the cross terms vanish. Thus
$\Phi(A)-sQ_A(m)\ge\mathbb E_V\max_y sQ_{A[V]}(y)$.

For $v=|V|\ge1$, abbreviate $B=A[V]$. Take a fair spin vector $X$
and $Z=s\operatorname{sgn}(BX)$, choosing either sign at ties.
Independent rounding of the vector $(2X+Z)/3$ preserves its
quadratic score in expectation. Since $\Phi(B)\le\Phi(A)$ by
restriction, the oriented maximum on $V$ is at least
$$
 \mathbb E\,sQ_B((2X+Z)/3)
       \ge \frac29 v\mathbb E|S_{v-1}|-\frac19\Phi(A)
       \ge \frac{2}{9\sqrt2}(v^{3/2}-\sqrt v)-\frac19\Phi(A).
$$
Here $S_j$ is a sum of $j$ fair signs and the final bound is also
valid for $v=0$. The walk formulas in
[the scan, §3](NOTE_2026-12-15_PREPRINT_DELTA.md#3-how-much-can-the-missing-alignment-cost)
give $\mathbb E|S_j|\ge\sqrt{j/2}$.
Indeed $\binom{2r}r/4^r\ge1/(2\sqrt r)$ for $r\ge1$ by induction
using $(2r+1)^2\ge4r(r+1)$, and $j=0,1$ are immediate.

Now $\mathbb E v\ge n(1-\sqrt{2\delta})$. Jensen and (6) imply
$$
 \frac{\Phi(A)-\mathbb E_\nu Y_A}{n^{3/2}}
 \ge\frac{2}{9\sqrt2}\left((1-\sqrt{2\delta})_+^{3/2}-1/n\right)
        -\frac1{15}-\sqrt\delta .
$$
If $\delta\le1/400$, the right side eventually exceeds $1/100$.
For instance $1-\sqrt{2\delta}>0.92$, so the power exceeds $0.88$,
and $2/(9\sqrt2)>0.15$. This contradicts the deficit bound for
$\nu=\mu_A^*$ and proves (5).

## 3. Comparing every order without rescaling

If $L<H$, fix **any** $K\ge100$ with $a/K<H-L$. Then
$\ell_K=\liminf f_K$ and $h_K=\limsup f_K$ satisfy
$\ell_K<h_K$ by (3). For either $\sigma=\pm1$ and **every** fixed
$b>0$ there exist orders $n\to\infty$ with $f_K(n)\to\ell_K$ and
$$
 M_K(k)\ge M_K(n)+
 \left(\frac{3M_K(n)}{2n}+\frac{\sigma b\sqrt n}{(\log n)^2}\right)(k-n)
             +\gamma\frac{(k-n)^2}{\sqrt{n+k}}
 \quad\text{for all integers } k\ge0,\qquad \gamma=1/10.             \tag{7}
$$
The two directions can select different orders.

Here is the [price selection](NOTE_2026-12-14_VERTEX_PRICES.md#2-what-a-gap-forces-even-under-arbitrarily-slow-drift)
with its constants checked. Take increasing triples $u<v<w$ tending
to infinity with $f_K(v)\to\ell_K$ and endpoints above a fixed
level strictly between the limits. Minimize
$f_K(k)+\sigma b/\log k$ on this window. The selected $n$ has
$f_K(n)\to\ell_K$. For $k$ in the window there is the lower bound
$k^{3/2}(f_K(n)+\sigma b(1/\log n-1/\log k))$. Its slope at $n$
is the one in (7), and its second derivative times $\sqrt k$
is $3\ell_K/4+o(1)>1/5$ on every compact positive range of $k/n$,
since $\ell_K\ge13/40-a/K>0.31$ by [CORE](../CORE.md).
Taylor's formula proves (7) there. For a violating subsequence
with $k/n\to r\ne1$ finite, dividing by $n^{3/2}$ would give
$$
 \ell_K(r^{3/2}-1-3(r-1)/2)
       \le\gamma (r-1)^2/\sqrt{1+r}.
$$
This contradicts Taylor's lower bound $3(r-1)^2/(8\sqrt{1+r})$
for the bracket. At $r=0$ use $M_K(k)\ge0$. At $r=\infty$ divide
by $k^{3/2}$ to get $\ell_K\le\gamma$. When $r=1$, monotonicity
of $M_K$ and the endpoint separation exclude a violating $k$ outside
the window. For $k<u$ use $M_K(n)\ge M_K(u)$, and for $k>w$
use $M_K(k)\ge M_K(w)$. This proves (7).

Choose **any** $A$ attaining $M_K(n)$. Write $\beta=1/T_A$ and
$\bar e_A=2\beta E_A/n$. For **every** signing $B$ of any order $k$,
$$
 F_B(\beta)-F_A(\beta)\ \ge\
 \left(\frac34\bar e_A-d_A+\frac{\sigma b c_A}{(\log n)^2}\right)(k-n)
 +\beta\gamma\frac{(k-n)^2}{\sqrt{n+k}}+R_B(T_A).                  \tag{8}
$$
Indeed subtract the same cubic at $T_A$ on each side of (7),
use $J_K(B)\ge M_K(k)$ and (4), and divide by $T_A$. Equation (2)
gives $3\beta M_K(n)/(2n)=3\bar e_A/4-d_A$.
In particular $A$ is an exact global minimum of $F(\beta)$.
At $k=n$ any tied pressure minimum must have $T_B=T_A$ by (4).
The inequality is simultaneous in $B$, even when $B$ changes all
of its edges. The [spectral bound for the modified pressure](NOTE_2026-12-15_FLIP_SCORES.md)
cannot be assumed for this unmodified minimum.

## 4. A criterion, and why its precision matters

Take $\sigma=-1$ and any $t$-vertex deletion giving $B$. With
$p_B=F_A(\beta)-F_B(\beta)$, (8) becomes
$$
 \frac{p_B+R_B(T_A)}{t}+
       \beta\gamma\frac{t}{\sqrt{2n-t}}
 \le\frac34\bar e_A-d_A-\frac{b c_A}{(\log n)^2}.                  \tag{9}
$$
For one vertex $i$, the [affinity formula](NOTE_2026-12-14_WALK_RESTRICTIONS.md#4-the-remaining-pressure-test-on-exact-minimizers)
gives $p_B=-\log\mathbb E_{\mu_A^*}\operatorname{sech}(\beta(Ax)_i)$.
Here $d_A$ is at least $1/400$ at fixed $K$ and (4) can only
strengthen the test. For example $p_B\ge0$ by Jensen, so
$K^2(T_A-T_B)^2\le(9/4)t\bar e_A$.

It would suffice, for arbitrarily large fixed $K$, to bound the
left side of (9) **from below** by
$3\bar e_A/4-d_A-C_K/(\log n)^2$ for one deletion of one minimizing
$A$ at every sufficiently large $n$. Choose $b>C_K/K$ in (9).
An alternative is one extension of cost at most the right side of
(8) with a smaller positive bias, using $\sigma=1$. These are
sufficient conditions. Neither has been proved.

**What holds without oscillation.** For every fixed $K\ge100$,
even without assuming oscillation, (7) and (8) hold along some
sequence with the signed bias coefficients $\sigma b/(\log n)^2$
and $\sigma b c_A/(\log n)^2$ replaced respectively by $o(1)$
and $c_A o(1)$. Indeed choose $N\to\infty$ with
$f_K(N)\to\ell_K$ and minimize
$f_K(k)+(\log(k/N))^2/1000$ over $k\ge2$. The minimum exists.
Since $f_K\ge0$, $n/N$ stays between positive constants. Hence
$f_K(n)\to\ell_K$ and $n/N\to1$. Use the lower comparison function
$$
 k^{3/2}\big[f_K(n)+((\log(n/N))^2-(\log(k/N))^2)/1000\big].
$$
Its slope at $n$ has bias coefficient $-2\log(n/N)/1000$.
For $k/n\to1$ the second derivative times $\sqrt k$ tends to
$3\ell_K/4-2/1000>1/5$. For every other limiting ratio use the
same contradiction as for (7).

Thus a lower bound consistently beating the entropy-adjusted neutral
threshold by a fixed positive amount at all large orders would itself
be false. The useful remaining task is to reach that threshold, to
the accuracy of the signed bias, using the common optimizing signing.
