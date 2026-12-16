# The gain from seeing the rows before choosing the spin

16 December 2026. Analytic draft for independent review.

A block of $t$ rows brings two advantages. Each spin has a
mean absolute field from each row, and the player can use the
realizations to choose among spins. [The previous comparison](NOTE_2026-12-16_FOLDED_TRANSFER.md#1-a-table-of-rewards)
kept the first advantage and used the second to increase the
variance of the smaller board. How much was lost?

At fixed positive noise, moving half the variance while keeping
the full mean field leaves a **strict excess of order at least
$t\sqrt n$** at a minimizing template, even if the smaller
board gets full credit. This holds both for the single deletion
with an extra scalar and for the growing block without one.
It rules out [the proposed uniform condition (12)](NOTE_2026-12-16_FOLDED_TRANSFER.md#5-what-the-board-gains)
with this fixed choice. For bounded thresholds the same obstruction
applies, and in the modified game even the threshold bound can
be removed. For the block we use the value of seeing
**all** the rows at once. No bound on the sum of the separate
deletion losses is needed.

The two ingredients are a differential inequality for the value
of this information and a lower bound on the price of increasing
the variance of a signing of bounded normalized score.

## 1. The value of the information

Normalize scores by $\sqrt m$ where $m$ is the number of surviving
vertices. Take two orientations $s=\pm1$, any integrable scores
$f_s(x)=f_s(-x)$ on spins $x\in\{-1,1\}^m$, and $t$ integrable rows $p_i$.
They may be jointly random and are independent of all the
Gaussians below. Fix $h>0$. At $0\le w\le h$ take the independent
centered Gaussian additions in this table.

| Variable | Variance per coefficient |
| --- | ---: |
| Row entries $g_{ij}$ | $w$ |
| Survivor edges $N_{jk}$ | $(h-w)t/(2m)$ |
| Shared scalar $Z$ | $wmt/4$ |

Write $Q_N(x)=\sum_{j<k}N_{jk}x_jx_k$. With
$\psi_w(a)=\mathbb E|a+\sqrt w\,G|$ for a standard normal $G$,
use the fourth-root choice of [the earlier path](NOTE_2026-12-16_FOLDED_TRANSFER.md#2-changing-the-row-strength).
Put
$$
 \begin{aligned}
 c&=(w/h)^{1/4},& a_{ix}&=|p_i\cdot x|/\sqrt m,\\
 L_{ix}&=|(cp_i+g_i)\cdot x|/\sqrt m,&
 P_{ix}&=\psi_w(ca_{ix}),\\
 B_{s,x}&=\frac{f_s(x)+sQ_N(x)+sZ}{\sqrt m}
                   +\sum_i\psi_h(a_{ix}),\\
 F(w)&=\mathbb E\max_{s,x}\{B_{s,x}+\sum_i(L_{ix}-P_{ix})\},&
 V(w)&=\mathbb E\max_{s,x}B_{s,x}.
 \end{aligned}                                                       \tag{1}
$$
Thus $F(0)=V(0)$ and $F(h)$ uses the actual Gaussian rows.
The difference $A(w)=F(w)-V(w)\ge0$ is the expected gain from
choosing the spin after seeing the rows. The scalar and the
survivor are observed either way.

For $0<w<h$ and $h\le v$ with $v>0$ fixed, there is $k_v>0$
independent of all scores and sizes such that
$$
       \boxed{\displaystyle F'(w)\ge k_v t\,
           \frac{(A(w)/t)^2}{1+A(w)/t}.}                             \tag{2}
$$

**Proof.** Let $(S,X)$ win in $F(w)$. For each row $i$ condition
on all randomness except $g_i$. Subtract the realized absolute
field $L_{ix}$ of that row in (1), leaving its compensation in
place. Call the deficit of $(s,x)$ from the maximum of the resulting
scores $d_{i,s,x}$. Write
$$
 D_i=\mathbb E_{g_i}(L_{iX}-d_{i,S,X}),\quad
 d_i=d_{i,S,X},\quad P_i=P_{iX},\qquad e_i=D_i+d_i-P_i .
$$
Every candidate can be tested before drawing $g_i$. Thus $e_i\ge0$
even after selection, and $D_i\ge\psi_w(0)$.
The crucial averaging identity and inequality are
$$
    \mathbb E\sum_i e_i
       =\mathbb E\sum_i(L_{iX}-P_i)\ \ge\ A(w).                      \tag{3}
$$
For the equality use iterated expectation. For the inequality use
$B_{S,X}\le\max B$ pointwise.

Let $\varphi_w$ be the normal density of variance $w$ and
$\mathcal K_w(y)=\varphi_w(\psi_w^{-1}(y))$, using the inverse
on the nonnegative half-line. Equation (9) of
[the comparison](NOTE_2026-12-16_FOLDED_TRANSFER.md#3-the-winning-spin-may-have-an-unequal-field)
at threshold zero gives
$$
       F'(w)\ge\mathbb E\sum_i
       \left\{\frac{e_i}{4w}
                +\frac{\mathcal K_w(D_i)-\mathcal K_w(P_i)}2\right\}. \tag{4}
$$
Indeed give each row its own parameter $w_i$ and split $N,Z$
into sums of independent additions, one per row. The single-row
proof applies to each partial derivative with the other rows held
fixed. Sum them on the diagonal $w_i=w$. The differentiation
is valid at interior positive variances by the Gaussian and
finite-maximum arguments of that proof.

Each summand in braces is at least $k_v e_i^2/(1+e_i)$.
For $D_i\le P_i$ use $\mathcal K_w$ decreasing. Otherwise put
$\delta=D_i-P_i>0$ so $e_i=\delta+d_i$. Define
$U_w(y)=y/(4w)+\mathcal K_w(y)/2$ and $l_w=\psi_w(0)$.
The brace is
$$
  \frac{d_i}{4w}+U_w(P_i+\delta)-U_w(P_i)
  \ \ge\ \frac{d_i}{4w}+U_w(l_w+\delta)-U_w(l_w) .                  \tag{5}
$$
This follows by convexity. At $w=1$ the last difference with
increment $u$ is bounded below by $c_0 u^2/(1+u)$ for $u\ge0$
and some $c_0>0$. In detail, $U_1'(l_1)=0$, $U_1$ is strictly
convex, and the ratio to $u^2$ has a positive limit at zero.
To see the limit put $u=\psi_1(a)-\psi_1(0)$ and expand
$$
 u=\varphi_1(0)(a^2-a^4/12+O(a^6)),\qquad
 U_1(l_1+u)-U_1(l_1)=\varphi_1(0)(a^4/24+O(a^6)).
$$
At infinity the ratio to $u$ tends to $1/4$. Now use
$U_w(y)=w^{-1/2} U_1(y/\sqrt w)$, so the lower bound in (5)
includes $c_0\delta^2/(w(\sqrt w+\delta))$. Since $0<w\le v$
this and $d_i/(4w)$ suffice. For instance
$y^2/(1+y)$ has derivative between zero and one for $y\ge0$,
so increasing $\delta$ to $\delta+d_i$ adds at most $d_i$.
Finally $y^2/(1+y)$ is convex and increasing. Apply Jensen to
(4) over the randomness and the row index, and use (3).

## 2. A positive price for increasing the variance

We will apply (2) to a survivor with independent sign reversals.
Here is a separate fact about that law. Take any order-$m$ signing
$B$ with $\Phi(B)=\max_x|Q_B(x)|\le C m^{3/2}$. Use independent
$X_e=\pm B_e\sqrt{1+v}$ with mean $B_e$ and variance $v>0$.
Let $U(s,x)$ be any potential independent of these signs and
the Gaussian additions below, with
$\mathbb E\max_{s,x}|U(s,x)|=o(m^{3/2})$.
Let $G_y$ have independent centered Gaussian edges of variance $y$.
Allow one or both orientations. In **unnormalized** units put
$$
 M(y)=\mathbb E\max_{s,x}\{s Q_{X+G_y}(x)+U(s,x)\}.
$$
Uniformly as $m$ grows, for $0\le y_1\le y_2=o(1)$,
$$
 \boxed{\displaystyle M(y_2)-M(y_1)\ge
       c_{C,v}(y_2-y_1)m^{3/2}-O_v(m^{3/8}\log^3(2m)),\qquad
       c_{C,v}>0 .}                                                  \tag{6}
$$
Here and below uniformity in an $o$ hypothesis uses a common bound
tending to zero on the indicated scale.

**An improvement of order $m^{3/2}$.** First omit $G_y,U$.
Choose $s,x$ maximizing $sQ_B(x)$ over the allowed orientations.
Split the vertices into $I,J$ of sizes $\lfloor m/2\rfloor$ and
$\lceil m/2\rceil$. For each $i\in I$ independently compute
$$
               R_i=\sum_{j\in J}s x_i x_j(X_{ij}-B_{ij}).
$$
Fix $L=18(C+1)$. There is $p=p(C,v)>0$ such that
$\Pr(R_i\le-L\sqrt m)\ge p$ for every $i$ at all large orders.
Here is an elementary uniform argument. A sum $Y$ on $l$ of
these independent entries has variance $\sigma^2=lv$ and fourth
moment at most $4\sigma^4$ for all large $l$ by expansion and
boundedness. Hölder gives $\mathbb E|Y|\ge\sigma/2$.
Its negative part therefore has mean at least $\sigma/4$.
Removing values of that part below $\sigma/8$ leaves expectation
at least $\sigma/8$, so Cauchy–Schwarz gives probability at
least $1/64$ of $Y\le-\sigma/8$. Partition $J$ into $k$ groups
as equally as possible with $k$ fixed and $kv\ge256 L^2$.
Each group eventually has size at least $m/(4k)$. Require this
event on all groups and take $p=64^{-k}$.

Flip $x_i$ only on this event of a sufficiently negative row
sum, using an additional independent coin to make the probability
**exactly** $p$ for each vertex. Thus the flip indicators are
independent with a common probability. The centered cross terms
gain at least $2p L\sqrt m\,|I|$ in expectation, and the other
centered edges still have mean zero. The deterministic cross
terms lose at most $2p\Phi(B)$ and the internal terms on $I$
lose at most $4p(1-p)\Phi(B)$. Indeed the cross sum is half the
difference upon reversing $I$, and the internal sum is an
average after randomizing the outside spins. Both have absolute
value at most $\Phi(B)$. Consequently the improvement over the
best deterministic value exceeds $c\,m^{3/2}$ for a fixed
$c=c(C,v)>0$ and large $m$.

**Converting this to a derivative.** Set $T=m^{1/8}$ and use the
unnormalized log sum in energy units $T\log\sum\exp(\mathrm{score}/T)$.
At any $y$ in the indicated interval, multiply $X-B$ by a real
amplitude $a$, holding $B,G_y,U$ fixed. The expected log sum is
convex in $a$. Its increase from zero to one is still at least
$c\,m^{3/2}/2$ uniformly. The log sum differs from a maximum
by at most $(m+1)T\log 2$, and the extra terms cost
$o(m^{3/2})$ since $\mathbb E\Phi(G_y)=O(\sqrt y\,m^{3/2})$
by the Gaussian exponential bound and the potential satisfies
the hypothesis.

At amplitude one the amplitude derivative is
$\mathbb E\sum_e(X_e-B_e)\langle s x_j x_k\rangle$ for
$e=jk$, with brackets denoting averages from the exponential
weights. By [the two-point covariance calculation](NOTE_2026-12-16_CUT_COMPARISON.md#4-a-deletion-comparison-for-random-signs)
it is **at most**
$$
  2v\exp(4\sqrt{1+v}/T)\sum_e D_e/T ,
$$
where $D_e$ is the mean probability of different signed products
on $e$ in two independent draws from those weights on the same
board. Indeed the conditional covariance is $v$ times the
uniform average of the second derivative in that edge over
$[-\sqrt{1+v},\sqrt{1+v}]$. Its ratio to $2v$ times the conditional
mean disagreement divided by $T$ is bounded using the variation
of that derivative on this interval. If both quantities vanish
the inequality is automatic.

By convexity the amplitude derivative is at least the increase
from zero to one. The sum $\sum_e D_e/T$ is exactly the derivative
in $y$ of the expected log sum by Gaussian integration by parts.
It is therefore at least $c_{C,v}m^{3/2}$. Integrate and use
[the smoothing estimate (5)](NOTE_2026-12-16_NEAR_WINNERS.md#3-smoothing-at-the-scale-of-one-deletion)
at $y_2$, conditioning on the independent additions and rescaling
by $\sqrt{1+v}$. The hard maximum at $y_1$ is at most the log
sum there. This proves (6).

## 3. A strict block comparison

Use the setting of [the block comparison (10)](NOTE_2026-12-16_FOLDED_TRANSFER.md#4-a-block-and-actual-reversals).
In particular $m=n-t$, $1\le t\le\lceil\log^4(en)\rceil$, and
the order-$n$ signing $A_0$ has survivor $B$ and cross rows $R_i$.
Assume $\Phi(B)\le C m^{3/2}$. Let $H(A_0;v,z)$ be the expected
absolute maximum after independent two-point reversals of
variance $v$ at unchanged means and an independent shared centered
normal of variance $z$ inside the absolute value.

Use $h_0\le h\le v$ with $h_0>0$, threshold zero, and transfer
rate $r=h/2$. Take $0\le z'=O_v(n^2)$ with either $t\to\infty$ or
$z'\ge c_1 m^2$ for some fixed $c_1>0$. Put $z=z'+hmt/4$.
Take independent cross rows $W_i$ at variance $v-h$ with means
$R_i$, a centered normal $Z'$ of variance $z'$, and a two-point
survivor $X'$ at variance $u=v+ht/(2(m-1))$ with mean $B$.
Define
$$
 Y=\max_x\left\{|Z'+Q_{X'}(x)|+
      \sqrt m\sum_i\psi_h(|W_i\cdot x|/\sqrt m)\right\}.
$$
Then at all sufficiently large orders
$$
       \boxed{\displaystyle
 H(A_0;v,z)\ \ge\ \mathbb E Y+c_*t\sqrt m,\qquad
 c_*=c_*(C,v,h_0)>0 .}                                              \tag{7}
$$
For the game without a scalar one can also set $z'=0$ and omit
the starting scalar if $t\to\infty$, with a smaller constant.

**Proof.** Take $f_s(x)=s(Z'+Q_X(x))$ in (1), with $X$ at
variance $v$, and $p_i=W_i$. First compare the values $V(0)$ and
$V(w)$ before applying (2). The table
$\sqrt m\sum_i\psi_h(a_{ix})$ and the independent scalar $Z'$
together give an admissible potential in (6). Its expected sup
norm is $O_v(tm+n)=o(m^{3/2})$ by the triangle inequality.
Apply (6) with $y_2=ht/(2m)$, $y_1=(h-w)t/(2m)$ and account
for the extra scalar variance $wmt/4$ in $V(w)$.

For $t\to\infty$ this scalar changes the unnormalized expectation
by at most $\sqrt{wmt/4}=o(t\sqrt m)$. For
$z'\ge c_1 m^2$, couple the scalars using the same
standard normal. The difference of standard deviations is
$O_{v,c_1}(t)=o(t\sqrt m)$. Thus **in either of these regimes**
there is $a>0$ uniform in $h\ge h_0$ such that
$$
     \frac{V(0)-V(w)}{t}
        \ge c_{C,v}\frac{w}{2}-o(1)\ge a\quad (h/2\le w\le h).       \tag{8}
$$
By (2) and continuity $F(w)\ge F(0)=V(0)$. Hence
$A(w)\ge at$ on this whole interval. Integrate (2) to obtain
$$
      F(h)-F(0)\ge (h_0/2) k_v t\,a^2/(1+a).                        \tag{9}
$$
Finally use the two sign replacements of
[the remainder draft (9)](NOTE_2026-12-16_ROW_REMAINDER.md#4-moving-only-the-variance-that-is-needed)
as explained after (10) of the folded comparison. Their cost plus
the internal charge is $O_v(t n^{3/8}\log^3(2n)+t^2)=o(t\sqrt m)$.
This proves (7) in the two stated regimes. For $z'=0$ and a
growing block, introducing the starting scalar also costs
$o(t\sqrt m)$, proving the last assertion.

## 4. Positive thresholds in a bounded interval

In fact (7) holds uniformly for $0\le b\le b_*$ with $b_*<\infty$
fixed. Replace $\psi_h$ in $Y$ by $V_{h,b}$ from
[(1) of the folded comparison](NOTE_2026-12-16_FOLDED_TRANSFER.md#1-a-table-of-rewards)
and $h/2$ in $r$ by the corresponding integrated rate, so
$u=v+rt/(m-1)$ and $z=z'+rmt/2$. The constant may now depend
on $b_*$. We give the details because at a positive threshold the
simple bound by $e_i$ in (4) need no longer follow from the
scalar inequalities alone.

Use $c,\rho$ and $C_x$ of
[the threshold path](NOTE_2026-12-16_FOLDED_TRANSFER.md#2-changing-the-row-strength)
for every row, so $C_{ix}=\psi_h(B_{ix})-\psi_w(cB_{ix})$ with
$B_{ix}=\max(a_{ix},b)$. Use independent survivor additions
of variance $t\int_w^h\rho(y)\,dy/m$ and scalar variance
$mt\int_0^w\rho(y)\,dy/2$. In (1) replace the table entry in
$B_{s,x}$ by $C_{ix}+P_{ix}$. This entry is at most $\psi_h(a_{ix})$
since
$$
 \frac{d}{dw}(C_{ix}+P_{ix})
     = U(P_{ix})-U(\psi_w(cB_{ix}))\ge0,\qquad
 U(d)=\gamma d+\rho\mathcal K_w(d),\qquad \gamma=(1-\rho)/(2w).
$$
The function $U$ is minimized at $q_*=\psi_w(cb)$.
The difference between this mean table and the initial table
$V_{h,b}$ might offset the price in (8). We show it is small
if the comparison has small derivative. We use the interval
$[h/2,h]$ and compare directly to the table on the final smaller
board.

### What vanishing curvature loss would require

Work on $h/2\le w<h$, with $h_0\le h\le v$, $0\le b\le b_*$.
The parameters lie in a compact range, $w$ and $\gamma$ bounded
away from zero. This follows from (4) in the folded comparison
and continuity at $b=0$ from the ratio formula there. In
particular $c\ge(w/h)^{1/4}$, by integration of
$c'/c\le1/(4w)$. Condition on the other randomness as in (3),
fix one row, and suppress its index. Write $D$ for its conditional
mean gain, $d$ for the deficit at the selected response, $P$ for
its mean field and $P^*=\psi_w(c\max(a_X,b))=\max(P,q_*)$.
Let $u=x_*/\sqrt m$ be a normalized spin of deficit zero,
orienting its representative so that $p\cdot u\ge0$.
The normalized realized gain as a function of the added normal
coordinate $g$ along $u$ is
$$
 f(g)=\max_{s,x}\{|(cp+G^\perp)\cdot x/\sqrt m+
             g\, u\cdot x/\sqrt m|-d_{s,x}\}
         =\int |g-\beta|\,d\nu(\beta).
$$
Here $G^\perp$ is the orthogonal part of the Gaussian row, and
$\nu$ is a probability measure depending on it. The representation
and the extreme intercepts follow from
[the slope proof (5)](NOTE_2026-12-16_ROW_REMAINDER.md#3-from-a-rows-gain-to-its-curvature).
In particular $\int\beta\,d\nu=-cp\cdot u$ for every realization.
Define the conditional slack
$$
 \begin{aligned}
 J&=\mathbb E_\perp\int \varphi_w(\beta)\,d\nu-\mathcal K_w(D),\\
 R&=\rho J+\mathbb E_g^{\rm row}
          [U(D)-U(P^*)+\gamma d].
 \end{aligned}                                                      \tag{10}
$$
The last expectation is over the entire Gaussian row. Here $J\ge0$
by strict convexity and $D=\mathbb E_\perp\int\psi_w(|\beta|)\,d\nu$.
The expression in brackets is pointwise nonnegative by
[the folded comparison (9)](NOTE_2026-12-16_FOLDED_TRANSFER.md#3-the-winning-spin-may-have-an-unequal-field).
Retaining the Jensen difference in that proof gives
$F'(w)\ge\mathbb E\sum_i R_i$ along this simultaneous path.

**Conditional claim.** For any sequence of these conditional
problems, with no fixed bound on the number of candidates,
$$
 R\to0\quad\Longrightarrow\quad
 \mathbb E_g^{\rm row}\big[e+(b-a_X)_+^2\big]\to0 ,
 \qquad e=D+d-P.                                                    \tag{11}
$$
Moreover the expectation on the right is always at most $C'(1+R)$
for a uniform constant. Indeed the bracket in (10) is at
least $\gamma e-\gamma(q_*-P)_+-\rho\mathcal K_w(P^*)$.
The two subtracted terms are bounded. Thus if $R\to0$, the
variables $e$ are uniformly integrable along the sequence.
It suffices to show convergence in probability.

Pass to subsequences so the parameters have limits. If
$D\to\infty$, the bracket diverges uniformly for bounded $P$,
using $d\ge0$. Therefore $P\to\infty$ in probability, $P^*=P$
with high probability and $\mathcal K_w(P)\to0$. The same
bound on the bracket then gives (11). Otherwise take $D$ to
have a finite limit. If it is strictly below the limit of $q_*$
the bracket is bounded below away from zero. Indeed for
$P^*=q_*$ use strict minimality, and otherwise $P>D$ eventually,
so the bracket is at least $\rho(\mathcal K_w(D)-\mathcal K_w(P))$.
If $D$ has limit strictly above that of $q_*$, then $P$ must
approach $D$ in probability. Below $D$ use strict increase of
$U$ above $q_*$ on $P^*\ge q_*$ and above $D$ use strict decrease
of $\mathcal K_w$. These bounds are uniform at fixed separation
by continuity and monotonicity. It follows that $d\to0$ in
probability and (11) holds.

It remains to treat $D-q_*\to0$. Again $P$ cannot exceed $D$ by
a fixed positive amount with appreciable probability. On $P\le q_*$
the bracket bounds $\gamma d$, and on $P>q_*$ its other terms
tend to zero in probability. Hence $d\to0$ in probability.
For $b\to0$ this already suffices because $P\ge\psi_w(0)$.
Otherwise pass to a limit with $cb\to B>0$, and put
$A=\lim cp\cdot u$ after extraction. A candidate of deficit zero
gives $0\le A\le B$ by (6) of the folded comparison.

**The two possible bends.** Since $J\to0$, under the joint law
of the orthogonal randomness and the measure $\nu$,
$\mathbb E||\beta|-B|\to0$. To justify this, subtract the tangent
line to $\mathcal K_w$ at $D$ inside the Jensen difference.
Its expected remainder is $J$. Strict convexity bounds the
remainder away from zero at any fixed positive separation from
$D$ on a compact interval of arguments. The negative tangent
slope, bounded away from zero here, also gives a linear lower
bound for sufficiently large arguments. Thus
$\psi_w(|\beta|)-D\to0$ in mean absolute value and the same
argument with continuity of the inverse and $\psi_w(y)\ge y$
gives the assertion.

The intercept identity now implies
$$
  \mathbb E_\perp\sup_{g\in\mathbb R}|f(g)-f_*(g)|\to0,\qquad
  f_*(g)=\frac{B+A}{2B}|g+B|+\frac{B-A}{2B}|g-B|.                  \tag{12}
$$
Indeed round the knots to $\pm B$ at mean cost tending to zero.
Their conditional mean must then be within that same error
of $-cp\cdot u$. The two weights are determined by the mean
and the two absolute values differ by at most $2B$.

Every candidate of deficit at most $1$ must now have
$|u\cdot x/\sqrt m|\to1$ uniformly. Otherwise at $g=0$ such
a candidate has an independent normal contribution of variance
$w(1-(u\cdot x/\sqrt m)^2)$ bounded away from zero. Its absolute
value exceeds $B+2$ with probability bounded away from zero
even allowing any deterministic shift. This follows by taking
the tail on the side of the shift. It contradicts (12) at zero.

If $A<B$, the slope of $f_*$ on $(-B,B)$ is $A/B<1$ and
nonnegative. On $[-B/2,B/2]$ all subgradients of $f$ would
then have absolute value bounded away from one with probability
tending to one over $G^\perp$. Bound them by the two secants
out to distance $B/4$ and use (12). Yet the independent
coordinate $g$ falls in this interval with probability bounded
below. With probability tending to one the selected response
has deficit at most one, so a maximizing affine piece has slope
of absolute value tending to one. This contradiction proves $A=B$.

Now $f_*(-B)=0$. For every fixed candidate, taking expectations
at $-B$ in (12) gives
$$
 \left|cp\cdot x/\sqrt m-B\,u\cdot x/\sqrt m\right|
       \le d_{s,x}+\mathbb E_\perp f(-B).
$$
This is simultaneous for all candidates, by Jensen on the
orthogonal component separately for each one. Apply it to the
selected response, using $d\to0$ and the overlap bound above.
It gives $ca_X\to B$ in probability. This proves (11) in the
last case.

### From a conditional row back to the block

For each $w$ let $V_0(w)$ be the value before seeing the rows
using the **initial** table $V_{h,b}(a_{ix})$ throughout, and
the current survivor and scalar. Thus $F(0)=V_0(0)$.
As in (8), for $h/2\le w<h$ we have
$$
    V_0(0)-V_0(w)\ge at .
$$
Indeed the variance increment is $t\int_0^w\rho(y)\,dy/m\ge
tw/(2m)$, and the potential and scalar costs satisfy the same
bounds. The mean table at $w$ exceeds the initial table by at
most
$$
 \psi_h(a_{ix})-V_{h,b}(a_{ix})
       \le (b-a_{ix})_+^2/\sqrt{2\pi h}
$$
by Taylor's theorem and §1 of the folded comparison.
Test the selected response in $V_0(w)$. Using (3) for the
centered row terms gives
$$
 at\le F(w)-V_0(w)
       \le\mathbb E\sum_i[e_i+(b-a_{iX})_+^2/\sqrt{2\pi h}].        \tag{13}
$$
By (11) the mean of the right side divided by $t$ cannot stay
positive if $\mathbb E\sum_i R_i/t\to0$. Explicitly for any
$\epsilon>0$, when $R_i\le\delta(\epsilon)$ the conditional
expectation is at most $\epsilon$ by the sequential claim.
On $R_i>\delta$ use the bound $C''(1+R_i)$ and Markov's
inequality, averaging over the other randomness and a uniform
row index. This forces $F'(w)/t$ to be bounded below away from
zero on the whole interval. Integration and the sign replacements
as in (9) establish (7) uniformly for the stated thresholds.

The conclusion also holds if **less** variance is moved while
keeping the table. At a fixed starting scalar variance, increasing
the survivor variance raises the expected endpoint at unchanged
final scalar, by convexity in each coefficient and
[the two-point identity (6)](NOTE_2026-12-16_CUT_COMPARISON.md#3-a-derivative-at-fixed-mean-for-genuine-reversals).
The possible scalar difference costs $o(t\sqrt m)$ in the two
regimes as in §3. Equivalently, hold the final scalar fixed and
charge this small difference at the start.

## 5. Which uniform tests fail?

Let $A_0$ minimize $J_n=\min_A H(A;v,z_n)$ with either of the
two conventions below throughout the comparison.
The modified game allows any fixed bound $T_0$ on $t$ here.

| Game | $z_n$ | $t$ |
| --- | ---: | ---: |
| Modified | $v\binom n2$ | $1\le t\le T_0$ |
| Ordinary | $0$ | $\lceil\log^4(en)\rceil$ |

The modified endpoint uses $z'=z_n-rmt/2$, the ordinary endpoint
uses $z'=0$. Every survivor has $\Phi(B)\le\Phi(A_0)\le J_n$
by restriction and Jensen. Moreover $J_n=O_v(n^{3/2})$ by testing
a uniform signing and using the exponential bound. Thus (7) and
its extension apply with a common $C$.

**Unbounded thresholds in the modified game.** Here the conclusion
still holds for arbitrary $b\ge0$, including the limiting table
$V_{h,\infty}(a)=a$ and rate $r=h$. To see this, first use the
full-transfer interpolation
[of the remainder draft, §§2–5](NOTE_2026-12-16_ROW_REMAINDER.md#2-keeping-one-direction-in-every-gaussian-row).
Its value is at most $J_n+O_v(t^2+t n^{3/8}\log^3(2n))$
throughout by monotonicity and the row replacement. Without any
one row it is at least $J_m$. In fact one can drop the remaining
absolute fields, independent Gaussian survivor additions and
any scalar variance in excess of $z_m$. We have
$z_n-hmt/2\ge z_m$. Also $J_n-J_m=O_v(t\sqrt n)$ by iterating
[the extension estimate in §5](NOTE_2026-12-16_ROW_REMAINDER.md#5-a-bound-for-the-modified-single-deletion).
Thus each of the $t$ mean deletion gains is $O_{v,T_0}(\sqrt m)$.
Equation (7) there and the two replacements give a strict loss
of at least $c_2t\sqrt m$ for some $c_2=c_2(v,h_0,T_0)>0$.

For all $a\ge0$ we have
$$
        0\le V_{h,b}(a)-a\le2h\varphi_h(b).
$$
Indeed the difference is decreasing in $a$ and has that value
at zero. The upper bound tends uniformly to zero for $0<h\le v$
as $b\to\infty$. The full rate $h$ has at least as much survivor
variance as any other rate considered here. The cost of replacing
one modified scalar by the other is $O_v(t)$. Thus for $b$ larger
than a fixed constant the loss remains at least $c_2t\sqrt m/2$.
Use §4 below that constant.

**Consequence.** Fix $v>0$ and $0<h_0\le v$. Use any $h\ge h_0$ up
to $v$ and $0\le r\le r(h,b)$ as in §4. The threshold can be chosen
freely in the modified game and in any fixed bounded interval
in the ordinary game. With the endpoint $Y$ at the chosen table
and rate, and $\lambda=\sqrt{1+rt/((m-1)(1+v))}$, the estimate
$$
 \mathbb E Y-\lambda J_m
     \ge \left(\frac32-\frac{r}{2(1+v)}\right)\frac{tJ_n}{n}
                                      -o(t\sqrt n)                   \tag{14}
$$
cannot hold at every sufficiently large $n$, even allowing the
minimizer, parameters and deletion to depend on $n$.
In particular the summable error target in the previous draft is
too strong in these ranges.

Indeed $J_n\ge\mathbb E Y+c_*t\sqrt m$ gives, on expanding $\lambda$
and $(m/n)^{3/2}$, with $j_n=J_n/n^{3/2}$,
$$
                 j_n-j_m\ge c_3 t/n
$$
eventually for some $c_3>0$. Iterate downward until reaching a
fixed large order or below. The sum of $t/n$ diverges as the
starting order grows since $\log(n/m)\le 2t/n$ for $t\le n/2$.
This contradicts boundedness of $j_n$. No assumption of
convergence is used.

**What a growing block would have to do.** For unbounded
thresholds in the ordinary game, any sequence with $h\ge h_0$
and $J_n-\mathbb E Y=o(t\sqrt m)$ must have $b\to\infty$.
The full transfer with the unaveraged fields would also have a
loss $o(t\sqrt m)$ by the same table bound, survivor monotonicity
and the $o(t\sqrt m)$ scalar cost. On the mixed full-transfer path
of the remainder draft, choose a row uniformly and a transfer
amount uniformly on $[0,h/2]$. Its **conditional** mean gain
over the Gaussian row, divided by $\sqrt m$, would have to tend
to infinity in probability. In fact (4)–(6) there apply with
Jensen over only the mixture of knots and the orthogonal row
component, leaving the other randomness outside. For gains bounded
by any fixed number the conditional kernel is bounded below by
a positive constant since the remaining variance lies in
$[h_0/2,v]$. Integrating gives the assertion, using the negligible
sign replacements and endpoint costs.

This necessary condition does not assert that the phenomenon can
occur. The [old block qualification](NOTE_2026-12-16_ROW_REMAINDER.md#5-a-bound-for-the-modified-single-deletion)
explains why the combined gain alone does not rule it out. The
direct deletion comparison at zero transfer and estimates retaining
the actual information gain also remain distinct possibilities.
[Finite checks](../tests/test_gain_from_observing_rows.py) address
identities and examples in the proof.
