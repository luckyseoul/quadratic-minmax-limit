# Choosing the spin after taking the mean absolute row field

16 December 2026. Analytic draft for independent review.

For each spin of the remaining board, compute the mean absolute
field from one deleted row. Use this whole table of rewards on
a **noisier** smaller board and let the player optimize again.
The noise on the row can pay for **both** the table and half
the variance transfer of [the earlier comparison](NOTE_2026-12-16_ROW_REMAINDER.md#2-keeping-one-direction-in-every-gaussian-row).
That earlier comparison moved the full variance and kept only the
absolute field of the original coefficients. A parameter below
interpolates between the two conclusions.

The Gaussian statement is exact at every order with arbitrary
fixed scores on the surviving spins. For independent sign reversals
there is a small error on the scale of a deletion. This gives
a simultaneous guarantee for a growing block. The resulting
comparison still needs a bound on how the deterministic rows
interact with nearly winning spins.

## 1. A table of rewards

Write $G$ for a standard normal, $\varphi_w$ for the centered
normal density of variance $w>0$, and on $a\ge0$ put
$$
 \psi_w(a)=\mathbb E|a+\sqrt w\,G|
     =a\psi'_w(a)+2w\varphi_w(a),\qquad
 \psi'_w(a)=2\int_0^a\varphi_w(u)\,du .
$$
The prime refers to $a$. Also $\psi_0(a)=a$ and
$\partial_w\psi_w(a)=\varphi_w(a)$.

Fix $h>0$ and a threshold $b\ge0$. With $\eta=\psi'_h(b)$ set
$$
 V_{h,b}(a)=
 \begin{cases}
 \psi_h(a),&a\ge b,\\
 \psi_h(b)+\eta(a-b),&0\le a<b.
 \end{cases}                                                        \tag{1}
$$
Below $b$ this uses the tangent line at $b$. In particular
$V_{h,b}(a)\ge \eta a+2h\varphi_h(b)$. At $b=0$ we get the full
mean absolute field, sometimes called a folded normal mean.
As $b$ tends to infinity we get $a$.

Take $m\ge2$ spins $x\in\{-1,1\}^m$, orientation $s=\pm1$ and
any real scores $f_s(x)=f_s(-x)$. A fixed row $p\in\mathbb R^m$
has field $a_x=|p\cdot x|/\sqrt m$. Use independent centered
Gaussians $g_j$ of variance $h$, $N_{jk}$ of variance $r/m$ for
$j<k$, and a single scalar $Z$ of variance $rm/2$.
Write $Q_N(x)=\sum_{j<k}N_{jk}x_jx_k$.

**Comparison.** There is a rate $r=r(h,b)$ given in (4) such that
$$
\begin{aligned}
 &\mathbb E\max_{s,x}\{f_s(x)+sZ+|(p+g)\cdot x|\}\\
 &\hspace{7mm}\ge
 \mathbb E\max_{s,x}\{f_s(x)+sQ_N(x)+\sqrt m\,V_{h,b}(a_x)\}.
                                                                    \tag{2}
\end{aligned}
$$
For a single orientation the scalar can be omitted.
The rate at $b=0$ is $h/2$, and for $b>0$ it satisfies
$$
          h\ \ge\ r\ \ge\
           h\,\frac{\eta}{\eta+2b\varphi_h(b)}\ >\ h/2 .              \tag{3}
$$
In particular the full rate $h$ with reward $a_x$ follows in the
limit. A smaller nonnegative rate also works with the same reward
and the corresponding smaller scalar variance, as shown below.

If one pair $\{x,-x\}$ alone is allowed in one orientation and
$a_x\ge b$, equality holds. With several spins, evaluating a
winner chosen before adding $N$ would miss the essential issue.
The right side can use the entire matrix $N$ to choose its spin.

## 2. Changing the row strength

Use $0<w\le h$ for the row variance. Its mean row will be $c(w)p$.
For $b=0$ take $c(w)=(w/h)^{1/4}$. For $b>0$ use the positive
solution of
$$
 c(w)\psi'_w(c(w)b)=\eta .
$$
The left side increases strictly from zero to infinity with $c$,
and $c(h)=1$. As $w$ decreases to zero the solution decreases to
$\eta$ since it is at least $\eta>0$ and $\psi'_w(\eta b)\to1$.
The fourth root also tends to $\eta$ in its case. Put
$$
 \rho(w)=1-2w\frac{c'(w)}{c(w)}
  =\begin{cases}
     1/2,&b=0,\\
     \displaystyle
     \frac{\psi'_w(u)}{\psi'_w(u)+2u\varphi_w(u)},\quad u=c(w)b,&b>0,
    \end{cases}
 \qquad r=\int_0^h\rho(w)\,dw .                                      \tag{4}
$$
Implicit differentiation gives (4) since
$\partial_w\psi'_w(u)=-u\varphi_w(u)/w$ for fixed $u$.
For $b>0$, $c(w)b/\sqrt w$ decreases with $w$ by (4). For $z>0$,
$$
 \frac{\psi'_1(z)}{2z\varphi_1(z)}
       =\int_0^1\exp\!\left((1-y^2)z^2/2\right)\,dy
$$
is increasing and greater than one. Thus $\rho(w)\ge\rho(h)>1/2$,
proving (3).

For each spin use the fixed-in-advance correction at variance $w$
$$
       C_x(w)=\psi_h(B_x)-\psi_w(c(w)B_x),\qquad
       B_x=\max(a_x,b).
$$
At $w=h$ this vanishes. At $w=0$ the residual deterministic row
plus the correction is $\eta a_x+C_x(0)=V_{h,b}(a_x)$.
Between the endpoints consider the expected maximum divided by
$\sqrt m$ of
$$
 f_s(x)+sQ_{N(w)}(x)+s Z(w)+\sqrt m\,C_x(w)
                        +|(c(w)p+g(w))\cdot x| .                    \tag{5}
$$
The row Gaussian has variance $w$ per entry. The independent
survivor edges have variance $\int_w^h\rho(y)\,dy/m$ each.
The scalar has variance $m\int_0^w\rho(y)\,dy/2$.
We prove this normalized value is nondecreasing.

## 3. The winning spin may have an unequal field

Fix an interior $w$. Condition on everything except the added
Gaussian row. Use normalized scores. Write $d_{s,x}\ge0$ for
the deficit from the best score in (5) with the final absolute
value omitted. This includes $C_x(w)$ in the scores used to
compute the deficit. Denote by $(S,X)$ a winner with the row
present, and set
$$
 L_x=|(c(w)p+g(w))\cdot x|/\sqrt m,\qquad
 D=\mathbb E_g[L_X-d_{S,X}],\qquad P_x=\psi_w(c(w)a_x).
$$
There is a simple bound for **every** candidate. Testing it alone
gives
$$
             P_x\le D+d_{s,x},\qquad
             D\ge\psi_w(0).                                         \tag{6}
$$
The second inequality uses a candidate of deficit zero.

We detail the derivative since correlations between the winner
and the row affect both terms. Define
$\mathcal K_w(d)=\varphi_w(\psi_w^{-1}(d))$ on $d\ge\psi_w(0)$.
By [the slope calculation](NOTE_2026-12-16_ROW_REMAINDER.md#3-from-a-rows-gain-to-its-curvature)
this function is strictly decreasing and convex, with right
derivative $-1/(2w)$ at the left endpoint. Let $T$ be the
conditional derivative in the common row variance alone, with
$c$, scores and other variances fixed.

* **Variances.** Their contribution to the full derivative is
  at least
  $$
       \mathbb E\{(1-\rho)T+\rho\,\mathcal K_w(D)\}.                  \tag{7}
  $$
  Indeed the cut inequality [(3)–(4) of the remainder draft](NOTE_2026-12-16_ROW_REMAINDER.md#2-keeping-one-direction-in-every-gaussian-row)
  at full rate leaves at least the curvature in the direction
  $x_*/\sqrt m$ of a zero-deficit spin. It holds for each
  pair of responses since $f_s$ and $C_x$ have no Gaussian
  derivatives. In that direction the normalized gain is a
  probability mixture of $|u-\beta|$ as a function of the
  remaining normal coordinate $u$. The extreme slopes are
  $\pm1$ with opposite intercepts by evenness and zero deficit.
  The half second derivative integrated against the density
  thus averages $\varphi_w(\beta)$, while the mean gain averages
  $\psi_w(|\beta|)$. Jensen first over the mixture and the
  remaining row randomness gives the **conditional** bound
  $\mathcal K_w(D)$. The unused fraction $1-\rho$ keeps $T$.
  The cut bound with the opposite-orientation case dropped
  proves the single-orientation version.
* **Row mean.** Its contribution is
  $$
    \frac{c'}c\,\mathbb E[L_X-2wT].                                 \tag{8}
  $$
  To see this, scaling the whole realized row by a multiplier
  with derivative one contributes $\mathbb E L_X$ at multiplier
  one. Scaling only its Gaussian part contributes $2w\mathbb E T$.
  The difference gives the derivative for scaling its mean.
  Equivalently this is Gaussian integration by parts in the row.
* **Correction.** For $P_x^*=\psi_w(c(w)B_x)$, write
  $$
      U(d)=\frac{1-\rho}{2w}\,d+\rho\,\mathcal K_w(d).
  $$
  The identities in §1 and (4) give $C_x'(w)=-U(P_x^*)$.
  Hence the contribution is $-\mathbb E U(P_X^*)$.

For rigor, each derivative is a partial derivative at the current
point. Gaussian variances are positive in the interior for the
variables used. The log sum approximation and differentiation
against Gaussian densities in the cited proof justify (7).
When varying the mean or correction, ties between different
spin pairs have probability zero because their Gaussian row
coefficient vectors, with the row spin included, differ. A tie
within a pair gives the same derivative almost surely. Finite
maxima and integrable Gaussian bounds justify differentiating
the two remaining terms. No derivative of a maximizing spin or
of its deficit is used.

The $T$ terms cancel by (4). Since
$\mathbb E_g L_X=D+\mathbb E_g d_{S,X}$, the derivative of the
normalized value is at least
$$
      \mathbb E\left[
          U(D)-U(P_X^*)+\frac{1-\rho}{2w}\,d_{S,X}
                \right].                                            \tag{9}
$$
The integrand is nonnegative pointwise. The convex function
$U$ has its minimum at $\psi_w(c(w)b)$, by (4) and
$\mathcal K'_w(\psi_w(u))=-u\varphi_w(u)/(w\psi'_w(u))$ for
$u>0$, with the endpoint derivative used when $b=0$.
If $a_X\le b$, this minimum is precisely $U(P_X^*)$.
Otherwise $P_X^*=P_X$ is on the increasing side. For $D\ge P_X$
use monotonicity on that side. For $D<P_X$ the decrease of
$\mathcal K_w$ gives
$$
 U(P_X)-U(D)\le\frac{1-\rho}{2w}(P_X-D)
                     \le\frac{1-\rho}{2w}\,d_{S,X}
$$
by (6). This proves the derivative claim. Continuity at both
endpoints follows by coupling with fixed standard normals, so
(2) follows. To use any smaller rate replace $\rho$ **in the
variances alone** by a constant fraction of itself. The
discarded multiple of the projected curvature in (7) is
replaced by the same multiple of $T$, which is at least that
curvature by positivity of the other row directions.

For $b=0$ the lower bound inside (9) simplifies to
$$
 \frac{D+d_{S,X}-P_X}{4w}
         +\frac{\mathcal K_w(D)-\mathcal K_w(P_X)}2 .
$$
When $P_X\ge D$, (6) pays for the first term. When $P_X<D$,
the slope bound $|\mathcal K'_w|\le1/(2w)$ pays for the second.
This is the fourth-root case of the argument.

## 4. A block and actual reversals

With $t$ independent Gaussian rows, apply (2) successively.
At each step condition on the other rows and all the other
Gaussian additions, including those introduced in previous
steps. Their scores are even. Use an independent scalar for
each application, summing to one shared scalar of variance
$rmt/2$. The survivor additions sum to independent Gaussians
of variance $rt/m$ per edge. The resulting reward is the sum
of the $t$ tables, all evaluated **at the same spin**. This
argument imposes no size restriction on $t$ for Gaussian rows
with no interactions inside the deleted group.

For actual signings fix $v>0$, $0<h\le v$, $m=n-t$ and
$1\le t\le\lceil\log^4(en)\rceil$. Let $A$ be any order-$n$
signing. The surviving submatrix is $B$, and the $t$ cross
rows form $R$. Use the independent two-point law of [the cut
comparison](NOTE_2026-12-16_CUT_COMPARISON.md#4-a-deletion-comparison-for-random-signs)
with mean the prescribed sign and variance $d$, so the absolute
coefficient is $\sqrt{1+d}$ and the reversal probability is
$(1-1/\sqrt{1+d})/2$. Denote the original expected absolute
maximum at variance $v$ with a shared independent centered
normal of variance $z$ by $H(A;v,z)$.

Take $0\le r\le r(h,b)$, $z'=z-rmt/2\ge0$ and
$u=v+rt/(m-1)$. Independently sample the survivor $X$ at
variance $u$, the cross matrix $W$ at variance $v-h$ and the
centered normal $Z'$ at variance $z'$. Define
$$
 \begin{aligned}
 Y &=\max_x\left\{|Z'+Q_X(x)|+
    \sqrt m\sum_{i=1}^t V_{h,b}(|W_i\cdot x|/\sqrt m)\right\},\\
 H(A;v,z)&\ \ge\ \mathbb E Y-\sqrt{1+v}\binom t2
                   -O_v(t n^{3/8}\log^3(2n)).                       \tag{10}
 \end{aligned}
$$
In particular $h=v$ uses just the known rows $W=R$.

To prove (10), delete the internal edges of the $t$ rows
and use the first replacement in
[the remainder draft, §4](NOTE_2026-12-16_ROW_REMAINDER.md#4-moving-only-the-variance-that-is-needed).
It compares the original rows to $W$ plus independent centered
normal entries of variance $h$. This replacement only changes
row coefficients, so the scalar may have any variance. Keep
the survivors at variance $v$ and split the scalar into $Z'$
and the independent addition of variance $rmt/2$. Apply the
Gaussian block comparison to obtain the table and survivor
variance addition $rt/m$. The second replacement in the cited
proof, now with $r$ for the amount moved, compares the mixed
survivor to the two-point law at $u$. Its edge covariance
bound uses only the survivor noise. Its smoothing estimate
permits arbitrary independent potentials after conditioning
on $W,Z'$ and the Gaussian additions. Thus the entire table
is allowed there. Together the two comparisons cost the error
in (10), uniformly over $A,h,b,r,z'$ in the stated ranges.

## 5. What the board gains

In the original game without a scalar put $J_n=\min_A H(A;v,0)$
and take $t=\lceil\log^4(en)\rceil$. In the modified game put
$J_n=\min_A H(A;v,v\binom n2)$ and take $t=1$. Within each
comparison use one convention throughout. Let $A$ attain $J_n$
and put
$$
  \lambda=\sqrt{1+\frac{rt}{(m-1)(1+v)}},\qquad
  \Gamma=\mathbb E Y-H(B;u,z').
$$
In the first game take $z'=0$ and pay at most $\sqrt{rmt/2}$
to introduce the scalar at the start. In the second use the
original scalar, so $z'=v\binom n2-rm/2$. The same composition
of reversals and comparison of scalar variances as in
[the cut comparison (12)](NOTE_2026-12-16_CUT_COMPARISON.md#5-how-much-must-come-from-the-deterministic-fields)
gives $H(B;u,z')\ge\lambda J_m$. The internal charge and any
scalar cost fit the error below. Hence
$$
 \boxed{\displaystyle
 J_n\ge \lambda J_m+\Gamma-O_v(t\sqrt n/\log^2(en)),\qquad
 \Gamma\ge 2h\varphi_h(b)t\sqrt m.}                                 \tag{11}
$$
The last bound tests a winner of the survivor and uses (1).
At $h=v$, $b=0$ and $r=v/2$ it guarantees
$t\sqrt{2vm/\pi}$ **in addition to** the increased survivor
variance. At the same $r$, the estimate from leaving $v/2$
on each row and testing a fixed winner guaranteed only
$t(\sqrt{vm/\pi}-O_v(1))$ from row noise alone.

The old [sufficient condition (13)](NOTE_2026-12-16_CUT_COMPARISON.md#5-how-much-must-come-from-the-deterministic-fields)
now also works with $\Gamma$ in place of the row gain and $r$
as the amount moved. In detail it would suffice to obtain
$$
    \Gamma+H(B;u,z')-\lambda J_m
       \ \ge\ \left(\frac32-\frac{r}{2(1+v)}\right)
                 \frac{tJ_n}{n}-O_v(t\sqrt n/\log^2(en))             \tag{12}
$$
for some such choice at every sufficiently large order, at
arbitrarily small fixed $v$. The proof is exactly the summation
following that condition. The noise term in (11) tends to zero
in units of $t\sqrt m$ as $v\downarrow0$. The field-dependent
part in (10) and the excess of the actual survivor remain
important. The [obstruction for the old endpoint](NOTE_2026-12-16_ROW_REMAINDER.md#6-what-this-rules-out)
used the unaveraged fields and a different rate. It does not
by itself establish (12) or its failure for the new table.

## 6. A limit on the transferable fraction

Already two tied responses exclude transferring the full
variance together with the full table for arbitrary scores.
Use $m$ even, one orientation, $p=0$, $b=0$ and two orthogonal
spins modulo reversal. Restriction to these responses is a
limit of finite scores by sending the others down to minus
infinity. The left side of (2), divided by $\sqrt m$, is
$\sqrt h\,\mathbb E\max(|G_1|,|G_2|)=2\sqrt{h/\pi}$ for
independent standard normals. Use
$2\max(|x|,|y|)=|x+y|+|x-y|$.
The normalized quadratic difference on the right has variance
$r$ because exactly $m^2/4$ products differ. Thus the right
side is $\sqrt{2h/\pi}+\sqrt{r/(2\pi)}$. Necessarily
$$
            r/h\le (2\sqrt2-2)^2<0.687 .                             \tag{13}
$$
This leaves room above $1/2$. No optimality assertion is made.
[Finite checks](../tests/test_folded_transfer.py) test the
calculus, both branches of (9) and direct Gaussian comparisons.
