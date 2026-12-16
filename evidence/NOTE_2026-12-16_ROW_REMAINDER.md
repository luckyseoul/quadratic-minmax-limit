# The discarded gain when moving the noise of a row

16 December 2026. Analytic draft for independent review.

[The marked calculation](marked_row_20261216/) showed a strict
loss for every positive transfer fraction at order ten. Here is
an obstruction at **all sufficiently large orders**. It concerns
the [cut comparison](NOTE_2026-12-16_CUT_COMPARISON.md), in which
an independently flipped row can be made deterministic at the
cost of increasing the flip rate on the smaller board. We retain
the normalization from that comparison, so each coefficient has
the original sign as its mean.

* At any fixed positive noise level, moving a fraction bounded
  away from zero discards at least a positive constant times
  $\sqrt n$ in the modified single deletion. This holds for
  **every** choice of the row, even if the actual survivor
  score is credited in full.
* Consequently [condition (13)](NOTE_2026-12-16_CUT_COMPARISON.md#5-how-much-must-come-from-the-deterministic-fields)
  for one row with such a fraction cannot hold at every large order.
  This includes full transfer. In fact if fractions may be chosen
  freely and that test holds at every large order, those fractions
  must be small on most orders in the logarithmic sense of §6.
* The correction comes from a one-dimensional normal integral.
  For one row there is a stronger alternative bound that can be
  evaluated from the score at the end of the transfer and a
  single scalar differential equation. Even this bound has a
  strict loss at a fixed positive fraction if the smaller board
  is held at its starting floor. See §7.

No conclusion about convergence follows just from this obstruction.

## 1. The comparison and its loss

For a complete order-$n$ signing $A$ write
$Q_A(x)=\sum_{i<j}A_{ij}x_ix_j$ for spins $x_i=\pm1$.
Use independent edges of mean $A_e$ and variance $v>0$ by taking
$X_e=\pm A_e b(v)$ with the minus sign of probability $q(v)$, where
$$
 b(v)=\sqrt{1+v},\qquad q(v)=(1-1/b(v))/2 .
$$
An independent scalar $Z$ is centered normal with variance $z$,
and $H(A;v,z)=\mathbb E\max_x|Z+Q_X(x)|$. Fix a set of $t$ rows
and put $m=n-t$. Denote the survivor template by $B$ and the
cross matrix by $R$. Remove all edges within the $t$ rows. This
changes any maximum by at most $b(v)\binom t2$. Without those
edges the expected maximum is
$$
 F=\mathbb E\max_x\left\{|Z+Q_{X_U}(x)|+
                                      \sum_{i=1}^t |W_i\cdot x|\right\},     \tag{1}
$$
where $x$ now ranges over the $m$ survivor spins, $X_U$ is the
surviving matrix and $W_i$ are the cross rows.

Fix $0\le h\le v$. Initially all variances are $v$ except the
scalar, with $z\ge hmt/2$. The endpoint in the cut comparison
uses cross variance $v-h$, survivor variance $u=v+ht/(m-1)$,
and scalar variance $z'=z-hmt/2$. Denote by $F_{\rm end}$ the
expected score (1) with these independent coefficients. For a single
row we will prove
$$
 \boxed{\displaystyle
 F_{\rm start}\ \ge\ F_{\rm end}
       +c(v,h_0)t\sqrt n-O_v\big(t n^{3/8}\log^3(2n)\big)}
                                                                        \tag{2}
$$
for $0<h_0\le h\le v$, with $c(v,h_0)>0$. Here $t=1$,
$z=v\binom n2$ and $A$ minimizes $H(A;v,z)$. A conditional block
version appears in §5.

The proof has two parts. A cut identity makes available a direction
of curvature in every row. A bound on the score gain then forces
a strictly positive contribution in that direction. We begin with
continuous noise and give the comparison with actual sign reversals
in §4.

## 2. Keeping one direction in every Gaussian row

Use any base coefficients in (1), possibly random and jointly
distributed but independent of the additional Gaussians below.
Write $r$ for the amount of variance already moved. For
$0\le r\le h$ add the following independent, centered Gaussians.

| Location | Added variance |
| --- | ---: |
| Each edge of the $t$ rows against the survivor | $h-r$ |
| Each survivor edge | $rt/m$ |
| Scalar inside the absolute value | $(h-r)mt/2$ |

Denote (1) along this path by $F(r)$. Write $F_{-i}(r)$ for
the value without row $i$, keeping the other variances exactly
the same, and put $D_i(r)=F(r)-F_{-i}(r)\ge0$. All base coefficients
are integrable. The scalar is a single random variable shared by
all responses.

For a pair of responses write $s,s'$ for their orientations.
The products against row $i$ have the form $a_j=\epsilon_i x_j$
with independently selectable $\epsilon_i=\pm1$, because the
row spin can absorb $s$. Let $k_i$ count the coordinates with
$a_j\ne a'_j$. Let $L$ count differences in the survivor products
$s x_j x_k$. Then for every $i$ and every vector
$e_i\in\{\pm1/\sqrt m\}^m$,
$$
 k_i-\frac Lm+\frac m2\mathbf1_{s\ne s'}
 \ \ge\ \frac{k_i^2}{m}
 \ \ge\ \frac14(e_i\cdot(a-a'))^2 .                                    \tag{3}
$$
Indeed $L=k_i(m-k_i)$ for equal orientations and
$L=\binom m2-k_i(m-k_i)$ otherwise. For opposite orientations
the excess over $k_i^2/m$ is $1/2+2k_i(m-k_i)/m$.
The last inequality is the triangle inequality on the $k_i$
changed coordinates. The denominator $m$ in the table leaves
an exact square. Restoring $m-1$ will cost little in §4.

At each point of the path fix all coefficients except the
Gaussian addition on row $i$. Choose a survivor spin $x_*$
maximizing the score **without** row $i$, breaking ties by a
fixed rule. Set $e_i=x_*/\sqrt m$. This direction is allowed
to depend on all other rows. Condition also on the projection
of the added Gaussian row onto $e_i^\perp$. The remaining
coordinate $g$ in direction $e_i$ is normal of variance $w=h-r$.
For fixed outside data let $f_i(g)$ be the maximum in (1)
before expectation, minus the maximum without the row. All remaining coefficients keep their realized values.

With $\varphi_w$ the $N(0,w)$ density and $f_i''$ the measure
of slope jumps, the following holds for $0<r<h$.
$$
 -F'(r)\ \ge\ \frac12\sum_i
            \mathbb E\int_{\mathbb R}\varphi_w(g)\,df_i'(g).           \tag{4}
$$
To verify it, first replace the maximum over all signed responses
by $T\log\sum\exp(\mathrm{score}/T)$ at $T>0$. A variance derivative
is half the expected second derivative in that coefficient, by
normal integration by parts. The latter derivative is the
conditional variance of the associated response product divided
by $T$. Using two independent responses on the same board gives
the expected squared difference divided by $2T$. Thus the
negative derivative of the smoothed value is the expectation of
the sum over $i$ of the left side of (3) divided by $T$.
The final term of (3) gives half the expected second derivative
in each direction $e_i$. This step is pointwise. No derivative
of the chosen direction is taken.

Pass to the maximum at each fixed order and interior $r$.
All differentiated Gaussian coefficients have positive variances.
Differentiation against their densities permits the uniform
log sum error $T(n+1)\log2$ to tend to zero, also for the
one-dimensional second derivative integrated against its density.
The integrated derivative on the right is exactly the integral
against the slope jumps by two integrations by parts. The same
integral is bounded by $2\sqrt m\,\varphi_w(0)$ in each row by
the slopes below. This proves (4). Endpoint values are continuous
by coupling the Gaussian additions with the same standard normals.

## 3. From a row's gain to its curvature

For fixed outside data $f_i$ is a convex piecewise linear function.
Its slopes lie in $[-\sqrt m,\sqrt m]$. The two extreme lines
come from $x_*$ with opposite row spins. The intercepts of these
lines, **after subtracting the maximum without the row**, are
opposites. Indeed a line of extreme slope can only come from
$\pm x_*$, by equality in the spin inner product bound. The
other contributions for this spin do not depend on its global
reversal, after maximizing over all remaining signs.
Consequently for a probability measure $\nu_i$ of finite support,
$$
             f_i(g)=\sqrt m\int |g-b|\,d\nu_i(b).                      \tag{5}
$$
Take $d\nu_i=df_i'/(2\sqrt m)$. The slopes at both infinities
are correct, so the difference between the two sides is constant.
The sum of the two limiting intercepts is zero on both sides,
which fixes the constant. A mismatch of intercepts here would
invalidate the curvature argument.

For $w>0$ let $\psi_w(b)=\mathbb E|b+\sqrt w\,G|$, $G$ a standard
normal. On $b\ge0$ this increases from $\sqrt{2w/\pi}$ to infinity.
Define
$$
 \mathcal K_w(d)=\varphi_w\big(\psi_w^{-1}(d)\big)
                  \quad\text{for }d\ge\sqrt{2w/\pi}.
$$
This function is positive, decreasing and convex. Indeed
$\psi'_w(b)=2\int_0^b\varphi_w(x)\,dx$ and
$\psi''_w(b)=2\varphi_w(b)$. For $b>0$ the sign of the second
derivative in $d$ is that of
$$
 (b^2-w)\psi'_w(b)+bw\psi''_w(b)
       =2\int_0^b (b^2-x^2)\varphi_w(x)\,dx>0,
$$
where integration by parts gives the equality. At the lower
endpoint the first derivative extends with value $-1/(2w)$.

Equation (5) gives $D_i(r)/\sqrt m=\mathbb E\int\psi_w(b)\,d\nu_i(b)$.
Apply Jensen to the measure, the outside randomness and the row
index in (4). Thus, writing $\bar D=t^{-1}\sum_i D_i$,
$$
 \boxed{\displaystyle
 -F'(r)\ \ge\ \sqrt m\sum_i\mathcal K_{h-r}(D_i(r)/\sqrt m)
 \ \ge\ t\sqrt m\,\mathcal K_{h-r}(\bar D(r)/\sqrt m).}             \tag{6}
$$
In particular if $\bar D(r)\le C\sqrt m$ on $0<r<h/2$, then
$$
 F(0)-F(h)\ge
       \frac h{2\sqrt{2\pi h}}\exp(-C^2/h)\,t\sqrt m .                 \tag{7}
$$
Indeed $\psi_w(b)\ge b$ for $b\ge0$, so the inverse is at most
$C$, and $h/2\le w\le h$ in this part of the integral.
Integrate first on closed interior intervals and take limits using
continuity and monotonicity. The coefficient in (7) may be very
small at small noise.

**A bound from one row alone.** For $t=1$, suppose
$F_{-1}(r)\ge L_*$ throughout the path. Put
$d(w)=(F(h-w)-L_*)/\sqrt m$ and $\psi_0(b)=b$ for $b\ge0$.
Then
$$
 d'(w)\ge\mathcal K_w(d(w)),\qquad
 \boxed{\displaystyle F(0)\ge L_*+\sqrt m\,
         \psi_h\!\left(\frac{F(h)-L_*}{\sqrt m}\right).}            \tag{8}
$$
Use (6) and monotonicity in $d$. The comparison function
$\psi_w(d(0))$ solves the equality since
$\partial_w\psi_w(b)=\varphi_w(b)$ by the normal density.
On any open interval of strict deficit against this function the
difference has nonnegative derivative, which is impossible by
continuity at the left endpoint. This also covers $d(0)=0$.
Taking $L_*=F_{-1}(h)$ is in general unjustified. The survivor
variance and scalar both change along the path.

## 4. Moving only the variance that is needed

Return to (1) with independent sign reversals and Gaussian scalar.
Take as base coefficients in §2 the survivor at variance $v$, the
rows at variance $v-h$ and the scalar at variance $z'$. We first
prove, for $1\le t\le\lceil\log^4(en)\rceil$ and all large $n$,
$$
 \begin{aligned}
 F(0)&\le F_{\rm start}+\mathcal E,\\
 F(h)&\ge F_{\rm end}-\mathcal E,\qquad
 \mathcal E=O_v(t n^{3/8}\log^3(2n)).                              \tag{9}
 \end{aligned}
$$
Both bounds are uniform over the signs, $z\ge hmt/2$ and $0\le h\le v$.
They concern the omission of the internal edges in (1).

Use the unnormalized log sum at $T=n^{1/8}$ as in
[the cut draft, (5)–(6)](NOTE_2026-12-16_CUT_COMPARISON.md#3-a-derivative-at-fixed-mean-for-genuine-reversals).
Within a group of edges change the sign variances together from
$d$ to $d-\ell$ and add independent normal variances $\ell$.
All other coefficients may be held fixed. For an edge $e$ let
$D_e$ be the mean probability of different signed products under
two independent draws from the same exponential weights.
The absolute derivative of the expected log sum in energy units
is at most
$$
            (e^{4b(d)/T}-1)\sum_{e\ \mathrm{in\ group}} D_e/T .       \tag{10}
$$
Indeed the Gaussian derivative is exactly $D_e/T$. For the sign
derivative one conditions also on the added Gaussian, so the ratio
bound applies to the same $D_e$.

For the survivor group with $d-\ell\ge v$, the covariance argument
in [§4 of the cut draft](NOTE_2026-12-16_CUT_COMPARISON.md#4-a-deletion-comparison-for-random-signs)
gives $\sum D_e/T=O_v(n^{3/2})$. Use it for $d=u$ over an interval
of length $ht/m$. Then remove the residual sign variance
$ht/(m(m-1))$ above $v$ at cost $O_v(t/\sqrt n)$ by the same bound.
At the sign endpoint the hard value is at most the log sum.
We need a smoothing error at the mixed endpoint to compare the log
sum there to $F(h)$. Conditional on the Gaussian additions, scalar
and rows, first maximize the row spins. Their log sum costs at most
$tT\log2$ over this maximum. The remaining function is a fixed
potential added to the order-$m$ noisy survivor. Divide by $b(v)$,
apply [the near-winner estimate (5)](NOTE_2026-12-16_NEAR_WINNERS.md#3-smoothing-at-the-scale-of-one-deletion)
and multiply back. This costs $O_v(n^{3/8}\log^3(2n))$. This proves
the second line of (9).

For the rows, $d=v$ and the interval has length $h$. We claim
$\sum_{\mathrm{rows}}D_e/T=O_v(t\sqrt n\log(2n))$, even if the remaining
sign variance becomes zero. A bound from the number of edges alone
would be too large. Here are the details.

**Centered changes on the rows.** For each fixed orientation
take the noisy survivor at variance $v$ and an independent even
potential $V$ on its spins, with $\mathbb E\|V\|_\infty=O_v(t m)$.
A single additional fair row increases the expected maximum by
$O_v(\sqrt m+t)$. This is the [row estimate with a potential](NOTE_2026-12-16_COMMON_COORDINATES.md#1-a-row-in-the-presence-of-a-potential)
with the dependence on its size kept. Indeed divide by $b(v)$,
condition on the potential, and use the [edge tests](NOTE_2026-12-15_EDGE_ROW_COMPARISON.md#1-a-comparison-for-arbitrary-even-scores).
In the proof for $j$ previous tests the bound
$|I|\le2|I^+|+2j+2\|V\|_\infty/b(v)$ gives an extra
$O(\mathbb E\|V\|_\infty/m)$ after the $65536m$ tests.
The row bound also works for both orientations together, even
with different potentials. The increase is bounded by the sum
of the separate increases. A constant depending on the orientation
alone drops out in each separate comparison.

This fair-row estimate gives the same bound for an independent
centered row with entries bounded by a fixed constant. Use the
rounding and successive fair rows in the cited argument. For
Gaussian changes a simpler estimate suffices here. Scale all the
independent Gaussian additions on the rows from zero to twice
their current amplitude. Conditional on the other edges use a
truncation at $L=C_v\sqrt{\log(2n)}$. The conditional expectation
of each symmetric truncated coefficient is zero, and the total
expected absolute tail over $tm$ edges is $O_v(1)$ by the Gaussian
density if $C_v$ is large. For a centered row bounded by $L$,
the same rounding uses $O_v(\log(2n))$ fair rows per original row.
Replace one centered row at a time. During one replacement the
previously added fair rows for that replacement contribute
$O_v(m\log(2n))$ to the potential bound. After that step keep
the actual changed row for the next replacement, so the fair
rows do not accumulate across the $t$ steps.
The expected maximum increases by $O_v(t\sqrt n\log(2n))$
over all changes. The original cross fields may be kept as an
even potential since $|(a+b)\cdot x|\le |a\cdot x|+|b\cdot x|$.
All other row terms have expected sup norm $O_v(tm)$ by summing
expected absolute coefficients. These estimates also apply to
the log sum, up to the smoothing cost already proved, since the
survivor coefficients keep variance $v$ in their two-point law.

For $\ell\ge v/2$, differentiate the expected log sum in the
common Gaussian **amplitude multiplier** at one. Integration by
parts makes this derivative $2\ell\sum_{\rm rows}D_e/T$.
By convexity it is at most the increase from one to two, which
is bounded by the increase from zero to two by Jensen. For
$\ell\le v/2$ instead use the multiplier of the centered sign
part $X_e-A_e$ in the rows, with the Gaussian part unchanged.
By [the covariance identity](NOTE_2026-12-16_CUT_COMPARISON.md#4-a-deletion-comparison-for-random-signs)
the derivative is at least
$2(v-\ell)e^{-4b(v)/T}\sum_{\rm rows}D_e/T$.
Use the same convexity bound for this bounded change, keeping
the deterministic row as a separate absolute field.
This proves $\sum_{\rm rows}D_e/T=O_v(t\sqrt n\log(2n))$.
Integrating (10) and using the smoothing bound at the starting
point gives the first line of (9). The mixing argument costs
only a logarithm for the Gaussian tails.

## 5. A bound for the modified single deletion

Use $t=1$, $m=n-1$ and $z=z_n=v\binom n2$. Write
$J_n=\min_A H(A;v,z_n)$ and take any attaining $A$.
For each deletion the mixed path satisfies
$$
 F_{-1}(r)\ \ge\ H(B;v,z_m)\ \ge\ J_m .
$$
Indeed $z_n-hm/2\ge z_m$, and the extra independent scalar and
survivor Gaussians can be dropped by conditional Jensen. By
(8)–(9) and the 1-Lipschitz property of $\psi_h$,
$$
 \boxed{\displaystyle
 J_n-J_m\ \ge\ \sqrt m\,\psi_h\!\left(\frac{F_{\rm end}-J_m}{\sqrt m}\right)
                         -O_v(n^{3/8}\log^3(2n)).}                    \tag{11}
$$
Here $F_{\rm end}\ge\lambda J_m$ with
$\lambda=b(v+h/(m-1))/b(v)$, as shown in
[the cut comparison (12)](NOTE_2026-12-16_CUT_COMPARISON.md#5-how-much-must-come-from-the-deterministic-fields).
One may replace $J_m$ on both sides of (11) by $H(B;v,z_m)$.
The latter substitution does not assume that $B$ minimizes.

For clarity the change $J_n-J_m$ is at most $C_v\sqrt m$.
Take an order-$m$ minimizer and average over independent fair signs
on the new template row before the flips. The row remains fair
at amplitude $b(v)$. By [the two separate orientation bounds leading
to (8)](NOTE_2026-12-15_EDGE_ROW_COMPARISON.md#3-one-vertex-and-a-block),
the mean increase of the score is $O_v(\sqrt m)$ with the old
scalar held fixed. In each orientation the scalar cancels from its
increase. The maximum over orientations increases by at most their
sum. Coupling the new scalar by adding variance $vm$ costs at most
$\sqrt{vm}$. Take a fixed extension no worse than this average.
The opposite inequality $J_n\ge J_m$ follows by restriction and
scalar comparison.

Consequently $(F_{\rm end}-J_m)/\sqrt m$ lies in some fixed
$[0,C_v]$ uniformly in the minimizer, vertex and $h$ at all large
orders, by (11) and $\psi_h(d)\ge d$ for $d\ge0$.
Moreover, for any such argument $d$ and $0<h\le v$,
$$
 \psi_h(d)-d=2\mathbb E(\sqrt h\,G-d)_+
   \ge 2\mathbb E(\sqrt h\,G-C_v)_+\ >0 .                            \tag{12}
$$
This proves (2) with $t=1$ for every $h\ge h_0>0$.
The bound (11) keeps the dependence on the endpoint explicitly.
At $h=0$ it is just the comparison without moving any noise.

**The block qualification.** The mixed path and (6), (7), (9)
apply also to a growing block. For the ordinary comparison take
$z=hmt/2$ and $z'=0$ as in the cut draft. If $\bar D(r)\le C\sqrt m$
throughout $0<r<h/2$, (7) and (9) give the analogue of (2) with
a constant depending also on $C$. The change from the ordinary
starting board costs at most $\sqrt{hmt/2}+b(v)\binom t2$.
For $t=\lceil\log^4(en)\rceil$ this is $O_v(t\sqrt n/\log^2(en))$.
The condition on $\bar D$ is additional. An upper bound on
$F(r)$ minus the score with **all** rows removed does not
automatically bound the **sum** of the $D_i$. For example
the maximum of the two functions $0$ and
$\sum_i w_i-(t-1)$ on zero-one row indicators has total gain
one, while each separate loss at the all-one point equals one.
Here this is a warning about the inference, with no claim that
this example is an actual minimizing signing.

## 6. What this rules out

Consider the modified single deletion of §5. Put $j_n=J_n/n^{3/2}$,
which is bounded by the [uniform noise estimate](NOTE_2026-12-16_CUT_COMPARISON.md#5-how-much-must-come-from-the-deterministic-fields).
Suppose at one fixed $v>0$ we could meet the earlier condition with
full survivor credit. In the present notation this means that,
for every sufficiently large $n$, there are $A$, a row and
$0\le h_n\le v$ with
$$
 F_{\rm end}-\lambda J_m
    \ \ge\ \left(\frac32-\frac{h_n}{2(1+v)}\right)\frac{J_n}{n}
           -O_v(\sqrt n/\log^2(en)).                                 \tag{13}
$$
This is weaker than requiring the field alone to meet the target.
Write $\delta_n=(F_{\rm end}-J_m)/\sqrt m$. By (11),
$J_n-J_m\ge \sqrt m\,\delta_n-O_v(n^{3/8}\log^3(2n))$.
Also $J_n-J_m=O_v(\sqrt n)$ and
$\lambda=1+h_n/(2(1+v)n)+O_v(n^{-2})$. Substituting into (13)
gives $\sqrt m\,\delta_n\ge3J_n/(2n)-O_v(\sqrt n/\log^2(en))$.
Hence (11) and a Taylor expansion yield
$$
 j_n-j_m\ \ge\ \frac{\psi_{h_n}(\delta_n)-\delta_n}{n}
                       -O_v(1/(n\log^2(en))).                       \tag{14}
$$
The error is summable. The main term is nonnegative, so by
boundedness
$$
      \sum_n\frac{\psi_{h_n}(\delta_n)-\delta_n}{n}<\infty,
      \qquad
      \sum_{n:\ h_n\ge h_0} \frac1n<\infty
                 \quad\text{for every fixed }h_0>0 .                \tag{15}
$$
The second assertion uses (12). In particular the earlier
single-deletion test with any fixed positive fraction, including
full transfer, is impossible. This is an obstruction to an
attempted sufficient condition. It has no bearing on whether
the original normalized minima converge.

**A second test, also limited.** Let $S=H(B;v,z_m)$ on a fixed deletion and
$d=(F_{\rm end}-S)/\sqrt m$. Equations (8)–(9) actually give
$J_n-S\ge\sqrt m\,\psi_h(d)-O_v(n^{3/8}\log^3(2n))$.
It would therefore suffice, at arbitrarily small fixed $v>0$ and
all sufficiently large orders, to find one minimizing template,
row and $h\in[0,v]$ for which
$$
        \psi_h(d)\ \ge\ \frac{3J_n}{2n\sqrt m}
                                     -O_v(1/\log^2(en)).             \tag{16}
$$
Indeed $S\ge J_m$ and the normalized errors sum, so $j_n$ would
converge. Send $v$ to zero last. One can use the same test with
$d=\delta_n$ when the smaller optimum is accessible.
This test keeps a positive term that (13) discarded. The next
section shows that even this improvement leaves a strict loss.

## 7. Why the moving survivor matters too

Even using $\psi_h$ with a **constant** floor $J_m$ in (11)
discards another term. The mixed survivor in §2 satisfies
$$
 F_{-1}(r)\ \ge\
     \sqrt{1+\frac{r}{(m-1)(1+v)}}\,J_m-O_v(n^{3/8}\log^3(2n))
                  \qquad (0\le r\le h).                            \tag{17}
$$
In fact repeat just the survivor argument of (9) with $r$ in
place of $h$, with scalar variance $z_n-rm/2$ and no rows.
For the resulting sign board the minimum comparison follows
as in (12) of the cut draft, taking the ratio of the amplitudes
and comparing the scalar to the correspondingly scaled $z_m$.
The proof does not require the restriction to minimize anything.

Since $J_m\ge m_m\ge c_0 m^{3/2}$ for all large $m$ for an absolute
$c_0>0$ by [the elementary bounds](../CORE.md), (17) implies
$$
 \frac{F_{-1}(r)-J_m}{\sqrt m}\ge a_v r-\eta_n,\qquad
 a_v>0,\quad\eta_n=O_v(n^{-1/8}\log^3(2n)).
$$
The left side is also nonnegative by §5. Set
$y(w)=(F(h-w)-J_m)/\sqrt m$. We have $y(w)\le C'_v$ by
monotonicity, (9) and the upper bound on $J_n-J_m$. Formula (6)
gives the stronger differential inequality
$$
 y'(w)\ge\mathcal K_w\!\left(
          y(w)-\max(0,a_v(h-w)-\eta_n)\right).                       \tag{18}
$$
Its argument is at least $\psi_w(0)$ by the row formula.
The moving floor will be strictly better than $J_m$ on a
fixed middle interval if $h\ge h_0>0$.

Specifically, on $h/4\le w\le h/2$ the subtraction in (18) is
at least $a_v h_0/4$ for all sufficiently large $n$.
On the compact set $h_0/4\le w\le v$,
$\psi_w(0)\le d\le C'_v$, the continuous quantity
$-\partial_d\mathcal K_w(d)$ has a strictly positive minimum
by §3. Thus $y'(w)\ge\mathcal K_w(y(w))+\rho$ there with
$\rho>0$ depending only on $v,h_0$. On $h/4\le w\le h$ the
derivative in $d$ is also bounded in absolute value by $2/h_0$
by convexity and the endpoint derivative. Put
$v_*(w)=y(w)-\psi_w(y(0))\ge0$ by the argument for (8).
Then
$$
 v_*'(w)+(2/h_0)v_*(w)\ge
                     \rho\,\mathbf1_{[h/4,h/2]}(w)
                   \qquad(h/4<w<h).
$$
Integrating with the positive exponential factor yields
$v_*(h)\ge(\rho h_0/4)\exp(-2v/h_0)>0$. Therefore for another
constant $c'(v,h_0)>0$,
$$
 \boxed{\displaystyle
 J_n-J_m\ \ge\ \sqrt m\left(\psi_h(\delta_n)+c'(v,h_0)\right)
                    -O_v(n^{3/8}\log^3(2n)),\qquad h\ge h_0 .}      \tag{19}
$$

Thus (16) with $d=\delta_n$ would also force the second
conclusion of (15) by the same summation. Using $S$ instead
of $J_m$ in (16) cannot help. Indeed
$\psi_h((F_{\rm end}-S)/\sqrt m)\le\psi_h(\delta_n)$
because $F_{\rm end}\ge H(B;v,z')\ge S$. Here $z'\ge z_m$ and increasing
a two-point variance at fixed mean only raises the expectation
of a convex function by (6) in the cut draft.

**Scope.** Moving a fixed fraction and discarding either term
therefore cannot yield a uniform deletion test for the modified
single-row game. A proof using this interpolation needs the moving
survivor and a sufficiently accurate estimate of the actual
curvature. At zero transfer the argument leaves the problem
of finding a large enough loss unchanged.
[Finite checks](../tests/test_row_remainder.py) cover the
curvature identities and the marked example.
