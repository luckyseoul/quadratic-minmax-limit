# Moving random edge scores by comparing cuts

16 December 2026. Analytic draft for independent review.

[The sampling result](NOTE_2026-12-16_MASKED_FIELDS.md) uses only
the ability to make the interaction of two blocks nonnegative.
Here we keep the fields of the deleted rows against the surviving
spin. Part or all of the randomness of these rows can simultaneously
be used to increase the noise on the survivors. Section 4 does this
for **actual independent sign reversals**, with an error that fits
the [one-sided convergence test](../GOAL.md). Section 5 states the
remaining inequality and explains the distinction between one
deletion and a growing block.

We start with an exact comparison in which each edge receives
a Poisson number of independent fair signs. This combines the
[partition of near winners](NOTE_2026-12-15_SPIN_AGREEMENT.md#2-a-common-restriction-including-the-two-orientations)
and [differentiation by adding one event](NOTE_2026-12-15_FLIP_TRANSFER.md#2-the-interpolation-and-its-exact-remainder).
It also explains why we need a correction for the overall sign.

## 1. Exactly which placements increase an expected maximum?

Take an arbitrary real function $f$ on spins $x\in\{\pm1\}^n$. For
each unordered edge $e=ij$, let $J_e$ be the sum of a Poisson number
of independent fair signs, with mean count $u_e\ge0$. Use independent
counts and signs everywhere. At any fixed amplitude $a>0$ put
$$
 L_f(u)=\mathbb E\max_x\left[f(x)+a\sum_{i<j}J_{ij}x_i x_j\right].
$$
For edge weights $w$ write $w(\partial S)$ for their sum on edges
with exactly one endpoint in $S$. Then
$$
 \boxed{\quad L_f(u)\ge L_f(v)\text{ for every } f
 \quad\Longleftrightarrow\quad
 (u-v)(\partial S)\ge0\text{ for every } S .\quad}                 \tag{1}
$$
It suffices on the left to test even $f$. There is no assumption on
the dependence of $f$ on a fixed template. A random $f$ independent
of the added signs and counts is allowed by conditioning.

**Sufficiency.** Differentiate on the segment from $v$ to $u$.
The derivative in one rate adds one independent fair sign on that
edge and subtracts the old maximum in expectation. This follows
from the Poisson series since the maximum in absolute value is
bounded by $\|f\|_\infty$ plus $a$ times the total count. The same
formula holds one-sidedly at zero. On the realized board choose a
winner $x_*$ of value $F$ and put
$$
 g_{ij}=F-\max_{x:\ x_i x_j\ne x_{*,i}x_{*,j}}\text{score}(x).
$$
The two possible changes are $a$ and $\max(-a,a-g_{ij})$. Thus the
conditional mean change is $(2a-g_{ij})_+/2$. For $0\le r<2a$ form
the partition $\mathcal P_r$ by putting $i,j$ in the same class
if $x_i x_{*,i}=x_j x_{*,j}$ for **every** spin of deficit at most
$r$. The edges with $g_{ij}\le r$ are exactly those between classes.
The segment derivative at each interior point equals
$$
 \frac14\,\mathbb E\int_0^{2a}
             \sum_{C\in\mathcal P_r}(u-v)(\partial C)\,dr .          \tag{2}
$$
Each crossing edge is counted twice. This gives an exact
nonnegative remainder, including ties.

**Necessity.** For a nontrivial cut give score zero to the constant
spin, the spin negative just on $S$, and their reversals. Give every
other spin score $-M$. Let $M$ tend to infinity. The absolute
maximum of the added scores bounds the difference from zero and
is integrable. The limit of $L_f(u)$ is $a$ times the expected
absolute value of a fair walk with Poisson mean length $u(\partial S)$.
Indeed the noncrossing sum has mean zero, and the two choices give
opposite crossing sums. This expectation is strictly increasing in
the mean length. Its derivative is the probability that the walk is
at zero, at least the probability of no events. Thus every cut
inequality is necessary.

**Gaussian version.** The same equivalence holds for independent
centered Gaussian coefficients of variances $u_e$, with $a=1$.
For two spins the variance of their score difference is four times
the cut weight of their disagreement. For clarity, interpolate on
variances and replace the maximum by $T\log\sum_x\exp(\text{score}(x)/T)$.
The derivative in a variance is half the expected second derivative
in the coefficient, by integration by parts in the normal density.
That second derivative is
$(1-\langle x_i x_j\rangle^2)/T$, which is $2/T$ times the probability
that two conditionally independent spins from the exponential weights
have different products. Sum the rates to obtain the expected cut
difference divided by $T$. The integrand is bounded at fixed $T$.
Continuity gives the endpoints and the log sum error is at most
$nT\log2$. Let $T$ decrease to zero. Necessity follows by the
same two-spin test. This is the finite Gaussian comparison used in
[the earlier superadditivity argument](NOTE_2026-10-11_FRAME_OBSTRUCTION_SINGLE_ROW_EXTENSION.md#8-gaussian-superadditivity-and-fekete-counterexamples),
now with an arbitrary unchanged score.

## 2. Transferring a block and retaining its deterministic fields

Partition the vertices into $S$ of size $t\ge1$ and $U$ of size
$m=n-t\ge2$. A rate of one on every edge between $S$ and $U$
dominates a rate of $t/(m-1)$ on every edge inside $U$.
In fact a cut with $k$ vertices in $S$ and $l$ in $U$ crosses
$$
 k(m-l)+(t-k)l\ \ge\ t\min(l,m-l)
                    \ge\ \frac{t}{m-1}l(m-l)                       \tag{3}
$$
edges between the blocks. Equality at $k=0,l=1$ proves optimality
of the uniform transfer for all $f$. More generally any nonnegative
rates within $U$ with weighted degrees at most $t$ are permitted.
The cut bound follows by summing degrees on the smaller side in
$U$. Singleton cuts show this degree condition is also necessary.

For a signing $A$ put $Q_A(x)=x^TAx/2$, $\Phi(A)=\max_x |Q_A(x)|$
and $m_n=\min_A\Phi(A)$. Take the bonus in (1) **outside** the
absolute value, with $f=|Q_A|$. Write $B=A[U]$, $C=A[S]$,
$R=A[S,U]$. Use rate $u$ on every edge. After transferring all
cross rates to $U$, the survivor has rate $u'=u(1+t/(m-1))$.
Test a spin maximizing the survivor score. On $S$ choose spins
aligning each field with the sign of the surviving $Q_B$. The
new internal bonus has conditional mean zero. Therefore
$$
 L_{|Q_A|}(u)\ \ge
  \mathbb E\max_{x\in\{\pm1\}^m}
   \left[|Q_B(x)|+a\sum_{i<j\ \mathrm{in}\ U} J'_{ij}x_ix_j+
                              \|Rx\|_1\right]-\Phi(C).               \tag{4}
$$
Here we may choose $x$ maximizing the entire bracket before
extending. The statement holds also with Gaussian bonuses at $a=1$.
For $t=1$ there is no internal charge. By testing a fixed winner
and by the exponential bound for the maximum of finitely many
linear forms, the Gaussian bonus changes the expected value by
between zero and $\sqrt{2u n\binom n2\log2}$. Thus the normalized
minima approach the original ones uniformly as $u\downarrow0$.

**Why a new argument is necessary for flips.** In the actual game
the edge observable is $y_{ij}=s x_i x_j$, with $s=\pm1$ chosen by
the player. If two responses change $s$ and negate just the spins
in $S$, **all** cross products $y_{ij}$ agree and **all** products
in $U$ disagree. Orientations cannot be suppressed when the
randomness is inside the absolute value. An extra scalar coefficient
of $s$ can pay for this case. A second issue is that a random sign
with nonzero mean cannot be replaced by independent additive noise
without accounting for its mean.

## 3. A derivative at fixed mean for genuine reversals

For $v\ge0$ set
$$
 b(v)=\sqrt{1+v},\qquad q(v)=\frac{1-1/b(v)}2.
$$
Use independent edge coefficients $X_e=A_e b(v_e)\xi_e$ where
$\Pr(\xi_e=-1)=q(v_e)$ and $\xi_e$ is a sign. They have means
$A_e$ and variances $v_e$. This rescaling is important. Increasing
the unscaled flip rate alone would shrink the mean. Include a
centered Gaussian scalar $Z$ of variance $z\ge0$ independent of the
edges. For responses $(s,x)$ write
$$
 Y(s,x)=s\left(Z+\sum_{i<j} X_{ij}x_ix_j\right),\qquad
 H_T=\mathbb E\,T\log\sum_{s,x}\exp(Y(s,x)/T)
 \quad(T>0).
$$
At $T=0$ use $H_0=\mathbb E\max Y$. The expectations include all
coefficients. The sum at positive temperature is unnormalized.
Denote by $D_e$ the probability that two independent responses
from the exponential weights **on the same board** differ on
$y_e=sx_i x_j$, averaged over that board. Write $D_0$ for the
analogous probability of different orientations.

For $b(v_e)\le B_*$,
$$
 e^{-4B_*/T}D_e/T\ \le\ \partial_{v_e}H_T
 \le e^{4B_*/T}D_e/T,\qquad \partial_z H_T=D_0/T.                  \tag{5}
$$
The scalar equality follows by Gaussian integration by parts as in
§1, extending to zero by continuity. For the other formula condition
on all remaining coefficients and call the log sum in energy units
$F(w)$ when the coefficient is $A_e w$. Put $b=b(v_e)$.
Differentiation and integration by parts give
$$
 \begin{aligned}
 \partial_{v_e}\!\left[\frac{b+1}{2b}F(b)+\frac{b-1}{2b}F(-b)\right]
 &=\frac{(b+1)F'(b)-(b-1)F'(-b)-(F(b)-F(-b))/b}{4b^2}\\
 &=\int_{-b}^b\frac{b+w/b}{4b^2}F''(w)\,dw .                        \tag{6}
 \end{aligned}
$$
The density in the last integral is nonnegative and has mass $1/2$.
Here $F'$ is the mean of $A_e y_e$ at argument $w$,
$F''=(1-(F')^2)/T$, and $F'''/F''=-2F'/T$. Thus the values
of $F''$ on the interval differ by a factor at most $e^{4b/T}$.
Compare the integral to half of the conditional mean of $F''$
at the two actual endpoints, then average. This proves (5).
All functions differentiated have bounded derivatives on the
finite parameter ranges used here. The integral formula also
gives monotonicity at $T=0$ by taking limits.

## 4. A deletion comparison for random signs

Take constant $v>0$ on the order-$n$ signing $A$. Write
$H(A;v,z)=H_0$ for this choice. Keep the notation $S,U,t,m,R,B,C$
from §2 and take $1\le t\le n/2$, $m\ge2$. Let $h_{ij}\ge0$ on $U$
have weighted degrees at most $t$, and write $d=\sum_{i<j} h_{ij}$,
so $d\le mt/2$. Put
$$
 T=n^{1/8},\qquad \kappa=\exp(-8\sqrt{1+3v}/T).
$$
For $0\le r\le v$ use these variances.
$$
 \begin{array}{c|c}
 \text{coefficient} & \text{variance at } r\\ \hline
 S\text{ to }U & v-r\\
 \text{inside } S & v\\
 ij\text{ inside }U & v+\kappa r h_{ij}\\
 Z & z-rd
 \end{array}                                                       \tag{7}
$$
Use $h_{ij}\le2$ here so $B_*=\sqrt{1+3v}$ works in (5).
The extra cap can be removed by using the corresponding larger
$B_*$ in $\kappa$. Take any endpoint $r_*\in[0,v]$ with $z\ge r_*d$.

**Transfer.** The expected hard maximum at the initial point is
at least that at $r_*$ minus
$$
                   E_n=O_v(n^{3/8}\log^3(2n)).                     \tag{8}
$$
Indeed on a pair of responses with the same orientation the
disagreements form a cut, so §2 applies. With opposite orientations
the entire target weight is at most $d$. Thus, writing $E(S,U)$
for cross edges,
$$
 \sum_{ij\subset U}h_{ij}D_{ij}
          \le\sum_{e\in E(S,U)}D_e+dD_0.                            \tag{9}
$$
By (5), $T\,dH_T/dr$ is at most
$$
 e^{-4B_*/T}\left(\sum_{ij\subset U}h_{ij}D_{ij}
                              -\sum_{e\in E(S,U)}D_e\right)-dD_0
 \ \le\ 0 .
$$
At the initial point condition on $Z$ and divide all scores and
$T$ by $b(v)$. The scalar gives a fixed potential. Use
[the count and smoothing estimate (5)](NOTE_2026-12-16_NEAR_WINNERS.md#3-smoothing-at-the-scale-of-one-deletion)
at rate $q(v)$ and multiply back by $b(v)$. This costs at most
(8). At the endpoint the log sum is at least the hard maximum.
No uniform estimate for contender counts along the path is needed.

**Keeping the full rate.** In the uniform case $h_{ij}=t/(m-1)$,
$d=mt/2$ one can set $\kappa=1$ in (7) at the cost of increasing
the error to
$$
 E_{n,t}=O_v\big(n^{3/8}(\log^3(2n)+t)\big).
$$
To prove this, condition as in (6) at an edge within $U$.
Write $\langle\cdot\rangle$ for the exponential average. Directly
averaging the two possible coefficients gives
$$
 \mathbb E[(X_e-A_e)\langle y_e\rangle\mid (X_j)_{j\ne e},Z]
      =\frac{v_e}{2b}\big(F'(b)-F'(-b)\big).
$$
This is $v_e$ times the uniform average of $F''$ on the interval.
By the ratio bound following (6) the unconditional quantity is
at least $2v e^{-4B_*/T}D_e/T$. The sum of the left sides after
averaging is at most
$$
 \mathbb E\max_{s,x}\sum_{e\subset U}(X_e-A_e)y_e
      \le B_*\sqrt{2\binom m2 (m+1)\log 2}.
$$
Indeed for each response on $U$ the centered sum has independent
terms of range length at most $2B_*$. Bound its exponential moment
by $\exp(\tau^2 B_*^2\binom m2/2)$ at argument $\tau$ and optimize
after summing the $2^{m+1}$ bounds. Thus
$\sum_{e\subset U}D_e/T=O_v(n^{3/2})$ uniformly along the path.
By (5) and (9) the derivative for the full rate is at most
$$
 \left(e^{4B_*/T}-e^{-4B_*/T}\right)
       \frac{t}{m-1}\sum_{e\subset U}D_e/T
       =O_v(t\sqrt n/T).
$$
Integration and the initial smoothing estimate give the claim.

**The surviving board.** For the rest of the note use this full
uniform transfer. At $r_*=\theta v$ write
$$
 u=v\left(1+\theta\,\frac{t}{m-1}\right),\quad
 w=(1-\theta)v,\quad z'=z-\theta v mt/2,\quad 0\le\theta\le1.
$$
Call the survivor coefficients $X_U$ with variance $u$, and the
cross matrix $W$ with mean $R$ and variance $w$ entrywise. Let
$Z'$ be the endpoint scalar. All are independent. For a survivor
spin put $f(x)=|Z'+Q_{X_U}(x)|$. Maximizing over the additional
spins with their internal edges omitted gives **exactly**
$\max_x(f(x)+\|Wx\|_1)$. Restoring those internal edges can
cost at most $b(v)\binom t2$. Consequently
$$
 \begin{aligned}
 H(A;v,z)&\ge H(B;u,z')+\mathcal G
                        -b(v)\binom t2-E_{n,t},\\
 \mathcal G&=\mathbb E\left[\max_x\{f(x)+\|Wx\|_1\}-\max_x f(x)\right]
       \ \ge\ \mathbb E\|W x_*\|_1
       \ \ge\ \mathbb E\|R x_*\|_1 .                                \tag{10}
 \end{aligned}
$$
Here $x_*$ may be any rule maximizing $f$ before $W$ is seen.
The last step is conditional Jensen. At full transfer $W=R$.
It is also valid to keep all the internal edges and use their
actual expected gain in place of $\mathcal G-b(v)\binom t2$.
For the original scalar-free board, use $z=\theta v mt/2$ at the
start and subtract at most $\sqrt{\theta v mt/2}$ by Lipschitz
continuity in $Z$. Then $z'=0$ exactly. More precisely, if
$P_\pm$ are the maxima of the two oriented scores without $Z$,
the cost is $\mathbb E(|Z|-|P_+-P_-|/2)_+$. This follows by writing
the new maximum as $(P_++P_-)/2+|Z+(P_+-P_-)/2|$ and averaging
over the sign of $Z$.

## 5. How much must come from the deterministic fields?

Let $P_q(A)=\mathbb E\Phi(B_q(A))$ for ordinary independent
reversals, and $M_q(n)=\min_A P_q(A)$. Fix $v>0$, let $q=q(v)$
and write
$$
 \begin{array}{ll}
 J_v(n)=\min_A H(A;v,0)=b(v)M_q(n) &\text{for the original block test},\\
 J_v(n)=\min_A H(A;v,z_n),\quad z_n=v\binom n2
                   &\text{for the modified single deletion}.
 \end{array}                                                       \tag{11}
$$
Use one convention throughout a comparison. In the first take
$t=\lceil\log^4(en)\rceil$ with $n$ large, in the second $t=1$.
In either, let $A$ be an exact minimizer, $m=n-t$ and
$$
 \lambda=b(u)/b(v)=
  \sqrt{1+\theta\frac{v}{1+v}\frac{t}{m-1}} .
$$
Uniformly over $S$ and $\theta$ as above,
$$
 J_v(n)\ \ge\ \lambda J_v(m)+\mathcal G
                        -O_v(t\sqrt n/\log^2(en)).                  \tag{12}
$$
Use $z'=0$ for the first line of (11). For the second start
at $z=z_n$, so $z'=z_n-\theta v m/2$. To check (12), increasing
the flip rate from $q(v)$ to $q(u)$ amounts to applying extra
independent template reversals before the original game. This follows
by multiplying the two mean sign factors. Every resulting template
has value at least the minimum. The survivor scalar must have variance
at least $\lambda^2 z_m$ for the modified comparison. In fact
$$
 z_n-\theta v m/2-\lambda^2 z_m
   =vm\left[1-\theta/2-\frac{\theta v}{2(1+v)}\right]\ge0.
$$
The excess variance is harmless by conditional Jensen. This proves
the first term in (12). Apply (10), using $E_{n,t}$ and the cost for
the scalar in the first convention. There $O_v(\sqrt{mt})$ is
$O_v(t\sqrt n/\log^2(en))$, and the internal charge fits as well.

**Sufficient field estimate.** At arbitrarily small fixed $v>0$,
for every sufficiently large $n$, it would suffice to find one
such $A,S,\theta$ with
$$
 \boxed{\quad
 \mathcal G\ge\left(\frac32-\frac{\theta v}{2(1+v)}\right)
              \frac{t J_v(n)}{n}
              -O_v(t\sqrt n/\log^2(en)).\quad}                     \tag{13}
$$
There is no need to change $v$ as $n$ varies. At $\theta=1$ the
test uses the whole clean field $\|Rx\|_1$ at the more strongly
flipped survivor. The rule may use the entire maximum in (10) and
credit improvements from changing the surviving spin. The first
term $\lambda J_v(m)$ may also be replaced by the actual value
$H(B;u,z')$, crediting the nonnegative difference on the left of
(13). In particular the test does not require the restriction
to minimize any objective.

Here is the convergence argument. Write $j_n=J_v(n)/n^{3/2}$.
By [the noise bound (4)](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders),
Jensen and the scalar Lipschitz estimate,
$$
 0\le j_n-\alpha_n\le 4b(v)\sqrt{q(v)}+\sqrt{v/(2n)},\qquad
 \alpha_n=m_n/n^{3/2}.
$$
In particular $j_n$ stays bounded. Expand
$\lambda=1+\theta v t/(2(1+v)n)+O_v(t^2/n^2)$.
Equations (12) and (13) give
$j_m\le j_n+O_v(t/(n\log^2(en)))$.
Starting at any large $n$ iterate down to the first order $k$
at most a chosen large $N<n$. The sum of the errors is bounded
by a constant times $\int_k^\infty dx/(x\log^2(ex))=1/\log(ek)$.
The overshoot $N-k$ is $O(\log^4(eN))$ since the previous order
is at most $2N$ eventually. Padding any template at order $k$
adds $O_v((N-k)N)$ to either value by the triangle inequality,
coupling the scalars by independent increments when present.
Thus $j_N\le j_n+O_v(1/\log(eN))$ uniformly for $n>N$.
This forces convergence at fixed $v$. Let $v$ decrease to zero
last to get the original conclusion.

**Size of the residual.** For $\theta<1$ a fixed survivor winner
already gives $\mathcal G\ge t(\sqrt{2w m/\pi}-O_v(1))$.
Indeed each of its row sums has independent centered parts of
variance $w$ per entry plus a fixed shift.

To minimize the mean absolute sum among all choices of mean signs,
flip a majority sign toward balance. After removing that sign the
remaining sum stochastically dominates its reflection, taking the
majority positive by symmetry. Indeed the matched pairs have
symmetric sums and the leftover positive-mean variables each
dominate their negatives. The function $|s+b|-|s-b|$ increases
and is odd, so the flip cannot increase the expectation. Thus use
$\lfloor m/2\rfloor$ matched pairs, and one unpaired term when
$m$ is odd. Dropping that term cannot increase the expectation by
symmetry and convexity. With $b=b(w)$ the paired sum is $2b$
times a fair walk of independent binomial length
$K\sim\mathrm{Bin}(\lfloor m/2\rfloor,w/(2b^2))$. For a fair walk
of length $k$, the mean absolute value is at least
$\sqrt{2/\pi}(\sqrt k-1)$. For example at $k=2r\ge2$ the exact
mean is $2r\binom{2r}r/4^r$ by summing the binomial masses, and
$\binom{2r}r/4^r\ge\sqrt{2/(\pi(2r+1))}$ by comparing the integrals
of $\sin^{2r}x$ and $\sin^{2r+1}x$ on $[0,\pi/2]$ using their
integration by parts recursion. At odd length use the preceding
even length by convexity. Finally
$\mathbb E\sqrt K\ge\sqrt{\mathbb E K}-1$ by Cauchy–Schwarz
on the deviation and $\operatorname{Var}K\le\mathbb E K$.
This gives the claimed estimate, including $w=0$ trivially.

The estimate from row noise alone loses its coefficient as
$v\downarrow0$. The deterministic part of (10), any improvement
from choosing a new spin and any credit from the survivor are
therefore essential possibilities. No lower bound of the size in
(13) has been proved here. [Finite checks](../tests/test_cut_comparison.py)
test the identities and a failure of uncorrected transfer.
