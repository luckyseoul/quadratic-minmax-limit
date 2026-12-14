# Signed disagreements, opposite extrema and extension

14 December 2026. Draft for independent review. The original limit is open.
All entropies use natural logarithms unless a base is indicated.

For a symmetric zero-diagonal complete signing $A$ of order $n$ put
$Q(x)=x^TAx/2$, $P_s=\max_x sQ(x)$ for $s=\pm1$, $F=\max_s P_s$,
$m_n=\min_A F$. Maxima are over spins in $\{-1,1\}^n$. We do not
assume $P_+=P_-$. Let $S_t$ be a sum of $t$ independent fair signs and
$a_t=\mathbb E|S_t|/\sqrt t$.

## 1. Results

* Given the signed difference of an exact maximum and an exact minimum,
  one can recover both up to at most one ambiguous bit. For even order
  there is no ambiguity. At total deficit $o(n^{3/2})$ the decoder
  still has $o(n)$ errors. This part is independent of the December
  estimates and needs no spectral hypothesis.
* For any sequence with $F/n^{3/2}\le1/2+o(1)$, the expected maximum
  field on spins of deficit $o(n^{3/2})$ satisfies (10) below.
  For $t=1$ this forces an average Hamming distance greater than
  $0.0228n$ from a fair spin to that set, eventually.
* Applying this to minimizers gives, eventually,
$$
 m_{n+1}-m_n\le0.9544n,\qquad
 m_{n+t}-m_n\le(\sqrt{2/\pi}-0.0073)n\sqrt t
                       \quad(t\to\infty,\ t=o(n)).                   \tag{1}
$$
The proof keeps every old edge. The [prediction argument](NOTE_2026-12-14_PREDICTABLE_SPINS.md)
gave $0.9818$ and $0.00205$ respectively. We use its Gaussian expansion
at the same mean in both orientations. Our new comparison couples the
maximizing spin to the actual field. Counting high spins is unnecessary.

## 2. A deterministic decoder

For spins $x,y$ let
$$
 D=(x-y)/2,\qquad C=(x+y)/2,\qquad S=\{i:D_i=0\},\qquad
 \Delta=P_s-sQ(x)+P_{-s}+sQ(y).
$$
The vectors $D,C$ have disjoint supports and $Q(x)-Q(y)=2C^TAD$.
Write $h_i=s(AD)_i$ on $S$. For **every** $U\subseteq S$, $k=|U|$,
$$
 2\sum_{i\in U}C_i h_i+\Delta
 \ \ge\ P_+(A[U])+P_-(A[U])
 \ \ge\ (2/\pi)k\sqrt{(k-1)_+}.                                    \tag{2}
$$
Indeed, keep the complements of $U$ fixed in $x$ and $y$. On $U$ use
an optimizer for $s$ in the first spin and for $-s$ in the second,
multiplying each by a fair global sign. The crossing terms then have
mean zero. The difference from the old oriented score sum is precisely
the middle term minus $2\sum_U C_i h_i$.

For the second inequality the cases $k\le1$ are immediate. Otherwise
write $B=A[U]$. The matrices
$(I\pm B/\sqrt{k-1})^2/2$ are positive semidefinite with diagonal one.
Round centered normal vectors with these two covariances by taking
signs. For correlation $r$ the expected product is
$2\arcsin(r)/\pi$ by the angle of two half-planes. The correlations
at $i,j$ differ by $2B_{ij}/\sqrt{k-1}$. Since the slope of arcsine
is at least one, the expected difference of the energies is at least
$(2/\pi)\binom k2\,2/\sqrt{k-1}$.

Predict $C_i$ on $S$ by the sign of $h_i$, breaking ties arbitrarily.
The set of errors, even including all ties, satisfies $C_i h_i\le0$.
Taking it as $U$ in (2) bounds its size by
$$
                  1+(\pi\Delta/2)^{2/3}.                           \tag{3}
$$
At $\Delta=0$ an incorrect nonzero sign is excluded by (2) on
singletons. There is at most one tie. When $n$ is even a flip of one
bit changes either score by a nonzero amount, because its full field
is odd. Thus two exact pairs with the same $D$ cannot both occur in
this case. The same reasoning works given $C$ by replacing $y$ by
$-y$. In particular (2) also bounds the number of small cross fields
without any independence assumption.

For sets of positive and negative near-extrema with total deficit
$\le\eta_n n^{3/2}$ for every pair, $\eta_n\to0$, take independent
uniform $X,Y$ in the two sets, assumed nonempty and closed under
global negation. Write $D=(X-Y)/2$. By (3) the list per value of $D$
has size at most a Hamming ball of radius $o(n)$, hence $\exp(o(n))$.
Each $D_i$ has law $(1/4,1/2,1/4)$ by the two sign symmetries. Therefore
$$
 \log_2(|\mathcal X||\mathcal Y|)
       \le\tfrac32 n+o(n).                                          \tag{4}
$$
Indeed use the entropy chain rule and subadditivity on $D$.
For exact sets the error in (4) can be replaced by $n\bmod 2$.
This product bound alone puts no comparable upper bound on each
factor separately.

## 3. Conditional comparison at arbitrary deficits

Now let $X,Y$ be arbitrarily coupled spins and allow $s$ to be random.
Condition on any data $\mathcal G$ including $D=(X-Y)/2$ and $s$.
Let $m=\mathbb E[X\mid\mathcal G]$ and
$m'=\mathbb E[Y\mid\mathcal G]$. Since $X-Y$ is known,
$X-m=Y-m'$ exactly, and therefore
$$
 \mathbb E[Q(X)-Q(Y)\mid\mathcal G]=Q(m)-Q(m').                      \tag{5}
$$
The means coincide on $S$ and have magnitude one off $S$. For
$i\in S$ choose $\theta_i$ with $2\Phi_{\rm G}(\theta_i)-1=m_i$,
where $\Phi_{\rm G}$ is the standard normal distribution function,
and put
$$
 R_i=e^{-\theta_i^2/2},\quad R=\frac1n\sum_{i\in S}R_i,\quad
 r=|S|/n,\quad K=\pi^{-1}\int_0^1(1-u^2)^{-1/4}\,du .
$$
Use $R_i=0$ at a deterministic spin. For $F/n^{3/2}\le C_0$,
$$
 \frac{\mathbb E[\Delta\mid\mathcal G]}{n^{3/2}}
        \ge 2K\,\frac{R^2}{\sqrt r}-o_{C_0}(1),                     \tag{6}
$$
with zero quotient for $r=0$, uniformly in the conditioning and means.

To prove it, first take $r$ bounded below. On $A[S]$ the normalized
score is bounded by $C_0/r^{3/2}$ by randomizing the complement.
Use [§§2.1–2.2 through equation (9)](NOTE_2026-12-14_PREDICTABLE_SPINS.md)
on this principal block. Round its common vector of means twice,
with orientations $s,-s$ and $a=b=1/\sqrt2$ in both experiments.
Keep the respective complements fixed. The means are exact, so all
terms involving the complement retain their values at $m,m'$ in
expectation. In the notation of that expansion, with $\ell$ the round
index and $H$ the truncation level, both experiments have
$$
 V_{i\ell}=b v_\ell R_i,\qquad
 \bar U_\ell\ge a u_\ell(R/r-e^{-H^2/2}),\qquad
 \bar V_\ell=b v_\ell R/r .
$$
These are the limiting coefficients after smoothing is removed.
The terms involving $M_{ij}(M^2)_{ij}$ cancel pairwise. Equation (9)
computes an expected gain, so the upper bounds on the two final
oriented scores can be their actual $P_s,P_{-s}$. By (5), their total
available gain equals the conditional expected deficit. First take
the order to infinity at fixed smooth rules, remove smoothing, then
send $H$ and the number of rounds to infinity. Since
$\sum_\ell u_\ell v_\ell\to 2K$, the lower bound on the total gain
in units of $|S|^{3/2}$ is $2K(R/r)^2-o(1)$. Rescaling gives (6).
For $r$ arbitrarily small the leading term in (6) is at most
$2Kr^{3/2}$ and the deficit is nonnegative. Splitting at any fixed
small $r$ and then sending the cutoff to zero proves uniformity.

## 4. A fair field and the cost of disagreements

Let $F/n^{3/2}\le1/2+o(1)$ and suppose $\mathbb E|Q(X)|\ge
F-o(n^{3/2})$. Let $Y$ be a fair spin independent of a vector $W$
of nonnegative magnitudes. No independence of $X$ from $Y,W$ is
required. Put $s=\operatorname{sgn}Q(X)$, taking $+1$ at zero,
and use $\mathcal G=(D,s,W)$. Then
$$
 \mathbb E\Delta\le F+o(n^{3/2}),
$$
because $P_s+P_{-s}\le2F$ and $\mathbb E|Q(Y)|\le\sqrt{\binom n2}$
even when $s$ depends on $Y$. Write
$$
 I_i=\mathbf1_{\{X_i\ne Y_i\}},\quad
 q_i=\Pr(I_i=1\mid W),\quad p=\frac1n\sum_i\mathbb E q_i=1-\mathbb E r,
 \qquad H_*=\frac1n\sum_i\mathbb E h(q_i),
$$
where $h$ is binary entropy. Cauchy–Schwarz gives
$(\mathbb E R)^2\le\mathbb E[R^2/\sqrt r]\,\mathbb E\sqrt r$.
By (6), Jensen and $K>0.381$ from the [integer bound in §3](NOTE_2026-12-14_PREDICTABLE_SPINS.md),
$$
 \mathbb E R\le c(1-p)^{1/4}+o(1),\qquad c=0.8101>1/\sqrt{4K}.      \tag{7}
$$

For the other direction set $I(z)=\log2-h((1+z)/2)$. The conditional
mutual information between $Y$ and $(D,s)$ given $W$ satisfies
$$
 \sum_i\mathbb E I(m'_i)\le
 \mathcal I(Y;D,s\mid W)\le H(D,s\mid W)
 \le\log2+nH_*+np\log2 .
$$
The first inequality uses the product law of $Y$ given $W$ and
conditional subadditivity. For the last one, encode $s$, the disagreement
indicators and one sign per disagreement. Off $S$, $I(m'_i)=\log2$
exactly. Subtract these terms. On $S$ we have
$1-R_i\le(\pi/2) I(m'_i)$ by
[the threshold inequality (10)](NOTE_2026-12-14_PREDICTABLE_SPINS.md).
It follows that
$$
                \mathbb E R\ge 1-p-(\pi/2)H_*-o(1).                 \tag{8}
$$
Since $(1-p)^{1/4}\le1-p/4$, combining (7) and (8) gives
$$
 H_*+a p\ge b-o(1),\qquad
 a=(1-c/4)\,\frac7{11},\qquad b=(1-c)\,\frac7{11}.                  \tag{9}
$$
Here $\pi/2<11/7$ and $H_*\ge0$. Using the agreement block in (6)
accounts for the factor $1-c/4$.

Suppose each $W_i$ has law $|S_t|/\sqrt t$, for any $t=t(n)\ge1$.
For every fixed $\lambda>0$, the scalar inequality
$h(q)+(a-2\lambda w)q\le\log(1+\exp(a-2\lambda w))$
applied conditionally at $q_i,W_i$ shows that
$$
 \frac1n\mathbb E\sum_i W_iY_i X_i
 \le a_t-\frac{b-J_t(\lambda)}{\lambda}+o(1),\qquad
 J_t(\lambda)=\mathbb E\log(1+\exp(a-2\lambda |S_t|/\sqrt t)).
                                                                         \tag{10}
$$
Indeed $Y_iX_i=1-2I_i$. This applies to $X$ maximizing the field
over any nonempty set of spins of absolute deficit $o(n^{3/2})$.
A disagreement at a larger field costs more in (10), while at zero
it contributes only through the information bound.

## 5. Constants and the simultaneous extension

At $t=1$, $\lambda=17/8$, use $J_1\le\exp(a-2\lambda)$ and bound
$\exp(2\lambda-a)$ below by its Taylor sum through degree $23$.
Then $(b-J_1)/\lambda>0.0456$. For $t\to\infty$, take $\lambda=8$.
The function averaged in $J_t$ is bounded and continuous, so the
central limit theorem and the bound $4/5$ on the half-normal density
give
$$
 \limsup J_t(\lambda)\le \frac{2}{5\lambda}J(a),\qquad
 J(a)=\int_0^\infty \log(1+\exp(a-u))\,du
 \le\frac{\pi^2}{12}+a\log 2+\frac{a^2}{4}+\frac{a^3}{24}.
$$
Indeed $J(0)=\sum_{j\ge1}(-1)^{j-1}/j^2=\pi^2/12$ by integration
of the logarithm series. Also $J'(a)=\log(1+e^a)$, $J''(0)=1/2$
and $J'''(a)\le1/4$. With $\pi<22/7$ and $\log2<0.694$,
$(b-\limsup J_t(8))/8>0.0073$. Moreover $a_t\to\sqrt{2/\pi}$
by uniform integrability since $\mathbb E S_t^2/t=1$.

For $1\le t=o(n)$ take a block $B$ of independent fair signs of size
$n$ by $t$. Fix $z\in\{-1,1\}^t$. The field $g=Bz/\sqrt t$ has
the law of $(W_iY_i)_i$ above, with independent magnitudes and
independent fair signs, including auxiliary fair signs at zeros. Put
$$
 \mathcal T=\{x:|Q(x)|\ge F-3n\sqrt t\}.
$$
This set is symmetric under negation and $3n\sqrt t=o(n^{3/2})$.
Apply (10) to a maximizer of $g^Tx$ on $\mathcal T$.
Both $n^{-1}\max_{\mathcal T}g^Tx$ and $n^{-1}\sum_i|g_i|$
change by at most $2/(n\sqrt t)$ upon changing one entry of $B$.
The bounded differences upper tails at displacement $\epsilon$
are at most $\exp(-n\epsilon^2/2)$. Thus with probability tending
to one the respective expectation bounds hold with an added $o(1)$
for all $2^t$ choices of $z$ at once, for example by taking
$\epsilon=(t/n)^{1/4}$. Off $\mathcal T$ even the second bound
$a_t+o(1)\le1+o(1)$ cannot pay for the deficit. On $\mathcal T$ the
maximum also controls the absolute cross term by symmetry. Choose the
internal $t$-vertex signing with score $O(t^{3/2})$ by the
[known upper bound](../CORE.md). This is $o(n\sqrt t)$. The two
strict numerical savings prove (1) for minimizers, which satisfy the
required bound on $F$ by the same source.

## 6. Scope and checks

The [exact checks](../tests/test_signed_disagreements.py) cover the
decoder, the conditional covariance identity, the cost of revealing
the signed disagreements, and the rational margins. They do not
certify the asymptotic Gaussian expansion. Review (6) at a random
principal block, the use of conditional information in (8), and the
union over the new spins after taking expectations in (10).

The neutral increment
$m_n((1+t/n)^{3/2}-1)$ has scale $t\sqrt n$. For $t=o(n)$ the
bounds in (1) still exceed this scale. Neither the product estimate
(4) nor the field estimate (10) proves the needed comparison for
all large multiples or convergence of $m_n/n^{3/2}$.
