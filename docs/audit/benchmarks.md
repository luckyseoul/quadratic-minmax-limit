# Proof benchmarks

[Audit](../../AUDIT.md) · [Results by route](routes.md) · [Evidence](README.md)

Use $m_n$, $\Phi$, $\alpha_n$, $L$ and $H$ as in the [scorecard](../../AUDIT.md#scorecard).
The question is whether $H-L=0$. A proof must control the **actual**
optimum, or approximate it with a uniform error that can be made
arbitrarily small. No particular matrix family, vertex move, pressure,
error rate or value is mandatory.

| Logical role | Precise test | Present state |
| --- | --- | --- |
| Equivalent | All late drops in $\alpha_n$ vanish uniformly. | Target unproved |
| Equivalent | The normalized minima converge on an unbounded increasing sequence with consecutive order ratios tending to one. | Transfer proved, convergence on such a sequence unproved |
| Equivalent | The optimal gaps $\gamma_p$ below converge for odd primes. | Reference values proved, behavior of the gaps unproved |
| Sufficient | A bounded normalized objective has summable losses in one direction and approximates $\alpha_n$ arbitrarily well. | Implication available, requisite price estimate missing |
| Sufficient | Constructions near $L$ cover every sufficiently large scale with vanishing normalized loss. | Special sources only |
| Sufficient | Real pressure converges along an unbounded set of fixed couplings with the approximation error tending to zero. | Draft in a small bounded range |
| Sufficient | The bounded counting entropies converge for a dense set of hard score thresholds. | Abundance proved, stability of the thresholds missing |
| Negative answer | A fixed positive gap separates two subsequences of actual optimal values. | No such pair certified |

The December comparisons below are **drafts pending independent review**.
An “open test” names the extra statement still needed even assuming
the cited drafts are correct.

## The error that can be summed

Take any nonnegative objective $F_n$ with $b_n=F_n/n^{3/2}$ bounded.
The exact saving that keeps $b_n=b_{n-1}$ is
$[1-(1-1/n)^{3/2}]F_n$. It is at most $3F_n/(2n)$ by convexity.
Consequently a sufficient raw comparison is

$$
 F_n-F_{n-1}\ge \frac{3F_n}{2n}-e_n,\qquad e_n\ge0,\qquad
 \sum_{n\ge 2}\frac{e_n}{(n-1)^{3/2}}\lt\infty.
$$

Indeed $F_{n-1}\le(1-1/n)^{3/2}F_n+e_n$, hence
$b_n-b_{n-1}\ge-e_n/(n-1)^{3/2}$. Add the partial sum of these
nonnegative errors to $b_n$. The result is eventually nondecreasing
and bounded above, so it converges. The partial sums also converge.
Controlling upward errors alone works by reversing the argument.

| Eventual raw allowance $e_n$ | After normalization | Does that bound alone pay for the sum? |
| --- | --- | --- |
| $O(1)$ | $O(n^{-3/2})$ | Yes |
| $O(\sqrt n/(\log n)^{1+\delta})$ for fixed $\delta>0$ | $O(1/(n(\log n)^{1+\delta}))$ | Yes |
| $O(\sqrt n/\log n)$ | $O(1/(n\log n))$ | No |
| $o(\sqrt n)$ with no rate | $o(1/n)$ | No |
| A fixed shortfall $c\sqrt n$, $c>0$ | Order $1/n$ | No |

The table judges a proof by summing its **guaranteed** losses.
A different proof may exploit cancellation or sparse exceptional orders.
Summability of one-sided losses is stronger than convergence. A statement
at finitely many orders, however accurate, does not bound the tail.

For a family $b_n^{(u)}$ of convergent approximations satisfying
$\alpha_n-a_u\le b_n^{(u)}\le\alpha_n+d_u$ eventually, taking upper
and lower limits gives $H-L\le a_u+d_u$. It suffices to make the
sum tend to zero **after** taking the order limits for fixed $u$.
This also works if the two approximation inequalities include an
extra term tending to zero with $n$ for each fixed $u$.

## Delete one vertex

The simplest direct target uses $F_n=m_n$. Given a minimizing
signing $A$ and any legal order-$(n-1)$ signing $B$,

$$
 m_n-m_{n-1}\ge\Phi(A)-\Phi(B).
$$

An arbitrary $B$ includes the smaller optimum itself. The challenge is
to produce one with the required bound independently of the unknown
minimum. A principal restriction is a particularly concrete choice.

For [independent noise](../../evidence/NOTE_2026-12-15_NOISY_EXTENSION.md),
let $B_q(A)$ flip every edge of $A$ independently with probability
$0\lt q\le1/2$, $P_q(A)=\mathbb E\Phi(B_q(A))$ and $M_q(n)=\min_A P_q(A)$.
Every realized signing is legal. The upper estimate in (4) follows
by centering, comparison to an independent copy and bounding the
maximum of the resulting signed sums. Thus

$$
0\le M_q(n)/n^{3/2}-\alpha_n\le4\sqrt q.
$$

**Open test.** For a sequence of positive fixed rates tending to zero,
at every sufficiently large $n$ for that rate, find *one* exact minimizing
template and *one* vertex $i$ chosen before the flips, such that

$$
 d_i=P_q(A)-P_q(A^{-i})\ge 3M_q(n)/(2n)-C_q\sqrt n/(\log n)^2.
$$

Since $d_i\le M_q(n)-M_q(n-1)$, this gives the preceding convergence
argument with $(a_q,d_q)=(0,4\sqrt q)$ for the approximation errors.
A single $q$ only bounds the possible gap by $4\sqrt q$. Changing
$q$ at every order requires a separate bound on the cost of changing
the law. An approximation to the optimum with raw excess $\delta_n$
costs an additional $\delta_n$ in the one-step comparison. A vanishing
normalized excess alone can swamp the saving.

**What reoptimization costs.** For each realization retain the old
winning spins and overall sign. Let $\ell_i$ be their signed score
loss on deletion, and $u_i$ the amount recovered by optimizing again
relative to those retained choices. Then $u_i\ge0$ and

$$
 \frac1n\sum_i d_i=\frac{2M_q(n)}n-\frac1n\sum_i\mathbb E u_i.
$$

An average recovery at most $M_q(n)/(2n)+e_n$ suffices. The open
test needs only one good $d_i$. A hindsight choice computes
$\mathbb E\max_i$ of the realized savings, which can exceed
$\max_i\mathbb E$ of those savings. [Measured difference](../../evidence/deletion_game_20261215/README.md#how-much-hindsight-buys)

**Exact optimizer formulation.** Fix $i$. Let $D$ be the noisy
survivor and let $\xi_j$ be independent signs of mean $1-2q$,
independent of $D$. Set $\Delta_D(x)=\Phi(D)-|Q_D(x)|$. Then

$$
 d_i=\min_{a\in\{\pm1\}^{n-1}}\mathbb E_{D,\xi}
       \max_x\left(\left|\sum_j a_j\xi_jx_j\right|-\Delta_D(x)\right).
$$

Optimizing the missing spin gives the absolute row sum. Replacing
the template row by any fixed $a$ cannot improve a global optimum.
This explains the outer minimum. A lower bound must work against
every fixed row for the chosen vertex. A bound on the number of
near-winning spins alone gives no such guarantee. See the [derivation
and quantifiers](../../HANDOFF.md#next-estimate-to-try).

**A weaker domain may suffice.** The [vertex price argument, §2](../../evidence/NOTE_2026-12-14_VERTEX_PRICES.md)
selects orders under a hypothetical oscillation. For the hard minimum
it yields orders approaching $L$ with

$$
 m_k\ge m_n+\left(\frac{3m_n}{2n}-c\frac{\sqrt n}{\log^2 n}\right)(k-n)
 \quad\text{for every }k\ge2 .
$$

At $k=n-1$ this is an **upper** bound on the saving. A construction
at such an order with error constant $C\lt c$ contradicts it. For
$M_q$, use the analogous statement at a rate where its normalized
minimum oscillates, as in the handoff. This still requires a theorem
guaranteeing success on the selected orders. A favorable finite
example does not do so. The opposite bias can select different orders.

## Compare one edited survivor

The following costs and allowances belong to **different objectives**.
Keep the optimizer, fee, information available and reference law from
the same row. In each case there are two obligations. First bound
the cost of giving the designer more choices. Then prove an admissible
choice has a sufficiently large net saving. The second step is missing.

| Objective and draft | Comparison available | Open test |
| --- | --- | --- |
| [Diagonal penalty](../../evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md), (2), (7) | Minimize $\Phi(A)+\tau(A)/\log^2 n$ with $\tau(A)$ the least trace of a diagonal dominating both $A$ and $-A$. Its normalized minima have endpoints $L,H$. | For fixed $c,C$ at each large order, one minimizer admits $1\le t\le n/2$ deletions and at most $ct\sqrt n$ sign edits on the survivor with $(\Phi(A)-\Phi(B))/t\ge3\Phi(A)/(2n)-C\sqrt n/\log^2 n$. Contradict the negative bias in (7). |
| [Smoothed noisy spin maximum](../../evidence/NOTE_2026-12-16_NEAR_WINNERS.md), (7) | At fixed $q$, log-sum smoothing at $T=n^{1/7}$ costs $o_q(\sqrt n/\log^2 n)$, using the same $T$ on both boards. | At the smooth optimum obtain the slope of its score with the allowed error, using one survivor fixed before noise. |
| [Local noisy edits](../../evidence/NOTE_2026-12-16_LOCAL_EDITS.md) | On a fixed survivor, a list with no improving addition, drop or exchange is within $O(r/\sqrt{nq})$ of the best fractional list of size at most $r$ for one deletion. | For $r=O_q(n/\log^2 n)$ prove a list saves enough. Approaching the best list says nothing by itself about its saving. |
| [Early signals](../../evidence/NOTE_2026-12-16_EARLY_FLIPS.md) and [protected edges](../../evidence/NOTE_2026-12-16_PROTECTED_EDGES.md) | Early noise of rate $O_q(1/\log^6 n)$ is affordable for deletion alone. Paying for protection enables overrides under the modified comparison. | Prove the corresponding net saving including any fee change. |
| [Unique correlations](../../evidence/NOTE_2026-12-16_UNIQUE_CORRELATIONS.md), (8) | Reoptimizing magnitudes gives exact survivor costs. For fixed scale $P=0$. At the variable-scale optimum $p=3P$. | In the note's notation bound $\sum_i R_i^-+T(\sum_i L_i-D)$ by $E/2+(p-3P)/2+O(n^{3/2}/\log^2 n)$ at one minimizer per large order for arbitrarily accurate fixed parameters. |

In the last row $E$ is the mean signed energy, $p$ the edge penalty,
$P$ the scale penalty, $D$ the full spin divergence and $L_i$ its loss
on taking the marginal. $R_i^-$ is the reverse cost of readjustment
in (4). Even a bound of the right order on this cost needs the
coefficient in (8).

### When the choice depends on the flips

For the [protected objective](../../evidence/NOTE_2026-12-20_INFORMED_DELETION.md),
a protected edge set $U$ is deterministic and all other signs flip at
rate $0\lt q\lt1/2$. For sufficiently large fixed $\lambda=\lambda(q)$ let

$$
 R_n=\min_{A,U}\left(\mathbb E\Phi(B)+\lambda |U|/\sqrt n\right),
 \qquad f_i=\lambda\left(\frac{|U|}{\sqrt n}-
                       \frac{|U|-\deg_U(i)}{\sqrt{n-1}}\right).
$$

Write $B$ for the random board, $I$ for the rule's deletion and $F$
for the survivor it outputs. The proposed comparison bounds
$G=\mathbb E[\Phi(B)-\Phi(F)+f_I]$ **above** by $R_n-R_{n-1}$
plus a cost. The approximation to $\alpha_n$ is again one-sided
within $4\sqrt q$. The required **lower** bound at an exact optimum is

$$
 G\ge\frac{3R_n}{2n}-O_{q,\lambda}(\sqrt n/\log^2 n).
$$

It must hold for all sufficiently large orders at arbitrarily small
fixed rates. The following are alternative ways to control the cost.

* [Redrawing inputs, (5), (11) and (12)](../../evidence/NOTE_2026-12-20_INFORMED_DELETION.md).
  For at most $r=o(n)$ edits let $d$ sum the probabilities the vertex
  changes on redrawing each noise input. Let $a$ sum half the expected
  absolute changes of the signed edit vector when the vertex stays.
  Keep any independent seed fixed during redraws.
  It suffices to have $d=O(\sqrt n/\log^2 n)$ and
  $a+r(1+d)=O(n/\log^2 n)$.
* [Product questions, (1)](../../evidence/NOTE_2026-12-20_PARITY_REPAIRS.md).
  Ask $d$ adaptive products in expectation. Permit arbitrary edge
  permutations and reversals from the transcript and $r$ additional
  signed product replacements in expectation. The transcript and seed
  must specify the replacements, even if their evaluation uses other
  input signs. The cost is
  $O_{q,\lambda}((d+r)/\sqrt n)$. It fits for $d+r=O_q(n/\log^2 n)$.
  For the ordinary noisy deletion-only game the [price bound](../../evidence/NOTE_2026-12-20_PARITY_PRICES.md)
  gives at most $O_q(\sqrt{d\log n}+d/\sqrt n)$ advantage over the
  best fixed choice. At this budget it cannot cover a fixed positive
  multiple of $\sqrt n$. This bound does not exclude a smaller deficit
  or the benefit of edits.
* [Posterior comparison, (4), (7) and (9)](../../evidence/NOTE_2026-12-20_POSTERIOR_NOISE.md).
  This uses its own product-mean minimum $N_n$ and quadratic charge
  $B_n(b)$ for means beyond $1-2q$ in magnitude. Use $N_n$ in the
  target and $f_I=B_n(b)-B_{n-1}(b^{-I})$. It suffices for the sum
  of squared posterior mean shifts $J$, residual conditional dependence
  $a$ and expected extra edits $r$ to be $O_q(n/\log^2 n)$ **and**
  to reach that net target. A short transcript alone need not give
  small residual dependence.

## Two temperatures and the duplicate calculation

In the [completion comparison](../../evidence/NOTE_2026-12-15_COMPLETION_COSTS.md)
use spin temperature $T$, signing temperature $S$ and the penalized
minimum $M(n)$ in (1). Here the normalized approximation is two-sided,
within $1/K$ of $\alpha_n$ for fixed $K\ge1000$. At an optimizing pair
$T$ has order $\sqrt n$ and $S$ order $1/\sqrt n$ for fixed $K$.
Use the **same** temperatures on the smaller order so the penalties cancel.

In [completion repairs, §3](../../evidence/NOTE_2026-12-20_COMPLETION_REPAIRS.md),
$D_x,D_e$ are the spin and signing divergences from uniform, $E$ the
mean score and $J_x,J_a$ the divergence costs of restoring the spin
and the row. $R$ is the marginal law of the survivor $B$. Write
$\ell(B)$ for the note's $L(B)$, the gain for a fixed averaged reference,
and $Q$ for its backward measure. The exact balance (7) splits the
fixed-temperature difference $\Delta$ as

$$
 \Delta-\frac{3M(n)}{2n}
 =\frac{E}{2n}-T(J_x-D_x/n)+S(J_a-2D_e/n)
   +\mathbb E_R\ell(B)+S D(R\Vert Q).
$$

**Open test (8).** For arbitrarily large fixed $K$ and all sufficiently
large $n$, at one optimizing pair and one such reference, prove

$$
 T(J_x-D_x/n)\le
 \frac{E}{2n}+S(J_a-2D_e/n)+\mathbb E_R\ell(B)
 +O_K(\sqrt n/\log^2 n).
$$

Dropping the nonnegative final divergence in the balance would then
give the required increment, hence $H-L\le2/K$ and finally equality.
This version is sufficient. A direct lower bound retaining the final
divergence could also work.

**Already charged.** The restriction entropy inequality pays
$J_a\ge2D_e/n$. Only the excess above that baseline can be spent
again. The [decoder estimate](../../evidence/NOTE_2026-12-20_TERMINAL_RESOLVENT.md)
has the right *scale* but may pay an existing charge. The paused
successive-row calculation rewrites [signing entropy](../../evidence/NOTE_2026-12-15_SIGNING_PRICES.md)
and the balance above. The [two-row comparison](../../evidence/NOTE_2026-12-15_COMPLETION_COSTS.md#3-a-comparison-on-one-base)
already keeps their interaction. A further identity is useful only
with a separate estimate on the unpaid terms at exact optima.

**Different law.** [Shared deletion, (5)–(7)](../../evidence/NOTE_2026-12-20_SHARED_DELETION.md)
uses the one-temperature cubic minimum, $t=\lfloor\sqrt n\rfloor$
steps and ordinary deletion ratios $q_i=Z_{C^{-i}}/Z_C$ at the
current board. The covariance control is averaged over stages. The
missing bound on regular stages with the stated probe cap is

$$
 \frac{\sum_i q_i^2(-\log q_i)}{\sum_i q_i^2}
 \ge p_*-C_K/\log^2 n.
$$

Here $p_*=3M_K(n)/(2nT)$ uses the **initial** optimizer and its
temperature from the [cubic objective, (1) and (8)](../../evidence/NOTE_2026-12-15_CUBIC_TEMPERATURE.md).
Regularity means the averaged squared covariances in (5) are at most
$n^{-1/8}$ and there have been at most $tn^{-1/32}$ probes so far.
The estimate must hold for arbitrarily large fixed $K$ on sufficiently
large exact cubic minima at all such stages. The intermediate restrictions
need not themselves minimize anything. These $q_i$ are partition ratios,
unrelated to the flip rate.

### Spectral deletion

In the [transverse field draft](../../evidence/NOTE_2026-12-17_TRANSVERSE_FIELD.md),
the alternative spin score $U(A,T)$ is the larger of the top eigenvalues
of $\pm Q_A-T\sum_j(I-X_j)$ on the cube. Here $Q_A$ multiplies by the
score and $X_j$ reverses spin $j$. For fixed $K$ minimize over all
legal signings and nonnegative temperatures. The draft gives

$$
 F_n=\min_{A,\,T\ge0}\big(U(A,T)+K^2T^3/3\big),\qquad
 \alpha_n-\frac{2}{3K}\le\frac{F_n}{n^{3/2}}\le\alpha_n.
$$

**Open test.** At one optimizing pair for each sufficiently large $n$,
obtain $U(A,T)-U(A^{-i},T)\ge3F_n/(2n)-C_K\sqrt n/\log^2 n$ for one
vertex and the same $T$. The cubic term cancels. The earlier summation
would give $H-L\le2/(3K)$ for each such $K$. Let $K$ grow last.
The note's fixed test $v/n\ge9/16+\epsilon$ on the survivor's mean
squared field would overshoot the ceiling if it held eventually for
sufficiently large $K$. Use the moving price (7) in tests (5) or (6).

## Add a vertex

For an exact minimizer $A$ define $r_n=m_n[(1+1/n)^{3/2}-1]$.
One new incident sign vector $a$ costs exactly

$$
 \Phi(A+a)-m_n=\max_x\left(|a\cdot x|-(m_n-|Q_A(x)|)\right).
$$

The player optimizes the new spin, so all old spins must meet the
bound for a common $a$. The [stable-state reduction](../../evidence/NOTE_2026-09-23_STABLE_STATE_EXTENSION_REDUCTION.md)
allows one representative per stable antipodal class with its best
orientation deficit $D_A([x])$.

**Open test.** At every large $n$, one minimizer has a row costing
at most $r_n+\rho_n$, where $\rho_n\ge0$ and
$\sum_n\rho_n/(n+1)^{3/2}\lt\infty$. This bounds the upward increments.
Two sufficient ways of obtaining such a row at $r=r_n+\rho_n$ are

* the [vector balancing test](../../evidence/NOTE_2026-09-24_KOMLOS_ONE_VERTEX_EXTENSION.md),
  using the strict constant cited in that note,
  $\sum_{D_A([x])+r\le n}(D_A([x])+r)^{-2}\le1/(18\pi)$, or
* the [deterministic rank test](../../evidence/NOTE_2026-09-28_DETERMINISTIC_LOW_RANK_EXTENSION.md)
  with a common $d$-dimensional space $V$ and
  $\sqrt n\,\mathrm{dist}_2(x,V)+d\lt D_A([x])+r$ on every active class.

The elementary row identity is independent of the external balancing
input. Failure of either sufficient test does not prove that no row
exists. Failure of this extension architecture would still leave other
ways of comparing optimal values.

## Transfer across scales

**Ratio-dense transfer, proved.** For $n_j\le N\le n_{j+1}$,
monotonicity gives

$$
 \alpha_{n_j}(n_j/N)^{3/2}\le\alpha_N\le
 \alpha_{n_{j+1}}(n_{j+1}/N)^{3/2}.
$$

Both factors approach one uniformly if $n_{j+1}/n_j\to1$.
Hence both endpoints are preserved. [Core §§5–8](../../CORE.md)

**Paley gaps, equivalent.** At $n=p^2+1$ for odd primes,
$\Phi(C_p)=np/2$. Thus
$\gamma_p=(\Phi(C_p)-m_n)/n^{3/2}=\tfrac12\sqrt{1-1/n}-\alpha_n$.
Convergence of $\gamma_p$ to *any* $g$ yields the value $1/2-g$,
and conversely. A small construction score gives a **lower** bound
on $\gamma_p$. To force $g=0$ needs an **upper** bound going to zero
for the optimal gap. A gap bounded away from zero still can oscillate.

**All large multiples, sufficient.** Take $n_j\to\infty$ with
$\alpha_{n_j}\to L$. For each $j$ and every integer $d\ge d_0(j)$
construct a complete signing of order $dn_j$ scoring at most
$(\alpha_{n_j}+\epsilon_j)(dn_j)^{3/2}$, with $\epsilon_j\to0$
uniformly over those $d$. For fixed $j$, restrict from
$\lceil N/n_j\rceil n_j$ and send $N\to\infty$. This yields
$H\le\alpha_{n_j}+\epsilon_j$. Now let $j\to\infty$. A single
unbounded sequence of widely spaced multipliers need not fill the gaps.

**Two multipliers, sufficient.** Write $h(n)=\alpha_n^{2/3}$.
[Core §7](../../CORE.md#7-optional-conditional-two-ray-criterion)
requires both $h(2n),h(3n)\le h(n)+\eta(n)$ eventually, for
$\eta\ge0$ with

$$
 E(N)=\sum_{j\ge0}\sup_{u\ge2^jN}\eta(u)\longrightarrow0
$$

over integer $u$. Products of twos and threes have successive ratios
tending to one and total error at most $E(n)$. A power saving or
$O((\log n)^{-1-\delta})$ for $\delta>0$ works. Merely $\eta(n)\to0$
does not bound this sum. The construction must cover unrestricted
spins and complete every edge.

## Count actual signings

Let $C_n(z)$ count all labeled signings with $\Phi(A)\le zn^{3/2}$
and $s_n(z)=\log(1+C_n(z))/\binom n2$. The [abundance bound](../../evidence/NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md)
gives

$$
 L=\inf\{z:\limsup_n s_n(z)>0\},\qquad
 H=\inf\{z:\liminf_n s_n(z)>0\}.
$$

A strict gap would therefore yield infinitely many empty levels and
infinitely many levels with exponentially many signings at **each**
$z$ strictly between the endpoints. Excluding that alternation for
a dense set of $z$ suffices. For example, convergence of $s_n(z)$ at
every rational threshold works. An exponentially small probability
under a uniform draw can coexist with exponentially many signings,
since there are $2^{\binom n2}$ possibilities. A spectral statistic or
positive-temperature count needs a separate transfer to this event.

## Take the large coupling limit last

For uniform signings and spins define
$W_n(A)=\log\mathbb E_x\cosh(cQ_A(x)/\sqrt n)$ and
$V_n(c,\lambda)=-(\lambda n^2)^{-1}\log\mathbb E_A e^{-\lambda n W_n(A)}$.
Keeping one winning spin and orientation in the first average and
one minimizing signing in the second gives

$$
 c\alpha_n-(1+1/n)\log2\le V_n(c,\lambda)
       \le c\alpha_n+\frac{\log2}{2\lambda}.
$$

**Open test.** If $V_n$ has an order limit for each fixed pair in
a sequence with $c\to\infty$ and $c\lambda\to\infty$, then

$$
 H-L\le\frac{\log2}{c}\left(1+\frac1{2\lambda}\right)
 \longrightarrow0.
$$

The [draft real limit](../../evidence/small_c_pressure_20261217/)
covers $0\lt c\le2^{-16}$ and $0\lt128e^4\lambda c^2\le1$. Its
[planar formula](../../evidence/NOTE_2026-12-16_PLANAR_SERIES.md#5-why-continuing-the-series-does-not-reach-low-temperature)
grows too slowly at large $c$ with $\lambda$ fixed. Convergence of
coefficients near zero and analytic continuation of that particular
formula cannot justify this step. The real limit may have a different
form in the required range.
