Start with the [one-page proof map](GOAL.md). The entries below are
dated handoffs. For paused attempts, evidence and criteria for
reopening a line of work, see the [research log](RESEARCH_LOG.md).

## 2026-12-29 — Paused after the small-entry comparison

**Start here on an explicit resume.** The question remains whether
$H=L$ for complete signings. The [review status](STATUS.md) and
[attempt log](RESEARCH_LOG.md#29-december-2026--can-small-entries-replace-constant-magnitude)
separate the actual game from the weighted reference below. This
checkpoint is analytic. No new experiment is running. The three
notes below need independent review. The [17 earlier checks](evidence/rounding_tilted_means_20261229/result.json)
cover the preceding Gaussian calculation only.

* [Small entries](evidence/NOTE_2026-12-29_CAPPED_WEIGHTS.md).
  At fixed entry cap $\delta$, allow arbitrary real symmetric hollow
  boards with every row of squared norm one. Disjoint copies give a
  common order limit. Letting the cap go to zero **afterwards** gives
  $G_\infty\le R\le L\le H$. At weak coupling its pressure agrees
  with that of complete signings. The entrywise fourth-power penalty
  recovers the weighted pressure in a second iterated limit.
* [Centered fields](evidence/NOTE_2026-12-29_WEIGHTED_CENTERED_FIELDS.md)
  extend the same lower bound $G_\infty>0.455319$ to every growing
  regular degree, even on disconnected supports. The new part is
  the graph estimate averaged over the root. It does not move the
  numerical bound for complete signings.
* [Variance obstructions](evidence/NOTE_2026-12-29_VARIANCE_OBSTRUCTIONS.md).
  At $p$ proportional to the order, preserving even the entire edge
  covariance can fail in the actual game. The example allows rare
  large entries. The example preserving individual Gaussian marginal
  laws uses a different spin prior.

**Missing comparison.** Producing complete signings at *all* large
orders with normalized cost at most $R+o(1)$ would suffice for
convergence. The weighted argument by itself allows unequal entries
and zero cross blocks. It gives no such construction. One cannot
insert $\delta=1/\sqrt{n-1}$ into a fixed-cap limit. A strict gap
between $R$ and $L$ would defeat this proposed comparison and leave
the original question undecided.

**Unproved idea left at the stop.** The [copy inequalities (7) and
(10)](evidence/NOTE_2026-12-29_CAPPED_WEIGHTS.md#3-a-second-variation-using-copies)
require a finite board attaining the infimum over every order.
A sequence of nearly optimal boards does not justify differentiating
a comparison with a fixed error. For a block of size $k$, try many
copies and rotate a positive fraction of pairs at each matching site
between copies. Keep the counts of magnitudes $\cos\theta\pm\sin\theta$
fixed at each rotated site, then optimize the joint spin law subject
to those counts. The target is a bound with error per site controlled
by the gap to the infimum uniformly in $k$. Check the entropy cost
and the effect of coincident pairs on the fourth powers. Do not
substitute the old Gibbs law or assume that such a bound recovers
equal magnitudes. A further suggestion about splitting weak links
has no calculation behind it. Neither proposal is a result.

**Avoid repeating work.** Use the [log](RESEARCH_LOG.md) and the
[branch and archive instructions](AGENTS.md) before a new attack.
Leave fixed-width allocation searches, tuning the centered witness,
and the $p=o(n)$ random threshold parked. The [preprint review](evidence/NOTE_2026-12-29_PREPRINT_DELTA.md)
records all eight additions and one correction. Use its pinned tree
as the next baseline. Preserve the unrelated untracked drafts
in the endpoint capacities note and its test. The [artifact record](ARTIFACTS.md)
identifies the published checkpoint and the supporting evidence.

## 2026-12-29 — A Gaussian rounding bound with prescribed means

[Variation and entropy](evidence/NOTE_2026-12-29_DESIGN_BEFORE_NOISE.md),
[rounding theorem](evidence/NOTE_2026-12-29_ROUNDING_TILTED_MEANS.md)
and [17 finite checks](evidence/rounding_tilted_means_20261229/result.json).
A fractional signing with centers $x_e$ and corner amplitudes $a_e$
can be perturbed by an arbitrary mean-zero law, paying its relative
entropy from the independent Gaussian with variances $a_e^2-x_e^2$
divided by $p$. The resulting expected log partition plus this cost
upper bounds the true signing minimum up to
$O(\sqrt{1+p}\max a_e)\sum_e(a_e^2-x_e^2)$. At $a_e=b/\sqrt n$
and $p=o(n)$ this is $o(n)$, or $o(1)$ on one free row. There is
no assumption on the other coefficients or the spin prior. Use
the tilted **covariance** for the second derivative test. A trace
bound from its diagonal alone would be invalid. To use this across
orders one still needs a low-cost law at the new order.
[Trial history](RESEARCH_LOG.md#29-december-2026--gaussian-variation-before-the-signing-choice).
Independent review is pending.

## 2026-12-29 — Where the random value stops being forced

[Scalar construction](evidence/NOTE_2026-12-29_STOPPED_SPINS.md),
[weighted transfer](evidence/NOTE_2026-12-29_RANDOM_PRESSURE.md),
[trial history](RESEARCH_LOG.md#29-december-2026--free-edges-up-to-the-random-optimum)
and [19 finite checks](evidence/stopped_spins_20261229/result.json).
For uniform random signings scaled by $1/\sqrt n$, the negative
power $-p^{-1}\log\mathbb E e^{-pF}$ per spin stays at the
ordinary random value for every $p=o(n)$, for both the maximum
and the spin pressure at fixed coupling. The same holds along the
entire balanced profile. Use this as an endpoint in comparisons.
A larger fixed number of message rounds or increasing $p$ more
slowly than $n$ cannot determine the minimum. The required new
information is uniform control across orders at $p$ comparable
to $n$ with arbitrarily large constant, or at the minimum itself.
The proof uses the cited full-support theorem at positive temperature
and awaits independent review.

## 2026-12-29 — Exact signing pressure at weak coupling

[Main proof](evidence/NOTE_2026-12-29_HARD_PRESSURE.md),
[entropy variations](evidence/NOTE_2026-12-29_MOMENT_VARIATIONS.md),
[negative interactions](evidence/NOTE_2026-12-29_NEGATIVE_INTERACTIONS.md)
and [trial history](RESEARCH_LOG.md#29-december-2026--exact-signing-minima-at-weak-coupling).
The normalized minimum of the log mean of the two spin partition
sums tends to $(d-1)/2-\log(d)/4$, $d=(1+\sqrt{1+4b^2})/2$, for
all sufficiently small $b\ge0$. This also holds for the mean of
the two logs, and uniformly across the balanced two-block profile.
The September signed imbalance is therefore sublinear on every
subinterval at these couplings. The [17 checks](evidence/moment_variations_20261229/result.json)
and [22 checks](evidence/hard_pressure_20261229/result.json)
do not fix the value of the universal radius. The next comparison
must let the limiting formula change. The old strict upper would
preclude a uniform Gaussian approximation at arbitrarily large $b$.

## 2026-12-29 — What the centered method can deliver

[Proof](evidence/NOTE_2026-12-29_CENTERED_PRICES.md),
[integer certificate and trial history](evidence/centered_prices_20261229/README.md)
and [16 checks](evidence/centered_prices_20261229/checks/result.json).
Draft bounds $0.455319<G_\infty<0.463265$ use the full prefix test
on a fixed two-block table for the lower bound, and price one
predictor time plus the terminal time for the upper. The lower
bound transfers to $L$, and to the coefficient $g$ in the
[across-order inequality (6)](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md#4-consequences-across-orders).
The upper bound applies only to this method. Leave optimization
of the same tests parked. The missing comparison concerns actual
minima at different orders.

## 2026-12-29 — All centered field tests on a common Gaussian path

[Proof](evidence/NOTE_2026-12-29_CENTERED_PATH.md),
[record](RESEARCH_LOG.md#29-december-2026--what-is-the-best-quadratic-end-slope-of-a-centered-test)
and [16 checks](evidence/centered_path_20261229/result.json).
A change of clock from Gaussian correlations to predictor
correlations gives a single convex optimization. At $k$ rounds
equal predictor correlations lose at most the factor $(1+1/k)^{3/2}$
for every moment exponent. The exact loss coefficient of the method
at the quadratic end is the entropy minimum (9). Using a partial
observation strictly improves on the best one-round test there.
At infinity (7)–(8) bracket the best centered coefficient. Try
conditional rank multipliers to avoid enumerating all bin paths.
An equality with the signing minimum has not been proved.
The [attempt log](RESEARCH_LOG.md) also notes an endpoint sign
correction in separate unfinished work and why the latest internal
edge and overlap tests stopped.

## 2026-12-29 — The moment game near its Boolean endpoint

[Uniform formula](evidence/NOTE_2026-12-29_UNIFORM_FIELD_CHANNEL.md),
[record](RESEARCH_LOG.md#29-december-2026--can-the-boolean-endpoint-be-taken-uniformly-over-orders)
and [13 checks](evidence/uniform_field_channel_20261229/result.json).
At $h=2/p$ the first-order gain is the best information of a mixture
of Boolean positive fields, charging each play its relative score
deficit divided by $h$. The log error is $O(h^2\log^2(1/h))$ at
all orders. Use (8) when the optimizing signing varies. In §4 a
strictly sub-half family has zero slope at every fixed order and
strictly positive slope after the order limit. Exact winners are
insufficient in general. A comparison at minimizing boards must
control the simultaneous choice of board and near-winner spread.
The two separate working files on fixed-order endpoint capacities
are preserved outside this commit.

## 2026-12-29 — A different construction for the unrestricted width question

[Proof](evidence/NOTE_2026-12-29_TRANSPOSE_LATTICE.md),
[record](RESEARCH_LOG.md#29-december-2026--can-an-involution-give-a-uniform-gap)
and [18 checks](evidence/transpose_lattice_20261229/result.json).
The two-layer transpose and rotation make a symmetric involution,
with only a vanishing operator error to the physical signing. Near
saturation forces a definite part of the transformed energy past
the first $q^{1/8}/100$ entries of each row, in aggregate. This
applies to the full score including arbitrary allocation width.
It leaves the case of energy spread over more entries. In particular
the spectral and width-one estimates from **different boards** here
and below cannot be combined.

## 2026-12-29 — Fractional packing is strictly below one half at fixed width

[Interval proof](evidence/NOTE_2026-12-29_INTERVAL_SHUFFLES.md),
[attempt record](RESEARCH_LOG.md#29-december-2026--does-the-allocation-minimum-also-fall-below-one-half)
and [32 checks](evidence/interval_shuffles_20261229/result.json).
Equation (2) charges a relative loss on every ternary packet of
every size, so fractional packing of principal subsets cannot force
one half. Equation (22) handles each fixed width. Together with the
activation lower estimate the normalized minimum at each fixed width
has liminf strictly above $0.47274$ and limsup strictly below $1/2$,
subject to review of both drafts. This is a bound on a relaxation.

**Next comparison.** The grid charge (18) competes with the cost
of the internal signs in (19). A width-independent gap would require
another estimate, in particular for tiny coefficients added around
sparse plays. The earlier uniform approximation error exceeds the
saving available here. Comparing the allocation minimum to the Boolean
one and controlling a full lift remain separate questions.

## 2026-12-29 — Independent arrays lose at full density

[Path calculation](evidence/NOTE_2026-12-29_INCIDENCE_GRAM.md) and
[31 checks](evidence/incidence_gram_20261229/result.json). The arrays
used to prove the sparse-mask upper estimate below yield a full
Boolean score at least $\sqrt3/\pi-o(1)$ with high probability when
sampled independently. Sources must be fixed before the arrays.
Fillings can depend on them. See [the attempt record](RESEARCH_LOG.md#29-december-2026--can-the-array-for-sparse-supports-work-at-full-density).
For near-isometric sites the off-diagonal row correlations used
here cannot give the same gain. There is no general lower bound
above one half.

## 2026-12-29 — Every line may have a different source

[Transversal draft](evidence/NOTE_2026-12-29_TRANSVERSAL_ALLOCATIONS.md),
[attempt record](RESEARCH_LOG.md#29-december-2026--can-changing-the-source-on-each-line-prevent-allocation)
and [36 checks](evidence/transversal_allocations_20261229/result.json).
Equation (11) settles the optimum for retaining **any vanishing
fraction** of coefficients in each site, with $n\to\infty$ and
$n=o(\log q)$. The full score in this regime is at least
$\min_A W_*(A)/n^{3/2}-o(1)$. Thus neither changing the placements
nor alternating the preferred signs can evade the allocation floor.
The comparison requires no classification of minimizing signings.

The missing upper estimate concerns a positive fraction of the
$q$ coefficients per site. The random arrays used in §6 only control
sparse supports. Matching the full construction to its lower bound
would still require $\liminf_n \min_A W_*(A)/n^{3/2}=L$ to finish
this route. Keep the two questions separate.

## 2026-12-29 — From signed to unsigned overlap

[Draft](evidence/NOTE_2026-12-29_UNSIGNED_OVERLAP.md) and
[duplicate check](RESEARCH_LOG.md#29-december-2026--can-the-two-signs-hide-large-overlaps).
If $W-m_n=o(n^{3/2})$, a single distribution on Boolean near-winners
has vanishing mean squared normalized overlap. The condition can be
replaced on near-minimizers by small same-sign field variation on
the caps in §5. A macroscopic obstruction to all such distributions
would rule out tight allocation. Neither direction proves tightness
or an upper bound on extension. Do not rederive the weaker unconditional
weak-site estimate, or assume the law is a Gibbs law.

## 2026-12-29 — Fractional packing versus centered Boolean rules

The [activation draft](evidence/NOTE_2026-12-29_TERNARY_ACTIVATION.md)
applies to actual minimizing sequences. It forces a positive width-one
gain along orders approaching $L$ if $L<0.47274$. This premise is
unknown. Conversely tight affine allocation there forces $L>0.47274$
by the strict margin of the certified test. Neither conditional
direction is a new unconditional bound on $L$.

**Do not repeat.** [Two certificate runs](evidence/ternary_activation_20261229/)
pin the constants. The centered Boolean term is below $0.46832$ even
with arbitrary rounds, shared seed and disjoint terminal rules.
The centered ternary ratio is at most $0.49125$. Combining disjoint
packets on one centered predictor list cannot realize the certified
fractional coefficient. A direct Boolean improvement must use more
information than this particular reduction to a common list, or use
an additional contribution such as the triangle term. See the
[attempt register](RESEARCH_LOG.md#29-december-2026--field-dependent-activation-in-a-fractional-packet).

## 2026-12-29 — Uniform width versus exact width

Read the [attempt register](RESEARCH_LOG.md#29-december-2026--can-increasing-allocation-width-hide-a-fixed-gain)
before running anything. Three different statements are in play.

1. [Exact stabilization](evidence/NOTE_2026-12-29_AFFINE_WIDTH.md)
   can fail arbitrarily late. The example is outside the minimizing
   scale. A longer run of equal finite widths cannot establish equality.
2. [Uniform approximation](evidence/NOTE_2026-12-29_AFFINE_COMPRESSION.md)
   gives $0\le W_*-W_k\le Ck^{-1/8}\Phi$ uniformly in order. Any
   fixed relative gain must appear at some fixed width along a subsequence.
3. [Field prices](evidence/NOTE_2026-12-29_AFFINE_FIELD_PRICES.md)
   give quantitative necessary conditions on the actual near-winners if
   there is no gap. Compare fields **within** one orientation.

The live implication concerns actual minimizers with $\alpha_n\to L$.
It now suffices for allocation tightness to prove the fixed-width
claims along one sequence. This does not control the unmasked lines
in [the old comparison (8)](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#6-the-open-comparison).
Do not reopen fixed-excess planting, family scans or the small-order LP
census. The [source scan](evidence/NOTE_2026-12-29_PREPRINT_DELTA.md)
pins the next comparison base. [43 new checks](evidence/affine_width_20261229/result.json)
passed. These are draft proofs pending independent review. Nothing
here changes a global claim.

## 2026-12-25 — Small-coefficient residuals, Bondareva–Shapley cores and obstructions to affine-line blow-ups

The original MO limit is OPEN. Nothing below was entered in
`src/original_mo_status.py`. No bound changed.

The [new analytic draft](evidence/NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md)
(pending independent review, with [61 staged checks](evidence/affine_residual_obstructions_20261225/result.json))
resolves the open small-coefficient and priced allocation structure in
§6 of [affine allocations](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md)
and establishes an elementary width-one all-orders obstruction across
bounded-norm near-minimizers:

* **Price-floor invariance, Bondareva–Shapley cores and exact minimizer gaps.**
  For every $A\in\mathcal S_n$, $s\in\{\pm1\}$ and $d\in[0,\infty)^n$,
  $\frac12\sum_{i=1}^n d_i+W_{*,s}(d)\ge\max(W_{*,s}(0),\max_{y\in[-1,1]^n}[sQ_A(y)+\frac12\sum_{i=1}^n d_i(1-y_i^2)])\ge W_{1,s}(A)\ge P_s(A)$,
  so nonnegative diagonal prices in (8)–(9) of
  [affine allocations](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md)
  cannot lower the allocation term below $W_*(A)$ and embed the
  variance-charged functional of
  [scalar replication](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md).
  At width $k=1$, $W_{1,s}(A)=P_s(A)$ holds iff the coalition game
  $S\mapsto P_s(A[S])$ has a nonempty Bondareva–Shapley core, giving an
  all-block-sizes deletion deficit bound. While every Boolean-attaining
  conference signing (including all Paley square orders $n=q^2+1$) has
  $W_1(C_n)=W_*(C_n)=\Phi(C_n)=\frac12 n\sqrt{n-1}$, on $C_6$
  ($\Phi(C_6)=5$) one has $W_1(C_6)=W_2(C_6)=6$ and $W_3(C_6)=63/10$,
  and **every** exact Boolean minimizer at orders $5\le n\le10$, $C_{14}$
  ($W_1=49/2>21$) and the stored order-15 exact minimizer ($W_1=61/2>27$)
  satisfies $W_1(A)>\Phi(A)$ (with $W_1(A)/n^{3/2}>1/2$ on all exact
  minimizers of orders $7,10,15$, reversing the ordering against $C_{10}$).
* **Variational lower bound on the polynomial-cutoff residual $D_s(d)$.**
  Partitioning each fiber into deterministic row-$0$ sites and
  smoothed-Gaussian line sites concentrates all active lines inside
  $R_{q^{-\beta}}(X)$ ($0<\beta<1/4$ under $\|w^{i,t}/\sqrt q\|_{\rm op}\le 1+q^{-1/2}$
  alone, and $0<\beta<1/2$ on permuted Paley site matrices) and proves
  $\liminf_{q\to\infty}\max_x D_{q^{-\beta},s}(x)\ge\max_{u\in[0,1]^n,\Sigma\succeq0,\Sigma_{ii}=1}[\frac{2}{\pi}\sum_{i<j}sA_{ij}u_i u_j\Sigma_{ij}-\frac12\sum_i d_i u_i]$.
  In particular, $D_s(0)\ge(2/\pi)V_s(A)\ge(2/\pi)P_s(A)$ never vanishes
  on any signing ($\frac12(D_+(0)+D_-(0))\ge n\sqrt{n-1}/\pi$), every
  fiber completion $B\in\mathcal S_{nq^2}$ obeys
  $\liminf_{q\to\infty}a(B)\ge\max(W_*(A)/n^{3/2},(2/\pi)v(A))$, and
  achieving $\Phi(A)+\varepsilon n^{3/2}$ in (8)–(9) forces
  $\sum_{i\in S}d_i^{(s_*)}\ge(4/\pi)V_{s_*}(A[S])-2\varepsilon n^{3/2}$
  for every $S\subseteq[n]$.
* **Elementary $C_5$-triangle obstruction near $L$.**
  For every $t>0$, planting a weak five-class $C_5$ block alongside a
  spectrally regularized near-minimizer produces arbitrarily large
  complete signings $A\in\mathcal S_n$ with $\|A\|_{\rm op}=O_t(\sqrt n)$
  and $a(A)\le L+0.99t$, yet already at width $k=1$ (with no
  high-dimensional Grothendieck input) $W_1(A)/n^{3/2}\ge L+1.21t$, so
  both $\liminf_{q\to\infty}a(B)$ (for every fiber completion) and the
  priced bound (8)–(9) (for all $d^{(+)},d^{(-)}\in[0,\infty)^n$) exceed
  $L+1.21t$. On the $(1-\eta)/2$ signings $A_n$ of
  [scalar replication](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md),
  $W_1(A_n)/n^{3/2}\ge(1-\eta/5)/2>(1-\eta)/2+o(1)$.

**Next implication.** Neither unpriced nor nonnegatively priced
affine-line blow-ups can preserve thresholds above $L$ on general
bounded-norm near-minimizers. Any constructive blow-up proof of $H=L$
along $\alpha_{n_j}\to L$ must either exploit an exact-minimizer structural
property absent from planted near-minimizers and small exact minimizers
($n\le15$), or replace independent-line affine lifts with a non-orthogonal
coupled replication avoiding fractional subset-packing gains.

## 2026-12-24 — Two-endpoint order selection, price-regular contacts and average-deletion obstructions

The original MO limit is OPEN. Nothing below was entered in
`src/original_mo_status.py`. No bound changed.

The [new analytic draft](evidence/NOTE_2026-12-24_CROSS_ORDER_ENVELOPES.md)
(pending independent review, with [76 staged checks](evidence/cross_order_envelopes_20261224/result.json))
supplies the cross-order selection mechanism requested after the order-ten
crossover obstruction in
[contact projections](evidence/NOTE_2026-12-23_CONTACT_PROJECTIONS.md)
and establishes an all-orders average-deletion obstruction across the
continuously readjusted approximations:

* **Two-endpoint order-price selection and moment contact concentration.**
  For any nondecreasing $n^{3/2}$-scaled sequence $M(k)$ with
  $\underline\mu<\overline\mu$, lower-supported orders $m_j\to\infty$
  ($\mu(m_j)\to\underline\mu$) satisfy the global quadratic price bound
  with curvature $\gamma=\underline\mu/5$, while maximizing
  $\mu(k)\mp c/\log k$ on oscillating windows yields **upper-limit**
  orders $\mu(N_j)\to\overline\mu$ and $\mu(K_j)\to\overline\mu$ where
  deletion savings fall below
  $3M(N_j)/(2N_j)-c\sqrt{N_j}/(\log N_j)^2$ and one-vertex extension
  costs exceed $M(K_j)[(1+1/K_j)^{3/2}-1]+c\sqrt{K_j}/(\log K_j)^2$. On
  any $\kappa$-price-regular signing in the coordinate-moment game
  ($\max_i(F_{p,\epsilon}(A)-F_{p,\epsilon}(A^{-i}))\le\kappa\bar d$,
  supplied with $\kappa=3/4$ at both $L_{p,\epsilon}$ and $H_{p,\epsilon}$
  under oscillation), the exponential $2^p-1$ duplication factor drops to
  $d_{\max}\le\kappa p\bar d$, and at $\epsilon=0$ every contact point
  $(s,x)\in\mathcal K_t(A)$ satisfies
  $|x_i|\ge[(1-1/n)^2/(4\kappa p(p-1)(2p+1)f_{\mathrm{norm}}^2)]^{1/(p-2)}
  =1-O((\log p)/p)\to1$ uniformly across all vertices as $p\to\infty$.
* **Price-regular, plateau-separated reduction of contact spread (8).**
  The order-limit envelopes $\underline f=\liminf f_n$ and
  $\overline f=\limsup f_n$ on $[0,1]$ are nonincreasing and absolutely
  continuous with derivative majorant $B(t)\le 4\log(4/(1-t))$. Applying
  two-endpoint selection to an integrated functional $\mathcal W(k)$ with
  Markov rearrangement and a last-exit Grönwall bound reduces inequality
  (8) of [contact spread](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md) to
  the restricted domain $\mathcal D_{N,m}(\kappa,\delta)$ where
  $f_N(t)-f_m(t)\ge 2\delta$, $f_m(t)\le\log(1/2)-\delta$ (macroscopically
  separated in operator norm from every flat conference plateau signing),
  and both orders $N,m$ are $\kappa$-price-regular.
* **Average-deletion and scarcity obstructions under continuous readjustment.**
  Deterministic rescaled sparse rounding couples $B\odot(1-h)$ to a
  complete signing $\widetilde B$, transferring the fixed-fraction bound
  of [repair cost](evidence/NOTE_2026-12-21_REPAIR_COST.md) as a black box
  to [quadratic shrinkage](evidence/NOTE_2026-12-16_SHRINKAGE.md),
  [unique correlations](evidence/NOTE_2026-12-16_UNIQUE_CORRELATIONS.md),
  [moment prices](evidence/NOTE_2026-12-21_MOMENT_PRICES.md) and
  [transverse field](evidence/NOTE_2026-12-17_TRANSVERSE_FIELD.md). Even
  allowing full continuous readjustment on every survivor, near-optimal
  principal restrictions of exact global minimizers fail the averaged
  single-vertex deletion threshold by at least $(\delta/4)\sqrt m$ at
  arbitrarily large orders, and $d_*$-locally-optimal boards have at most
  $e^{-c_0 t}$ fraction of successful $b_0 tn$-edited $t$-deletions
  simultaneously for all $1\le t\le n/2$.

**Next implication.** Inequality (17) of
[cross-order envelopes](evidence/NOTE_2026-12-24_CROSS_ORDER_ENVELOPES.md)
(equivalently (8) of [contact spread](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md)
restricted to $\kappa$-price-regular, plateau-separated pairs) remains
unproved, and any proof of the averaged deletion tests must use global
minimality at the tested order itself.

## 2026-12-23 — Contact-floor proofs, weak-transport duality and crossovers

The original MO limit is OPEN. Nothing below was entered in
`src/original_mo_status.py`. No bound changed.

The [new analytic draft](evidence/NOTE_2026-12-23_CONTACT_PROJECTIONS.md)
(pending independent review, with [93 staged checks](evidence/contact_projections_20261223/result.json))
supplies self-contained proofs for the four contact-floor estimates recorded
in [Astra contact floors](evidence/NOTE_2026-12-23_ASTRA_CONTACT_FLOORS.md),
extends the simultaneous floor inequality to all signings $A\in\mathcal S_n$
($n\ge3$), proves quadratic endpoint rigidity $F_0(A)=n\sqrt{n-1}/2\iff A^2=(n-1)I_n$
with an explicit operator-norm stability bound, and resolves the variational
form of the compact-height cap comparison:

* For any unit-mean laws $\mu_m,\mu_n$ on $[0,\infty)$, the one-sided
  barycentric convex-order projection deficit in (9) of
  [contact spread](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md) equals
  $\overline{\mathcal T}_+(\mu_n\mid\mu_m)=\frac12\inf_{\zeta\le_{\rm cx}\mu_n}W_1(\mu_m,\zeta)
  =\sup_{h>0}[S_n(h)-S_m(h)]_+$. Combined with the polynomial-in-$p$
  contact-floor bound and the $(1+t/2)$-moment cap, (8), the optimal
  coupling cost in (9) and $\sup_{h\in[b,U]}[S_n(t,h)-S_m(t,h)]_+$ on
  compact height intervals are two-sided quantitatively equivalent at
  every $t\in(0,1)$ and bounded universally by $I_m(t)$. (Bibliographic
  note: the 1D martingale transport paper intended by `2612.00092` is
  Wu and Peng, `hexagon:2612.00092v2`; it requires $\mu_m\le_{\rm cx}\mu_n$,
  where $\overline{\mathcal T}_+=0$ already.)
* Contact entropy rigidity gives $I_A(t)=0\iff R=1\text{ a.s.}\iff F_t(A)=\Phi(A)$.
  On $C_6$, $F_t(C_6)=(3\sqrt5)^{1-t}5^t$ with $t$-independent contact
  marginal $\frac16\delta_3+\frac56\delta_{3/5}$, so $\min_i\rho_i(t)=3/5<1$
  right down to $t\downarrow0$ on a global minimizer. At Paley square orders
  $n=q^2+1$ where every symmetric conference signing attains
  $\frac12 n\sqrt{n-1}>m_n$, the conference plateau ends at $0<t_*(n)<1$
  with coexisting global minimizers having separated contact laws ($\delta_1$
  versus $\mu_*$ with $\overline{\mathcal T}_+(\delta_1\mid\mu_*)=1-S_{\mu_*}(1)>0$);
  at $n=10$, quantitative stability and the stored $p=7$ rational box
  certificate bracket $7.48\times10^{-7}<t_*(10)<5/7$ without a new census.

**Next implication.** Inequality (8) of [contact spread](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md)
remains unproved. Because equal optimal scores can coexist with separated
contact marginals at conference crossovers, single-order stationarity and
closeness of $f_n(t),f_m(t)$ cannot bound $\sup_{h\in[b,U]}[S_n(t,h)-S_m(t,h)]_+$
by themselves; resume only with a cross-order mechanism controlling which
contact marginals arise along minimizing sequences away from isolated
conference plateaus, or with a distinct convergence comparison in [GOAL.md](GOAL.md).

## 2026-12-23 — Astra on the contact floors

The original MO limit is OPEN. Nothing below was entered in
`src/original_mo_status.py`. No bound changed.

The gluing suggestion in the next section came from `gpt-6.1-sol`.
That was the old referee pin. It is not the consult. A direct Codex
0.179.0 call on `gpt-6.3-astra` at effort `ultra` returned
UNCERTAIN, confidence 0.95. It did not prove \(H=L\) or \(H>L\).
The text is saved, unreviewed, in
[the contact-floor note](evidence/NOTE_2026-12-23_ASTRA_CONTACT_FLOORS.md).
Do not cite those estimates as theorems. The open question it left
is the one-sided cap comparison on compact height intervals.

## 2026-12-23 — Literature check and one gluing suggestion

The original MO limit is OPEN. Nothing below was entered in
`src/original_mo_status.py`. No bound changed. Do not repeat these
five reads, and do not open a signing-gluing attack from the
suggestion below.

The five leads queued on 22 December were read. None bounds the
coupling excess in (9) of the
[contact-spread draft](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md).
Inequality (8) stays unproved. Resume only with a quantitative
mechanism for that excess, or with a distinct implication.

1. Gozlan, arXiv:2612.13123, proves that the forward quadratic
   Wasserstein projection of \(\nu\) onto the convex-order upper set
   of \(\mu\) equals \(\mu\) when \(\mu=e^{V}\gamma\) and
   \(\nu=e^{-W}\gamma\) with \(V\) and \(W\) convex. Martingale
   couplings are confined to affine contact sets only after convex
   order is already known. The budget marginal \(R\) is not known to
   lie in that Gaussian class.
2. Che, Das, Lim and Sun, arXiv:2612.02887, prove duality for
   martingale optimal transport after adding finitely many observable
   prices. The argument assumes the martingale-feasible set is
   already nonempty. It does not bound the distance to that set.
3. Chen, Issa and Mourrat, arXiv:2612.07384, identify the
   Crisanti–Sommers formula with the Hopf formula for spherical
   multi-species spin glasses by the change of variables
   \(p=\lambda_\infty\odot(\Phi\circ Q_\zeta)\). Uniqueness of that
   maximizer, for spherical zero field and for centered Ising, is a
   statement about a disorder-averaged free energy. It does not
   separate a global Seidel minimizer from a stationary signing.
4. The cited arXiv:2612.00092 is a data-poisoning note by Kurnala
   and Elsayed, not a transport-cost paper. Convex order was not
   established, so no transport-cost bound applies.
5. Young, arXiv:2612.12372, proves that there are at least
   \(n-O(n^{3/4})\) pairwise orthogonal vectors in \(\{\pm1\}^n\)
   when \(4\mid n\). Partial orthogonality does not compare
   minimizing signings. The Hadamard route stays closed.

A `suggest_direction` call (Codex, `gpt-6.1-sol`, effort ultra)
returned one sufficient inequality: for \(b_n=m_n/\sqrt n\), a
universal \(K\) and \(n_0\) with
\(b_{r+s}\le b_r+b_s+K\sqrt{r+s}\) whenever
\(n_0\le r\le s\le 3r\). A balanced merge of blocks of size about
\(n\) would then give \(H\le\alpha_n+O(n^{-1/2})\), hence \(H=L\).
The call also recorded why a triangle inequality cannot prove it:
every cross block has infinity-to-one norm at least
\((\sqrt{2/\pi}+o(1))n^{3/2}\), above the rescaling slack
\((\sqrt2-1)n^{3/2}\). Exact subadditivity of \(b_n\) already fails
at orders \(5+5\)
([Fekete note](HANDOFF.md#2026-10-21-feketes-lemma-does-not-apply-to-the-certified-minima)).
The cancellation needed to beat the triangle inequality is the same
cross-block control already left open. Do not restart it.

## 2026-12-22 — Paused at the comparison of vertex budgets

Stopped at Nick's request. No jobs remain. Do not replay the
[finite checks](evidence/moment_comparison_20261221/) or expand the
deletion census. The order-ten example repeats the strategic lesson
from December 15 for a different objective.

The [new analytic draft](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md)
starts at a common quadratic endpoint and reaches the Boolean score
exactly. It needs independent review. Read (7) for the consequence
of a gap and (8) for a sufficient comparison. The missing step is
to use actual minimizing signings to control the excess in capped
vertex budget use between orders. Stationarity and a tail bound
alone do not give that ordering. Resume only with a quantitative
mechanism for this step or a distinct implication. No bound changed.

**Literature to check when work resumes.** These are leads only.
The pause and reopening criteria above still apply.

1. Read [Gozlan on convex-order projections](https://arxiv.org/abs/2612.13123)
   with [Che et al. on observable constraints](https://arxiv.org/abs/2612.02887).
   Check whether the contact equations can bound the coupling error in
   (9) without assuming convex order or martingale feasibility.
2. For the pressure route, check [Chen, Issa and Mourrat](https://arxiv.org/abs/2612.07384)
   for a change of variables that could distinguish global optimizers
   from stationary points. Their spherical setting differs from ours.
3. Secondary checks include [Wu and Peng on transport costs](https://arxiv.org/abs/2612.00092)
   if convex order is established, and [Young on partial Hadamard matrices](https://arxiv.org/abs/2612.12372)
   for cross-order constructions. Partial orthogonality alone gives no
   comparison of minimizing signings.

## 2026-12-21 — Stop after the final Soulkiller run

All session computations are complete. The [last run](evidence/repair_targets_20261221/)
found that every shortest five-edge repair to score 23 on the 13
nontrivial deletions of the order-15 board extends uniquely to a
six-edge repair to 21. There are two all-positive vertices. Copying
the deleted row onto either one explains the entire list. Keep this
as a finite example. There is no need to extend the censored census.

The [new corollary](evidence/NOTE_2026-12-21_LOCAL_OPTIMA.md) separates
two targets. At some exact minima, reaching any other exact minimum
cheaply is rare simultaneously for all block sizes up to half the
board. For a target allowing small normalized drift, the argument
obtains local optimality near the liminf. The drafts need independent
review. One exceptional deletion can still work.

**Next implication.** Compare the actual values. In the [moment
approach, (10)](evidence/NOTE_2026-12-21_MOMENT_PRICES.md), control
the removed row evaluated on an optimal law of the survivor, including
the nonnegative residual. A stationary row still present on the board
does not supply this estimate. See the [log](RESEARCH_LOG.md#21-december-final-comparison)
for the saved state and precise stopping point.

## 2026-12-21 — Paused after the repair comparison

Read [the latest log](RESEARCH_LOG.md#21-december-after-the-audit).
The three analytic drafts extend the snapshot covered by the audit.
No jobs are running from this session. No independent review is claimed.

* [Repair cost, (3)–(4)](evidence/NOTE_2026-12-21_REPAIR_COST.md#4-selection-or-changes-to-the-edges)
  rules out following the optima through uniform deletions with
  sublinear expected edits at every step. The policy may reoptimize
  globally. An exceptional chosen deletion can evade this theorem.
* [Sparse edits](evidence/NOTE_2026-12-21_SPARSE_EDITS.md) supplies a
  separate proof at small fractions. Check the conditional fourth
  moment estimate in §1 and the Gaussian comparison in §3.
* [Moment prices](evidence/NOTE_2026-12-21_MOMENT_PRICES.md) gives a
  precise outstanding test in (10). On the smaller board the removed
  row has no stationarity equation. Bound its average field moment
  and the extra gain at exact minima, or obtain a different comparison
  of the values. No inference from Hamming distance alone will suffice.

## 2026-12-21 — Paused after the audit

Start with the [scorecard](AUDIT.md), [proof benchmarks](docs/audit/benchmarks.md)
and [results by route](docs/audit/routes.md). The [evidence index](docs/audit/README.md)
covers `8f1dc09`, including the December 20 pause below. No research,
proof rerun or follow-up job was started for this audit. The [registry](src/original_mo_status.py)
is unchanged. The December analytic claims still need independent review.

The last comparison still needs a lower bound on the **net** saving
at exact optima. For the two-temperature version this is [equation (8)](evidence/NOTE_2026-12-20_COMPLETION_REPAIRS.md#3-which-part-of-the-entropy-is-available-for-the-slope).
The successive-row calculation duplicates the entropy balance. Check
the index for the same quantity, assumptions and required error before
any future work. The older entries below are historical.

## 2026-12-20 — Paused after the family 386 comparison

Research stopped at `025aa90b0e5c4c2ba5656a17e2bfc0796c10ab6d`.
The [evidence](evidence/preprint_delta_20261220/) and backup cover
that research commit. No worker needs restarting.

**Park the extra-row calculation suggested below.** The weighted
sum of successive row prediction errors rearranges the December 15
[signing entropy](evidence/NOTE_2026-12-15_SIGNING_PRICES.md)
and December 20 [completion balance](evidence/NOTE_2026-12-20_COMPLETION_REPAIRS.md).
It gives no additional saving by itself. The two-row interaction
already appears in [the earlier comparison](evidence/NOTE_2026-12-15_COMPLETION_COSTS.md#3-a-comparison-on-one-base).
Reopen only with a separate quantitative estimate toward (8) of
the completion balance at exact optima. Skip further rewrites of
these identities and repeats of the order-ten census.

The unreviewed scratch calculation is outside Git at
`~/quadratic-minmax-drafts/20261220-025aa90/` on the controller.
Its verified `SHA256SUMS` has SHA-256
`398a46bbe63b8e8c6585d97c7a04c213a01fb900315e587e76fbe534d85cd7ce`.
No further computation or agent work was scheduled.

## 2026-12-20 — New observations in the deletion game

Start with the [four preprints and transfers](evidence/NOTE_2026-12-20_PREPRINT_DELTA.md).
The [order-ten game](evidence/preprint_delta_20261220/) now has exact
thresholds on what can be observed. Reuse the corrected record.
The earlier game on preselected edits is unchanged. These small
examples do not need extending to another census.

1. [Pricing a decision](evidence/NOTE_2026-12-20_PARITY_PRICES.md)
   bounds what adaptive product queries can buy relative to a fixed
   menu. [Comparing with the minimum](evidence/NOTE_2026-12-20_PARITY_REPAIRS.md)
   permits all permutations and reversals of the survivor, even with
   a large menu. The actual lower estimate is (12) of
   [informed deletion](evidence/NOTE_2026-12-20_INFORMED_DELETION.md).
   For other signals check (7) of
   [posterior noise](evidence/NOTE_2026-12-20_POSTERIOR_NOISE.md).
2. [Exact completion costs](evidence/NOTE_2026-12-20_COMPLETION_REPAIRS.md)
   leave (8). Try (11) when one extra row is hidden. Check against
   the [resolvent credit](evidence/NOTE_2026-12-20_TERMINAL_RESOLVENT.md)
   before combining bounds. The ordinary signing entropy already
   consumes part of the information in the deleted row.
3. [Common prediction](evidence/NOTE_2026-12-20_SHARED_DELETION.md)
   leaves the weighted one-site estimate (7). It has a different
   choice of temperature and law. The [fourth moment count](evidence/NOTE_2026-12-20_STAR_FOURTH.md)
   concerns shrinking spectral deviations, independently of the
   unpublished December 17 work below. All 15 earlier draft hashes
   were rechecked. Their review is still pending.

## 2026-12-17 — Pause after coordinated edits

The last research commit is `2dac8b97ed26321dd121568e8cc176167fb4e817`.
The [evidence](evidence/coordinated_edits_20261217/) covers 110
passing finite checks. No computation needs restarting.

On the controller, the unfinished drafts are in
`~/quadratic-minmax-drafts/20261217-2dac8b9/`.
Verify `sha256sum -c SHA256SUMS` there before review.
These are working files outside Git. Their claims are pending review.

1. For deletion, check `qml-interval.md` and `qml-frame.md` before
   `qml-response-floor.md`. The question is whether the cost of
   changing the spin law is always of order $\sqrt n$ under its
   hypotheses. Even a positive answer leaves the coefficient in the
   [deletion budget](evidence/NOTE_2026-12-16_UNIQUE_CORRELATIONS.md)
   to determine. The files on weighted boards, ties and near ties
   have supporting arguments.
2. For pressure, check the triangle and square identities (7) and
   covariance (8) in `qml-pair-curvature.md`, then the second
   deletion in `qml-quartic-scale.md`. Check the order of limits in
   `qml-fourth-rate.md` before using the proposed counting formula.
   The [published range](evidence/small_c_pressure_20261217/) stands
   until review.
3. For large coupling, review `qml-third-cumulants.md`,
   `qml-cavity-rank-sharper.md` and `qml-cavity-variance.md`
   together. Check the passage from negative directions to
   covariance errors and which conditional laws are used.

## 2026-12-17 — Coordinated changes in the survivor

The [pair comparison](evidence/NOTE_2026-12-17_COORDINATED_EDITS.md)
charges every pair and individual flip using a single law.
Start with (1), (5) and (6). The unsigned term is essential
in the [example approaching the minimum](evidence/NOTE_2026-12-17_NEAR_MINIMUM_PAIRS.md).
The key selection step is (3)–(5) there. Review especially the
change of measure on completions. The example distinguishes
two tests on a prescribed set of edges. The target is now to
bound the joint cost after a deletion at an exact minimum,
including the entropy cost of evading all proposed edits.

## 2026-12-17 — Single-spin moves and deletion

In the [transverse field draft](evidence/NOTE_2026-12-17_TRANSVERSE_FIELD.md)
the change after deleting a vertex is measured by a Schur
complement. Try to reach (7) using both components in (6).
At [order seven](evidence/transverse_field_20261217/) the first
component must be allowed to vary to pass the neutral threshold
at $K=12$. Failing all deletions puts simultaneous bounds on
exponential tilts of the different smaller states by (12).
The obstacle is relating these states across deletions.

## 2026-12-17 — Paying for the change of spins after a deletion

The [hard game](evidence/NOTE_2026-12-16_SHRINKAGE.md) permits
reducing edges at a cost. Its averaged comparison is (12).
For the [unique signed correlations](evidence/NOTE_2026-12-16_UNIQUE_CORRELATIONS.md)
start with (5) and the budget (8). Try to predict the removed
row's log cosh by changing the surviving coefficients.
[Equation (3)](evidence/NOTE_2026-12-17_ROW_RESPONSE.md#2-a-test-under-just-the-full-law)
evaluates the cost of any candidate in the original law.
Equation (7) also admits changes of sign. Optimizing it globally
uses the entire smaller minimum. The useful step would be to
bound it using a specific correction, with control of the lower
tail in both spin orientations.

## 2026-12-17 — Convergence of the real pressure at small coupling

Start at [the guide](evidence/small_c_pressure_20261217/).
This is a result about the values at fixed positive coupling.
It uses the real spin laws and the original uniform law on
the signs. Review the two row arguments, especially (11) of
[the first](evidence/NOTE_2026-12-16_SPIN_CAVITY.md) and (12)–(14)
of [the second](evidence/NOTE_2026-12-16_SPECTRAL_ROW.md).
There is an independent derivation of the same formula from
the [limiting Taylor coefficients](evidence/NOTE_2026-12-16_PLANAR_SERIES.md).

**Next implication.** Real limits for $c$ arbitrarily large with
$c\lambda\to\infty$ would suffice. The present proof uses a
small spectral norm for the spin covariance upper bound and a
small $\lambda c^2$ for a variance bound on signings. The
[formula cannot continue unchanged](evidence/NOTE_2026-12-17_SPECTRAL_BOUNDARY.md).
Keep the spin response beyond a covariance approximation, or
compare hard optima by reoptimizing the survivor. The estimates
at fixed low degree alone cannot recover these limits.

## 2026-12-16 — Where the finite series stops

The [first singularity](evidence/NOTE_2026-12-16_PRESSURE_RADIUS.md)
is at distance $n^{-1/2}+a_*/n+o(1/n)$ with
[$a_*\approx1.723503$](evidence/pressure_radius_20261216/).
Review (5), (8) and the final loop. A [change of law](evidence/NOTE_2026-12-16_MATCHED_PRESSURE_COEFFICIENTS.md)
can match $\delta n^2$ coefficients while changing the real
pressure by more than one at $c=40$, even at exponentially
small relative entropy. For a route to real values try the
distribution of spectra under the exact tilted weights.
Continuing the formal **limit** is a separate question from
continuing the finite functions.

## 2026-12-16 — A pressure series with coefficient limits

[The fixed-degree theorem](evidence/NOTE_2026-12-16_PRESSURE_SERIES.md#2-a-polynomial-in-the-number-of-vertices)
applies at every degree. The stored orbits give exact polynomial
coefficients through degree 20. The two orientation choices
$d=n$ and $d=\log n$ are close on the real line but have
different behavior at zero. The remaining question is how to
compare actual values at fixed positive $c$ growing arbitrarily
large **after** taking order limits. More coefficients alone
do not address this. The direct interaction test below is separate.

## 2026-12-16 — Paused after comparing sparse samples

Read [the sparse sample draft](evidence/NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md)
and the [verification record](RESEARCH_LOG.md#live-comparison).
The result compares the best player's score on a uniform small
block with the independent signing limit $g$. It covers both
orientations for any host of bounded normalized score. The
proof needs independent review, especially (4), (7)–(9) and (12).
The [49 finite tests](evidence/sparse_sample_universality_20261216/result.json)
finished. No computation needs resuming.

**Where to continue.** For a uniform growing $k=o(N)$ block,
its own optimum has scale $k^{3/2}$. Relative to $k\sqrt N$ this
loses a factor $\sqrt{k/N}$. Keep the interaction of the two
parts and the change of winner on the complement. The [one
deletion test](GOAL.md#one-deletion-that-would-suffice) specifies
the needed coefficient and error for one sufficient approach.
The fixed positive transfer attempt below discards too much
of the gain. Avoid repeating that test or the sparse sample
experiments without a new implication.

## 2026-12-16 — The player gains by seeing all rows

[Equation (14)](evidence/NOTE_2026-12-16_GAIN_FROM_OBSERVING_ROWS.md#5-which-uniform-tests-fail)
rules out the fixed positive $h$ target below, including all
bounded thresholds for the growing block. Keep the information
gain in (3) if using the table again. The [price of added
variance (6)](evidence/NOTE_2026-12-16_GAIN_FROM_OBSERVING_ROWS.md#2-a-positive-price-for-increasing-the-variance)
holds separately for any survivor with bounded normalized score
and independent potentials of expected sup norm $o(m^{3/2})$.
The direct deletion and edited survivor tests remain available.
For full transfer of a growing block first address the necessary
divergence of conditional gains at the end of §5.

## 2026-12-16 — A reward for every surviving spin

[The new comparison](evidence/NOTE_2026-12-16_FOLDED_TRANSFER.md) gives an unconditional
block bound different from the one discussed below. Start with
(2) for a Gaussian row and (10) for reversals. The key choice
is $h=v$, $b=0$, $r=v/2$. The added function of the remaining
spin is then deterministic. The lower bound at zero field alone
will not reach (12) for small $v$. Track how much the player
can gain by choosing another spin and how far the restriction
is above the smaller minimum. Before targeting (12) uniformly,
check the loss in (9) against the required accuracy.

## 2026-12-16 — A strict loss at fixed positive transfer

[The remainder draft](evidence/NOTE_2026-12-16_ROW_REMAINDER.md) supersedes the suggestion
below to try full transfer for a single row. Equations (15)
and (19) exclude that target at every large order taken together,
even allowing a row that depends on the order. Read (3)–(6)
for the curvature estimate. The block question is whether a
uniform bound on the sum of individual losses is available
along the mixed path, or whether a large loss for a single
row yields a better deletion on its own. The direct test in
[the proof map](GOAL.md) has no positive transfer requirement.

## 2026-12-16 — All transfer fractions checked at order ten

The [marked game](evidence/marked_row_20261216/) is complete. At $1/16$ the
credited margin is positive at zero transfer and negative at
full transfer. At $1/64$ even the zero-transfer margin is negative.
Both margins decrease strictly over the entire interval. Reuse
[the counts](evidence/marked_row_20261216/counts.npz). To use the comparison
below, keep track of the expected score lost along the path.
Changing the transfer fraction alone cannot help in this case.

## 2026-12-16 — Retain the row when moving its noise

Read [the cut comparison, §§4–5](evidence/NOTE_2026-12-16_CUT_COMPARISON.md#4-a-deletion-comparison-for-random-signs).
For a single row, use the variance $v\binom n2$ on the overall
sign. At full transfer measure how much the deterministic field
adds to the maximum at survivor variance $v(1+1/(n-2))$. Include
the option of changing spin and any excess of the actual survivor
over the scaled smaller minimum. A uniform bound of the size in
(13) would suffice. The unmodified block version pays separately
for the overall sign. The estimates are asymptotic, so a finite
violation with the error set to zero would be informative only
about that stronger claim.

## 2026-12-16 — Stopped after the random subset comparison

The [sampling draft](evidence/NOTE_2026-12-16_MASKED_FIELDS.md)
and its [14 checks](evidence/masked_fields_20261216/result.json)
are complete for this pass. The analytic argument awaits review.
The two game series below are complete. No experiment needs
resuming. Reuse the [stored records](ARTIFACTS.md#2026-12-16-deletion-games).

**What changed.** A random subset can be analyzed by including
its membership bits in the player's random seeds on the full
board. Section 3 removes the host score cap for the absolute score
only. This excludes a search using $\exp(o(t))$ uniform draws for
score at most $t^{3/2}/2$ when $t\le0.763N$ and $t$ grows. That
fraction is a certified choice in the draft, with no optimality claim.
Use the separate fixed orientation statement to combine two blocks.

**Where to resume.** The comparison for $t=o(N)$ raises the
coefficient of $t^{3/2}$ from about $0.532$ to over $0.76275$.
Reversing a block makes the interaction nonnegative but gives no
size estimate. Improving that coefficient again cannot reach
$t\sqrt N$. To continue on this route, control the interaction
with a winning spin of the complement while retaining its score.
Otherwise return to [the protected comparison (14)](evidence/NOTE_2026-12-16_PROTECTED_EDGES.md#6-the-comparison-still-needed)
below. The finite games leave that inequality unresolved.

## 2026-12-16 — Which information can a repair use?

[The two-round experiment](evidence/early_flips_20261216/) is
complete. The exact class laws and the 76 compact records can be
reused without another search. At $1/16$ the price rule clears the
sample target on all 18 large boards after a first rate of $q/2$.
This timing falls outside the proved range. At $q/n$ it clears 12.
The [projection](evidence/NOTE_2026-12-16_EARLY_FLIPS.md#6-how-much-variation-survives-in-two-continuations)
uses the survivor prices alone to compare labels.

The [protected-edge draft, (10)](evidence/NOTE_2026-12-16_PROTECTED_EDGES.md#5-use-the-smaller-boards-freedom-to-protect-edges)
permits a first rate of $1/\log^6(en)$ and $O(\sqrt n)$ overrides.
The smaller board can choose different protections. The penalty
on its comparison list pays for fluctuations of that list.
The original noisy problem also allows an early choice of vertex
by [equation (10)](evidence/NOTE_2026-12-16_EARLY_FLIPS.md#4-which-comparisons-the-bound-permits).

**Next step.** Prove enough saving in (14) of the protected-edge
draft, or return to the exact minimizer in the [proof map](GOAL.md).
An upper bound on the usefulness of early information alone cannot
supply the missing lower bound. Keep the charge of the selected
vertex when comparing protections. The cancellation in (3) holds
only in the uniform average.

## 2026-12-16 — A test for a whole budget of edits

[The local comparison (5)](evidence/NOTE_2026-12-16_LOCAL_EDITS.md#2-why-tiny-moves-suffice)
controls the gap at **every** stopping point for adding, dropping
or exchanging one edit. At $r=O_q(n/\log^2 n)$ the response test in
§3 is enough. At one vertex of a minimizing signing, must a
survivor response with small expected deficit have a large sum of
its $r$ largest positive mean edge contributions? The response is
allowed to depend on the realized survivor. Its correlations have
to be averaged before ranking. [28 finite checks](evidence/local_edits_20261216/result.json)
cover the move decomposition, fractional comparisons and the strict
loss possible at order ten.

## 2026-12-16 — What the games rule out

Read [the measured laws and exact example](evidence/deletion_game_20261215/).
All runs through order 32 finished. Reuse the shell polynomials and
the held-out data. A different random seed alone gives no new implication.
At order ten the best first pair cannot participate in any shortest
repair. In the larger paired search, the only selected edit at
$1/64$ is a symmetry. After seeing the noise a player can often
choose a better vertex, but this biases the remaining board.

The [rare-edge proof, (6)](evidence/NOTE_2026-12-16_RARE_EDGES.md#5-one-list-of-prices-for-all-edits-fixed-before-the-noise)
limits the gain from combining $r$ edits above their single savings
to $O_q(r/\sqrt n)$ on any fixed survivor. For a repair based on
$o(n)$ edits, any gain of order $\sqrt n$ must already be visible
in the single savings. Inspect the sum of their positive parts at
a deletion from an exact minimum, allowing the vertex to be chosen.

**Next comparison.** The [counting draft, (7)](evidence/NOTE_2026-12-16_NEAR_WINNERS.md#3-smoothing-at-the-scale-of-one-deletion)
allows the unnormalized log sum at the same temperature $T=n^{1/7}$
on both orders. Try to prove the [saving below](#next-estimate-to-try)
at its exact minimum, allowing coordinated survivor edits fixed
before the noise. The [improved sparse estimate](evidence/NOTE_2026-12-16_RARE_EDGES.md)
controls changes under a short list of edits but does not control
full deletion. For the weighted variant use [the floor comparison
(7)](evidence/NOTE_2026-12-16_ROW_SWITCHES.md#3-which-laws-approach-the-original-question).
It needs the initial slope or the distribution of actual switches.
Section 4 explains the obstruction to an estimate for every possible
switch based on the weight law alone.

## 2026-12-15 — Testing the cost of an extension at a single order

[The transfer draft](evidence/NOTE_2026-12-15_FLIP_TRANSFER.md)
turns random new rows into independent flips of the given old signing.
For $t=o(n)$, (2) pays $O(t\sqrt n)$ plus $M_q(n)-m_n$ at a
specified $q\sim 131072t/n$. At scale $n\sqrt t$, counting nearly
winning spins, testing all fixed multiples of the rows, and testing all
fixed multiples of the noise are equivalent for a given template
sequence. Do not run three searches. Section 5 explains why the
many ties at the start need not last long enough.
[47 checks](evidence/flip_transfer_20261215/result.json).

**Next step.** Return to [the sharper comparison](#next-estimate-to-try).
At a minimizing template use the effect of replacing a whole row
or changing a group of edges. Can optimizing the surviving signs
offset the recovery that makes the average deletion fail?

## 2026-12-15 — Row cost from changes on old edges

[The comparison proof](evidence/NOTE_2026-12-15_EDGE_ROW_COMPARISON.md)
establishes the previously missing $O(\sqrt{n/q})$ expected cost
of a fair row for any template after independent flips at rate $q$.
For $t$ new vertices use (1). Equation (2) works conditionally on
any even score. It pays for global reversals by concentration and
a packing of Hamming balls. Then (6)–(7) average over the noisy
signing using a product switch for each random edge change.
[51 checks](evidence/edge_row_comparison_20261215/result.json).

**Next estimate.** The [deletion target below](#next-estimate-to-try)
still calls for the coefficient $3/2$. For a direct transfer the
initial flip cost would need improvement at $q$ of order $t/n$
or larger. The two current estimates balance at $n\sqrt t$.
Inspect which products change on reversing a template edge at an
exact minimum of $P_q$.

## 2026-12-15 — Stopping point after the independent flip estimates

Resume with [the extension proof, §2](evidence/NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders).
The five drafts through `9d8124be53379083643f1cffc00fce27f5aa7765`
postdate the [paper](paper/README.md). They await independent review.
The [log](RESEARCH_LOG.md#live-comparison) records 143 focused checks
and the [verified backup](RESEARCH_LOG.md#last-major-checkpoint).
No jobs from this session are pending. The bounds on the original
limit are unchanged.

**What changed.** Flip every edge of a template $A$ independently
with probability $q$ to get $B$. Write $\Phi(B)=\max_x|x^TBx/2|$
over sign vectors, $P_q(A)=\mathbb E\Phi(B)$ and $M_q(n)=\min_A P_q(A)$.
At fixed $0\lt q\le1/2$, adding $t\le n$ vertices with independent
fair new edges costs $O_q(t\sqrt n)$ in expectation for bounded
normalized starting scores. This averages over both the old flips
and the new edges. For one vertex, the multiplier of $M_q(n)/n$
in the upper bound from (5) with $m=\lceil1/q\rceil$ tends to
$2m$, above the needed $3/2$. Keep $q$ fixed across orders. The uniform
error $0\le M_q(n)/n^{3/2}-\alpha_n\le4\sqrt q$ is paid only at the end.

### Next estimate to try

For arbitrarily small fixed $q\gt0$, seek a constant $C_q$ such
that at every sufficiently large $n$ there is **one exact minimizer**
$A$ of $P_q$ and one vertex $i$ chosen **before the flips** whose
deletion gives a template $A^{-i}$ with
$$
 d_i=P_q(A)-P_q(A^{-i})
 \ \ge\ \frac{3M_q(n)}{2n}-C_q\frac{\sqrt n}{\log^2 n}.             \tag{*}
$$
This is a sufficient target. Since $M_q(n-1)\le P_q(A^{-i})$,
the increment of $M_q$ is at least $d_i$. Use
$1-3/(2n)\le(1-1/n)^{3/2}$ to bound the negative increments of
$M_q(n)/n^{3/2}$ by $O_q(1/(n\log^2 n))$. They sum to a finite
number, so the bounded normalized sequence converges. Then
$H-L\le4\sqrt q$ along these $q$, which would give $H=L$.

One can narrow the search further. If the normalized $M_q$ oscillates,
apply [the vertex price argument, §2](evidence/NOTE_2026-12-14_VERTEX_PRICES.md#2-what-a-gap-forces-even-under-arbitrarily-slow-drift)
to $M_q$ in place of $m$. The proof uses monotonicity and the
two-sided growth bounds, which follow here from (4)–(5) and
[CORE](CORE.md). With negative bias and $c\gt C_q$, it selects
orders approaching the lower endpoint of $M_q(n)/n^{3/2}$ with
$M_q(k)\ge M_q(n)+(3M_q(n)/(2n)-c\sqrt n/\log^2 n)(k-n)$
for every $k\ge2$. It suffices to establish (*) at one such order,
since it would contradict this line at $k=n-1$.

**Where exact optimization enters.** Set $D=B^{-i}$,
$\Delta_D(x)=\Phi(D)-|x^TDx/2|$ and let $\xi_j$ be independent signs
of mean $1-2q$, independent of $D$. For every $i$,
$$
 d_i=\min_{a\in\{\pm1\}^{n-1}}\mathbb E_{D,\xi}
       \max_x\left(\left|\sum_j a_j\xi_j x_j\right|-\Delta_D(x)\right).
$$
For each $x$, optimizing the deleted spin uses
$\max_{\pm}|u\pm v|=|u|+|v|$. This gives the expression for the
original row. Replacing the template row by any fixed $a$ cannot improve
$P_q(A)$, giving the minimum. One row must work across all realizations
of $D$. Choosing the best deletion separately for each $B$ would
also reverse the required order of optimization and expectation.

The [agreement estimate](evidence/NOTE_2026-12-15_SPIN_AGREEMENT.md)
controls distances at deficits $o(\sqrt n)$ for fixed $q$. The row
test can involve deficits of order $\sqrt n$ or larger. The
[entropy bound](evidence/NOTE_2026-12-15_NOISY_ENTROPY.md) limits the
count but gives no lower bound on the displayed minimum. The
[earlier counterexample, (12)](evidence/NOTE_2026-12-15_SIGNING_PRICES.md#5-the-entropy-difference-alone-can-miss-the-drift)
also shows why a small fixed tolerance above $L$ can be too coarse
for the **average** version of (*). See the [quantifiers in the log](RESEARCH_LOG.md#live-comparison).

## 2026-12-15 — Sparse noise and row cost

[The entropy and row calculation](evidence/NOTE_2026-12-15_NOISY_ENTROPY.md)
works on every deterministic template after independent flips. For
$nq\to\infty$ it gives $\mathbb E\log N_n=o(n)$ and expected fair
row cost $O(n(nq)^{-1/4})$. The new argument uses two independent
Gibbs samples for (1)–(4), then **exact** maximizing spins for
(6)–(7). Squaring the optimized row contribution cancels reversals
on the large set from the agreement result. The bound
$O_q(\sqrt n)$ from grouping is stronger at fixed $q$ on bounded
normalized inputs. [36 checks](evidence/noisy_entropy_20261215/result.json).

## 2026-12-15 — Near-maximizers agree after edge noise

[The agreement proof](evidence/NOTE_2026-12-15_SPIN_AGREEMENT.md)
uses resampling of a single sign. For deficit below four all
contenders agree up to reversal off one common set of expected
size $O(\sqrt{n/q})$. For any deficit $o(\sqrt n)$ at fixed $q$
and bounded expected normalized score, the whole family lies
in one Hamming ball of radius $o(n)$ up to reversal with high
probability. See (11) for the order of limits in the shifted
test field and [28 checks](evidence/spin_agreement_20261215/result.json).

**Limit of the argument.** A fixed multiple of $\sqrt n$ in (11)
would require a field which no longer vanishes. The exceptional
coordinates in (7) need not be common. The derivative of the row
cost also sees global reversals, even though the edge products
do not. Keep the $1/q$ dependence in (6) of the extension note.

## 2026-12-15 — A square-root bound after independent sign flips

Start with [the extension argument](evidence/NOTE_2026-12-15_NOISY_EXTENSION.md).
The Boolean objective is exact after noise. Group $m=\lceil1/q\rceil$
old vertices for each new one. Auxiliary signs make the residual
terms cancel. Equation (3) simulates all new edges simultaneously,
and (1) pays for the grouped vertices by deleting only from the
old ones. Equation (6) gives $O_q(t\sqrt n)$ in expectation.
The cap count in (9) and the packing test in (12) apply to the
perturbed signings. [37 checks](evidence/noisy_extension_20261215/result.json).

**Next implication.** Compare the smoothed minima in (5) at a
fixed noise level, keeping track of the coefficient. Charging
(4) on every addition is too expensive. For a fair row the
fixed maximizing spin already gives $\sqrt{2n/\pi}+o(\sqrt n)$.
One can choose the template row before its flips, or try the
lower comparison by deleting a vertex from a minimizing template.

## 2026-12-15 — Restoration and extension at common temperatures

Use [the new comparison](evidence/NOTE_2026-12-15_COMPLETION_COSTS.md).
Equation (8) holds on one law of signings, in both directions and
at the same raw temperatures. Equation (9) allows changing the
surviving signs. The cost in (6) averages over **all** possible new
rows with a penalty for deviating from fair signs. It does not
depend on which rows were deleted. The scale of the edge temperature
uses the quadratic lower tail. [14 checks](evidence/completion_costs_20261215/result.json)
include exact rational sums with two new blocks.

**Keep the bias.** The identity in (12) compares two extensions of
one base to their union. It gives an exponential tail on scale
$t^2$ but drops the slope. It holds on some sequences even
without oscillation. Seek a one-sided inequality as in §5.

## 2026-12-15 — Comparing weighted signings after deletion

[The new calculation](evidence/NOTE_2026-12-15_SIGNING_PRICES.md)
uses separate weights on spins and on signings. See (9) for what
oscillation forces. The same entropy list works for every deletion
and every prescribed relation with few possible inputs per output.
One may choose after seeing the signing. The law has exponentially
many completions even conditional on the retained signs. See
[28 checks](evidence/signing_prices_20261215/result.json).

**Next implication.** Find one deletion with low total charge and
a rewrite of the surviving signs that offsets the increase of the
normalized pressure. An invertible map on the retained signing
can change many signs for free. If the choice of map uses the
deleted row, count how many retained inputs could produce the same
output. Section 5 rules out relying on abundance and the entropy
change alone near a minimum.

## 2026-12-15 — Stopping point after the cross-block estimate

Start with the [short writeup](paper/README.md) or pages 14–15 of
the [paper](paper/quadratic-minimax.pdf). The mathematical snapshot
is `ae0fe04d33e3eb59f887225113b99c3e5ae7b696`. Equation (13) is a
sufficient target. Equation (14) shows which signed inequalities
must hold together. The target has no known proof.

In [the new draft](evidence/NOTE_2026-12-15_ITERATED_LOWER_TAIL.md) only the $m^2$ signs
between two halves need be random. With probability at least
$1-\exp(-c m^2)$, **every** choice of the interiors has normalized
score above $1/2$, eventually. The key is the $O(n)$ bound on the
sum of squared spin correlations in §3. The coefficient in §4
is a threshold for the random test. It does not raise $L$.
See [19 checks](evidence/iterated_lower_tail_20261215/result.json)
on [these inputs](evidence/iterated_lower_tail_20261215/inputs.json).

**Next implication.** Try to bound the actual saving after a deletion
and a joint edit of the surviving edges, for one minimizer of
[the penalized objective](evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md#3-consequences-for-the-boolean-maximum).
The last paragraph there states a sufficient estimate. A restriction
can have different maximizing spins. The estimates on random completions
give no control of that change. Do not restart the uniform search.

## 2026-12-15 — A quadratic exponent for the Bernoulli lower tail

After f22df6e, [the path proof](evidence/NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md)
gives a rate bounded away from zero below $2/\pi$. It includes
arbitrary fixed signs outside a dense graph of free edges and
has a uniform conditional bound for extending an order-$\lfloor n/2\rfloor$
signing. Use the law of a fair signing and the perturbed signing
**together** in (2). Edge exposure order is independent of the
fair signing. The odd path expansion (5) removes all even paths.
See [22 checks](evidence/quadratic_lower_tail_20261215/result.json)
on [these inputs](evidence/quadratic_lower_tail_20261215/inputs.json).

**Next implication.** At a threshold between putative endpoints,
the September counting lemma gives positive entropy at infinitely
many orders. Here the entropy is also bounded strictly below full
entropy. Transfer positive entropy, or just nonemptiness with a
small fixed threshold increase, to every sufficiently large order.
Equation (7) is a lower bound on the rate, allowing infinity.
It gives no such transfer on its own. The conditional bound rules
out subexponential lists of uniform completions on the $n^2$ scale.

## 2026-12-15 — What an edited deletion saves in pressure

After 4b65254 the [pressure calculation](evidence/NOTE_2026-12-15_DELETION_REPAIR.md)
uses the cubic objective at its common temperature. Maximize (3) on
the surviving edges of a restriction. Formula (4) produces an actual
signing saving at least the value in (5). Under oscillation this
leaves one spin law for each deletion with a bound on the cost of
changing the law and the number of edges exceeding the flip threshold.
The law in (7) can differ from the Gibbs law on the restriction.
See [24 checks](evidence/deletion_repair_20261215/result.json)
on [these inputs](evidence/deletion_repair_20261215/inputs.json).

**Next implication.** For one deletion prove the lower bound at the
end of §3 using the optimum in (3), or just one feasible vector in
(4). Retain the joint normalization. Summing the separate gains
can overcount even on four vertices. Maximizing over all anchors
in (9) recovers the complete discrete problem.

## 2026-12-15 — Deleting vertices and editing the remaining edges

After ed69a90 the [diagonal comparison](evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md)
uses the original Boolean maximum plus the minimum trace of a
diagonal dominating both signs of the signing, weighted by
$1/(\log n)^2$. Under oscillation, at selected orders the same
signing has operator norm at most $\sqrt n(\log n)^2$ and exact
Boolean optimality for changes of fewer than $(\log n)^2/2$ edges.
Equation (4) includes every multiplicity of each vertex and edits
of the resulting edges. See [25 exact checks](evidence/diagonal_prices_20261215/result.json)
and [their inputs](evidence/diagonal_prices_20261215/inputs.json).

**Next implication.** For one minimizer of (2) at each large order,
find one deletion and up to $ct\sqrt n$ edits attaining a saving
of at least $(3\Phi(A)/(2n)-C\sqrt n/(\log n)^2)t$ with fixed
$c,C$. This would contradict (7) with $a>C$. Exact global Boolean
optimality at the selected orders cannot be assumed. For the
opposite bias (8) covers copies of inexpensive vertices. The
quadratic cost in their multiplicities is sharp before filling
the internal edges even for a two-vertex base.

## 2026-12-15 — Comparing orders at a common temperature

After 5bfe3c9 the [temperature note](evidence/NOTE_2026-12-15_CUBIC_TEMPERATURE.md)
applies the idea of choosing a stage before the next test. It uses
the vertex price argument with a cubic penalty independent of the
order. A selected signing minimizes the ordinary symmetric pressure
at its chosen temperature. Equation (8) tests every competing signing
at that same raw temperature, including changes in the number of
vertices. The normalized inverse temperature lies in $[K,20K]$ for
fixed sufficiently large $K$. The warm spectral bound for the
different objective in the two-spin note does not follow here.

**Next implication.** In (9), prove a lower bound of
$3\bar e_A/4-d_A-C_K/(\log n)^2$ on the left for one deletion at
each sufficiently large order, for arbitrarily large fixed $K$.
The opposing bias is available under oscillation. An uncontrolled
$o(1)$ has no such implication, as the final paragraph shows.
The [23 checks](evidence/cubic_temperature_20261215/result.json)
on [these inputs](evidence/cubic_temperature_20261215/inputs.json)
cover the exact algebra and numerical temperature identities.

## 2026-12-15 — Four new preprints and a test on the two restored rows

After b02f383 the [differential scan](evidence/NOTE_2026-12-15_PREPRINT_DELTA.md)
compares the old catalogue with OpenAI Math at
`d8a83e95f2784780115951f4e26343f0de305676`. Use that revision for the
next scan. [All four additions](evidence/preprint_delta_20261215/scan.json)
belong to family 385. None of the existing preprint subtrees changed.

The joint linear test detects the split in the two-row formula,
but cannot tell how the signs on the two supports align with the
base. Equations (3) and (4) bound the resulting ambiguity in the
maximum and in the pressure. Even the complete absolute minor data
of the restored block can be identical for very different extensions.
The comparison is with a competitor. It does not apply the exact
optimality assumption to that competitor. Mixed minors of the full
signing recover its switching class up to overall sign.
[17 checks](evidence/preprint_delta_20261215/result.json) on
[these inputs](evidence/preprint_delta_20261215/inputs.json).

**Next implication.** Use exact optimality and the common base in
[the deletion test (11)](evidence/NOTE_2026-12-15_FLIP_SCORES.md).
The level selection argument in the two new height papers needs
uniform control of the accumulated error and the cost of the reference
extension. No such estimate for changes of order is supplied by the
linear test.

## 2026-12-15 — Stopping point after the Gaussian comparison

After f2c1d2a, the [unit-variance calculation](evidence/NOTE_2026-12-15_UNIT_VARIANCE.md)
gives a sharp Gaussian minimum at all fixed inverse temperatures.
Equation (3) expresses the excess derivative as three nonnegative
terms. Equality at positive inverse temperature requires $M^2=I$.
The proof uses $M=A/\sqrt{n-1}$. See the [17 checks](evidence/unit_variance_20261215/result.json)
and [input hashes](evidence/unit_variance_20261215/inputs.json).

For spins, use (4) of that note. The signed density correction is
positive near zero at each fixed order and negative at $b=240/31$
for the six-vertex conference example. Do not drop it or assume the
Taylor remainder in (5) is uniform. The Gaussian comparison alone
does not change the bounds on the original limit.

**Resume here.** For the direct route, use the simultaneous test
(11) below. For a pressure comparison, the unresolved step is
control of the change with order of the optimized correction in
(4), with all terms on the same signing. No search is pending.

## 2026-12-15 — Joint deletion scores and a uniform spectral bound

After f5603f0 the [two-spin argument](evidence/NOTE_2026-12-15_FLIP_SCORES.md)
gives $\|A\|_{\rm op}=O_b(\sqrt n)$ at **every edge-local minimum**
of the average log partition function for the signs $\pm b/\sqrt n$,
at fixed $b>0$. This strengthens the September $o(n^{3/4})$ bound
for global minima. Equations (3)–(4) use the conditional two-spin
law. Equation (7) puts every single and double deletion in one
positive semidefinite matrix. Neither argument assumes independent rows.

For the original objective use §5. The two pressures must use the
same signing. Under oscillation, for every fixed $D>0$ we can impose
both $\|A\|_{\rm op}\le80\sqrt n(\log n)^4$ and the simultaneous
upper bound (11) on all cold deletion gains at exact minima of
$G_{c_n,8}$. The proof even keeps the positive warm deletion gains.
The changed temperatures in the comparison cost $O(t\sqrt n/\log^4 n)$.
Do not assume that the selected signing separately minimizes either
pressure or the Boolean norm.

**Next implication.** Use the common matrix and exact optimality to
contradict (11) for one deletion. The pair formula for the unmodified
pressure still holds, but its separate branch optimizers need not
minimize the modified objective. See [19 checks](evidence/flip_scores_20261215/result.json)
on [these inputs](evidence/flip_scores_20261215/inputs.json).
The [first run](evidence/flip_scores_20261215/initial_result.json)
used float division on the empty restriction. The replay uses
fractions throughout and explicitly checks that type.

## 2026-12-15 — Keeping the first split

After bbe45c3 the [first split draft](evidence/NOTE_2026-12-15_FIRST_SPLIT.md)
gives $H<0.49978$. This changes the draft endpoint only. The
predecessor used the sending support and discarded the first
generation's increase in information. We charge the first type
and retain both child laws. The receiving proof still needs
independent review. The [integer certificate](evidence/first_split_20261215/result.json)
on [these inputs](evidence/first_split_20261215/inputs.json) covers
273 terminal boxes. The [14 checks](evidence/first_split_20261215/tests.json)
on [these test inputs](evidence/first_split_20261215/test_inputs.json)
include a separate Gaussian series and all output bins. An initial
Python forkserver socket denial occurred before subdivision. The
authorized local run used the same inputs.

**Priority.** The bound does not compare distinct minima. Focus
on (4) of the weighted code note below and the biased vertex prices.
The earlier proof notes retain their original constants for provenance.

## 2026-12-15 — The full minimum and the two-row comparison

The [weighted code calculation](evidence/NOTE_2026-12-15_WEIGHTED_CUT_CODE.md)
after 8c56e8a realizes the full pressure minimum by a tensor ratio,
gives the explicit rate error (2) and recovers $m_n$ by integer
extraction. The number of terms in the code sum is exponential.
See [15 passing checks](evidence/weighted_cut_code_20261215/result.json)
on [these inputs](evidence/weighted_cut_code_20261215/inputs.json).

The [manuscript map](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/CONTENTS.md)
led to the Gaussian cut formula in the arithmetic tensor paper and
the two-pattern argument in the perceptron paper. Sections 1–3 are
elementary. The Haar or independent Gaussian assumptions in the spin
glass and perceptron papers do not hold by optimality alone.

**Next implication.** Equation (4) gives a genuine change of order
for each base. Bound the gain after deleting a pair from an exact
minimum, or produce a split of the old vertices permitting two
whole new rows at the target price. Keep both branches and their
common base. The elementary product bound fails already at order two.

## 2026-12-15 — Tensor comparisons for a fixed signing

After 71227d8 the [tensor note](evidence/NOTE_2026-12-15_TENSOR_PRICES.md)
identifies the convex hull of the Euclidean paired-wire tests and
derives two tensor realizations of a one-sided maximum. Section 3 is
self-contained. Its excess log cost is $O(n)$ even on a single copy.
The [17 checks](evidence/tensor_prices_20261215/result.json) on
[hashed inputs](evidence/tensor_prices_20261215/inputs.json) include
all signings at order five for the first power. The proof draft is
separate from the author-reviewed bounds.

**Next implication.** Preserve a single signing across independent new
spin sites. A tensor power alone preserves the original site set, and
linear prices of products of shared labels already average over cuts.
Use the actual optimization over signings in a comparison of orders.

## 2026-12-14 — Typical restriction and a failed deletion shortcut

After 90976f6 the [walk proof](evidence/NOTE_2026-12-14_WALK_RESTRICTIONS.md)
gives a small-block gain $m_N-m_{N-t}\ge(0.531923\ldots-o(1))t^{3/2}$
for $t\to\infty$, $t=o(N)$. The exact coefficient is
$2\sqrt{2/\pi}/3$. This is a bound for a difference of minima.
It does not apply to $m_t/t^{3/2}$. Equation (7) reaches fixed small
retained fractions, extending September's uniform sampling bound.
The [13 finite checks](evidence/walk_restrictions_20261214/result.json)
on [these inputs](evidence/walk_restrictions_20261214/inputs.json)
include all ordered three-vertex draws from every order-four signing.

**What to skip.** Equation (9) disproves the average three-quarter
deletion estimate for general asymptotically optimal signings. It
also fails for their actual slowly cooled Gibbs laws. The argument
uses the stopping time only to find a state before threshold crossing.
It never conditions the last uniform subset on survival.

**What to test.** Under oscillation, (12) would force a large entropy
cost on *every* row of certain exact pressure minimizers. Look for
a reason specific to optimizing **all** entries that rules out this
simultaneous condition. A mean over general near-minimizers cannot
supply this. The alternative test (9) in the vertex price note
still allows designing the new rows jointly.

## 2026-12-14 — A lower bound and a comparison with the sign fixed

The original MO problem is OPEN. After 806b2de the new drafts give
$0.4552<L\le H<0.499886$. The reviewed interval in CORE is unchanged.
The [centered field proof](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md)
uses the Gaussian test of Rob Sneiderman with Astra 6.3 and evaluates
the term lost on averaging the two signs. The [terminal decision](evidence/NOTE_2026-12-14_TERMINAL_REGION.md)
integrates out the seed and extends the decision into negative first
coordinates. Both notes pin the upstream sources. The
[receipt](evidence/centered_fields_20261214/result.json) on Soulkiller
records 13 finite checks and a rational lower endpoint above 0.45522345
for the test score with [these inputs](evidence/centered_fields_20261214/inputs.json).

**Review priorities.** Check the reduction to triangles in (2)–(3),
the atom at the start of the decreasing part of the weight, and the
upper chord estimates in (3) of the terminal calculation. The tests
use only the standard library for the enclosures. No fitted numerical
profile or simulation is used as a proof.

**Next comparison.** Equation (6) in the centered field note works
even when the complement has fixed the required sign. For $t=o(N)$
it does not yet recover the $t\sqrt N$ scale of the price test below.
To reach that scale the cross edges between the two sets must
contribute. In particular a comparison using random replacement
rows must account for the choices the remaining spins can make
after seeing those rows.

## 2026-12-14 — A local test for oscillation

The MO problem remains OPEN. After a58401a, the
[vertex price draft](evidence/NOTE_2026-12-14_VERTEX_PRICES.md)
shows that a gap forces (4) near the lower endpoint with either
sign of the slope correction, possibly at different orders.
Review the tilted minimum and the argument outside its window.
The [16 finite checks](evidence/vertex_prices_20261214/result.json)
on 12 Soulkiller workers used [these inputs](evidence/vertex_prices_20261214/inputs.json).
They include the fractional row obstruction and the original
order-15 witness. They do not prove the all-orders implication.

**Next comparison.** Try (9) on one of these orders. Erase
$t=\lfloor\sqrt n\rfloor$ vertices and replace the $t$ incident
rows by $2t$ whole sign rows. For (9) the same rows must work for
every remaining spin, with the deficit of that spin included.
The missing internal edges cost $O(t^{3/2})$, already absorbed
by the slope correction. In the other direction the deletion
test following (10) needs three quarters of the saving computed
before the spin sees the deleted set, up to the stated error.
A uniform random deletion need not achieve this.

## 2026-12-14 — A joint estimate for a new symmetric construction

The original MO limit is OPEN. After 79f4f64 the
[directed shuffle draft](evidence/NOTE_2026-12-14_DIRECTED_SHUFFLES.md)
gives $H<0.499886$. Together with the martingale draft it leaves
$0.4153<L\le H<0.499886$. The reviewed bounds in CORE are unchanged.
The [25 exact checks](evidence/directed_shuffles_20261214/result.json)
on 16 Soulkiller workers with [these inputs](evidence/directed_shuffles_20261214/inputs.json)
include a rational certificate for all 100 intervals of (14).

**Review priorities.** Verify the support partitions on both sides of
the routing, the exponential tilt in (9), and the cancellation between
the support count in (11) and the sending choices in (12)–(14).
The internal edges are charged for the same choices. No separate
maximum over them is taken.

**Next comparison.** The construction selects its own sources. To
prove convergence one still needs, for example, the large-multiple
comparison below along a sequence with score tending to $L$.
Determine whether the cost of concentrating weight in the affine
construction can be controlled together with its dispersed part.
An absolute improvement to the upper bound alone is insufficient.

## 2026-12-14 — Which coefficients survive an affine lift

The MO limit is OPEN. After 4e13823 the [affine construction](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md)
places $q^2$ copies of an order-$n$ source on $nq^2$ spins, for
fixed $n$ and prime $q\to\infty$. Equation (4) identifies the
maximum cross score with at most $k$ retained coefficients per site
via an explicit fractional allocation. This also lower bounds the
full maximum with arbitrary internal fillings. Equation (4a) extends
the identification to $k\to\infty$ with $\log k=o(\log q)$.
[17 checks](evidence/affine_allocations_20261214/result.json)
on 12 Soulkiller workers use [these inputs](evidence/affine_allocations_20261214/inputs.json).
Review the packet placement, the within-site averaging and (4b).

**Next implication.** For low-score sources along some sequence
approaching $L$, control the allocation and the remaining lines
jointly at $\Phi(A)+o(n^{3/2})$ in the units of (8). By (9) the
remaining lines can have every coefficient bounded by a small
negative power of $q$. Allocation alone can already exceed $\Phi$
on five vertices. No conclusion about optimal large sources follows
from that example. The comparison below remains sufficient.

## 2026-12-14 — What would close the gap

The MO problem is OPEN. The [new lower bound](evidence/NOTE_2026-12-14_MARTINGALE_GRID.md)
after 578525c and the December upper draft leave a possible spread
below $0.084699$. The V100 supplied the grid. The [integer check](evidence/martingale_grid_20261214/result.json)
on 12 Soulkiller workers gives at least $0.415317834671$ for the
integral with [these inputs](evidence/martingale_grid_20261214/inputs.json).
Review the smooth realization and its two limits before promoting it.

**Next proof target.** On some orders $n_j$ with $\alpha_{n_j}\to L$,
construct signings at every $n_jd$ for $d\ge D_j$ of score at most
$(\alpha_{n_j}+o_j(1))(n_jd)^{3/2}$ uniformly in $d$. Restriction
then proves convergence as detailed under the branch integration
entry below. A new argument must control the maximum on all spins
of the larger signing. In replication this means bounding the old
cell-mean energy and the residual jointly on the same spin. Tightening
the grid alone gives no such upper comparison.

## 2026-12-14 — Coupling the old spins to the new field

The original MO limit is OPEN. The [signed-disagreement draft](evidence/NOTE_2026-12-14_SIGNED_DISAGREEMENTS.md)
after 7fd47e1 keeps the old edges. Given $(X-Y)/2$, the centered
parts of $X,Y$ coincide. Apply the opposite roundings of e5479ab to
the common coordinates, charge the information in that difference,
then take a simultaneous bound over new spins. This gives (1) for
extensions. Separately, (2) recovers an exact maximum and minimum
from their signed difference up to at most one bit.
[14 exact checks](evidence/signed_disagreements_20261214/result.json)
on Soulkiller include every pair and subset through order five up
to switching, a two-choice fiber and the numerical margins. The
[manifest](evidence/signed_disagreements_20261214/inputs.json) pins
the inputs. Review the uniform restriction in (6) and the conditional
entropy accounting in (8).

The field estimate (10) still allows a linear response in $n$ to a
single row. A neutral extension needs control at $t\sqrt n$ after
subtracting the old deficits. The sufficient large-multiple comparison
and its quantifiers are below.

## 2026-12-14 — Rounding old and new edges with a chosen subspace

The original MO limit is OPEN. The [draft after e5479ab](evidence/NOTE_2026-12-14_CONSTRAINED_EDGE_ROUNDING.md)
gives (1) for changes at the same order, (8) for appending vertices,
and (11)–(13) for many separated spins at **every** sufficiently large
exact minimizer. The last result uses the same signing throughout the
packing. It gives approximate stability under collective changes.
The [14 checks](evidence/constrained_edge_rounding_20261214/result.json)
on Soulkiller cover finite identities and margins with
[hashed inputs](evidence/constrained_edge_rounding_20261214/inputs.json).
Review the Hessian on fractional coordinates, the two union bounds
in (12), and the order of choosing the penalized center in (13).

The open step is to bound one cross block on all dangerous spins
at the neutral cost after subtracting their old deficits. The center
criterion (9) is sufficient. With $u=t/n\to0$ it cannot work with
$1\le k\le10^{-6}nu^2$ centers. This restriction concerns (9) alone.
The direct large-multiple comparison remains below.

## 2026-12-14 — Prescribed means and a better upper bound on growth

The original MO limit is OPEN. The
[draft](evidence/NOTE_2026-12-14_PREDICTABLE_SPINS.md) after `ac8db9b`
uses unequal Gaussian thresholds and an opposite experiment to
cancel the terms in $M_{ij}(M^2)_{ij}$. Equation (4) bounds the loss
at any prescribed vector of means. Apply it to conditional predictions
in a fixed order to obtain (1) and the improvements in (2) and (3).
The [seven checks](evidence/predictable_spins_20261214/result.json)
on Soulkiller cover exact arithmetic and finite identities. The
[manifest](evidence/predictable_spins_20261214/inputs.json) pins the
inputs. Independent review should check the summation over the extra
index in (8), uniformity for extreme thresholds, and the two limits in
the application of (9). The new implication to seek is control of the
new field on the near-maximizers themselves at scale $t\sqrt n$,
or the direct comparison below. A fixed entropy loss still gives
order $n\sqrt t$.

## 2026-12-14 — All branches integrated through `e9dca50`

The original MO limit is OPEN. Read [STATUS.md](STATUS.md) for the
reviewed bounds and the separate December drafts. The [merge record](evidence/branch_integration_20261214/README.md)
covers the restored November review, the November 12 supplement, the
November 13 and 15 consultation, and the order-16 fixes. [ARTIFACTS.md](ARTIFACTS.md)
indexes the archived experiments, conditional notes and corrected ledger.
The production registry remains empty.

**One sufficient comparison.** Put $L=\liminf\alpha_n$ and
$H=\limsup\alpha_n$. Choose $n_j\to\infty$ with $\alpha_{n_j}\to L$.
Find $\varepsilon_j\to0$ and finite thresholds $D_j$ such that for
every integer $d\ge D_j$ there is a complete signing $B$ of order $n_jd$
with

$$
 \max_{x\in\{\pm1\}^{n_jd}}
 \frac{|x^T B x|}{2(n_jd)^{3/2}}\le\alpha_{n_j}+\varepsilon_j.
$$

For fixed $j$ take $d=\lceil N/n_j\rceil$. Restrict to $N$ vertices
and average over omitted spins. This costs at most a factor
$(n_jd/N)^{3/2}\to1$, so $H\le\alpha_{n_j}+\varepsilon_j$. Now let
$j\to\infty$. The missing step is the displayed estimate. In the
replication approach it requires the joint maximum of the old energy
at the cell means and the residual on that same assignment. The
selected sources in (1) are not known to approach $L$.

## 2026-12-14 — Sharp variance charges still lose

[Section 6](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md) after
`6af196f`. For (11) with fixed nonnegative per-cell charges the
average charge is at least twice the unrestricted upper endpoint
asymptotically. Equation (14) then forces the optimized envelope
strictly above that endpoint assuming the December 12 strict upper
bound. The old bilinear soft-spin estimate has a different charge.
Do not iterate or tune (13) to seek convergence. The actual joint
maximum remains open. This argument is pending review.

## 2026-12-14 — Replication below one half

The original MO limit is OPEN. Local parent
`ae129417da3e27beb4c23294a2924ccaae854316`.
[Draft for independent review](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md).

* Full recovery of the old vector score is avoidable. Equations
  (1) and (10) give selected sources whose scalar scores are preserved
  asymptotically at all multipliers $d\ge n^4$ with a fixed gap below
  one half. No selection of unrestricted minimizers is claimed.
* For arbitrary sources, including actual minimizers, (11) controls
  each new energy by its old cell means and a variance cost. The
  cost at zero means in (13) is already at least the best upper
  bound obtained from the projected residual alone. Applying (13)
  repeatedly is insufficient. A comparison reaching the unrestricted
  lower endpoint or a separation of actual endpoints remains open.
* Review the binned orbit bound at a cut in Section 1, the use of
  coordinate accuracy in Section 2, the order of the coarse and fine
  thresholds in Section 3.3 and the random placement in Section 5.
  The corner rows are selected after the shuffle. The input columns
  must be fixed before it. Placement and switches are independent
  of the shuffle before imposing their simultaneous good events.
* Reused the December 12 pair construction and December 13 noise
  identity. Checked the worktree, five heads, two tags, three reset
  commits, proposition audit and five indexed archives for the
  replication, sparse sampling and variance comparisons. The previous
  orthogonal and Fourier results concern different lifts.
* Scratch stage `edf91b078c39` checked the five-cycle polynomial and
  all 32 sign values, (7) including pair edges on 384 integer inputs,
  and the two projection identities on 256 inputs. These are algebra
  checks only. The proof has no finite certificate for the limiting
  entropy and probability estimates.

## 2026-12-14 — Mixed directions in the quadratic Fourier lift

The original MO limit is OPEN. Local parent commit
`f9b7d9c85d7226b705ee1a86b3a0020fedf73d30`.
[Proof for independent review](evidence/NOTE_2026-12-14_FOURIER_SIGN_GRAMS.md).

* At fixed source order, the lifted sign Grams fill the real
  correlation matrices as the prime tends to infinity. This works
  for arbitrary distinct labels, even with short integer relations.
  Cross terms give the exact vector value. For full signings the
  vector value is an asymptotic lower bound for every filling.
  The best iterated limit within this family is $1/2$.
* Review the integer shear and inertia in (9)–(10), the retained
  Fourier mass after (15), conditioning on one frequency in Lemma 4
  and the uniform marginal in (21). For (24) the polynomials must
  be finite and of mean zero before taking the prime limit.
* The comparison at order 125 uses integer arithmetic. On the ideal
  cross matrix it gives 624 against 500. On a complete signing it
  gives 1008 against a certified maximum of 996 for one direction per
  fiber. No full maximum of the order-125 matrix is claimed.
* Three checks passed in single-worker stage `bbcd13f6ab48`. In the
  initial test port `3d489a861787` a zero filler was switched twice
  on negative source edges. Fixed the constructor, retained both
  thresholds, and compared all 15,625 entries to the discovery matrix.
  Reproduce with the command at the end of the proof.
* Checked the worktree, five heads, two tags, three reset commits,
  proposition audit and five indexed archives. The old binary Radon
  supports are a different problem. The previous orthogonal obstruction
  used a planted source. The present result applies even to exact
  minimizers but only to (1)–(3). Only the last comparison with the
  unrestricted strict upper bound uses the December 12 draft.
* A fixed source cannot be sent arbitrarily far along this construction
  while retaining a fixed saving below $1/2$. The proof supplies no
  uniform rate in the source order, nor an obstruction for unrelated
  signings. Deciding the two unrestricted endpoints is still open.

## 2026-12-13 — Orthogonal lifts can cross any prescribed threshold above the liminf

The original MO limit is OPEN. Parent main commit
`175c45405c5b5d5f36cf22b08dba19539cb4440e`.
[Proof for independent review](evidence/NOTE_2026-12-13_ORTHOGONAL_LIFT_GAP.md).

* For every fixed $t>0$ there are bounded-operator-norm sources after
  normalization with score at most $L+0.99t$, $L=\liminf\alpha_n$.
  Every lift (1) with sufficiently small Boolean error scores at least
  $L+1.02t$, for every multiplier $d\ge2$. This tests the lifted
  maximum directly, with no local decoder. The proof also handles
  compositions with small total error.
* Review (8)–(10) and the simultaneous choice of orientation for the
  two parts. The planted block realizes a finite real Grothendieck gap
  even after paying the $2/\pi$ loss. Exact rational checks of the
  margins passed in scratch stage `614a92468044`.
* Reused same-order regularization and the vector upper bound. Checked
  the worktree, five heads, two tags, three reset commits, proposition
  audit and five indexed archives. The old coherent doubling is a
  different matrix. The September scalar diagnostics do not establish
  a gap between scores of complete signings under these lifts.
* A transfer only for selected optimizers, or with a loss that tends
  to zero with the source excess, still escapes this theorem. The
  source excess and gap here are of the same order.

## 2026-12-13 — What a local comparison must recover

The original MO limit is OPEN. Parent main commit
`d8a14078e734f6a6292da0e327c70c5b0ae31e68`.
[Proof for independent review](evidence/NOTE_2026-12-13_COST_OF_LOCAL_COMPARISON.md).

* Choose arbitrary exact minimizers at orders $2^k$. For each fixed
  $0<\eta<1$, a positive lower density of doublings $n\to N$ admit
  a set of at least $2^{(1-\eta)N}$ spins of equal target score.
  Every map taking disjoint input groups to odd signs loses a constant
  on all but an $\exp(-\Omega(n^{3/4}))$ fraction of this same set.
  This forces an information cost even for randomized, input-dependent
  choices of the map. Section 6 matches the exponent for bounded scores.
* Review uniformity in the group sizes in (3)–(4) and the passage from
  trace norm to (7). Reused the cubic bound and same-order regularization.
  Earlier information bounds concern laws of cross edges. Checked this
  map comparison and common score set against the worktree, five heads,
  two tags, three reset commits, proposition audit and five archives.
* Scratch check `053034673b64` matched all 43,008 pair coefficients in
  (3) at the linear term by exact Walsh sums for two odd triple outputs
  and a negated singleton, all odd triple truth tables and order-3 signings.
  The all-orders proof is analytic.
* The unresolved comparison is between **maxima**. The set in (L) need
  not contain any maximizer. An upper construction may use overlapping
  inputs, global selection, or bound the new maximum directly.

## 2026-12-13 — A square-root extension test at the neutral threshold

The original MO limit is OPEN. Parent main commit
`baba54536d265496047d6456661e28e3741370e2`.
[Proof for independent review](evidence/NOTE_2026-12-13_STABLE_PACKING_AND_ROUNDING.md).

* Every nondecreasing normalized step forces (1)–(2) for **every**
  order-$n$ minimizer. At some distance and deficit scale, many
  stable states remain separated even after projecting away an
  arbitrary subspace of the stated dimension. The scales must work
  before choosing the subspace. The witnesses may change.
* Equation (8) gives a sufficient test with actual sign recovery by
  partial coloring. Section 2 gives $o(\sqrt n)$ cost under explicit
  hypotheses on clustering and count growth. No proof that actual
  optimizers meet these hypotheses is available. The unconditional
  one-step upper bound remains linear.
* Section 5 shows that the obstruction is forced even after arbitrary
  small sets of edge edits on many orders, at costs approaching the
  neutral coefficient from below. Its mere presence does not imply
  oscillation. Review (7) when the subspaces change and the bound
  on how many rounding phases can charge one scale.
* Reused the September stable-state formula. The reciprocal-square
  bound counts individual states, and the nullspace argument uses a
  single subspace. Prior partial coloring discussions concerned the
  two-half construction and maximizers without positive deficits.
  Checked the worktree, five heads, two tags, three reset commits,
  proposition audit and all five indexed archives for this implication.
* Four finite checks passed in stage `9b4ce271b9a1`. The projection
  fixture there only exercised equality, so its strict-case assertion
  failed. Retained the equality case and added a nontrivial line.
  The revised projection test passed alone in stage `1593e8ab1d1d`.
  Both used one worker. These checks cover deterministic details only.
  Reproduce with `python3 -m unittest discover -s tests -p 'test_stable_packing_and_rounding.py' -v`.

## 2026-12-13 — An upward comparison from conditional spin correlations

The original MO limit is OPEN. Parent main commit
`e728b8124fc7de89547b96ef771877e1343af0b0`.
[Proof for independent review](evidence/NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md).

* For sufficiently large orders the proposed one-step bound is
  $m_{n+1}-m_n\le(549/550)n$. For $t\to\infty$ with $t=o(n)$, the
  proposed bound is $(\sqrt{2/\pi}-1/30000)n\sqrt t$. These extend
  every minimizer without changing its old edges. The neutral scale
  is $t\sqrt n$. The remaining factor $\sqrt{n/t}$ is unbounded.
* At deficit $o(n^{3/2})$ the high-scoring spins occupy at most
  $\exp(-n/135+o(n))$ of the cube. Revealing one spin at a time
  charges conditional pair correlations to the entropy loss. Use
  (8) for the finite comparison at a given shell count. Section 6
  separately bounds the number of weak local fields on each witness.
* The proof reuses the diagonal majorizer and cubic estimate.
  Section 2 includes a one-round proof of the weaker product input
  needed here, so the comparison does not rely on the pending
  adaptive Gaussian estimate. Earlier random padding counted all
  joint spins. The previous deletion theorem bounds packings from
  below. Neither supplies the upper count used here.
* Checked the working tree, five preserved heads, two tags, three
  reset commits, proposition audit and text/source in all five indexed
  campaign archives. No matching conditional entropy recursion,
  field quantile estimate or extension saving was found.
* Five finite checks passed on one worker in fresh stage
  `eedd0b7555fc`, with hashes verified before and after. Reproduce with
  `python3 -m unittest discover -s tests -p 'test_entropy_and_extension.py' -v`.
  These checks do not verify the asymptotics. Review the replacement
  law in §3, normalization of (7), and conditioning order in (8).

## 2026-12-13 — Deletion and the geometry of near-maximizers

The original MO limit is OPEN. Parent main commit
`b66961ffb9407b8272ff1f6ecfc93bcdda9eb72f`.
[Proof for independent review](evidence/NOTE_2026-12-13_DELETION_AND_PACKING.md).

* If every deletion of $t$ vertices keeps at least $(1-bt/N)F$ for
  $3/2<b<2$, the full Boolean vectors at this score include an
  exponential packing and realize all high/low patterns on linearly
  many local fields, both measured in $t$. See §1 for ranges and
  constants. Failure of either conclusion gives an actual restriction
  below the neutral normalized score by (2).
* Section 2 gives unconditional orders with these properties from
  reviewed bounds alone. With $b=1.9$ at least $N/20$ orders in
  $(N,4N]$ qualify for all large $N$, for **every** minimizer there.
  A blanket claim that the near-maximizers always cluster would
  contradict this. A downward crossing forces the same structure
  in every intermediate band. Comparing different bands remains open.
* This uses the September 5 diagonal majorizer, September 24
  hypercontractive completion estimate and a weighted version of the
  December 13 row contraction. The stable skeleton estimates concern
  one-spin stability. The new separation bound uses a controlled
  gain per flip for arbitrary moves, without claiming exact stability.
* Checked the worktree, all five preserved heads, two tags, three
  reset commits, proposition audit and source/text in the five indexed
  campaign archives. No matching deletion-to-packing or field pattern
  result was found. No signing census was run.
* Five finite checks passed in a fresh single-worker stage
  `74e01ebaec0c` with hashes verified before and after. Reproduce with
  `python3 -m unittest discover -s tests -p 'test_deletion_and_packing.py' -v`.
  These do not certify the asymptotic theorem. Review the saturation
  case in (7), the two different completions in §5 and the passage to
  a fixed set of rows in §6.

## 2026-12-13 — Numerical upper bounds from signed shuffles

The original MO limit is OPEN. Parent main commit
`473f71d3b4d5023158debac120c174bad6eedcff`.
[Proof for independent review](evidence/NOTE_2026-12-13_GAUSSIAN_SHUFFLE_BOUND.md).

* The draft gives $\limsup\alpha_n\le0.499999$. With the separate
  lower draft the proposed interval is $(0.407162113429,0.499999]$.
  For the square Gale–Berlekamp bilinear minimum it gives
  $\limsup F(n)/n^{3/2}\le0.995$. The construction depth and starting
  order are still nonexplicit. Neither draft has independent review.
* The [December 12 proof](evidence/NOTE_2026-12-12_STRICT_UPPER.md)
  already proves qualitative strictness subject to review. Reuse its
  binary tree, orbit counts, corner selection and three-group signing.
  The [November 11 calculation](evidence/NOTE_2026-11-11_RANDOM_ORTHOGONAL_MODEL_LAW.md)
  applies to a Haar model. The new proof uses actual signs. It bounds
  translated target probabilities at a level with small smoothed
  entropy error, then exploits residue constraints on eight descendants.
  The slope of (2) cancels the support dependence of the symmetric bound.
* **Duplicate check.** Checked the single worktree, all five preserved
  heads, two tags, three reset commits, proposition audit and source/text
  in the five indexed archives. No matching quantitative estimate was
  found. No signing census or family scan was run.
* Six arithmetic checks passed in a fresh stage on one CPU worker,
  with input hashes verified before and after. To reproduce, run
  `python3 -m unittest discover -s tests -p 'test_gaussian_shuffle_bound.py' -v`.
  These check only the scalar inequalities and local identities.
* **Review next.** Inspect the conditioning on the tail vector in (9),
  weak convergence without second moment convergence in Section 3.3,
  and the joint law used in (11)–(12). No comparison with arbitrary
  smaller minimizers follows. The all-future upper comparison and
  the original convergence question remain open. Registry unchanged.

## 2026-12-13 — Adaptive Gaussian rounding and deletion bounds

The original MO limit is OPEN. Parent main commit
`2bce161a4035aa4cd4ed62c2e4400c4a3bc7da57`.
[Proof for review](evidence/NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md).
Independent of the December 12 upper bound. Both await independent review.

* The new draft gives $\liminf\alpha_n\ge g>0.407162113429$.
  Each round draws fresh noise and adapts the covariance to local
  histories. In (6) the even squared weights eliminate first-order
  terms involving the extra site. Averaging signs cancels the signed
  triangle contribution. Keeping it yields (2) for actual minima.
* For $t\to\infty$, $t=o(N)$, the draft gives
  $m_N-m_{N-t}\ge(g-o(1))t^{3/2}$. For arbitrary deletions (19)
  replaces the asymptotic product coefficient $1/(9\pi)$ by
  $\mathrm B(1/2,3/4)^2/(4\pi^2)\approx0.145451$.
  Keep the September finite estimates for small orders.
* **Duplicate check.** Reuses the September 5 cubic bound and vector
  inequality, September 23 paired phases and September 24 strict
  restriction and product comparisons. Checked the worktree, all
  preserved heads, both tags, three reset commits, proposition audit
  and source/text in all five indexed campaign archives. No matching
  adaptive expansion or triangle sampling comparison was found.
* **Checks.** The integer certificate passed on 24,576 intervals.
  Five scoped tests passed, including direct density quadrature,
  conditional covariances and the triangle variance on a fixed signing.
  Separate fresh stages used one CPU worker with input hashes checked
  before and after. Reproduction commands follow.

```sh
python3 scripts/adaptive_gaussian_floor.py
python3 -m unittest discover -s tests -p 'test_adaptive_gaussian_floor.py' -v
```

**Review next.** Check the averaged remainder in (6)–(9), the order
of the grid and size limits in (12), and the rescaled error in (22).
The numerical certificate covers only (15). Growth from below on
the $t^{3/2}$ scale still allows normalized oscillations. An upper
comparison uniform in future orders would settle convergence. The
reviewed bounds and global registry are unchanged.

## 2026-12-12 — Proposed disproof of E(1) by a strict upper bound

The original MO limit is OPEN. Parent main commit `7151abc`.
[Proof for review](evidence/NOTE_2026-12-12_STRICT_UPPER.md).
Independent review pending. This supersedes the E(1) target below.

* The draft gives $\limsup\alpha_n\le 1/2-c$ for some absolute $c>0$.
  The [square-order eigenvector](evidence/PROOF_rho_eq_1.md) then
  refutes both E(1) in Theorem E and the historical gap-two bound.
  No shell hypothesis or E(2) is needed. No numerical $c$ is claimed.
* **Duplicate check.** The [November 15 consultation](https://github.com/luckyseoul/quadratic-minmax-limit/blob/25cc75f7288a410c40b35106ec6426061a0b661b/evidence/NOTE_2026-11-15_RANDOM_MATCHING_CRYSTALS.md)
  counts finite exact matches and exhibits a diagonal obstruction.
  Here two entropy bounds on full-node signed shuffles exclude near
  matches for ternary vectors. A third group removes the diagonal
  obstruction at cost $O(t^{3/2})$ against a gain of order $t$.
  Only one corner must be small, unlike the simultaneous cuts in
  [the September audit](evidence/NOTE_2026-09-02_COMPLEXIFICATION_OPPOSITE_DIAGONAL_AUDIT.md).
  Checked the worktree, main, other preserved heads, tags, September
  reset commits, proposition audit and the five indexed campaign
  archives. No family search or amplification campaign was repeated.
* **Checks.** Six tests passed in a fresh checksummed stage on one
  CPU worker. Run `python3 -m unittest discover -s tests -p 'test_strict_upper.py' -v`.
  They include the full 12-vertex cube for (11) and the row selection
  inequality. These are local checks only.
* **Review next.** Check the order of limits in (4)–(6), the
  per-subtree moment cap and the passage from (9) to (14). The strict
  bound still leaves the all-future comparison of actual minima open.
  The registry and the historical positive-route flags are unchanged.

## 2026-12-12 — Paley E(2) for every prime power and a Fourier bound for arbitrary signings

The original MO limit is OPEN. Parent main commit `a0db946`. Both
proofs below await independent review. The global registry is unchanged.

* [Paley saturation](evidence/NOTE_2026-12-12_PALEY_SATURATION.md)
  proves $1-\rho(C_{q+1})=O((\log q)^{-1/16})$ uniformly for prime
  powers $q\equiv1\bmod 4$. This gives E(2) in Theorem E, with a
  large threshold. Retire the November 11–12 off-resonance target.
  Section 3 proves the October signed tight covariance identities at
  every Paley order, even on each pair of opposite energy levels.
* [Abelian Fourier bound](evidence/NOTE_2026-12-12_ABELIAN_FOURIER_BOUND.md)
  gives a necessary condition for a fixed improvement below $1/2$
  in every abelian labeling of an arbitrary signing. In particular,
  after $o(m)$ vertex additions/deletions and $o(m^2)$ edge changes
  to an abelian conference core of order $m$, the normalized Boolean
  maximum still has liminf at least $1/2$.

**Duplicate check.** The consultation branch already has a qualitative
prime-only argument at [7063772](https://github.com/luckyseoul/quadratic-minmax-limit/commit/706377205b83e71f070016634b044211ea6aa4d6).
That note leaves an effective rate and small characteristic open.
The additive construction here avoids its equidistribution step.
The second proof uses finite Hales–Jewett and a bounded trigonometric
recursion. Checked main, the other branch heads, both tags, the three
September reset commits, the proposition audit and source/text in all
five September campaign/checkpoint archives. The checkout had one
worktree. No family search or old campaign was rerun.

**Verification.** Seven scoped tests passed with one CPU worker in a
fresh staging directory, with input checksums verified before and after.
To reproduce, run `python3 -m unittest discover -s tests -p 'test_abelian_fourier_bound.py' -v`.
They check local identities including phase aliasing over $\mathbf F_{125}$
and all energy levels at orders 10 and 14. The proofs are analytic.

**Remaining target.** No estimate places arbitrary minimizers near
these cores. E(1) remains open. A proof of convergence can still use an
all-future upper comparison of the actual minima without proving E(1).
Do not count saturation of a reference family as a new global lower bound.

## 2026-12-02: the rectangular Matrix Spencer shape stays above 1/2

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Kathuria, arXiv:2609.18914 Theorem 1.1, bounds N symmetric contractions
of size m by \(10^8\sqrt{N(1+\log(2m/N))}\) when \(m\ge N\). The
degree-two encoding has \(N=\binom{n}{2}\) diagonal matrices of size
\(2^{n-1}\). Shipped `rectangular_spencer_normalized_cap` drops the
factor \(10^8\), which only lowers the cap, and divides by \(n^{3/2}\).
On orders \(32,64,\ldots,4096\) the cap is strictly increasing, every
term is above \(1/2\), and every term is below both \(\sqrt{\log 2/2}\)
and the Chernoff constant \(\sqrt{\log 2}\). The remaining gap under
\(\sqrt{\log 2/2}\) at the last order is smaller than that order's
excess over \(1/2\). The shape tends to \(\sqrt{\log 2/2}>1/2\), so
constant 1 is already weaker than the conference cap. The same numeral
is the sign-change of the independent-skew first moment; this cap is
the discrepancy shape, not that moment. It is not the square-root
dimension radius and not the Akbas--Sra factor \((1+\log)^2\). It does
not decide \(\lim\alpha_n\). `tests/test_rectangular_spencer_normalized_cap.py`.

## 2026-11-15: random-matching Hadamard matrices lose their crystals; the flat symmetric gadget keeps them

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`. Draft; independent review pending. Parent
checkpoint: `7063772`. Not an amplification route: no bound on `m_N` from
`m_n` is claimed, and no gadget family was scanned (09-13 instruction).

**Object.** The bilinear twin of the MO constant. For a Hadamard matrix `H`,
`max x^T H y <= N^(3/2)`, with equality iff some `y` has a flat image (a
crystal; for Sylvester, the bent functions). Whether the Gale-Berlekamp
minimum is `(1+o(1)) N^(3/2)` is open (arXiv:2412.16994, section 5.3).
Ensemble: `H_2N = [[A, PB], [A, -PB]]`, `A`, `B` iid, `P` a uniform
permutation; Sylvester is the member with `P = I`.

**Proved / exact** (`evidence/NOTE_2026-11-15_RANDOM_MATCHING_CRYSTALS.md`).

- Proposition 1: exact first-moment recursion over image types, in
  rationals; it matches exhaustive enumeration of the ensemble at orders 4
  and 8.
- Expected crystals: `8`, `896/5`, `17.534...`, `1.3802555e-19` at
  `N = 4, 16, 64, 256`. The Sylvester member has 8, 896, 5425430528 and about
  `2^106` (bent-function counts, OEIS A004491).
- Corollary 2: `P(max x^T H_256 y = 256^(3/2)) <= 1.381e-19`.
- Lemma 3 (identity): a near-crystal at `2N` with defect `delta` is a pair of
  near-half-flat children with near-complementary supports, `l2` defect
  exactly `4 delta N`.
- Proposition 4 (quadrupling identity): for
  `Q = [[A,A,B,B],[A,A,-B,-B],[B^T,-B^T,D,-D],[B^T,-B^T,-D,D]]`,
  `x^T Q x = 4[p^T A p + s'^T D s' + 2 p'^T B s]`, and `Q^2 = 4qI` for
  symmetric Hadamard `A, D` and every row permutation of Hadamard `B`.
  Removing the diagonal changes the operator norm by at most one.
- Corollary 5 (inheritance): crystals of `A` and `D` lift to `Q(A, D, PB)`
  for every `P`. The flat symmetric gadget cannot lose crystals.

**Observed, not bounds.** Monte Carlo agrees with the recursion at orders 16,
32 and 64 (order-64 crystal counts heavy-tailed: 89.9% of 2000 samples have
none). The recursion `[[S, H], [H^T, S']]` without the gadget is a signing at
every order `2^k` but not flat (`lambda_max / sqrt(n-1) = 1.74`, fourth
moment `1.667`, the free-CLT value `5/3`, at `n = 2048`); explicit states give
`Phi(S)/n^(3/2) >= 0.648` on the sampled signings at `n = 64, 128, 256`.

**Reading.** E(1) needs every flat signing to be asymptotically crystalline.
The bilinear form of that fails for exact crystals once symmetry is removed;
the flat symmetric gadget carries crystals up without cooperation. Conjecture
G (bilinear): `max x^T H_N y <= (sqrt(15)/4 + o(1)) N^(3/2)` w.h.p. in the
ensemble. For the MO limit the open question is rigidity, not more data.

**Next unresolved target.** (1) Near-crystal first moment for the ensemble,
`E #{y : |H_N y|_1 >= (1 - delta) N^(3/2)} -> 0` for one `delta > 0`; this
would answer the section 5.3 question negatively along `N = 2^k`. (2) A flat
or nearly flat symmetric family whose top-level crystals need two halves to
agree through a random permutation, or a proof that symmetric flatness
excludes it.

Files: the note; `evidence/random_matching_20261115/` (`exact_counts.json`,
`monte_carlo.json`, `symmetric_checks.json`, `naive_recursion.json`);
`scripts/random_matching/`; `tests/test_random_matching_note.py` (13 tests,
pass). Order 1024 (`crystals.py 5`) did not finish in 25 minutes on 2 cores.

## 2026-11-13: Paley phase model; rho -> 1 along all prime Paley orders (modulo one citation review); Phi(Mathon C46) = 147

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`. Draft; independent review pending. Parent
checkpoint: `076b8c4`.

**Proved** (`evidence/NOTE_2026-11-13_PALEY_PHASE_MODEL.md`, sections 1-2).
In the coordinates `z_s = x(g^s)` on `GF(q)*` the Paley form is

    sum chi(g^s - g^t) z_s z_t = (q-1) sum_k J_k zhat(k) zhat(M-k),   M = (q-1)/2,

with `J_k = J(chi, psi^k)` Jacobi sums, `|J_k| = sqrt(q)` for `k != 0, M`,
`J_0 = J_M = -1` and `J_{M-k} = J_k`:
frequency `k` couples only to `M-k`, through one phase `phi_k = arg J_k`.

- *Theorem R (exact).* For the square wave of frequency `k` and shift `delta`
  (state written out in the note), with `M' = M/gcd(k,M)`, `k' = k/gcd(k,M)`:

      Q = 1 + (q-1) sqrt(q)/2 * (4/M'^2) sum_{m odd < M'}
              sin(phi_{mk}) sin(pi m (2 delta + k')/M') / sin^2(pi m/M').

  Checked against exact integers, including even `k` and `gcd > 1`.
- *Corollary R2.* If the phases at `k, 3k, ..., (2r-1)k` are within the stated
  tolerance `eta` of `-+pi/2` with alternating signs, then
  `rho >= 1 - eta - 4/(pi^2 r) - 2 pi^2 r^2/M'^2`.
- The quartic states of 11-11 and 11-12 are the one self-paired frequency
  `k = M/2`.

**Proved modulo review of one citation** (section 3). *Theorem S:*
`Phi(C_{q+1}) / S -> 1` as `q -> infinity` through primes `q = 1 (mod 4)`.
The proof is Corollary R2 plus joint equidistribution of
`(phi_k, phi_3k, ..., phi_(2r-1)k)` over odd `k`, taken from Theorem 4 of
A. Rojas-León, *Equidistribution and independence of Gauss sums*,
arXiv:2207.12439v3. The linear-independence hypothesis of that theorem is
verified in the note. The application was made from the statement of the
theorem, not its proof.

**Consequences.**

- E(2) of `solution.md` on prime orders, with `rho_* = 1`.
- The "uniform bound off resonance" target of the 11-11 and 11-12 entries is
  withdrawn: no set of primes has one. A dated update is in the 11-11 note.
- No Paley matrix of prime order can certify a constant below 1/2. E(1) and
  every lower bound on `m_n` are untouched.
- Heuristic only: the mechanism needs a flat spectrum and a cyclic symmetry
  of order comparable to `n`. Candidates for a constant below 1/2 should have
  no such symmetry.

**Certificates** (`evidence/phase_model_20261113/`). Best square-wave state per
prime, exact integer `Q`: `rho` = 0.853 (101), 0.909 (1009), 0.944 (10009),
0.9615 (100049), 0.9653 (1000033). Not maxima: 437 against the exact 501 at
`q = 101`. Counts of frequencies with `r` aligned harmonics match the Haar
prediction (436 against 435.4 for `r = 3`, tolerance 0.3, `q = 500009`);
22 mixed Weyl sums times `sqrt(q)` are at most 7.0.

**Exact at order 46.** The parity ceiling with the row identity gives
`Phi(C) <= 147` for every symmetric conference matrix of order 46 (one
admissible field pattern `{3:10, 7:33, 11:3}`). Mathon's matrix attains it
(six descendants with matching 4-clique profiles, consistent with one
switching class). So
`m_46 <= 147`, `alpha_46 <= 0.4712`. First exact value on file for a
non-Paley conference matrix.

**Operational.** `phase_lib.exact_Q` evaluates the Paley conference form in
exact integers at `q = 10^6` in about 12 seconds on one core (Kronecker
substitution), so witnesses at that size need no floating-point trust.

**Next unresolved target.** (1) Review items (i)-(iii) under Theorem S.
(2) The order-50 test: a conference matrix of order 50 with no Boolean `+-7`
eigenvector has `Phi <= 167 < 169` by Prop 15.762. Nets, Pasechnik and
two-block group-developed matrices are all regularizable. E. Spence's file
`conf2graph.50` (known regular two-graphs on 50 vertices) decides it but is
served as binary and was not readable from the session; it needs to be added
to the repository by hand. (3) Rate in Theorem S; not attempted.

**For the reviewer.** (1) The proof of Theorem R (half a page).
(2) `python3 scripts/phase_model/verify.py` (seconds). (3) The hypothesis check
in section 3 against arXiv:2207.12439v3, Theorem 1 and Theorem 4. (4) The scan
regenerates in about five minutes on one core.

Files: `evidence/NOTE_2026-11-13_PALEY_PHASE_MODEL.md`;
`evidence/phase_model_20261113/` (identities, scan, mathon46);
`scripts/phase_model/` (phase_lib, verify, scan, README);
`tests/test_paley_phase_model_note.py` (27 tests, pass). The three failures in
`tests/test_corrected_proof_ledger_parity.py` predate this branch and are
unchanged.

## 2026-11-12: a vanishing n/log n window does not force convergence

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The scalar sequence in `scripts/scalar_axiom_full_gap.py` obeys
monotonicity and the step ceiling and has ends \(1/\pi\) and \(1/2\).
Its alpha change across a window of length \(\lfloor n/\log n\rfloor\)
tends to 0: shipped `long_window_drift` on orders \(10^3,10^4,10^5,10^6\)
is strictly decreasing, and the last drift is under one twentieth of the
fixed gap \(1/2-1/\pi\). A modulus that vanishes on windows that long
is still compatible with the whole sandwich oscillating. It is not an
existence proof. `tests/test_scalar_axiom_full_gap.py`.

## 2026-11-12: the reverse-information slack grows like sqrt(n)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The exact same-center reverse-information identity adds
\(\binom{n}{2}(\log\cosh(k\beta)-k\log\cosh\beta)\) to \(k\) times the
shallow budget. The per-edge factor is positive and tends to
\((k-1)\log 2\), so it does not tend to 0. Shipped
`bsc_reverse_normalized_slack` divides the slack by \(n^{3/2}\). At
\(k=2\) and \(\beta=1\), orders 32, 128, 512, 2048 give a strictly
increasing sequence, the last term is more than twice the first, and
every term exceeds the sandwich diameter \(1/2-1/\pi\). The identity
is already synchronized, so the obstruction is the slack itself, not a
missing identification. It does not supply a vanishing all-future
error. `tests/test_bsc_reverse_normalized_slack.py`.

## 2026-11-12: Matrix Spencer on the projective encoding is exponential

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The degree-two Walsh encoding writes \(m_n\) as the minimum operator norm
of a signed sum of \(\binom{n}{2}\) diagonal matrices of size \(2^{n-1}\).
Matrix Spencer, applied in that dimension, returns a radius
\(2^{(n-1)/2}\) once the implied constant is taken to be 1. Shipped
`matrix_spencer_encoding_radius`. Divided by the conference scale
\(\tfrac12 n\sqrt{n-1}\), the ratio on orders 10, 14, 18, 22 strictly
increases and the last exceeds ten times the first. An exponential upper
bound does not place \(\alpha_n\) inside the sandwich, so this encoding
does not decide the limit. The hereditary form of the same encoding was
already recorded and is not reused here.
`tests/test_matrix_spencer_encoding_radius.py`.

## 2026-11-12: the fourth-moment cap on alpha vanishes

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

For every Seidel matrix, \(\sum\lambda_i^2=n(n-1)\) and \(|\lambda_i|\le n-1\),
so \(\operatorname{tr}(A^4)\le n(n-1)^3\). The cube fourth moment is an
affine function of that trace, and the resulting lower bound on \(\Phi\)
is at most order \(n\). Shipped `fourth_moment_normalized_cap` divides
the safe upper bound by \(n^{3/2}\). On orders 64, 256, 1024, 4096 the
cap decreases and the last term is under one fifth of the first, and
every term sits under the sandwich diameter \(1/2-1/\pi\). Conference
matrices uniquely minimise the fourth moment, but that uniqueness does
not force \(\alpha_n\) onto one cluster point.
`tests/test_fourth_moment_normalized_cap.py`.

## 2026-11-12: the step ceiling is already order 1 on a sqrt(n) window

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

CORE §2 gives \(m_{k+1}-m_k\le k-2\) for \(k\ge5\). Summing and dropping
the nonpositive change in \(m_n/n^{3/2}\) produces
\(\alpha_{n+t}-\alpha_n\le\bigl(t(n-2)+t(t-1)/2\bigr)/(n+t)^{3/2}\).
Shipped `step_ceiling_alpha_modulus`. At \(t=\lfloor\sqrt n\rfloor\) the
bound is already above the sandwich diameter \(1/2-1/\pi\) and climbs
toward 1. At \(t=n\) it grows. The one-sided all-future comparison needs
a modulus that tends to 0 for every \(t\ge1\). The step ceiling does not
supply that modulus. `tests/test_step_ceiling_alpha_modulus.py`.

## 2026-11-12 — Paley-core lifts, Phi(C198) = 1373 and windows below 1000

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`. Draft; independent review pending. Parent
checkpoint: `581b955`.

**Proved** (`evidence/NOTE_2026-11-12_QUARTIC_RESONANCE.md`, sections 1-3).
`m` prime, `m = a^2 + b^2 = 1 (mod 4)`, `a` even; `psi` the quartic character;
the *square wave* is `+1` on two consecutive quartic classes of `GF(m)*` and
`-1` on the other two. One Jacobi sum `J(chi, psi)` (`|Re J| = b`,
`|Im J| = a`) evaluates every form on these states.

- *Theorem L (lifts).* Both coherent lifts `K_+-(Q_m)` of the Paley core have
  a square-wave pair `(u, v)` with `|Q_K| = (m-1)(a+b) + 1`. If `2m - 1 = p^2`
  then `a + b = p`, so

      Phi(K_+-(Q_m)) >= m p - (p-1).

  This is the inequality left open in D9 of
  `NOTE_2026-09-19_SUPERLEVEL_DISCRETE_DERIVATIVE.md`, in the direction that
  matters for `gamma_p`. Where a Paley reference of order `p²+1` exists
  it has value `mp`. These candidates undercut that reference by at most
  `(p-1)/n^(3/2)` after normalization. This leaves the minimum's gap open.
  The December 14 addition to §3 gives a proof for prime powers
  `m=(p²+1)/2` using primitivity of the Jacobi sum, pending review.
  Equality at `p = 3, 5, 7` (13, 61, 169 on
  file; the `GF(25)` state evaluates to 169 for both signs). Checked exactly
  for all 59 primes `m < 700`, both signs; lift state values at orders 82,
  122, 226, 362: 361, 661, 1681, 3421.
- *Theorem Q (Paley).* `Phi(C_{q+1}) >= (q-1) a / 2 + 1`. With Theorem 4 of the
  parity-ceiling note, `rho >= max(cos w, sin w) - O(1/q)`, `tan w = a/b`.

**Exact.** `Phi(C198) = 1373` (`q = 197 = 14^2 + 1`): Theorem Q meets the
parity ceiling. Ten exact Paley values are now on file at prime `q`:
5, 13, 17, 29, 37, 41, 53, 61, 101, 197.

**Windows.** `evidence/quartic_resonance_20261112/windows.json` has rigorous
`L <= Phi(C_{q+1}) <= U` for all 80 primes `q = 1 (mod 4)` below 1000. `L` is
the best candidate from the inspected subgroups with at most 26 orbits
(both tori and sampled A4, S4, A5 generators), each inspected quotient
maximised exactly; `U` is the parity ceiling. Narrow
windows: `173: [1131, 1133]`, `229: [1725, 1731]`, `257: [2049, 2055]`,
`293: [2499, 2509]`, `401: [4001, 4009]`, `577: [6913, 6921]`,
`677: [8789, 8797]`. Certified `L/S >= 0.97` at 28 of 80 primes. A wide window
does not imply a gap. The December 14 [addendum](evidence/quartic_resonance_20261112/window_witnesses.json)
completes all 80 lower witnesses, preserving the original 74 vectors.

**Operational.** Full-cube annealing on the order-122 lift stops at 645 and
never finds the 661 state; the 10-orbit quotient finds it at once. Do not read
an annealing shortfall on a lift or a Paley matrix as an undercut. Use orbit
quotients (`scripts/parity_ceiling/sym.py`, `windows.py`).

**Retired.** Exhaustive or annealed evaluation of Paley-core lifts at orders
82, 122, ... as a route to a permanent same-order gap at crystalline orders
with prime core: the undercut is at most `p - 1` there by theorem. Other
orders and lifts of other blocks are not covered by that theorem; the
standing no-retread instructions still apply.

**Subsequent work.** The November 13 phase model and December 12
prime-power saturation argument retire the uniform off-resonance target.

**For the reviewer.** (1) The Lemma `Q g_alpha = g_{conj(alpha J)}` and the
two short proofs. (2) `python3 scripts/parity_ceiling/quartic.py 1000`
(seconds). (3) The order-198 hand argument in section 4. (4) The windows
table regenerates in about 25 minutes on two cores.

Files: `evidence/NOTE_2026-11-12_QUARTIC_RESONANCE.md`;
`evidence/quartic_resonance_20261112/` (quartic, windows, lift_search);
`scripts/parity_ceiling/{quartic,windows}.py`;
`tests/test_quartic_resonance_note.py`.

## 2026-11-11: conference parity ceiling; Phi(C54) = 189, Phi(C102) = 501, Phi(C62) = 229; no uniform Paley gap

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`. Draft; independent review pending. Parent
checkpoint: `e6ab7bd`.

**Proved** (`evidence/NOTE_2026-11-11_CONFERENCE_PARITY_CEILING.md`, sections 1, 2, 4):

- *Parity lemma, all orders.* For every symmetric conference matrix `C` of
  order `n = q+1` and Boolean `x`, the local fields `h_i = x_i (Cx)_i` are all
  congruent mod 4. This is Proposition 15.762's switched degree-parity lemma;
  its proof needs `4 | n-2`, not `8 | n-2`.
- *Ceiling.* With `sum h_i^2 = q n`: `Phi(C) <= max_r min_{kappa = r (4)}
  n (q + kappa^2 - 4) / (4 kappa)`, sharpened by integrality of
  `(sum t, sum t^2)` for `h = c + 4t` and by the row identity `D h = q 1`.
  It holds for every symmetric conference matrix of that order and satisfies
  `1 - ceiling/S = O(1/q)`, so it cannot give a fixed gap.
- *Torus witness.* For prime `q = a^2 + b^2`, `b` odd, an explicit state has
  `x^T C x = (q+1) b` with fields in `{b-a, b+a}`. So
  `rho(C_{q+1}) >= b / sqrt(q)`. Checked exactly on all 80 primes
  `q = 1 (mod 4)` below 1000.

**Exact values** (section 3):

    order   spectral   ceiling   Phi(Paley)
     42      134.47      129       129     (now also without the 2^41 run)
     54      196.56      189       189     NEW: closes {189,191,193,195} below
     62      242.12      235       229     NEW: first Paley off its ceiling
    102      512.54      501       501     NEW

At every Paley order up to 54 the Paley value IS the ceiling; that is why the
Haar band of the ROM law failed there. Orders 54 and 102 are three-line
arithmetic plus a witness. Order 62: admissible values from the top are
`235, 229, ...` (231 and 233 are inadmissible); the six field patterns at 235
are excluded by `scripts/parity_ceiling/defect.c`, a search over sparse defect
vectors `e = (Cx - 7x)/4` (supports 12 and 15) instead of `2^61` states:
224,280 + 520,107,727 nodes, 0 solutions. The solver agrees with brute force
on all 245 admissible patterns at orders 14 and 18. Independent support: every
state with a nontrivial stabiliser in `PSL(2,61)` has `|Q| <= 229` (exact
quotients), and 1,030,000 annealing restarts stop at 229.

Explicit upper bounds (draft, per order): `m_54 <= 189`, `m_62 <= 229`
(`229 / 62^1.5 = 0.4691`), `m_102 <= 501`; from the ceiling alone
`m_74 <= 305`, `m_90 <= 417`, `m_98 <= 473`, `m_110 <= 565`, `m_114 <= 599`.

**Retired / retracted.**

- The 08-29 target "`rho <= 1 - eta` uniformly on the ratio-dense prime
  subfamily" is false for the full prime Paley family: `Phi(C174) >= 1131`
  (`rho >= 0.9884`), and by Hecke equidistribution `limsup rho = 1`.
- Statement (U) of the ROM note, in its prime-Paley form, is false (11 of the
  80 primes below 1000 exceed `sqrt(15)/4`; first at `q = 173`). A correction
  line was added to that note.

**Witnesses only** (not exact): `Phi(C74) >= 297` (ceiling 305),
`Phi(C90) >= 401` (417), `Phi(C98) >= 457` (473), `Phi(C110) >= 555` (565),
`Phi(C114) >= 591` (599). The best states at 62, 74, 90, 98 have stabilisers
of order 6, 2, 2, 2; the ceiling orders have stabilisers of order 14 to 60.
Annealing is not a certificate at larger orders: at `q = 173` it stops at 1085
and never finds the torus state.

**Next unresolved target.** A uniform gap off resonance: for some explicit
ratio-dense set of primes, every `+-1` sequence `f` of length `q` has
`M_N(f) + (sum f -+ sqrt q)^2 / 2 >= eta q^2`, where `M_N` is the Fourier mass
on the nonsquares (section 6 gives the exact identity
`S - Q = (M_N + (s - x_inf sqrt q)^2 / 2) / sqrt q`). That would give
`limsup alpha_n < 1/2`. Theorem 4 says the set must avoid small `a/b`, and
the order-102 and order-114 states say it must avoid the sporadic
large-stabiliser cases. Order 62 is the base case on file.

Not a substitute for that: more annealing, or enumerating `C74`. `Phi(C74)`
is in `{297, 303, 305}` with 26 patterns to exclude; `defect` does not finish
those (loose supports of 14 to 26) and a faster solver would only add one
more finite point.

**For the reviewer.** (1) Lemma 1 and Theorem 2 are a page; check the
`(mod 4)` step and the equality case. (2) `defect.c`: the reduction
`(C + c) e = m x` and the three symmetry pins (inf, 0, then 1 or the least
nonsquare). (3) Re-run the three order-62 commands in
`scripts/parity_ceiling/README.md` on soulkiller (minutes). (4) The
Momihara-Suda statements were read from the arXiv listing and a machine
summary, not line by line.

Files: `evidence/NOTE_2026-11-11_CONFERENCE_PARITY_CEILING.md`;
`evidence/parity_ceiling_20261111/` (ceilings, torus, witnesses,
small_maximisers, symmetric_states, stabilisers, c62_exclusion);
`scripts/parity_ceiling/`; `tests/test_parity_ceiling_note.py` (9 tests, pass).

## 2026-11-11: order-50 minus-I lift is 169; both signs exhausted

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The order-50 coherent lift `K = [[B, B+dI],[B+dI, -B]]` of the campaign's
`B25` now has exact values on both signs over the full `2^49` cube:

    d = +1 :  Phi = 169   (8311 s, September receipt)
    d = -1 :  Phi = 169   (8246 s, this run)

Both runs reached `1/1` completion on the same source (md5
`4877cb1cb3ed29b09e91d1dcab1372fd`) and the same tiling. Prediction 4 of the
ROM law ("some signing of order 50 has `Phi <= 167`") is therefore not met by
this family: it is exhausted at 169, six above Paley `C50` (175) and two above
the prediction.

Receipt: `evidence/k50_lift_20261111/minus_i_result.json`; note:
`evidence/NOTE_2026-11-11_K50_MINUS_I.md`.

## 2026-11-11: Phi(C54) >= 189 refutes the law's order-54 prediction

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Paley `C54` (q = 53; `C C^T = 53 I` checked exactly) has an explicit Boolean
state with `(1/2) x^T C54 x = 189`, verified in exact integer arithmetic
(bitmask `10774371055909017`). Hence `189 <= Phi(C54) <= 196`; the halved form
is a sum of 1431 terms of `+-1`, so `Phi(C54)` is odd and lies in
`{189, 191, 193, 195}`. The law predicted 187 or 185, and its own Haar mean
was 188.5, so the prediction is refuted at the central estimate, not just at
the parity step.

Lower bound only: 2 signs x 16 rounds x 131072 restarts plus 12 kick rounds
found 189 immediately and never improved it. Closing the remaining three
candidates needs an exact `2^53` enumeration (~29 core-days) or a
branch-and-bound; neither was run.

Tool: `scripts/rom_law/c54_search.py`. Receipt:
`evidence/c54_20261111/witness.json`. Note:
`evidence/NOTE_2026-11-11_C54_LOWER_BOUND.md`.

## 2026-11-11: order-36 lift plateau at 108 is a matching-frustration cost

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The coherent lift `K0 = [[A,A],[A,-A]]` of a Paley source has zeros in its
cross-block diagonal (they are the diagonal of `A`), so it is a relaxation,
not a signing. Exact full-cube values:

     q   order   Phi(K0)   Phi(B=A+-I)   relax attained
     5    12      18          18          yes
     13   28      70          70          yes
     17   36     102         108          NO

At order 36 the relax value 102 is exactly what the ROM law predicted, but
no completion reaches it: the 204 distinct matching patterns at the relax
maximum are not co-orientable, the extremal set alone forces 106, and the
wave-6 exhaustion of all `2^18` diagonals (32 sources, 8,388,608
completions) gives 108. So the 108 plateau is the price of the sign alphabet
on 18 entries, not a search failure. Prediction 2 (`Phi <= 104` at order 36)
remains open and would have to come from outside this family.

Tool: `scripts/rom_law/lift_frustration.py`. Receipt:
`evidence/coherent_lift_frustration_20261111/result.json`. Note:
`evidence/NOTE_2026-11-11_COHERENT_LIFT_FRUSTRATION.md`.

## 2026-11-11: Phi(C42) = 129 falsifies the random-orthogonal law's first prediction

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The 2026-11-11 random-orthogonal-model law predicted
`Phi(C42) in {127, 125}` and stated that `Phi(C42) >= 129` would count
against it. The full `2^41` projective cube now gives exactly
**`Phi(C42) = 129`** (`x^T C42 x = +-258`). An explicit state
(bitmask `67778113536`, 18 negative spins, `x_41 = +1`) has
`x^T C42 x = 258` in exact integer arithmetic, so the falsification does
not rest on the enumeration; the enumeration shows no larger value and
attainment on both signs. In alpha units the miss is small
(`129/42^(3/2) = 0.47393`, Haar-law value about `0.4736`): the magnitude
survives, the parity-step prediction does not.

Harness: sharded Gray-code walker `scripts/rom_law/gs2s.c` (prefix-fixed
slices of the branch's `gs2.c`), 4096 shards x `2^29`, 88 threads, 567 s;
validated end-to-end against C14 = 21, C18 = 33 and C38 = 109 (256 shards,
37 s). Branch builder equals the repo builder at q = 13, 41.

Receipt: `evidence/rom_law_20261111/c42_result.json`; note:
`evidence/NOTE_2026-11-11_C42_FALSIFIES_ROM_LAW.md`. The remaining
predictions of the law are untouched; do not cite the law as a theorem or
the C42 value as a bound on `m_42`.

## 2026-11-11: flat-order minima sit on the random orthogonal model

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Fable 5.2 (`claude-fable-5-2`) was asked for a route outside the list.
It did not prove convergence and it did not bound \(m_N\) by \(m_n\).
What it recorded is a comparison that is not in the September audits:
the exact minima and records at flat-spectrum orders against exhaustive
ground states of Haar-conjugated flat spectra
\(J=O\,\mathrm{diag}(\pm1)\,O^T\), the random orthogonal model of
Marinari, Parisi and Ritort. At orders 6, 8, 10, 12, 14, 16, 18, 20, 24,
26, 28, 30 and 38 the value on file equals the Haar mean times the
spectral ceiling \(S_n\), rounded down to the admissible parity, or one
parity step lower. Every gap lies in \([0,2.7]\) and does not grow with
\(n\). Table, Haar means and receipts:
`evidence/NOTE_2026-11-11_RANDOM_ORTHOGONAL_MODEL_LAW.md`,
`evidence/rom_law_20261111/`, `scripts/rom_law/`,
`tests/test_rom_law_note.py`.

Proved in the note: a first-moment lemma capping the Haar model at
\(\sqrt{15}/8=0.48412\ldots\) in \(\alpha\) units, and the vector
inequality \(V^+(A)V^-(A)\ge n^2(n-1)/4\) over the elliptope, with
equality at conference matrices and at the all-negative signing. The
lemma is about Haar conjugates, which are not sign matrices. The
inequality is vector-side, and its Boolean analogue fails at order 10
(\(13^2<225\)). Neither is a cross-order bound. Do not record the law as
a theorem, do not cite the table as a bound on any \(m_n\), and do not
open a branch from the vector inequality.

New exact evaluations, CPU, full projective cube: the trace-zero
Hadamard lift \([[C,C-I],[C-I,-C]]\) of \(C_{18}\) has
\(\Phi=108=S_{36}\) with both signs attained, \(C_{38}\) minus two
points has \(\Phi=108\), and the same lift of \(C_{14}\) has
\(\Phi=70\). So `m_36<=108` is unchanged and the order-36 lift is
crystalline, like \(C_{10}\) and \(C_{26}\). These two order-36 numbers
were single discriminators for the note's prediction 2. They are not a
reopening of the Hadamard route.

GPU suggestion. One job, with the answer written down first. Evaluate
\(\Phi(C_{42})\), \(q=41\), over the \(2^{41}\) projective states with
the complete-cube kernel of
`evidence/NOTE_2026-09-12_CONFERENCE_EVALUATIONS.md`, on the V100, and
replay on NUKA as was done for \(C_{38}\). The implication under test is
the law, not the limit. The law predicts 127 or 125 against the spectral
value 134.47; the Haar mean at order 42 is 0.9585 by annealing, so the
product is 128.9. The \(C_{38}\) timings, 1243 s on the V100 and 1178 s
on the RX 9070 XT, scale by \(2^4(42/38)^2\) to about six and a half
hours per host. All energies are odd integers of size at most 861, so
the float32 path stays exact. `scripts/rom_law/paley.py` builds the
matrix for prime \(q\) and reproduces \(C_{14}\to21\) and
\(C_{18}\to33\). Reading of the outcome:

- 127 or 125: the law survives one more order and `m_42` gets an
  explicit bound. Record it and stop.
- 129 or more: the law is dead. Record that and stop.
- 123 or less: sign matrices beat the Haar model by a growing margin and
  \(\sqrt{15}/8\) is too high as a candidate value. Record that and stop.

No outcome settles the limit, and one hit does not license other \(q\).
If the 13 September correction is read as covering this evaluation, skip
it; nothing else in this entry depends on it.

Only if a GPU is then idle: order 36, where the law expects a signing at
104 or below, most likely 102. This is a search, so fix the budget
before starting. Do not seed it from the Hadamard lift; no single-edge
move leaves its maximiser set. A capped search that floors at 106 or 108
is evidence against the law and should be recorded as such.

The live target is unchanged: an all-future upper comparison for the
actual minima, or an equivalent cross-order construction.

## 2026-11-10: Fable's "novel" routes are September objects

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Asked for approaches outside the known list, Fable 5.2 named three.
Two are already in the 2 September audits. The polar convexification is
the Boolean Sidon constant of
`evidence/NOTE_2026-09-02_ORIGINAL_MO_L1_INFLUENCE_CALCULUS.md`: Sidon
theory gives the power \(n^{3/2}\) and does not give a cross-order law.
The two-temperature regularization is the critical-pressure sandwich (1)--(2)
of `evidence/NOTE_2026-09-02_THERMODYNAMIC_INTERPOLATION_GATE.md`. The
weighted homotopy is not that blow-up; it is the same shape as the exact
optimized-path identity in
`evidence/NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md`,
whose own heading says it is not a cross-order bound. Do not open a
branch from this consult.

## 2026-11-10: Fable's ray writeup duplicates the September blow-up

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Fable 5.2 was asked to prove
\(m_{qn}\le q^{3/2}m_n+C n^{3/2-\delta}\). The writeup it returned is
not a new bound. The factor \(q^2\), the endpoint maximization of
\(Q_A(s)\), and the matching lower estimate are equation (9) of
`evidence/NOTE_2026-09-02_SHARP_INFLUENCE_TENSORIZATION_AUDIT.md`
(2 September 2026), already logged on 21 October under lexicographic
blow-up. Section 6 of that note is the balanced-tensor obstruction,
including the fixed \(\sqrt2\) loss. Do not cite the 10 November
writeup as a source. The sharp \(q^{3/2}\) inequality stays unproved.

## 2026-11-10: Fable blocks the power-saving ray bound

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The submitted claim was: there exist \(C,\delta>0\) and \(n_0\) such that
for every \(n\ge n_0\) and both \(q=2,3\),
\(m_{qn}\le q^{3/2}m_n+C n^{3/2-\delta}\). Any signing of order \(qn\) is
allowed. The comma in the source was read as one error term.

Claude Fable 5.2 (`claude-fable-5-2`, effort max) `math_review` returned
BLOCK, confidence 0.9, `caller_action` `branch_only_on_this_block`. The
payload contained no proof. Fable neither proved nor refuted the
inequality. The gap it named is a lifting lemma: a Seidel signing \(B\) of
order \(qn\) with \(\Phi(B)\le q^{3/2}\Phi(A)+C n^{3/2-\delta}\). Routes
it checked and rejected at the leading constant were the \(J_q\) blow-up
(leading factor \(q^2\), not \(q^{3/2}\)), the block signing
\([[A,A],[A,-A]]\) (it got \(6\Phi(A)\), not \(2\sqrt2\Phi(A)\)), a
\(3\times3\) core whose spectral norm is at least \(2\) rather than
\(\sqrt3\), and a cross-block triangle inequality whose cost sits above
the room under \(q^{3/2}\). Do not record the inequality as a theorem.
It remains the two-ray input to Proposition 6.3 with
\(\eta(n)=O(n^{-\delta})\), still unproved. Do not open a new attack
from this BLOCK beyond that already-open hypothesis.

## 2026-11-07: mixed-center BSC accounting; original limit OPEN

The November 4 L1 principal-restriction theorem is a genuine new constraint
on low-loss restrictions, but it bounds the loss from BELOW. It does not
prove the all-future UPPER comparison for actual minima. The November 4
BSC bridges are exact for their stipulated kernels but still lack an
identification with the source MOP-DINF-CLOSURE factors.

`evidence/NOTE_2026-11-07_MIXED_CENTER_BSC_ACCOUNTING.md` proves the
exact mixed-center, mixed-temperature reverse-BSC budget margin
`|E| Gamma - 2 sum_e w_e y_e z_e`, with weighted-majority center z.
Uniform-in-output recovery holds iff `2W <= |E| Gamma`. Its matching
forward-surprisal penalty is `|E|s+2W` in the worst output. This relaxes
exact same-center synchronization within the BSC algebra and quantifies
the missing compatibility assumption; it does NOT yet supply a signing
construction or the original all-future normalized upper comparison.
No entry was made in `src/original_mo_status.py`.

Do not restart retired Hadamard/Paley family scans, autopilot,
unchanged finite campaigns, generic doubling, random padding, or one-step
chaining. The remaining live target is still an all-future upper comparison
for the actual minima (or a genuinely equivalent cross-order construction).

## 2026-11-04: one-sided all-future criterion

The original MO limit is still OPEN. Nothing in this entry is a completion proof and nothing was entered in `src/original_mo_status.py`.

A weaker sufficient condition than the previously targeted two-sided modulus is enough for convergence. Define
`alpha_n = m_n / n^(3/2)`, `L_- = liminf alpha_n`, and `L_+ = limsup alpha_n`.
If there exists `epsilon_n -> 0` such that, for every sufficiently large `n`,
`alpha_m <= alpha_n + epsilon_n` uniformly for all `m >= n`, then `alpha_n` converges.

Proof: choose `n_j` with `alpha_{n_j} -> L_-`. The uniform one-sided bound gives
`sup_{m >= n_j} alpha_m <= alpha_{n_j} + epsilon_{n_j}`. Letting `j -> infinity`
yields `L_+ <= L_-`; since always `L_- <= L_+`, equality follows.

This reduces the convergence target from a two-sided all-future modulus
`|alpha_m-alpha_n| <= omega(n)` to the one-sided upper comparison above.
The existing monotonicity/restriction facts do not establish this direction:
`m_n <= m_m` for `m >= n` only yields the lower comparison
`alpha_m >= alpha_n (n/m)^(3/2)`.
No unconditional one-sided upper comparison is proved here.

Next serious attack: obtain an all-future upper comparison for actual minima,
or an equivalent cross-order construction whose normalized error tends to zero.
Do not count adjacent-step control alone as sufficient unless its errors have a
summable tail strong enough to imply the uniform all-future bound.

## 2026-10-23: modulus consult, do not branch

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

OpenAI `deep_review` on `gpt-6.1-sol` at effort `ultra`, no subprocess
timer, returned PASS, confidence 0.98, `caller_action` `do_not_branch`.
Findings, open questions, and recommendations were empty. The missing
statement it named is an unconditional bound \(|\alpha_m-\alpha_n|\le\omega(n)\)
for the actual minima, uniformly in \(m\ge n\), with \(\omega(n)\to 0\).
That is the same modulus as \(\omega_N\to 0\). It is not proved. Do not
open a branch from this note.

Claude Opus 5.5 at effort `max` was called second, also with the timer
off. The print call returned no verdict: `loggedIn` was false and the
OAuth session had expired. Do not treat that miss as a review.

## 2026-10-21: the CHSH vector step loses a fixed factor

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_SHARP_INFLUENCE_TENSORIZATION_AUDIT.md`
records that the matrix \([[1,1],[1,-1]]\) has scalar bilinear norm \(2\)
and vector value \(2\sqrt2\). Shipped `chsh_scalar_bilinear` and
`chsh_vector_value` reproduce those two numbers, and their ratio is
\(\sqrt2\). Scaling the gap between `spherical_half_bound` and
`dual_gaussian_lower_bound` by that ratio keeps the image strictly wider
than the original gap at orders \(10,100,1000\). The upper end of the
image stays above \(1/2\). The extra width from the factor exceeds the
drift of the image between the first and last of those orders. A fixed
factor above one does not force \(\lim\alpha_n\), and this one ratio is
not two subsequences a fixed positive distance apart.
`tests/test_chsh_vector_loss.py`.

## 2026-10-21: random padding is wider than the sandwich

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_SHARP_INFLUENCE_TENSORIZATION_AUDIT.md`
equation (8) bounds a random filling of \(k\) new vertices by
\(m_n+\sqrt{2E(N\log 2+1)}\). Shipped `random_padding_increment` is
that square root. At orders \(5,10,20,40\) the one-vertex value is
strictly larger than the proved step \(n-2\). At doubled orders
\(16,32,64,128\) the increment divided by \(N^{3/2}\) is strictly
decreasing and stays above \(0.7\), and at each of those orders it
exceeds the gap between `spherical_half_bound` and
`dual_gaussian_lower_bound`. The comparison error is larger than the
sandwich, so this bound does not force \(\lim\alpha_n\) and does not
produce two subsequences a fixed positive distance apart.
`tests/test_random_padding_increment.py`.

## 2026-10-21: lexicographic blow-up scales above the conference cap

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_SHARP_INFLUENCE_TENSORIZATION_AUDIT.md`
equation (9) bounds the lexicographic blow-up of an order-\(n\) signing
by \(r^2\Phi(A)\pm n m_r\). Shipped `lexicographic_blowup` of the
order-two seed at block size \(2\) is a Seidel matrix, and shipped
`phi` on it respects `lexicographic_blowup_ceiling`. With the seed
height `spherical_half_bound(6)` and block sizes \(2,4,8,16\), both the
normalized ceiling and the normalized floor are strictly increasing.
The floor starts above \(1/2\) and the last floor exceeds \(1\). The
ceiling's total rise exceeds its first step. These bounds describe one
family of signings whose normalized height leaves the sandwich upward.
They do not force \(\lim\alpha_n\), and the four block sizes do not form
two subsequences of \(\alpha_n\) a fixed positive distance apart.
`tests/test_lexicographic_blowup_scale.py`.

## 2026-10-21: the Walsh discrepancy radius leaves the sandwich

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_DIRECT_LIMIT_LITERATURE_AUDIT.md` encodes
\(m_n\) as the operator norm of a signed sum of \(E=\binom{n}{2}\)
diagonal Walsh tests. The Akbas--Sra hereditary radius on that encoding
has the shape \(\kappa\sqrt{E}\,(1+\log(2^n/E))^2\). Shipped
`walsh_discrepancy_radius` is that shape at \(\kappa=1\). It matches
the displayed formula at order \(10\). At orders \(10,20,40,80\) it
stays strictly above `spherical_half_bound`, and the normalized radius
is strictly increasing. At order \(80\) it is more than ten times the
order-\(10\) value and greater than \(100\). The excess over the
spherical cap, divided by \(n^{3/2}\), is strictly increasing on the
same orders. A growing ceiling above the conference cap does not force
\(\lim\alpha_n\), and these four radii do not form two subsequences a
fixed positive distance apart.
`tests/test_walsh_discrepancy_radius.py`.

## 2026-10-21: the character-block cap stays above the spherical cap

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-11_PALEY_TWO_BLOCK_DECOMPOSITION.md` splits a
Paley conference matrix of order \(q+1\), \(q\equiv1\pmod4\), into
blocks \([[A,B],[B^{\mathsf T},-A]]\). The conference equation then
forces \(A^2+BB^{\mathsf T}=qI\). Shipped `character_block_gram_gap` is
below \(10^{-8}\) at primes \(5,13,17,29\). The resulting height cap is
\(\tfrac12 k\sqrt q\) with \(k=(q+1)/2\). Shipped
`character_block_cap_ratio` is strictly above \(\sqrt2\) at primes
\(5,13,29,101\), and smaller at each later prime. The normalized caps
rise through an interval that stays above \(1/2\), and the width of
that interval is smaller than the distance from its left end down to
\(1/2\). The cap is a weaker bound than `spherical_half_bound` on the
same block. It does not force \(\lim\alpha_n\), and these caps do not
form two subsequences a fixed positive distance apart inside the
sandwich.
`tests/test_character_block_cap.py`.

## 2026-10-21: the conference-op shell product is the Boolean height

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-19_BEATER_SHELL.md` asks for an infinite family in
the conference-op shell whose Boolean alignment stays a definite factor
below 1. Proposition 15.6 writes that alignment as
\(\rho(A)\|A\|_{\mathrm{op}}/\sqrt{n-1}\), and the product
\(\rho(A)\|A\|_{\mathrm{op}}\) equals \(2\Phi(A)/n\). Shipped
`operator_alignment` returns that same value at every operator norm on
or above the Proposition 15.5 floor. At the certified records
\((n,\Phi)=(10,13),\ (26,61),\ (50,169)\) the common value is \(13/15\),
\(61/65\), and \(169/175\). These rise toward \(1\). The normalized gaps
to `spherical_half_bound` fall, and the last is less than half the first.
The alignment is a function of the Boolean height alone, so these three
gaps do not form two subsequences separated by a fixed positive distance.
This does not prove \(\lim\alpha_n\).
`tests/test_conference_op_shell_product.py`.

## 2026-10-21: the near-annihilator family is not a minimizer sequence

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-06_EXACT_ENDPOINT_RANK_STABILITY_BARRIER.md`
builds complete signings of order \(n=2\cdot4^\ell\) whose Boolean norm
is \(nd/2\) with \(d=2\sqrt{4^\ell}+1\). The normalized norm tends to
\(1/\sqrt2\), above the conference cap. Shipped
`endpoint_annihilator_signing(1)` has order \(8\), and shipped `phi`
matches shipped `endpoint_annihilator_height`. That value, and the same
height at levels \(2\) and \(3\), lies strictly above \(1/2\) and strictly
above `spherical_half_bound` on its order. The normalized heights
decrease toward \(1/\sqrt2\) and stay above it. The family does not upper
bound \(m_n\) by a constant below \(1/2\), so it does not force
\(\liminf\alpha_n<\limsup\alpha_n\). It does not prove \(\lim\alpha_n\).
`tests/test_endpoint_annihilator_family.py`.

## 2026-10-21: degree-four preordering does not refute the critical cover

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_BIVECTOR_DEGREE4_PREORDERING_NO_GO.md` shows
that from order \(45\) onward the critical widths dominate every
degree-four squared-row localizer, including affine SOS multipliers and
pairwise row products. Shipped `degree_four_width_dominates` is the
note's rational comparison \(1372(n-1)>60000\), using
\(\sqrt2<5657/4000\) and \(\pi^2<10\). It is false at order \(44\) and
true at orders \(45\), \(100\), and \(10000\). On those three orders
shipped `bivector_critical_excess` stays above \(0.12\). The
pseudoexpectation can remain feasible whether or not an orientation
exists, so the barrier does not force
\(\liminf\alpha_n=\limsup\alpha_n\) and does not split the cluster set.
This does not prove \(\lim\alpha_n\).
`tests/test_degree_four_preordering.py`.

## 2026-10-21: the bivector elliptope score misses the critical excess

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_BIVECTOR_ENERGY_LAYER_MINIMAX.md` bounds the
critical elliptope ratio by \(\pi^2/(4(\sqrt2-1)^2(n-1))\). Shipped
`bivector_elliptope_score` is strictly below \(1\) at orders \(16\),
\(100\), and \(10000\), and smaller at each later order. Shipped
`bivector_critical_excess`, the normalized gap \((\sqrt2-1)\) times the
Gaussian floor, stays above \(0.12\) on those orders, and the smallest is
more than nine tenths of the largest. A vanishing relaxation score does
not cancel that excess, so it does not prove the multiplier-two bound. It
does not force \(\liminf\alpha_n=\limsup\alpha_n\) and does not split the
cluster set. This does not prove \(\lim\alpha_n\).
`tests/test_bivector_elliptope_score.py`.

## 2026-10-21: one minimizer breaks the coherent zero-loss lemma

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_COMPLEXIFICATION_OPPOSITE_DIAGONAL_AUDIT.md`
says a coherent clique flip of a global minimizer would have to stay at
most \(\sqrt2\) times its Boolean norm for the zero-loss lemma to close
the opposite-diagonal lift. Shipped `order_four_optimal_signing` has
shipped `phi` equal to shipped `exact_m(4)`. Shipped `clique_flip_norm`
on that signing is strictly above \(\sqrt2\) times the height. The
identity \(2L_{\rm cl}-n\le\Phi({\cal K})\le 2L_{\rm cl}+n\) puts shipped
`doubling_image` strictly inside that interval, so the lift does not
decide the multiplier-two comparison. The normalized excess of the clique
flip over \(\sqrt2\,\Phi\) is strictly smaller than \(1/2-1/\pi\). One
order does not force \(\liminf\alpha_n=\limsup\alpha_n\) and does not
split the cluster set. This does not prove \(\lim\alpha_n\).
`tests/test_opposite_diagonal_zero_loss.py`.

## 2026-10-21: the ordered-skew endpoint ceiling misses the doubling image

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_ORDERED_SKEW_PREFIX_HALF_CUT.md` writes the
ordered skew cross term as half the total variation of the prefix
energies. If every prefix energy is at most the Boolean norm, that
variation is at most \(n\) times the norm. Shipped
`ordered_skew_total_variation` matches shipped `ordered_skew_cut_norm`
on a random order-6 signing and on the stored order-15 minimizer. Shipped
`ordered_skew_range_ceiling` is strictly above shipped `doubling_image`
at the conference level on orders \(100\) and \(10000\), and the ratio is
larger at the later order. On the order-15 minimizer, shipped `phi`
recovers \(\Phi=27\), the realized variation stays within the ceiling,
and the ceiling stays strictly above the doubling image. The endpoint
bound does not put the cross term under \(2\sqrt2\,m_n\). It does not
force \(\liminf\alpha_n=\limsup\alpha_n\) and does not split the cluster
set. This does not prove \(\lim\alpha_n\).
`tests/test_ordered_skew_range_ceiling.py`.

## 2026-10-21: conference signings stay outside arcsine saturation

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_GAUSSIAN_SATURATION_CENTRAL_SADDLE.md` forces
Hamming-central opposite near-extremizers only along signings whose
Boolean norm, divided by \(n^{3/2}\), tends to \(1/\pi\). Shipped
`arcsine_saturation_level` is that arcsine value. Its distance to shipped
`spherical_half_bound`, divided by \(n^{3/2}\), is strictly above \(0.18\)
at orders \(100\) and \(10000\), and larger at the later order. The same
level sits strictly above shipped `dual_gaussian_lower_bound`, and that
normalized excess is smaller at the later order. Conference signings do
not enter the saturation regime. The regime itself assumes minimizers
approach \(1/\pi\), which is not proved. A gap between these two
envelopes is not two cluster points of \(\alpha_n\). This does not prove
\(\lim\alpha_n\).
`tests/test_arcsine_saturation_gap.py`.

## 2026-10-21: the convex half-cut relaxation stops at the Boolean norm

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-02_HALF_CUT_LOCAL_MINIMAX_OBSTRUCTION.md` proves
that the convex half-cut relaxation has optimum exactly \(\Phi(A)\), while
the integral target is \(\sqrt2\,\Phi(A)\). A one-edge witness only forces
a near-maximizer within an additive \(2\). On the stored order-15
minimizer, shipped `phi` recovers \(\Phi=27\), and shipped
`fractional_half_cut_gap` exceeds shipped `half_cut_witness_slack`. At
the conference cap, the slack divided by that gap is strictly smaller at
order \(10000\) than at order \(100\). The relaxation does not prove
\(\min_S\Lambda_A(S)\le\sqrt2\,m_n\), so it does not force
\(\liminf\alpha_n=\limsup\alpha_n\) and does not split the cluster set.
This does not prove \(\lim\alpha_n\).
`tests/test_fractional_half_cut_gap.py`.

## 2026-10-21: the hypercontractive deletion floor is the weaker linear bound

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-24_HYPERCONTRACTIVE_RESTRICTION_LOSS.md` gives
\(m_N-m_{N-t}\ge\sqrt{\binom{t}{2}}/(2e^2)\) for \(t\ge2\). Shipped
`hypercontractive_deletion_floor` is strictly below shipped
`fourth_moment_deletion_floor` and strictly below shipped
`half_vertex_deletion_floor` at deletions \(2\), \(3\), \(4\), \(100\),
and \(10000\). Every two-step gain on the stored exact table meets the
\(t=2\) hypercontractive floor. At the Gaussian level, shipped
`neutral_mass_increment` across two vertices is strictly larger than that
floor at orders \(100\) and \(10000\), and the ratio is larger at the
later order. A weaker linear deletion floor does not force
\(\liminf\alpha_n=\limsup\alpha_n\) and does not split the cluster set.
This does not prove \(\lim\alpha_n\).
`tests/test_hypercontractive_deletion_floor.py`.

## 2026-10-21: coherent-cross ceiling and mixed moments miss the limit

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-05_DIAGONAL_PAYMENT_COMPATIBILITY.md` proves that
the relaxed payment threshold is at most \(3/2\) times the largest
conjugate-pair cost, and that a coherent cross \(R=\pm C\) cannot be
repaired by a diagonal skew filling. Charged at a pair cost of twice the
block norm, shipped `relaxation_ceiling_exceeds_doubling` stays strictly
above the doubling image \(2\sqrt2\) times that norm at heights \(1\),
\(4\), \(100\), and \(10000\). On the note's order-four pair, shipped
`order_four_coherent_gap` puts the relaxed threshold strictly under
shipped `doubling_image` and every skew-sign completion strictly over it.
The normalized sign excess on that one matrix is strictly smaller than
\(1/2-1/\pi\). One matrix and a factor that stays above the doubling
image do not force \(\liminf\alpha_n=\limsup\alpha_n\) and do not split
the cluster set.

`evidence/NOTE_2026-09-05_ACTUAL_DIAGONAL_MIXED_MOMENTS.md` proves
averaged covariances. Shipped `row_energy_covariance` is positive on one
zero-diagonal Hermitian block and negative on another, so the identity
is not a one-sided payment bound. The uniform maximum (D19) is the open
multiplier-two gate. Shipped `original_mo_limit_closed` and
`multiplier_two_closed` are both false. This does not prove
\(\lim\alpha_n\).
`tests/test_coherent_cross_ceiling.py`.

## 2026-10-21: the row-tilt moment budget is not a neutral step

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-05_WEIGHTED_ROW_TILT_FOURTH_MOMENT.md` bounds a
weighted fourth-moment integral on one row by
\(2e^{c^2/2+4\lambda}(c^2+8\lambda)\). Summing over rows is a multiple of
the order. At coupling \(1\) and penalty \(1/4\), shipped
`row_tilt_fourth_moment_budget` times the order exceeds shipped
`neutral_one_step` at the conference level on orders \(100\) and
\(10000\), and the ratio is larger at the later order. Shipped
`row_tilt_window_charge`, the same mass divided by \(k^{3/2}\) and summed
across a doubling window, is larger on \([1000,2000)\) than on
\([100,200)\). The ceiling does not put the one-step excess under a Dini
tail, and it does not separate \(\liminf\alpha_n\) from
\(\limsup\alpha_n\). This does not prove \(\lim\alpha_n\).
`tests/test_row_tilt_fourth_moment.py`.

## 2026-10-21: the partition tail sum misses the order-15 minimizer

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-23_PARTITION_EXTENSION.md` gives a sufficient
one-row test: if the sum over antipodal states of the Rademacher tail
\(P\{|S_n|\ge D(x)+r\}\) is strictly below 1, the extension increment is
strictly below \(r\). At the neutral increment that would force
\(\alpha_{n+1}<\alpha_n\) for that minimizer. On the stored order-15
minimizer, shipped `phi` recovers \(\Phi=27\). Shipped `rademacher_tail`
at the neutral margin is strictly below 1, and shipped
`partition_tail_sum` on the actual deficit spectrum is strictly larger
than that one-state tail and at least 1. The certificate does not apply.
One failed sufficient test does not separate \(\liminf\alpha_n\) from
\(\limsup\alpha_n\). This does not prove \(\lim\alpha_n\).
`tests/test_partition_tail_sum.py`.

## 2026-10-21: stable-skeleton packing misses the ancestry bar

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-23_STABLE_SKELETON_GEOMETRY.md` confines nearby
same-orientation stable states to the light coordinates of either
endpoint. At even order every local field is odd, so shipped
`even_order_stable_separation` is \(2\). On the stored table the step
from order \(4\) to order \(5\) is \(0\), which is strictly below shipped
`neutral_one_step` at that height. Replacing the light set by the full
vertex set, shipped `skeleton_ball_volume` at radius the integer part of
the conference-level neutral increment exceeds shipped
`ancestry_mass_threshold` at orders \(64\) and \(1024\), and the ratio is
larger at the later order. The packing does not put the skeleton under
the mass bar and does not force \(\liminf\alpha_n=\limsup\alpha_n\).
`tests/test_skeleton_packing_volume.py`.

## 2026-10-21: ancestry mass does not extend the order-15 minimizer

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-28_ENTROPY_COST_COMPATIBILITY.md` says a
compatibility tree of mass \(Z_T<2^r\) produces a one-row extension
strictly below \(F+r\). At the neutral increment that would force
\(\alpha_{n+1}<\alpha_n\) for that minimizer. On the stored order-15
minimizer, shipped `phi` recovers \(\Phi=27\). Shipped
`one_vertex_extension_minimum` is at least that height plus shipped
`neutral_one_step`, so the strict extension does not exist and the mass
certificate does not apply. Shipped `ancestry_mass_threshold` at this
level sits strictly between \(2\) and the number of antipodal states.
A bar of size \(2^{\Theta(\sqrt n)}\) inside a cube of size \(2^{n-1}\)
does not put every compatibility tree under the bar. This does not
prove \(\lim\alpha_n\).
`tests/test_ancestry_mass_extension.py`.

## 2026-10-21: the equal-block bridge floor misses the doubling target

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Every ±1 cross block of width \(n\) has cut norm at least
`rectangle_switching_lower`. Adding that floor to two block norms is the
sum-of-maxima comparison in
`evidence/NOTE_2026-10-01_DOUBLING_WINDOW_DEBT.md`. At the conference
level \(1/2\), shipped `sum_of_maxima_floor` exceeds shipped
`doubling_image` at block orders \(64\) and \(4096\). The excess divided
by \(n^{3/2}\) is larger than \(0.35\) at both orders, and larger at the
later order. An aligned extreme pair can keep the joint value inside the
doubling image only when its cross term is at most
`aligned_extreme_cross_budget`, and that budget stays strictly below the
cross floor. The same sum divided by \((2n)^{3/2}\) stays strictly above
\(1/2\). The comparison does not put \(m_{2n}\) under \(2\sqrt2\,m_n\),
and it does not pull the doubled normalized norm down to the block level.
This does not prove \(\lim\alpha_n\).
`tests/test_doubling_window_debt.py`.

## 2026-10-21: odd-order plateaus force only a unit step

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The orthogonal-completion identity says a flat step \(m_{n+1}=m_n\) needs
a Boolean dot product to vanish, which happens only for even \(n\). On the
stored exact table every flat step has even order, and every odd order
from \(3\) through \(13\) steps by at least shipped
`odd_order_forced_increment`, which is \(1\). At the Gaussian level,
`neutral_one_step` exceeds that unit at orders \(101\) and \(10001\), and
the excess is larger at the later order. A unit lower bound does not meet
the neutral increment. This does not prove \(\lim\alpha_n\).
`tests/test_odd_order_plateau.py`.

A forward direction request, not a review of these discards, was sent to
OpenAI. The call and one retry both hit the usage limit, with a reset
quoted at 2:27 AM. Claude was asked that same forward question twice.
Each call timed out at 680 seconds. At 01:37 UTC the OpenAI reset had
not arrived. Neither house returned a direction. Do not invent one.

## 2026-10-21: the bootstrapped interior root leaves a conference gap

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-24_RESTRICTION_BOOTSTRAPPED_INTERIOR_GAP.md`
turns the complement's product payment into a lower bound for
\(\liminf\alpha_n\). At the note's rational parameters \(t=4967/5000\)
and \(p=61/625\), shipped `bootstrap_interior_root` lies strictly above
\(1/\pi\), strictly below \(2/5\), and more than \(0.15\) below \(1/2\).
A floor inside the sandwich is not equality of the two ends. This does
not prove \(\lim\alpha_n\). Do not assign this root to \(B_\infty\).
`tests/test_bootstrap_interior_gap.py`.

## 2026-10-21: the coupled half-loss stays below neutral doubling

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The equipartition product floor is \((4/9)m^2\mu_m^2\). Substituted into
the balanced coupled restriction, it lower-bounds \(m_{2k}-m_k\) by
\([F-\sqrt{F^2-4\Gamma_k}]/2\). That loss is largest when the host norm
is smallest. At the Gaussian floor, shipped `coupled_half_loss` is
strictly below the increment that holds the same level fixed, for
half-orders \(50\) and \(500\). At half-order \(500\) the loss is
strictly below half of that increment. The bound does not keep
\(\alpha_{2k}\) at \(\alpha_k\). This does not prove \(\lim\alpha_n\).
`tests/test_coupled_half_loss.py`.

## 2026-10-21: the full-cube partition extension bound is order \(n\)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The partition-extension lemma bounds a one-vertex increment by
\([n\log\cosh\lambda+\log(2S_A(\lambda))]/\lambda\). With the full cube
\(S_A=2^n\), shipped `partition_extension_full_cube_min` minimizes that
expression. At the conference level from `spherical_half_bound`, the
minimum is strictly above shipped `neutral_one_step` at orders \(100\)
and \(10000\), and the ratio of those two quantities is larger at the
later order. The estimate is a multiple of \(n\), not of \(\sqrt n\).
A smaller deficit partition sum is not proved. This does not prove
\(\lim\alpha_n\).
`tests/test_partition_extension_full_cube.py`.

## 2026-10-21: the fourth-moment deletion floor is a harmonic shortfall

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

`evidence/NOTE_2026-09-24_FOURTH_MOMENT_RESTRICTION_LOSS.md` gives
\(m_n-m_{n-t}\ge c_4\sqrt{\binom t2}\) for \(t\ge2\), with
\(c_4=(\sqrt{18}-\sqrt{14})/2\). Shipped
`fourth_moment_deletion_floor` is that quantity. Every two-step gain on
the stored exact table meets the \(t=2\) floor. At the Gaussian level,
shipped `neutral_mass_increment` is strictly larger than the floor at
orders \(100\) and \(10000\). Shipped `deletion_shortfall_density`,
multiplied by the order, stays positive and changes by less than five
percent between those orders. The shortfall is a constant multiple of
\(1/n\). Its sum over a doubling does not tend to \(0\). This does not
prove \(\lim\alpha_n\).
`tests/test_fourth_moment_deletion_floor.py`.

## 2026-10-21: Fekete's lemma does not apply to the certified minima

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Superadditivity or subadditivity of \(m_n/\sqrt n\), or subadditivity of
\(H(n)=m_n^{2/3}\), would give a limit by Fekete's lemma. On the stored
exact table, shipped `root_scale` fails superadditivity at orders \(3+3\)
and fails subadditivity at orders \(5+5\). Shipped `two_thirds_scale`
fails subadditivity at \(2+2\) and at \(3+5\). The Gaussian chaos whose
expectation is superadditive is a different sequence. These failures do
not prove \(\lim\alpha_n\).
`tests/test_fekete_scale_fails.py`.

## 2026-10-21: the step equilibrium does not beat the conference cap

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Suppose \(m_{n+1}-m_n\le K\sqrt n\) for every large \(n\). The resulting
recurrence has fixed point \(2K/3\). That fixed point lies strictly above
\(1/2\) whenever \(K>3/4\). On the stored exact table, shipped
`step_equilibrium_level` of the largest consecutive step ratio is strictly
above \(1/2\). Any single \(K\) compatible with every certified step
through order \(15\) is therefore too large to push \(\limsup\alpha_n\)
below the conference cap. A smaller \(K\) that holds only for all
sufficiently large \(n\) is not proved, and these finite steps do not
refute it. This does not prove \(\lim\alpha_n\).
`tests/test_step_equilibrium_level.py`.

## 2026-10-21: fixed-beta pressure and one-step chaining stay off the limit

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

At a fixed temperature \(\beta>0\), the symmetric pressure of a minimizer
lies between \(\beta m_n-n\log 2\) and \(\beta m_n\). Dividing by
\(\beta n^{3/2}\) leaves a window of size \((\log 2)/(\beta\sqrt n)\).
Shipped `fixed_beta_entropy_window` is strictly smaller at order \(1400\)
than at order \(14\). On the Paley matrices of orders \(6\) and \(14\),
shipped `fixed_beta_pressure_gap` at \(\beta=1\) is positive and strictly
below \(n\log 2\). Block subadditivity does not turn that into a Cauchy
sequence: the doubling cross term is \(n^2\log\cosh\beta\), and shipped
`fixed_beta_block_defect` is larger at order \(1400\) than at order \(14\).

Chaining the one-step inequality at the moving critical temperature, across
one doubling, sums to \((c^2/2)\log 2\). Shipped
`one_step_critical_pressure_sum` at \(c=1\) is closer to that positive
constant from start \(10000\) than from start \(100\), and the later sum
stays above half the constant. The older doubling defect \(c^2/8\) is
smaller and already recorded; it does not tend to \(0\) either.

The selected-half bound \(m_{2n}\ge 2m_n-(n-1)\) is the factor \(2\), not
\(2\sqrt2\). That comparison is already in
`evidence/NOTE_2026-09-05_SELECTED_HALF_RESTRICTION.md`.
`tests/test_fixed_beta_and_one_step_pressure.py`.

## 2026-10-21: the spectral discriminator fails at order 15

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The spectral discriminator asks for a dimension below the order whose top
singular subspace leaves every active stable state a positive margin and
whose union bound is below 1. On the stored order-15 minimizer, shipped
`phi` recovers \(\Phi=27\). Shipped `spectral_extension_score` is strictly
above 1, so no such dimension certifies a neutral extension of this
minimizer. This does not prove \(\lim\alpha_n\).
`tests/test_spectral_extension_score.py`.

## 2026-10-21: the exact-rank union bound fails at order 15

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The exact-rank corollary says that a sum over active stable states of
\(2\exp(-(D_s+r)^2/(2d_H))\) below 1 produces a one-vertex extension
below the neutral increment. On the stored order-15 minimizer, shipped
`phi` recovers \(\Phi=27\). Shipped `exact_rank_extension_sum` is
strictly above 1, so the certificate does not apply to this minimizer
and does not prove \(\lim\alpha_n\).
`tests/test_exact_rank_extension_sum.py`.

## 2026-10-20: exact doubling does not force the slope to converge

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

CORE §7 needs both the doubling ray and the tripling ray, with a
dyadic tail that tends to zero. Shipped `doubling_only_oscillator` is
the scalar example \(G(x)=x(1+\varepsilon\sin(2\pi\log_2 x))\). It
satisfies \(G(2x)=2G(x)\) on the tested points. Its slope attains both
\(1+\varepsilon\) and \(1-\varepsilon\) at arbitrarily large dyadic
shifts, and the gap between those slopes does not shrink. The same
function's tripling defect is a positive constant on the powers of two.
Exact doubling is not a convergence criterion. This example is not the
sequence \(m_n\), and it does not prove \(\lim\alpha_n\).
`tests/test_doubling_only_oscillator.py`.

## 2026-10-20: the Paley bounds do not split \(\gamma_p\)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

CORE §8 equates two cluster points of \(\gamma_p\) with divergence of
\(\alpha_n\). Shipped `paley_gamma_envelope` is the Gaussian upper bound
on that gap. Its distance to \(1/2-1/\pi\) is positive and strictly
smaller at orders \(100\) and \(1000\) than at the previous tested order,
so the envelope tends to one constant. Shipped `linear_undercut_gamma`
is the normalized gap \((p-1)/n^{3/2}\) at \(n=p^2+1\). On \(p=3,5,7,11\)
it is strictly decreasing, and a search finds an odd integer whose value
is below one tenth of \(1/2-1/\pi\) and below half the value at \(p=3\).
Every such undercut lies strictly under the envelope at the same order.
A vanishing lower bound and a single upper constant are not two cluster
points of \(\gamma_p\). This does not prove \(\lim\alpha_n\).
`tests/test_paley_gamma_two_bounds.py`.

## 2026-10-20: the 1:2 shield leaves the product residual

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Proposition 6.8 builds an order-\(3n\) signing from optimal blocks of
orders \(n\) and \(2n\). The paired Paley-Hadamard cross is at most
\(4\sqrt{q k_A k_B}+6n\). On the strip \(k_A k_B\le n^2/100\) the leading
term is \(0.4 n^{3/2}\). Shipped `bibalanced_gaussian_headroom` is the
limit of \((T-M-N)/n^{3/2}\) at the Gaussian floors, and it is strictly
larger than `bibalanced_strip_cross(0.01)`. Shipped
`bibalanced_composition_headroom` exceeds that strip plus the normalized
border `bibalanced_border_coefficient` at a finite order found by search,
and again at four times that order. Doubling the product fraction pushes
`bibalanced_strip_cross` strictly above the same headroom. The residual
pairs (6.42)--(6.43) are exactly the pairs this majorant does not cover.
No second cluster point of \(\gamma_p\) is obtained. This does not prove
\(\lim\alpha_n\).
`tests/test_bibalanced_residual_headroom.py`.

## 2026-10-20: the approximate-rank certificate fails at order 15

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The approximate-rank corollary says that a dimension \(d\) with
\(d+\varepsilon_d<r_n\) produces a one-vertex extension below the neutral
increment. On the stored order-15 minimizer, shipped `phi` recovers
\(\Phi=27\). Zero-deficit stable states alone force
\(d+\varepsilon_d\) above \(r_{15}\) at every dimension, so shipped
`approximate_rank_obstruction` is positive. The certificate does not
apply to this minimizer and does not prove \(\lim\alpha_n\).
`tests/test_approximate_rank_certificate.py`.

## 2026-10-20: the tetrahedral diamond misses its first-moment budget

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Residue (6.20) remains nonempty on the exact minimizers of orders \(5\),
\(6\), and \(8\). Emptying it would be only the doubling half.

The tripling ray reduces to the tetrahedral diamond. An independent-skew
first-moment certificate needs the level \(\sqrt{18\log 2}\). The
multiplier-three budget is at most \(3^{3/2}/2\). Shipped
`tetrahedral_union_bound_level` is strictly larger than
`tetrahedral_budget_level`. On the order-five minimizer, every single-skew
specialization has \(K_3\) strictly above \(3^{3/2}\) times `phi`. That
specialization does not meet the sharp constant, and the pairwise diamond
does not imply the triple one. This does not prove \(\lim\alpha_n\).
`tests/test_tetrahedral_diamond_budget.py`.

## 2026-10-20: phase self-gluing overshoots the factor \(2\sqrt2\)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The rank-one phase lift \(K\otimes(A+iR)\) multiplies the fourth-phase
energy by exactly \(4\). The natural symmetric and skew completions
\(S_D\) and \(U_E\) change that energy by at most \(2n\) and change
\(\Phi(S_D)\) by at most \(n\). Charging the Gaussian floor then leaves
a defect of order \(n^{3/2}\). Shipped `phase_self_gluing_defect` exceeds
the gap between `spherical_half_bound` and `dual_gaussian_lower_bound`
at a finite order found by search, and the normalized defect is larger
at four times that order. At order \(2\), shipped `phi` and `form_Q` on
the explicit lift obey the linear perturbation bounds. No vanishing
dyadic error absorbs the excess, so this reuse of the two halves does
not prove the multiplier-two bound. It does not prove \(\lim\alpha_n\).
`tests/test_phase_self_gluing_defect.py`.

## 2026-10-20: the conference cube gap of eight misses Paley

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Proposition 15.762 says that on every symmetric conference matrix of order
\(n=p^2+1\), odd \(p\ge5\), both \(Q_C(x)\) and \(\Phi_{\rm sph}=pn/2\) are
odd, so the defect is even. Either \(Cx=px\) or \(Q_C(x)\le pn/2-8\). If
there is no Boolean \(\pm p\) eigenvector, then \(\Phi(C)\le pn/2-8\).

Paley is the eigenvector case. Shipped `halfspace_boolean_vector` and
`form_Q` on `paley_conference_prime_power` for \(p=5\) and \(p=7\) meet
`spherical_half_bound` exactly, so the energy sits strictly above that
bound minus \(8\). The gap-eight alternative does not apply to the
\(\rho=1\) family. A constant defect of \(8\) would be \(o(n^{3/2})\) only
if it bounded \(m_n\) under \(\Phi(C)\), and that comparison is not proved.
This does not prove \(\lim\alpha_n\) and does not assign the value \(1/2\).
`tests/test_conference_cube_gap_not_paley.py`.

The top-degree antipodal audit and the two-half near-pencil reduction
remain residual-(ii) barriers. They do not prove the limit.

## 2026-10-20: no fixed temperature squeezes both pressure errors

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The critical-pressure gate says that if \(s_n(c)\) converges for arbitrarily
large \(c\), with oscillation \(o(c)\), then \(\alpha_n\) converges. One
temperature leaves the window \((\log 2)/c\). Common-temperature doubling
leaves a further defect: shipped `critical_block_excess(n,c)` tends to
\(c^2/8\), which is \(c/8\) on the \(\alpha\) scale. These two errors meet
at \(c=\sqrt{8\log 2}\), and the common value is
`pressure_comparison_window` there. That value lies strictly above the gap
between `spherical_half_bound` and `dual_gaussian_lower_bound` at orders
\(10,100,1000\). No single temperature makes both errors smaller than the
sandwich. Oscillation \(o(c)\) as \(c\to\infty\) is not proved.
`tests/test_critical_pressure_window.py`.

The top-degree and near-pencil notes are residual-(ii) barriers. The
two-half random-skew note is the central-cut first moment already recorded.

## 2026-10-20: arcsine mate rigidity is vacuous at the cap

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The signed-regular arcsine bound meets \(M/\sqrt2\) exactly at
\(\alpha=1/\pi\). Away from that floor, a successful orientation forces
\(\Sigma(A,R)/n^4\le 64\pi(\alpha-1/\pi)\) plus a Dini term. The elementary
ceiling is \(8(1-1/n)(1-2/n)^2\), since each off-diagonal entry of
\(A^2\), \(R^2\), \(AR\), and \(RA\) is a sum of \(n-2\) signs. Shipped
`sigma_square_mass` on the Paley matrices of orders \(6\) and \(14\),
against `skew_tournament`, respects `commutator_square_ceiling`. At orders
\(10,100,1000\) that ceiling lies strictly below
`arcsine_rigidity_allowance` of `alpha(spherical_half_bound(n), n)`. The
inequality does not constrain signings at the conference cap, and it does
not construct the orientation.
`tests/test_arcsine_rigidity_vacuous_at_cap.py`.

## 2026-10-20: the product pressure curve fails at order five

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The proposed bound
\(\mathbb E\cosh(cQ/\sqrt n)\ge\cosh(c\sqrt{1-1/n})^{n/2}\) is false for
every \(c>0\). Shipped `pentagon_signing` has `phi` equal to `exact_m(5)`,
and `cosh_pressure` lies strictly below `product_pressure_lower_curve` at
couplings \(0.25\), \(1\), and \(3\). This kills that curve. It does not
decide \(\lim\alpha_n\). The optimized critical-pressure gate remains a
separate open hypothesis.
`tests/test_pressure_lower_curve_order_five.py`.

## 2026-10-20: tournament feedback can exceed the cube scale

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The orientation-structure note proves
\(0\le B_{\rm ord}(A)-B_*(A)\le 4\tau(S)\). An \(O(n)\) feedback number
would be harmless on the \(n^{3/2}\) scale. It is not guaranteed.
Shipped `nearly_regular_tournament` and `directed_triangle_count` give a
lower bound \(\tau\ge C/(n-2)\) by charging each directed triangle to a
feedback arc. For that regular family, \(4\tau\) exceeds \(n^{3/2}\) at a
finite odd order and again four steps later. The missing theorem is
\(\tau(S_*)=o(n^{3/2})\) for a minimizer, or a near-transitive orientation
of the same quality. The factor \(\sqrt2\) remains forced on any complete
dyadic tail, and that sharpness does not supply the matching upper bound.
`tests/test_tournament_feedback_scale.py`.

## 2026-10-20: one Boolean anchor is an \(o(n^{3/2})\) shield

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Any fixed list of Boolean anchors can be shielded from a skew form at cost
\(Ln\), with \(L\) the number of signature cells. For one anchor the
optimum is \(0\) when \(n\) is odd and \(n\) when \(n\) is even. Shipped
`nearly_regular_tournament` and `tournament_all_one_l1` match those two
values. The even-order cost \(n\) falls below `dual_gaussian_lower_bound`
at a finite even order, and \(n/n^{3/2}\) is then below the Gaussian
\(\alpha\) at twice that order. Pairs outside the finite list are not
controlled. Two projectively distinct anchors cannot both lie in the
kernel. The direct-limit audit's joint Bernoulli lower tail is the same
unproved sufficient rate already recorded for the counting entropy, and
its matrix-Spencer encoding lives in dimension \(2^{n-1}\).
`tests/test_one_anchor_tournament_floor.py`.

## 2026-10-20: fixed real part misses both spectral edges

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Greaves--Mohar--O control the largest eigenvalue of a pure orientation
because \(iR\) is symmetric about zero. A fixed real part \(A\) destroys
that symmetry. On \(K_3\) with \(A=J-I\), shipped
`min_hermitian_op_over_skew` equals \(1+\sqrt3\) for every skew signing,
and shipped `expected_triangle_polynomial_radius` of \(x^3-6x-2\) is
strictly smaller. The averaged characteristic polynomial does not select
a signing that meets both spectral edges. Applying the one-sided theorem
to \(A\) and to \(-A\) produces two signings. A full operator bound strong
enough for the half-cut target is the same conference-value demand already
recorded for the Clifford sphere. The multiplier-two estimate remains
unproved.
`tests/test_hermitian_interlacing_gap.py`.

## 2026-10-20: exact Clifford flattening is parity-impossible

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

For every symmetric sign matrix \(A\) and skew sign matrix \(R\) of order
\(n\ge3\), \(AR+RA\neq0\). The parity floor is
\(\|AR+RA\|_F^2\ge2n(n-2)\) for even \(n\) and \(2(n-1)^2\) for odd \(n\).
Shipped `anticommutator_squared_frobenius` on the Paley matrices of orders
\(6\) and \(14\), against `skew_tournament`, meets
`anticommutator_frobenius_floor` and is positive. That floor is only an
\(O(\sqrt n)\) operator-norm obstruction, so it does not rule out a
Dini-scale approximate anticommutator.

The full complex operator bound \(\|A+iR\|_{\mathrm{op}}\ge\sqrt{2(n-1)}\)
would give the doubling diamond only if
\(m_n\ge n\sqrt{n-1}/2-o(n^{3/2})\). Shipped
`clifford_sphere_requirement` equals `spherical_half_bound` and lies
strictly above `dual_gaussian_lower_bound` at orders \(6,14,100\). The
sphere bound asks for the conference value. It does not prove doubling on
the Gaussian floor. The Banaszczyk linear-size anchor theorem still leaves
the vertex cover of the non-anchor pairs unproved, because it does not
bound \(\Gamma(R)\).
`tests/test_clifford_parity_floor.py`.

## 2026-10-20: the zero-defect spectral bridge loses a factor \(\pi/2\)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The random-skew-mate note converts an approximate commuting mate into a
cube-norm bound by the trace/Frobenius comparison. At zero defect that
bound is \(D_\to\le(1/(2\sqrt2)+o(1))n^{3/2}\). The outgoing-half target
at the Gaussian floor is \(n^{3/2}/(\pi\sqrt2)\). Shipped
`zero_defect_spectral_bridge` divided by `directed_half_floor_constant`
equals \(\pi/2\). On orders \(10,100,1000\), the same bridge sits strictly
above \(\alpha/\sqrt2\) for both `dual_gaussian_lower_bound` and
`spherical_half_bound`. The comparison can meet the target only at the
endpoint \(\alpha=1/2\) with vanishing defect. It does not prove
\(D_\to\le m_n/\sqrt2\) on the open interval between those envelopes.
`tests/test_spectral_bridge_factor.py`.

The ordered-skew prefix identities are equivalent to one-sided cut-flip
stability, not to existence of \(\lim\alpha_n\). The one-edge convex
minimax returns the value \(m_n\) and no integral tournament. The
outgoing-half first moment repeats the already recorded central-cut
divergence under the conference cap.

## 2026-10-20: the independent-skew first moment diverges under the cap

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

For an optimal signing the independent-skew first moment, in the fictitious
case \(I=0\) on every central cut, is bounded below by
\(\exp((\log 4-4\alpha^2+o(1))n)\). At the conference cap \(\alpha=1/2\) the
rate is \(\log 4-1>0\), so the expectation diverges. The sign change of that
rate is \(\alpha=\sqrt{\log 2/2}\). Shipped
`independent_skew_ideal_threshold` lies strictly above
`alpha(spherical_half_bound(n), n)` at orders \(2,10,100,1000\), and shipped
`uniform_partition_threshold` lies strictly above the ideal level. Counting
near-maximizers does not remove this central contribution. An existence
proof for the multiplier-two ray has to use an \(A\)-dependent skew signing,
or a dependency finer than the first moment. No two cluster points of
\(m_n\) follow.
`tests/test_independent_skew_first_moment.py`.

## 2026-10-20: conference push-forward does not compare \(K_n\)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

For every symmetric conference matrix the synchronous best-response
coordinates are pairwise unbiased, so the mean energy after one response
is \(0\). The coarse ceiling \(2+2\sqrt{1-|E|}\) therefore collapses to
\(4\). Shipped `best_response_mean_energy` is \(0\) on the Paley
conference matrices of orders \(6\) and \(14\). Shipped
`pushforward_influence_ceiling(0)` is \(4\), while the sharp value
\(n\mu_{n-1}/m_n\) at order \(6\), from `exact_m` and
`rademacher_absolute_moment`, is strictly smaller. An upper bound of
\(4\) does not compare \(K_n\) with \(K_{n+1}\). The missing pieces are
an \(A\)-dependent lower bound on the absolute joint response energy and
an outer-layer multiplicity theorem from global minimality.
`tests/test_conference_pushforward_ceiling.py`.

## 2026-10-20: cut discrepancy renames the limit

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

For the half-density cut discrepancy \(H_n\), the cut-code note proves
\(m_n-1\le 4H_n\le m_n+\sqrt{\binom n2}\). Both slack terms are
\(o(n^{3/2})\), so \(\lim\alpha_n\) exists if and only if
\(\lim H_n/n^{3/2}\) exists, and the limits then differ by the factor \(4\).
Shipped `cut_discrepancy_window` is that slack divided by \(n^{3/2}\). It
decreases, and at a finite order it falls strictly inside the gap between
`spherical_half_bound` and `dual_gaussian_lower_bound`, and it stays inside
that gap at twice the order. The comparison does not shrink the cluster set
of \(\alpha_n\). No value of \(\lim H_n/n^{3/2}\) is proved.
`tests/test_cut_discrepancy_window.py`.

## 2026-10-20: the random-order Chernoff level sits inside the sandwich

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The random-order half-cut note gives the exact variance
\(\operatorname{Var} Z_\pi=(h+D_A)/3\). In the ideal case \(D_A=0\), \(I=0\),
a central cut, the quadratic-variance union bound needs
\(\alpha>\sqrt{\log 2/6}\). Shipped
`quadratic_variance_chernoff_threshold` lies strictly above
`alpha(dual_gaussian_lower_bound(n), n)` and strictly below
`alpha(spherical_half_bound(n), n)` at orders \(2,10,100,1000\). The
argument does not cover the whole sandwich, and the note states that (17)
is not a lower-tail theorem. The missing object is a uniform joint tail for
\((I(U,y),D_A(U,y),Z_\pi)\). Global minimality supplies only the lower bound
\(\Phi\ge m_n\) on directed half-cuts. The rectangle construction in that
note is not a minimizer. Averaging vertex orders does not prove
\(\Lambda_\pi\le\sqrt2\,m_n+O(n)\), and it does not produce two cluster
points of \(\alpha_n\).
`tests/test_random_order_chernoff_gap.py`.

## 2026-10-20: weighted compactness does not pass the filler to \(K_n\)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The equimodular note proves that the weighted relaxation \(U_n\) is
monotone and convergent, and that a \(t\times t\) sign filler has Boolean
cut norm at least \(t\mu_t\). Shipped `rectangle_switching_lower` exceeds
`dual_gaussian_lower_bound` on the filler's own order at widths \(8,20,40,80\),
so the filler is a leading \(t^{3/2}\) term. Normalized on the doubled order
\(2t\), the same values sit strictly under `dual_gaussian_lower_bound(2t)`.
Convergence of \(U_n\) does not force convergence of \(K_n=n\mu_{n-1}/m_n\),
and this filler does not separate \(\liminf\alpha_n\) from \(\limsup\alpha_n\).
`tests/test_equimodular_filler_floor.py`.

## 2026-10-20: the Hadamard-frame target sits above the conference cap

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Proposition 6.4 gives \(|L_2(n)-2G_2(n)|\le n\) for the Hadamard-cloud
subclass. Reaching the multiplier-two threshold on that subclass still
requires
\[
G_2(n)\le\sqrt2\,m_n+n^{3/2}\omega(n)
\]
with a Dini-summable \(\omega\). That upper bound is not proved.
`hadamard_cap_over_sqrt2_floor` equals \(\pi/(2\sqrt2)>1\) at every
order, because both shipped envelopes are constant multiples of
\(n\sqrt{n-1}\). `hadamard_cap_exceeds_sqrt2_floor` becomes true at a
finite order and stays true at twice that order: the linear slack \(+n\)
in (6.7) is then smaller than the constant-factor gap between the
conference cap and \(\sqrt2\) times the Gaussian floor. Those two
envelopes do not prove the display above.
`tests/test_hadamard_frame_target.py`.

## 2026-10-20: the orthogonal square gap is a lower-order payment

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The orthogonal-completion identity says that for every Boolean state on a
principal set,
\[
Q(A[S])^2+\binom{t}{2}+\|Bx\|_2^2\le\Phi(A)^2.
\]
The proved payment drops the cross term. Shipped
`orthogonal_square_gap_minimum`, fed `spherical_half_bound` at order 80,
lands strictly under `dual_gaussian_lower_bound` at the later orders 120
and 160. The binomial is a fraction \(O(1/n)\) of the squared conference
value, so at leading order the bound is monotonicity.

A lower bound \(\|Bx_\star\|_2^2=\Omega(n^3)\) is not proved. The row-sum
maximum of that term is \(t n^2\). Shipped `orthogonal_max_cross_minimum`,
iterated on six doublings from `dual_gaussian_lower_bound(40)`, stays under
`spherical_half_bound` by more than \(0.05\). The pure doubling map of that
maximum has fixed point \(1/\sqrt7\), below the conference cap. That maximum
is not a theorem about minimizers. The identity does not force
\(\liminf\alpha_n=\limsup\alpha_n\).
`tests/test_orthogonal_square_gap.py`.

## 2026-10-20: product and phase-range payments miss the Gaussian floor

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The optimized two-sided product payment and the phase-range payment are
proved for every complete signing. On a minimizer they give
\[
m_N\ge m_{N-t}+\frac{\Delta_t}{m_N},
\qquad
m_N\ge\frac{m_{N-t}+R_t}{2},
\]
with \(\Delta_t=\max_b(t-b)^2\mu_b^2/4\) and \(R_t=2\max_b(t-b)\mu_b\).
Both hypotheses are the moment identities already in the September 24–25
notes. Fed the strongest past value inside the conference cap, shipped
`spherical_half_bound`, `optimized_product_delta`, `phase_range_lower`,
and `dual_gaussian_lower_bound` put the resulting normalized bounds
strictly under the Gaussian floor once the order ratio reaches \(3/2\),
and again at a doubling. A short ratio \(11/10\) product bound stays
between that floor and the conference cap of the later order, which is
the same vanishing-gap room already in CORE §3. Neither payment forces
\(\liminf\alpha_n=\limsup\alpha_n\).
`tests/test_product_phase_range_floor.py`.

## 2026-10-20: the coherent clique-flip counterfamily stays above 1/2

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Proposition 6.5n builds complete signings, for every Hadamard order \(r\)
and every block count \(b\ge2\), whose proved ceiling is
\[
\frac{\Phi(A)}{n^{3/2}}
\le\frac{\sqrt\kappa}{4}+\sqrt{\log2},
\qquad\kappa=r/b.
\]
The second term is the shipped random-method constant
`random_method_upper_bound`. It is already larger than \(1/2\), and the
block term is nonnegative for every \(\kappa>0\). No aspect ratio in this
family undercuts the conference cap. A nonnegative leading coherent defect
\(L_{\rm cl}-\sqrt2\,\Phi\) forces \(\kappa\) at least about \(64.6\), and at
that threshold the same ceiling is larger than \(2\). At the note's choice
\(\kappa=256\) the ceiling is larger than \(4\) while the defect is larger
than \(1\). The family is not a sequence of minimizers, so it supplies
neither \(\liminf\alpha_n<\limsup\alpha_n\) nor a squeeze. The minimizer
form of coherent control stays open, as the proposition already says.
`tests/test_clique_counterfamily_above_half.py`.

## 2026-10-20: the Dini two-ray estimate is neither proved nor refuted

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Proposition 6.3 needs both
\(H(2n)\le 2H(n)+2n\eta(n)\) and \(H(3n)\le 3H(n)+3n\eta(n)\) for
\(H=m^{2/3}\), with the tail \(E(N)=\sum_j\eta^*(2^j N)\to 0\). The
zero-error case is \(m_{2n}\le 2\sqrt2\,m_n\) and \(m_{3n}\le 3\sqrt3\,m_n\).

Shipped `exact_m` gives \(m_4=4>2\sqrt2\,m_2\) and \(m_6<2\sqrt2\,m_3\).
Finite failures do not refute the estimate for every large \(n\). Shipped
`dual_gaussian_lower_bound` sits strictly above its own zero-error
doubling and tripling targets, because
\(\sqrt{2n-1}>\sqrt2\sqrt{n-1}\) and
\(\sqrt{3n-1}>\sqrt3\sqrt{n-1}\). The relative excess is \(O(1/n)\). Along
dyadic \(n\), that tail sums to a quantity that shrinks as the starting
index grows, so the floor does not refute a Dini-summable \(\eta\). The
proved step ceiling produces an \(\eta\) that grows, so it does not prove
the estimate either.

The remaining hypothesis is exactly the pair of ray inequalities for the
true \(m_n\), with some \(\eta\) whose dyadic tail \(E(N)\) tends to \(0\).
`tests/test_dini_two_ray_floor.py`.

## 2026-10-20: edge, degree, and Frobenius Lipschitz do not cap \(k_\star\)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Propositions 15.20, 15.20b, and 15.20c lower-bound \(\Phi\) by
\(\Phi(C)-n\sqrt{2k}\), \(\Phi(C)-2k\), and \(\Phi(C)-Dn\). Each forbids
only small disagreement. At the diameter \(k=\binom n2\), and at maximum
degree \(n-1\), shipped `spherical_half_bound`,
`phi_edge_lipschitz_lower`, and `phi_degree_lipschitz_lower` are negative
on the Paley orders \(10,26,50\). A negative lower bound does not forbid
that distance. The diameter divided by \(n^{3/2}\) increases over those
orders, so these inequalities do not imply \(k_\star=O(n^{3/2})\).
`tests/test_lipschitz_distance_allows_diameter.py`.

## 2026-10-20: dual-Gaussian does not bound the switching distance by \(O(n^{3/2})\)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The other estimate named next to Max-Lipschitz is dual-Gaussian on
\(W=A\circ C\). It does not give \(k\le\binom n2/2-\Omega(n^{3/2})\).
Switching distance is \((N-\max Q_W)/2\), and \(\Phi(W)=\max|Q_W|\) need
not equal the positive peak. For \(W=-(J-I)\), shipped `phi` returns
\(\binom n2\) and the positive peak found by `form_Q` is \(n/2\), so the
minimized disagreement is \(N/2-n/4\). That exceeds
\(N/2\) minus the shipped Gaussian floor at orders \(6\), \(8\), and \(10\).
A large Boolean norm on the negative side does not produce an
\(\Omega(n^{3/2})\) agreement surplus. This method does not prove
\(k_\star=O(n^{3/2})\). `tests/test_dual_gaussian_hamming_ceiling.py`.

## 2026-10-20: Max-Lipschitz cannot prove \(k_\star=O(n^{3/2})\)

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

After the best switching, \(\Phi(A)\ge|\Phi(C)-2k/p|\). For a minimizer
this is
\[
\frac p2\bigl(\Phi(C)-m_n\bigr)\le k_\star\le\frac p2\bigl(\Phi(C)+m_n\bigr).
\]
The right side is at most \(p\Phi(C)=n(n-1)/2\), and that value is attained
in the bound whenever \(m_n\) meets the conference value. Divided by
\(n^{3/2}\) it equals \((n-1)/(2\sqrt n)\), which tends to infinity.
Shipped `spherical_half_bound` matches \(\Phi(C)=\tfrac12 np\) at
\(p=3,5,7,11\), and the ratios increase from order \(10\) through order
\(122\). The proved ceiling is \(\Theta(n^2)\), a factor \(\Theta(\sqrt n)\)
above \(O(n^{3/2})\). No rearrangement of this inequality yields
\(k_\star=O(n^{3/2})\). A refutation would need
\(k_\star/n^{3/2}\to\infty\), which needs \(\gamma_p\) not \(O(n^{-1/2})\).
That is the same open gap. `tests/test_paley_distance_ceiling.py`.

## 2026-10-20: the uniform Paley gap is still one distance hypothesis

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The uniform gap \(\Phi(C)-m_n=O(n)\) on \(n=p^2+1\) would force
\(\gamma_p\to0\) and \(\lim\alpha_n=1/2\). By Corollary 6 of
`evidence/NOTE_2026-10-11_MAX_PLUS_FRAME_IDENTITY_ALL_P.md`,
\(\Phi(C)-\Phi(A)\le 2k/p\), so for a minimizer this gap is \(O(n)\) if and
only if its switching distance satisfies \(k_\star=O(n^{3/2})\). That
distance bound is the remaining hypothesis. It is not proved, and the
stored distances do not refute it.

Shipped `spherical_half_bound` gives \(\Phi=15,65,175\) at orders
\(10,26,50\). The known gains are at least \(2,4,6\), hence
\(0.2n\), \(0.15384615384615385\,n\), and \(0.12n\). The known distances
are \(k=5\) at order \(10\) (\(k/n^{3/2}=0.15811388300841897\)) and
\(k=122\) at order \(26\) (\(k/n^{3/2}=0.9202372494945559\)). Order \(50\)
has no stored distance. One multiple of \(n^{3/2}\) at two orders does
not prove the bound for every large prime, and it does not make
\(k/n^{3/2}\) unbounded. The Gaussian floor only caps the gap by
\((1/2-1/\pi)n^{3/2}\), with \(1/2-1/\pi=0.1816901138162093\).

## 2026-10-20: scalar axioms allow the whole sandwich to oscillate

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Monotonicity of \(m_n\), the ceiling \(m_{n+1}-m_n\le n-2\), and the
sandwich \(1/\pi\le\liminf\alpha_n\le\limsup\alpha_n\le 1/2\) do not
force convergence. For every \(0<\lambda\le\Lambda\le 1/2\) there is an
integer sequence with those axioms and those exact ends. The case
\(\lambda=1/\pi\), \(\Lambda=1/2\) has gap \(1/2-1/\pi\). The sequence is
\(m_n=\lfloor n^{3/2}g(\ln n)+1/2\rfloor\) with a sine of \(\ln n\), slowed
so the derivative stays positive. It is not a sequence of Seidel minima.
Proof and check: `evidence/NOTE_2026-10-20_SCALAR_AXIOM_FULL_GAP.md`,
`scripts/scalar_axiom_full_gap.py`,
`tests/test_scalar_axiom_full_gap.py`. A convergence proof has to use a
property of \(\Phi\)-minimizers outside these axioms.

## 2026-10-20: the frame identity is not a flat-spectrum floor

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

The Max\(_+\) frame identity does not extend to a functional of a general
Seidel matrix that is minimized at flat spectra. Corollary 5 of
`evidence/NOTE_2026-10-11_MAX_PLUS_FRAME_IDENTITY_ALL_P.md` is an inner
product with one switched Paley matrix. At order \(10\), shipped `phi`
and `spherical_half_bound` both give \(15\), and the correlation bound
on that conference matrix is \(15\). A half-flip of the same matrix has
`phi` \(21\) and frame bound \(5.666666666666667\). The shipped Gaussian
floor is \(9.549296585513721\). The frame bound lies under that floor.
Eight random signings of order \(10\) do the same. Do not reopen this
route as an all-orders floor. The corollary hypothesis \(k_\star=o(n^2)\)
stays open.

## 2026-10-18: discrepancy-scale steps do not settle the limit

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`. A fresh import of `original_mo_status()`
returns status OPEN, `problem_settled` false, `registry_valid` true,
and an empty reviewed-completion list. No referee was called.
MathOverflow 413935, read on this date, still has zero answers. The
acceptance criteria were not weakened. An open status is not a solution.

Do not re-run the checks below. Each one was carried through the rays,
a summable tail, \(\lim\gamma_p\), an \(O(n)\) Paley gap, and two
cluster points, and each one stayed conditional.

- Spencer-scale one-step ceiling. A bound \(\Delta_k\le\sqrt{k\log k}\)
  is already larger than the neutral increment at every \(\alpha\le1/2\).
  Summing it from \(n\) to \(2n\) produces
  \((2\sqrt2-1)\,n^{3/2}\) times \(1.4889937073260355\),
  \(1.8023697236173986\), \(2.067157442164167\), and
  \(2.5139974016092204\) at \(n=100\), \(10^3\), \(10^4\), and \(10^6\).
  The zero-error doubling room is that same unit times \(\alpha\le1/2\),
  so every one of those ratios overshoots. The neutral telescope
  \(\sum_{k=n}^{2n-1}((k+1)^{3/2}-k^{3/2})=(2n)^{3/2}-n^{3/2}\) matched
  with relative error \(0\) at \(n=100\), \(10^3\), and \(10^5\).
  Shipped `exact_m` returns \(m_6=5\) and \(m_7=9\), and
  \(9-5=4=6-2\), so the proved saving of \(2\) is still sharp. A
  discrepancy-scale improvement of the one-step bound does not
  discharge CORE §7. CORE §8 is untouched by this summation.
- Stored Paley certificates. Shipped
  `paley_conference_prime_power`, `halfspace_boolean_vector`, `form_Q`,
  and `spherical_half_bound` at \(p=3,5,7\) give \(\rho=1\) and
  \(\Phi=15,65,175\), with absolute error \(0\) against the spherical
  bound. Shipped `dual_gaussian_lower_bound` then caps \(\gamma_p\) by
  \(0.17236637639833466\), \(0.17816181457225871\), and
  \(0.17986403617559613\). The cap tends to
  \(1/2-1/\pi=0.1816901138162093\). Three finite caps are not two
  cluster points, and the cap does not force \(\gamma_p\to0\) or
  \(\Phi(C)-m_n=O(n)\).
- `evidence/NOTE_2026-09-05_SCALAR_TEMPLATE_CUBIC_ALIGNMENT.md`.
  Inside that template, \(q\ge12/5\) forces
  \(\Gamma(C)>283/200>\sqrt2\). The square gap is \(89/40000\), and
  \(17^2\cdot2=578>576\). The note does not bound an arbitrary Boolean
  signing. Shipped `exact_m` on orders \(2\) through \(8\) returns
  \(1,3,4,4,5,9,10\).
- `evidence/NOTE_2026-09-12_COMPLETION_DISCREPANCY_FRAMEWORK.md`.
  Lemmas T1, T2, and T3 stay open. T1 is the doubling comparison
  alone. The note's reported order-8 completion floor \(32\) sits
  above \(2\sqrt2\,m_8\) because \(8\cdot10^2=800<32^2=1024\). That
  is one construction family at one order. The note leaves \(m_{16}\)
  open for every other construction.
- The same pass left these notes conditional. Do not open them again
  as a route to the limit:
  `NOTE_2026-09-05_DIRECT_CROSS_COVARIANCE_NORMALIZATION.md`,
  `NOTE_2026-09-06_ORIGINAL_SOURCE_NEAR_FLAT_STRICT_GAIN.md`,
  `NOTE_2026-09-06_TWO_CROSS_MOMENT_SOURCE_NUCLEAR_TRANSFER.md`,
  `NOTE_2026-09-27_BALANCED_CORE_HYPERGEOMETRIC_EXTENSION.md`,
  `NOTE_2026-09-28_HYBRID_KOMLOS_HYPERGEOMETRIC_EXTENSION.md`,
  `NOTE_2026-09-28_RANDOM_LEFTOVER_BALANCED_CORE_EXTENSION.md`,
  `NOTE_2026-09-05_DIAGONAL_MAJORIZER_METRIC_STABILITY.md`,
  `NOTE_2026-09-05_HALFPRODUCT_NEARMINIMIZER_STRUCTURE.md`,
  `NOTE_2026-09-24_BOTH_PHASE_DISAGREEMENT.md`,
  `NOTE_2026-09-24_OPTIMIZED_SUCCESSOR_ENVELOPE.md`,
  `NOTE_2026-09-24_SUCCESSOR_FLIP_NOISE.md`.
  The influence renaming \(K_n=n\mu_{n-1}/m_n\) (solution.md
  Proposition 5.3), the Cesàro test \(\delta_n/\sqrt n\to L\), and the
  multipartite majorants in solution.md Props 7.1, 7.3, and 8.1 were
  checked in the same pass. Proposition 5.3 renames the open limit.
  The Cesàro hypothesis is strictly stronger than existence and is
  not proved. The multipartite bounds do not forbid a climb from
  liminf to limsup. The successor checkers print
  “original convergence OPEN”. A higher floor inside
  \((B_{\rm tilt},1/2)\) is not existence. Do not assign a new decimal
  to \(B_\infty\).
- Two notes landed on `main` as `daf2a46` and `1c1fa6d` while the
  checks above were being written. Do not re-prove them and do not
  read them as a settlement.
  `evidence/NOTE_2026-10-11_MAX_PLUS_FRAME_IDENTITY_ALL_P.md` proves
  the frame identity (F) for every odd prime \(p\). The Max-Lipschitz
  corollaries still require \(k_\star=o(n^2)\) for minimizers, and
  that hypothesis is open. The known undercut at \(n=26\) has
  \(k/N=0.375\).
  `evidence/NOTE_2026-10-11_FRAME_OBSTRUCTION_SINGLE_ROW_EXTENSION.md`
  proves a single added row is bounded by \(\sqrt n\). Block
  extensions with \(d=o(n)\) stay unresolved. Its log-periodic model
  is an integer sequence inside the step axioms, not a realization
  of \(m_n\).

Stop while the statement is conditional. The next step is still an
unconditional existence argument or an unconditional nonexistence
argument.

## 2026-10-11: step bound sharpened by 2; window test is not existence

The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`.

Proved, and now in CORE §2: for every \(n\ge5\),
\(m_{n+1}\le m_n+n-2\). The Gaussian floor already exceeds the flat
second-moment value \(\sqrt{\binom n2}\), so a minimizer has a vector
\(s\) with \(|Q(s)|\le m_n-2\), and the column \(s\) extends it with
increment at most \(n-2\). Equality holds at \(n=3\) and \(n=6\), so the
saving cannot be \(3\). The constant is summable and does not shrink the
cluster set. The excess of \(n-2\) over the neutral increment is still of
order \(n\).

Checked and left conditional:

- Summing the proved one-step modulus across consecutive square Paley
  orders does not make \((\alpha_{p^2+1})\) Cauchy. The triangle bound is
  \(2(\sqrt{n+t}-\sqrt n)\) with \(t\) the gap of primes \(1\pmod4\). For
  primes below \(5000\) the median is about \(24\) and the maximum is
  \(120\), while \(\alpha_n\) lives in an interval of length under \(0.18\).
  The bound grows with the prime gap.
- Claude Opus 5.5 at effort max, on the Paley literature: PASS-WITH-NOTE,
  `do_not_branch`. A fact about the Paley matrix is a construction, so it
  upper-bounds \(m_n\). It cannot prove \(\gamma_p\to0\), which is a lower
  bound for every Seidel matrix of every order \(p^2+1\).
- The same model, asked for a forward move: PASS-WITH-NOTE,
  `do_not_branch`, no recommendation. No concrete step toward that
  all-matrix lower bound or toward two cluster points was visible.
- The same model, asked to prove the windowed increment bound:
  PASS-WITH-NOTE, `do_not_branch`. An integer sequence inside the proved
  scalar axioms oscillates in \((0.42,0.46]\). A second sequence converges
  to \(0.44\) and still has infinite positive variation on every
  ratio-dense checkpoint sequence. The window bound is a sufficient test,
  strictly stronger than existence, and it is not a consequence of the
  scalar axioms.

## 2026-10-06 repo layout: main plus two side branches

**Historical layout.** The [December 14 integration](evidence/branch_integration_20261214/README.md)
made both branches ancestors of `main` and kept their material in
quarantine. The following describes October 6.

Tracking is `main` only. The limit is still OPEN. Do not reopen a side
branch as a live attack, and do not recreate the deleted branch names.

- `speculative/conditional-notes` holds the unadmitted 2026-09-15 explicit
  lower-bound note and the 2026-09-23 conditional Boolean update, including
  their scripts and tests. They are not theorems and they are not on `main`.
- `archive/superseded-experiments` is commit `b6a9aaf`, the 2026-08-31
  snapshot of superseded proof experiments. It is not an ancestor of `main`.
- Tag `archive/2026-09-05-reset-edits` is commit `c2e1321`, the pre-reset
  worktree edits. It is not an ancestor of `main`.
- Every other former branch name was already contained in `main`. The
  commits remain on `main`. The extra worktrees were clean checkouts of
  those commits and were removed.

## 2026-10-06 later: existence still open; ladder and restriction slope do not settle

After `8fe73ce` the original MO limit is still OPEN. No theorem file was
written, and `src/original_mo_status.py` was not edited. The production
registry stays empty. No referee was called. The user then paused the proof.

Checked and left conditional:

- The public catalogue at `https://github.com/openai/math` (722 manuscripts,
  372 families) contains no proof or disproof of this Seidel minimum, of
  MathOverflow 413935, or of \(\gamma_p\). Adjacent families 097, 234,
  217/227/281, 175/186, 102/161, and 076 stay off the limit.
- CORE §4 strict corollary \(\liminf\alpha_n>1/\pi\), with unspecified
  \(\varepsilon_0\). The 2026-09-06 note says \(F_1(1)\) is not that
  \(\varepsilon_0\). A floor below \(1/2\) leaves the closed interval between
  liminf and limsup free. The §3 Chernoff cap \(\sqrt{\log 2}\approx0.8326\)
  is weaker than the conference cap \(1/2\). Boundedness plus
  \(O(n^{-1/2})\) gaps does not give convergence. Padding over a window of
  length \(\theta n\) is \(O(n^2)\) against an \(O(n^{3/2})\) climb.
- Komlós box \(\Xi_A(r)\le1/(18\pi)\). One near-edge class is
  \(\Theta(1/n)\), below the threshold. A nondecreasing step forces about
  \((\alpha^2/(8\pi))n\) classes, which is where a forced decrease would have
  mattered. CORE already calls this a cross-order implication, not a
  convergence proof.
- Residue (6.20) and the switching-distance reading of the \(O(n)\) Paley
  gap. Emptiness of (6.20) is not proved, and emptiness would be only the
  multiplier-two half. One flipped edge changes \(Q\) by 2, so a uniform
  \(O(n)\) switching distance is the same \(O(n)\) gap. The \(n=26\) distance
  122 is one order.
- Tie-resolved ladder. The scalar recursion of
  `evidence/NOTE_2026-09-24_TIE_RESOLVED_INFINITE_LADDER.md` keeps every
  closure root strictly below \(2/5\). The depth-1 mean is at most about
  \(0.32653\). The field floors sum to less than \(0.112\), each mean step
  rises by at most \(G/4\), and the closure adds at most another \(G/4\).
  The resulting cap is about \(0.3726<2/5<1/2\). The certificate was rational
  arithmetic (12-term Machin bracket, \(399/500>\sqrt{2/\pi}\),
  \(G_1<11/152\)). It was not shipped. \(B_\infty<2/5\) does not meet the
  conference cap and does not separate the ends.
- Half-vertex restriction,
  `evidence/NOTE_2026-09-24_HALF_VERTEX_RESTRICTION_LOSS.md`:
  \(m_N-m_n\ge\lfloor(N-n)/2\rfloor\). The coefficient \(1/2\) is attained by
  \(m_6-m_4=1\). On a doubling window the added mass is \(n/2\), which is
  \(1/(4\sqrt{2}\sqrt{n})\) in the \(\alpha\) scale. The sandwich already
  forces an average step of about \(0.400\sqrt{n}\) on \([n,2n]\). The
  restriction bound is weaker than that on every long window.

Do not reopen those gates, the closed September routes, order-16 SAT, K50,
or the untracked 2026-09-15 and boolean-update files. Existence is still
equivalent to \(\lim\gamma_p\) and to \(\lim K_n\). Stop while the statement
is conditional.

## 2026-10-06: existence still open; no new gate discharged

The original MO limit is OPEN. No theorem file was written, and
`src/original_mo_status.py` was not edited. The production registry stays
empty. Existence is still equivalent to existence of \(\lim\gamma_p\) on the
Paley orders \(n=p^2+1\), and to existence of \(\lim K_n\).

One OpenAI `deep_review` (gpt-6-astra) returned PASS, `do_not_branch`, on
the claim that the height-one fiber calculation does not prove existence or
nonexistence. That is not a settlement review. Claude was not called.

Checked and left conditional, in this order:

- Coordinate fiber of \(K(A,r,M)\). One maximizer slab has mean fiber
  \(2rM/(M+r)\), so the uniform test needs \(r\ge3\). The neutral increment
  exceeds 3 for large \(n\) and does not produce the density. A second tight
  \(\pm1\) slab cuts the mean. The intersection of every such slab is the
  \(\ell_1\) ball, with mean fiber \(2r/n\).
- Dyadic target (26). For an iid normal cross block, sign-flip symmetry gives
  \(\mathbb E\Phi\ge\mathbb E\max_y\|Gy\|_1\). Exact samples of that maximum,
  in units of \(n^{3/2}\), sit near \(\sqrt2\approx1.414\) through order 22
  and do not clear it. The second-moment count stops near \(1.20\). The
  spherical cap is \(2\). The two-sector factorization
  \(\Sigma_*=uP\otimes P+vQ\otimes Q\) caps the cross term by a constant in
  \([2,2\sqrt2]\), above the budget of (26).
- Cube imbalance of \(P_+\). Exact \(\rho(C_n)\) increases on
  \(n\in\{6,14,18,30,38,42\}\) and is bounded by 1. Six terms do not prove
  the tail. Nesterov gives \(\liminf\rho\ge2/\pi\), and a stored interval
  signing gives \(\limsup\rho\ge0.9882\).
- Stolz: \(\delta_n/\sqrt n\to\ell\) is not proved. A failure of that
  hypothesis would not refute existence.
- Critical pressure (6.52). The identity
  \(|s_n(c)/c-\alpha_n|\le(\log2)/c\) makes (6.54) circular up to that
  window. Proposition 6.9 already kills every fixed \(c\).
- Projective binomial tails. One zero-deficit class does not break the
  union bound at the neutral increment. Two classes can. A Seidel matrix
  need not attain both signs of \(Q\).
- Closing items 2, 4, and 5 in `solution.md`. Multipartite comparison cannot
  forbid the climb from liminf to limsup. Maximizer delocalisation is not
  proved, and an \(\Omega(\sqrt n)\) extension cost would not pin
  \(\delta_n/\sqrt n\). Asymptotic Paley optimality is open; the order-10 gap
  is 2.
- Two densities. No stored construction and lower bound pair has the lower
  bound strictly above the construction. Proposition 6.2 still says any real
  oscillation is visible on every ratio-dense subsequence.
- The \(O(n)\) Paley gap. Order 10 has gap 2. The order-50 plus-I value 169
  against \(\Phi(C)=175\) is only a lower bound of 6 if that signing is
  minimal. Neither is an \(O(n)\) cap or a superlinear gap on an infinite set.
- Doubling residue (6.20) was opened and not closed. Emptying it would be
  only the multiplier-two half. CORE §7 still requires a tripling ray.

Do not reopen the closed September routes, order-16 SAT, K50, or the
untracked 2026-09-15 and boolean-update files. The next step is still an
unconditional existence or nonexistence proof. Stop if the statement is
conditional.

## 2026-10-05: existence still open; target (26) not discharged

The original MO limit is OPEN. No theorem file was written, no referee
was called, and `src/original_mo_status.py` was not edited. A fresh
import of `original_mo_status()` returns status OPEN, `problem_settled`
false, `registry_valid` true, and an empty reviewed-completion list.

The implication that settles existence is still existence of
\(\lim\gamma_p\). CORE §8 equates that with existence of \(\lim\alpha_n\),
through the Paley orders \(n=p^2+1\). The same question is existence of
\(\lim K_n\). `evidence/NOTE_2026-09-19_PALEY_P2_CLUSTER.md` states the
equivalence and does not retract it. A uniform \(O(n)\) bound on the
optimal Paley gap would force \(\gamma_p\to0\) and
\(\lim\alpha_n=\tfrac12\). That bound is not proved. No second realized
cluster point of \(\alpha_n\) was found.

Inequality (25) in
`evidence/NOTE_2026-09-05_UNIVERSAL_SPECTRAL_MIDPOINT_GAUSSIAN_REDUCTION.md`
stays the proved reduction: for every complete source, including every
exact minimizer,
\(m_{2n}\le\mathbb E\Phi(\mathcal A_Z)+D_0 n^{16/11}\).
The dyadic target (26),
\(\mathbb E\Phi(\mathcal A_Z)\le 2\sqrt2\,m_n+o(n^{3/2})\),
is still unproved. The remainder \(n^{16/11}\) is already small enough
for the doubling half of CORE §7 once the leading factor is \(2\sqrt2\):
an additive gap \(O(n^{3/2}/\log^{1+\varepsilon}n)\) makes the dyadic
envelope \(E(N)\) tend to 0. Doubling alone does not give existence.
The tripling ray is still required. The finite midpoint ratios in
`evidence/NOTE_2026-09-11_MULTIPLIER2_SCOUT.md` stay above 1 through
order 15. They do not prove an asymptotic constant-factor gap.

An iid probe does not refute (26). For a cross block with i.i.d.
standard normal entries, a sign-flip symmetry of the \(\ell_1\) argmax,
not separately reviewed, gives
\(\mathbb E\Phi\ge\mathbb E\max_y\|Zy\|_1\)
for every Seidel source, because the internal energies average to zero.
Chernoff's bound caps the maximum by \((\beta_*+o(1))n^{3/2}\), where
\(\beta_*\approx1.628\) solves the Cramér equation \(I(\beta_*)=\log 2\)
for the mean of \(|N(0,1)|\). Hamming-shell second moments already have
negative slack at height \(1.35\,n^{3/2}\), and a boolean-code chaining
lower bound reaches only about \(1.09\,n^{3/2}\). Neither proves a
factor above \(\sqrt2\), which is the conference-scale ceiling on
\(2\sqrt2\,m_n\). Exact gray-code samples of
\(\max_y\|Gy\|_1/n^{3/2}\), one core per sample, read:

- \(n=12\), 80 reps, mean 1.346, se 0.013
- \(n=16\), 48 reps, mean 1.377, se 0.013
- \(n=20\), 28 reps, mean 1.385, se 0.014
- \(n=24\), 40 reps, mean 1.425, se 0.011
- \(n=28\), 24 reps, mean 1.431, se 0.011
- \(n=30\), 16 reps, mean 1.452, se 0.013

\(\sqrt2\approx1.414\). The sample means sit near that line. They do
not identify a limit, and this law is not the midpoint covariance in
(26). The original limit remains OPEN.

## 2026-09-28: transform tested and full-deficit K15 run executed

The 13 small exact tests in `tests/test_deficit_transform_certificate.py`
passed once on an external CPU host with one worker, at source commit
`fd05d10b334e45c1d3b291cb8d89c7d3aa257eea`. Both staged input hashes matched
the reviewed files. Raw receipt:
`evidence/deficit_transform_20260928/regression.json`, SHA-256
`ef767d48405195f2c42480f4cfe91c3870f5851ce9be5369f554cc6315b12ab9`.
The run covered synthetic fixtures only, including exact section geometry,
both phases, positive deficits, reverse sign recovery, and cache scope.
It did not evaluate a recorded research matrix or establish convergence.
The older "regressions pending" statements below describe the September 26
checkpoint and are superseded by this receipt.

The first full-deficit source run then executed once, on the recorded K15
matrix, targeting extended norm 30. It enumerated all 16,384 projective
states and saved the complete 340-class stable skeleton. It finished in
0.906 seconds with `RESOURCE_LIMIT`: the first transform exceeded 20,000
distinct retained facets. No transform step completed, no row was recovered,
and no mathematical infeasibility was established. The cap was not raised.
This is the deficit-aware construction, not a replay of the old zero-deficit
depth engine.

Retained evidence is in `evidence/deficit_transform_20260928/`:

- `execution.json`: exact command, budgets, input/output hashes, exit 2.
- `k15-stable.json`: complete saved skeleton; SHA-256
  `fd997da804aaf70855cbca14e31610f872216e83e49cb32f58aa7a8da55e0ff6`.
- `k15-result.json`: resource-stop receipt; SHA-256
  `647763aa5579fb3d6f4aed21967c169b74c46541f418d56353e553564f0c26d1`.

Reuse this skeleton in any justified follow-up; do not enumerate it again.
The subsequent core profile reads this cache only. Taking all 66 zero-deficit
states as the balanced core leaves 13 odd signature classes, so that chosen
core does not satisfy `u<7/2`. This says nothing about every smaller core.
No core search, larger budget, alternate engine, or additional source run
was launched.

Fetch on September 28 found and fast-forwarded the two September 27 proof
notes: `NOTE_2026-09-27_BALANCED_CORE_HYPERGEOMETRIC_EXTENSION.md` and
`NOTE_2026-09-27_LOCAL_LEMMA_BALANCED_CORE_EXTENSION.md`. Their sufficient
conditions are retained. The local-lemma condition uses impurity overlap;
it can improve on the global union bound for sparse dependency graphs,
but it does not uniformly replace that bound in dense graphs.

The open implication is unchanged: construct an extension at the neutral
increment plus a summable excess for suitable minimizers at all large
orders. No new research row, bound on the full deficit recursion, or major
milestone is claimed here. A resource stop and the failure of one chosen
core are not substitutes for that implication.

## 2026-09-26: deficit-aware constructive discriminator prepared, not executed

The next discriminator requested below now has an implementation:
`scripts/deficit_transform_certificate.py`. It includes positive stable
deficits and both phases, carries exact rational reserve/cost data, and
recovers an actual incident sign row when its sufficient transform path
completes. It uses zero-coordinate **sections**, retaining expanded original
slabs as well as pair constraints. The prior projected zero-deficit depth
calculation is unchanged.

This checkpoint is **PREPARED, NOT EXECUTED**. No new row, finite norm bound,
or convergence-producing estimate has been obtained. A stopped transform
is inconclusive about existence of a row; budget exhaustion is separately
reported. Cached skeleton completeness is explicitly conditional unless
the program performs the complete enumeration in that run.

Proof and scope:
`evidence/NOTE_2026-09-26_DEFICIT_TRANSFORM_CERTIFICATE.md`.
Provenance and hashes:
`evidence/deficit_transform_20260926/checkpoint.json`.
Review is analytic/code author review and syntax validation only. The
first external verification command, from the repository checkout, is:

```sh
python3 -m unittest discover -s tests -p test_deficit_transform_certificate.py -v
```

No test or mathematical computation was dispatched to any host. Honor the
external-execution instruction in the final checkpoint below; do not turn
this prepared code into a claimed execution. Before a subsequent research
run, use the fetch, matrix/output and process deduplication checks below.
Reuse any saved stable skeleton when changing only the target or ordering.
No new major milestone or major-milestone backup is claimed.

## 2026-09-26: zero-deficit transform-depth discriminator executed

The discriminator committed earlier today (`10fbea8`,
`scripts/zero_deficit_transform_depth.py`) had never produced an output (a
0-byte file was its only local artifact). It has now been executed,
accelerated, and validated.

- **Executions** (raw receipts in
  `evidence/zero_deficit_depth_20260926/results/`): 14 structured objects --
  exact minimizers/records at n = 6, 7, 8, 9, 10, 13, 15, 16, 19, 25, 26
  (the Phi=61 plus-I lift record) and Paley conferences at n = 14, 18, 26.
  The n = 30 Paley conference was NOT completed: its two duplicate-engine
  runs were stopped on user instruction (one object through two engines is
  duplicated compute, not verification). n = 30 remains uncomputed; do not
  restart it without a purpose that clears the checkpoint standard below.
- **Result**: the pure zero-deficit same-phase branch is safe
  (`minimax unit-cost depth < r_n`) at EVERY tested object with n >= 13,
  margins +0.29 .. +1.55. The single exhaustion is the n = 10 exact
  minimizer (depth 2 vs r = 1.998; shortfall 0.002). Depth grows slowly
  over the tested range (1 at n = 6-8; 2 at n = 9-19; 3 at n = 25-26)
  while `r_n` grows like `~0.68 sqrt(n)`. The n = 26 record object is the
  safest (depth 2, margin +1.55 -- shallower than the Paley conference at
  the same order).
- **Validation**: the reference script, the new packed-popcount parallel
  engine `scripts/zero_deficit_depth_fast.py` (subclasses the reference
  `Engine`; only the maximizer-enumeration kernel differs), and an
  independent pure-Python brute-force implementation of the documented
  recursion agree on all pinned cases.
- **K15 twin**: the K15 numbers reproduce the independently recorded
  `d99955b` result exactly (depth 2; same witness chain 15 -> 8 -> 4):
  two independent executions agree.
- **Live target status**: this clears the R = 0 (zero-deficit ancestry)
  side of the Sep 25 next target for every tested order n >= 13; the
  n = 10 exhaustion shows the small-order regime is genuinely tight
  (relevant only if a proof needs small orders). Deficit-carrying
  ancestry (R > 0) has no discriminator yet.

Do not re-run the same objects as new work. Compute discipline for this
line: before launching any run, (a) `git fetch` and check for
concurrent-session outputs, (b) search `evidence/` and `/tmp` and the
running process list for the same object (diff matrices before treating
two files as distinct objects), and (c) confirm the output is more than
another finite supporting datum. Never run the same object through two
engines "for verification".

Next useful steps: a deficit-aware version of the recursion (R > 0
branches); an enumeration-smart extension to n >= 38 if the depth growth
needs pinning (brute force is 2^(n-1) per block and is not feasible there).

## 2026-09-26: final checkpoint before model-upgrade retry

The current attempt did **not** obtain a proof of convergence or a new
convergence-producing recurrence. Do not reinterpret the September 25--26
supporting work as such.

Latest valid committed work:

- `f3bff9433ef7` / `afbc3e26e8be`: the Banaszczyk transform recursion
  has an all-depth field-width upper potential and a complementary normalized
  width lower recursion. This controls generated non-Boolean normals but does
  not prove positivity along every ancestry branch.
- `10fbea8ed3f7`: exact zero-deficit same-phase transform-depth
  discriminator.
- `d99955b01db8`: finite K15 discriminator result. For the recorded
  order-15 exact minimizer, `Phi=27`, neutral buffer
  `r_15=2.7445120988729617`, and minimax zero-deficit same-phase depth is
  2, with witness chain `15 -> 8 -> 4`. This is finite evidence only and
  is **not** a convergence theorem.
- `c5df76c0ab77`: the discriminator script falls back to NumPy if CuPy
  runtime compilation fails.

Important strategic record for the next attempt:

1. The user explicitly rejects further accumulation of negative results,
   obstruction catalogs, finite route-kills, and micro-lemmas as "progress".
   A useful result must construct an extension/composition with summable
   error, prove a convergence-producing recurrence, or prove convergence.
2. Before claiming novelty, perform a repo-wide deduplication audit. Several
   mechanisms were rediscovered during this campaign.
3. Do not run substantial calculations inside the model environment. If a
   calculation is genuinely needed, package it as one explicit command and
   hand it to the user for the external compute hosts.
4. Do not assume the one-vertex Banaszczyk architecture deserves further
   investment merely because much work has accumulated around it. Synthesis
   or replacement is preferred over another supporting lemma.
5. The exact target remains a cross-order estimate such as
   `m_(n+1) <= m_n (1+1/n)^(3/2) + rho_n` with
   `sum rho_n/(n+1)^(3/2) < infinity`, or an equivalent Dini-summable
   multiplier-2/-3 composition theorem.

No additional theorem from the final exploratory pass was committed because
none met that standard.

## 2026-09-25: field-width potential controls all transformed normals

The Banaszczyk recursion now has BOTH an upper field-width invariant and a
lower normalized-width recursion.

For a transformed slab `|c.z|<b`, padded by zeros on eliminated
coordinates, define

`P_A(c,b)=b+(1/2)||A c||_1`.

Every original stable slab satisfies exactly `P_A=F+r`. For the general
compatibility child
`h=d_i c-c_i d`,
`beta=d_i b_c+c_i b_d-2c_i d_i`,
normalize by `g=h/2, b_g=beta/2`. Infinity norm remains at most one, and
if both parent potentials are at most `L>=2`, then the child potential is
at most `L-1`. Thus every genuine compatibility generation drops the
potential by one; non-Boolean coefficient growth is controlled at all depths.

Complementary lower bound: rescale nonzero parent normals to infinity norm
one and write their normalized half-widths as `w_c,w_d`, with positive
pivot magnitudes `p=c_i,q=d_i`. Then

`w_child >= (q w_c+p w_d)/(p+q)-1`.

Original widths are `D+r`. Hence an equal-depth generation-`k` child
satisfies

`w >= r + D_bar - k`

for a convexly weighted ancestral stable deficit `D_bar`. The fully
general recursion uses pivot-weighted reserve/cost variables
`R_child=(qR_1+pR_2)/(p+q)`,
`K_child=1+(qK_1+pK_2)/(p+q)`, giving
`w>=r+R_child-K_child` while positive.

So the remaining obstruction is no longer coefficient growth or generic
non-Boolean normals. It is a deep compatibility branch whose pivot-weighted
near-edge deficit reserve fails to pay its accumulated transform cost.

Proof:
`evidence/NOTE_2026-09-25_FIELD_WIDTH_POTENTIAL_RECURSION.md`.
Commits: `4c2c9bde89cd5b790bf0dc835d9aa2d5c6c32dca`,
`afbc3e26e8be1d1852f16f511b6a71463ee21a61`,
cleanup `d286342d1c89dc6fdf0cb60d3d8423f389bed963`.

Next live target: rule out low-deficit ancestry deep enough that
`r+R-K<=0`, using the stable-skeleton geometry rather than another
generic discrepancy bound.


## 2026-09-25: opposite-phase children have vertexwise bipartite dominance

The current Banaszczyk recursion had one explicit structural gap: opposite-
phase parent pairs produced child supports with only an aggregate size lower
bound. That branch now has a stronger inherited constraint.

Switch by the +stable parent x. If y is -stable and T is their disagreement
cut, write a_i for the signed degree of vertex i inside its own side and c_i
for its signed degree across T|T^c. Then, vertex by vertex,

`c_i >= |a_i|`.

Thus every signed cross-degree is nonnegative and dominates the magnitude of
the corresponding internal signed degree. If
`C=F-(D_x+D_y)/2` is the parent cross energy, then

`||B[T]1||_1 <= C` and `||B[T^c]1||_1 <= C`.

So opposite-phase children are not arbitrary unsupported principal states:
their support is one side of a vertexwise-dominant signed cut. This is
strictly stronger than the prior aggregate bound `|T|(n-|T|)>=C` and feeds
directly into the one-vertex transform route.

Proof:
`evidence/NOTE_2026-09-25_OPPOSITE_PHASE_BIPARTITE_DOMINANCE.md`.
Commit: `aaaa0da2bb2a2468b5175b1064b7b841b9b4d5b3`.

This does NOT yet close the recursion or convergence. The next live question
is whether vertexwise dominance is preserved strongly enough under the next
coordinate transform to control the resulting non-Boolean normals.

## 2026-09-25: core-signature pairing attacks the one-vertex target directly

The frozen one-vertex route now has a correlation-sensitive certificate that
does not pay the full reciprocal-square mass `Xi_A(r)`.

Choose a core `C` of active stable classes. Coordinates are grouped by their
projective sign signatures on `C`; pair coordinates inside each class so
that every pair cancels every core constraint identically. If `u` coordinates
remain unmatched and `u<r`, Komlos is applied only to the residual pair
differences. For a pair `p=(i,j)` with projective relation
`sigma_j=lambda_p sigma_i`, define

`M_p(r,u)=sum_(s outside C, x_i^s != lambda_p x_j^s) 1/(D_s+r-u)^2`.

If the pairing satisfies

`4 max_p M_p(r,u) <= 1/(18 pi)`,

then there is an ACTUAL incident sign row with extension increment strictly
below `r`. At `r=r_n` this gives `alpha_(n+1)<alpha_n`; the usual
Dini-summable excess version also follows.

This replaces the fatal global `Xi` charge by a bottleneck weighted
DISAGREEMENT charge after annihilating a selected dangerous core. It therefore
uses redundancy among stable constraints instead of treating them as
independent rows.

Proof and exact finite search formulation:
`evidence/NOTE_2026-09-25_CORE_SIGNATURE_PAIRING_EXTENSION.md`.
Commit: `733be9f82108fb3999208a6720a6b1a5b86bebb3`.

A diagnostic on the recorded exact order-15 minimizer explains why this is
needed: the neutral old certificate has 301 active antipodal stable classes
and `Xi_A(r_15)~=14.1414`, versus the required `1/(18 pi)~=0.01768`,
even though the exact best one-vertex extension only raises `Phi` from
27 to 30. The next live task is therefore to find/prove a small-core pairing
with uniformly bounded residual disagreement mass, not to bound `Xi`
itself.

# Handoff: original convergence problem

## 2026-09-24: new Komlós theorem hits the cross-order bottleneck

A literature search for September 2026 mathematics found the Guo--Fang--Lu
resolution of the Komlós vector-balancing conjecture
(arXiv:2609.11189, submitted 2026-09-10). Their dimension-free theorem gives
constant `K=3 sqrt(2 pi)`.

Apply it to the EXACT stable-state one-vertex constraints.  After identifying
antipodes and merging the two orientations, let `D_A([x])` be the stable
deficit and, for desired increment r, define

`Xi_A(r)=sum_{D_A([x])+r<=n} 1/(D_A([x])+r)^2`.

Weight the constraint [x] by `1/(D_A([x])+r)`. Every old-vertex column
then has Euclidean norm exactly `sqrt(Xi_A(r))`. Komlós therefore gives
one ACTUAL sign row balancing every active stable state simultaneously.
The exact theorem is

`Xi_A(r)<=1/(18 pi)  =>  Phi(extension)<Phi(A)+r`.

For an exact minimizer and the neutral increment
`r_n=m_n[(1+1/n)^(3/2)-1]`, this implies

`alpha_(n+1)<alpha_n`.

With an added `rho_n` satisfying
`sum rho_n/(n+1)^(3/2)<infinity`, the same theorem gives convergence.

The unconditional contrapositive is already informative: if
`alpha_(n+1)>=alpha_n`, then EVERY exact minimizer has
`Xi_A(r_n)>1/(18 pi)`. Since no term exceeds `1/r_n^2`, every nondecreasing
step forces more than

`r_n^2/(18 pi)=(alpha_n^2/(8 pi)+o(1))n`

active one-flip-stable antipodal classes within raw deficit at most `n-r_n` of
the edge.  So even a flat normalized step has a proved LINEAR near-edge degeneracy
cost.

This is qualitatively stronger than the old random-row union certificate.
At deficit zero and r=Theta(sqrt(n)), the random union criterion charges
constant probability per state and effectively tolerates only O(1)
constraints. The Komlós certificate charges Theta(1/n) per state and
tolerates a linear near-edge family before it can fail.

Proof:
`evidence/NOTE_2026-09-24_KOMLOS_ONE_VERTEX_EXTENSION.md`.
Main theorem commit: `efcc0257ba77b610709feadac3c04e6a3715b147`.

If alpha_n failed to converge, such nondecreasing steps would have to occur infinitely often, so this degeneracy obstruction would recur infinitely often. This is a genuine cross-order advance, but the reciprocal-square bound is
not yet proved for all minimizers, so convergence remains OPEN.

## 2026-09-24: zero-field ties remove the finite-depth wall

The previous actual-successor proof kept the old spin at zero local field,
which forced the universal count recursion down to `mu'>=p^2 mu`.
That convention was unnecessarily destructive. A zero field is a genuine
best-response tie, so choose the opposite spin instead.

For every original changed-or-tied coordinate i, the successor field is
independent of i's own flip coin. Conditional on all other coins, if
`a=x_i F'_i`, then successor disagreement-with-tie occurs with probability

`(1-p) 1_{a<=0}+p 1_{a>=0} >= p`.

At `a=0` the probability is one. Therefore, FINITELY and for every order,

`mu' >= p mu`.

All weighted identities are unchanged because zero fields carry zero
weight. The shifted-noise proof also survives unchanged, so

`g' >= 2p d_p mu^(3/2)-O_p(n^-1/2)`

and the interior count now propagates as `eta'>=p^3 mu^3-o(1)`, replacing
the old `p^6` loss.

This produces an arbitrary-fixed-depth scalar recursion for actual
non-Gaussian successors. If a state has
`e>=a-b alpha`, count floor M and disagreement floor G, then one update
with probability p gives

`a'=(1-p^2)a+p(1-p)G`,
`b'=(1-p^2)b+p^2`,
`M'=pM`,
`G'=2p d_p M^(3/2)`.

The deficit closure is
`[(1+b)alpha-a](alpha+G/2)>=G^2/8`.

There is also a strict continuation theorem. If x is the positive closure
root and `X=(1+b)x-a`, then choosing
`p_*=G/[2(2x+G-X)]` makes the NEXT mean certificate strictly exceed x.
The new count remains positive, so the process can be repeated.

Applied after the existing B_2 state, this gives

`B_2 < B_tie=x_2 < x_3 < x_4 < ... < B_infty <= 1/2`

and, because every rung is a fixed finite-depth theorem before taking the
scalar supremum,

`liminf alpha_n >= B_infty > B_2`.

Proof:
`evidence/NOTE_2026-09-24_TIE_RESOLVED_INFINITE_LADDER.md`.

This is the first current result showing that the actual repeated-update
lower-bound mechanism has NO finite-depth saturation: every certified finite
stage admits a strictly stronger finite successor stage. It does not yet
connect different matrix orders, so the original convergence problem remains
OPEN.

## 2026-09-24: second actual update gives another strict gain

The first ACTUAL successor already has a positive disagreement floor.
Applying the arbitrary-law mean-update inequality once more to that
non-Gaussian successor gives, for a second fixed update probability v,

`alpha >= T(t,u,v)=D/C`,

with
`C=1+v^2+(1-v^2)u^2` and
`D=(1-v^2)A+v(1-v)G`.

Define
`B_2=sup_{99/100<=t<=1,0<u<=1/2,0<=v<=1/2} T(t,u,v)`.
Then

`B_2 > B_opt > B_noise > B_both > B_int > B_tilt`.

The strict step needs no numerical optimizer. At a pair attaining B_opt,
write `x=B_opt`, `X=(1+u^2)x-A`. The first-step closure gives
`X=G^2/[4(2x+G)]`. The second-step slack at alpha=x is
`X-Gv+(2x+G-X)v^2`; its minimizing admissible v makes the slack strictly
negative. Thus one further actual update excludes alpha=B_opt.

Numerical locator only:
`t~=0.9934102, u~=0.0974342, v~=0.0046322, B_2~=0.3258669876`.
Proof:
`evidence/NOTE_2026-09-24_TWO_STEP_SUCCESSOR_GAIN.md`.

This is fixed-time repeated-update progress. A nondecaying long-time gain
or cross-order convergence mechanism is still OPEN.

## 2026-09-24: optimized successor envelope is strictly stronger

Verification pass on the merged September 24 branch checked the
both-phase residual-square identity, the shifted-noise moment bound, the
phase/state normalizations, the successor energy recursion, and the algebra
leading to `B_noise`. No contradiction was found in those derivations.

The next positive step removes two unnecessary historical parameter freezes.
For each fixed `99/100<=t<=1`, retain the exact both-phase disagreement
angle

`H(t)=min(1/4, atan(sqrt(beta(t))/C(t))/pi)>1/5`.

For an independent actual partial-flip probability `0<u<=1/2`, define

`G(t,u)=2u*2sqrt(u(1-u)/3)*H(t)^(3/2)`,

`A(t,u)=(1-u)^2 e(t)+u(1-u)f(t)`, and `c=1+u^2`.

The actual successor law then satisfies the exact asymptotic envelope

`liminf alpha_n >= L(t,u)`,

where

`L=(A-cG/2+sqrt((A+cG/2)^2+cG^2/2))/(2c)`.

Hence

`B_opt=sup_{99/100<=t<=1,0<u<=1/2} L(t,u)`

is a valid unconditional lower bound. It is STRICTLY stronger than the
merged `B_noise`: at the old parameters the exact angle already improves
the coarse `H>=1/5` replacement, and differentiating the new envelope
shows the old pre-successor update optimizer has positive one-sided
derivative. A numerical locator is approximately
`t=0.9934103, u=0.0974340, B_opt~=0.3258669873`; the theorem is the exact
supremum, not the decimal.

Proof:
`evidence/NOTE_2026-09-24_OPTIMIZED_SUCCESSOR_ENVELOPE.md`.
Original convergence remains OPEN.

## 2026-09-24 follow-up: both phases and actual successor flip noise

Two further analytic results, with author review only:

1. [Both-phase disagreement](evidence/NOTE_2026-09-24_BOTH_PHASE_DISAGREEMENT.md)
   retains the phase previously discarded. A square-completion identity
   gives a residual-variance floor in both phases, followed by convexity
   of the Gaussian disagreement angle. For the initial tilted source,
   `mu_0>=1/5-o_L(1)` and `eta_0>=1/125-o_L(1)`: an eightfold
   improvement of the earlier conservative eta floor. The interior-only
   bound becomes `B_both=[B+sqrt(B^2+p^2/(750*(1+p^2)))]/2`.
2. [Actual successor flip noise](evidence/NOTE_2026-09-24_SUCCESSOR_FLIP_NOISE.md)
   proves finite cap-free estimates after independently flipping each bad
   coordinate with probability `0<p<=1/2`. Writing `mu=average E[k]/n`,
   `g=f-2e`, `d_p=2sqrt(p(1-p)/3)`, and `E_p=d_p+4/3`,
   `mu'>=p^2 mu` and `g'>=2p d_p mu^(3/2)-2p E_p/sqrt(n)`.
   These concern the ACTUAL non-Gaussian successor, using conditional
   flip-coin independence and a shifted fourth-moment estimate.

Keep `t=993/1000`, its existing optimizing p, and `B=B_tilt`. Set
`G=2p d_p/5^(3/2)`, so `G^2=16p^3(1-p)/375`. The source energy
bound and sharp deficit closure applied to the actual successor prove

`liminf alpha_n >= B_noise = [B-G/2+sqrt((B+G/2)^2+G^2/(2*(1+p^2)))]/2`.

An exact rational comparison gives `B_noise>B_both>B_int>B_tilt`.
No new decimal evaluation is claimed. Same-order regularization removes
the initial fixed cap with the established order of limits. The two gap
corrections are compared, NOT added to the same successor energy.

There is now quantitative control at every FIXED number j of these
constant-p updates: `eta_j>=p^(6j)/125-o_L(1)` and
`g_(j+1)>=G p^(3j)-o_L(1)`, alongside the existing energy recursion.
The floors decay exponentially. They do not give a useful long-time
energy limit, state-dependent update control, or cross-order comparison.
Those are the next unresolved implications. Original convergence is OPEN;
the completion registry is unchanged.

New checkers, both UNEXECUTED:
`evidence/both_phase_disagreement_20260924/check.py` and
`evidence/successor_flip_noise_20260924/check.py`. Each is a serial SymPy
scalar check with 60-digit (not interval-certified) decimal evaluation.
Pinned hashes and a fresh-staging remote command are in
`evidence/successor_flip_noise_20260924/README.md`.
The NUKA SSH preflight failed with a socket permission error. No controller
mathematical test, independent review, or new major-milestone backup is
claimed. The user's earlier Orin `0` report covers only the OLD checker:
`evidence/paired_disagreement_floor_20260924/USER_REPORTED_CHECK.md`.
The research is published on
`research/paired-disagreement-floor-20260924` at commit
`bd5f2465ec40615d99da0622c26487b42bc496af`. The checker results remain
pending.

## 2026-09-24: the paired source activates the interior correction

Review of main at `889a4c88c8aa0634693e9b7db54de6db4fa7c18d` and all
eight requested September 23 commits:
`evidence/REVIEW_2026-09-24_CURRENT_GAP.md`.

The initial tilted Gaussian phases at `t=993/1000` have phase-averaged
changed-coordinate fraction at least `1/10-o_L(1)` and therefore
`eta>=1/1000-o_L(1)` for every fixed source cap L, with constants independent
of L. The new step uses the existing distinguished-coordinate joint
Gaussianization lemma and a scalar covariance comparison; it does not
assume a Gaussian post-update law. Keeping the already-optimized weight p
and writing B for the previous tilted lower constant gives

`liminf alpha_n >= B_int = [B+sqrt(B^2+p^2/(6000*(1+p^2)))]/2 > B`.

The exact expression was the lower bound at the first checkpoint; it is
now superseded above. Proof: `evidence/NOTE_2026-09-24_PAIRED_DISAGREEMENT_FLOOR.md`.
Review is analytic author review only. No check was run at that checkpoint:
the NUKA preflight failed to resolve its hostname. A subsequent user-reported
Orin scalar check and its limited scope are recorded in the receipt linked
above. This supporting lemma required no new major-milestone backup.

This supplies eta control for the INITIAL paired source and makes the
interior term strictly positive. Quantitative control of actual repeated
updates, or a neutral-increment extension with summable excess, remains
missing. The original convergence problem remains OPEN.

## 2026-09-23: stable-skeleton Hamming geometry

If x,y are stable in the same orientation and differ on T, `|T|=t`,
then every i in T obeys `w_i(x)<=2(t-1)`, and
`sum_{i in T} w_i(x)<=4 sigma Q_{A[T]}(x_T)`.
Thus the disagreement set is contained in the `2(t-1)`-light coordinates
of either endpoint.  A stability margin h forces Hamming separation
`d_H>=1+ceil(h/2)`, and the local number of stable states within radius r
is bounded by the corresponding binomial volume on the light-coordinate
set.  This gives actual packing structure on the exact state family left by
the one-vertex stable-state reduction.
Proof:
`evidence/NOTE_2026-09-23_STABLE_SKELETON_GEOMETRY.md`.

## 2026-09-23: one-vertex extension reduces exactly to stable states

For any proposed incident row `a`, the extension objective is
`max_{sigma,x}[sigma Q_A(x)+|a.x|]`.  If
`sigma x_i(Ax)_i<0`, flipping coordinate i raises the oriented quadratic
energy by at least 2, while the absolute row correlation can drop by at most
2.  Therefore the extension score never decreases under such an improving
flip.  Iteration terminates at a one-flip-stable state, giving exactly

`Phi(A+a)=max_{sigma,x sigma-stable}[sigma Q_A(x)+|a.x|]`.

Hence the random-row exact-tail criterion needs to sum only over stable
states, not the full cube.  This is an exact cross-order simplification,
not a heuristic pruning.  Proof:
`evidence/NOTE_2026-09-23_STABLE_STATE_EXTENSION_REDUCTION.md`.

## 2026-09-23: sharp pointwise deficit-disagreement envelope

For any oriented Boolean state x, put
`D=alpha*n-Q(x)` and let
`R=sum_{i: sign(Mx)_i != x_i}|(Mx)_i|`.
Optimizing the exact mean-update interpolation parameter state by state gives

`R <= D + sqrt(2 alpha n D)`.

This is equivalent to the whole fixed-p inequality family, but stronger than
the previously recorded averaged adaptive closure because it is pointwise.
In particular an O(sqrt(n))-near-edge state has only O(n^(3/4)) weighted
best-response disagreement.  Averaging and Jensen give exactly
`f-2e <= 2(alpha-e)+2sqrt(2alpha(alpha-e))`, whose solved form is the
optimized mean-update bound already used for the tilted Gaussian theorem.
Proof:
`evidence/NOTE_2026-09-23_POINTWISE_DEFICIT_DISAGREEMENT.md`.

## 2026-09-23: cap-free weighted-disagreement closure

For any actual phase law, let `R` be the total local-field mass on
coordinates whose synchronous best response changes sign.  Independently
flip each such coordinate with the sample-dependent probability
`p=R/(4 alpha n)`.  Principal restriction bounds the internal flipped-set
energy, and polarization gives `p<=3/4`.  The resulting actual Boolean
update gains at least

`R^2/(4 alpha n)`

conditionally.  Averaging the two phases yields the new distribution-free
closure

`alpha >= e + (f-2e)^2/(16 alpha)`,

or `f-2e <= 4 sqrt(alpha(alpha-e))`.  This is valid for Gaussian, Gibbs,
or arbitrary post-update laws and does not use an operator cap or the
changed-coordinate count `eta`.  It therefore advances the repeated-update
bottleneck: weighted disagreement is now forced to vanish whenever the
source energy approaches the Boolean norm.  Proof:
`evidence/NOTE_2026-09-23_ADAPTIVE_BEST_RESPONSE_CLOSURE.md`.

## 2026-09-23: tilted paired phases improve the bound again

The September 17 Gaussian phases were not optimal at their fixed tilt
`t=1`.  Keeping `t` symbolic in
`R_s(t)=(I+s t M)^2/(1+t^2q)` preserves the paired-variance proof and
the same-order cap removal.  After optimizing the existing Boolean update,
the exact bound is

`B(t)=e(t)-f(t)/2+0.5*sqrt(f(t)^2+(f(t)-2e(t))^2)`,

with `e(t)=kappa*t/(1+t^2)` and
`f(t)=sqrt(kappa*(1-kappa*asin(t^2/(1+t^2))+kappa*t^2/(1+t^2)))`.
The envelope derivative satisfies `B'(1)<0`, so this is a strict
analytic improvement, not parameter noise.  At the explicit rational
choice `t=993/1000`,

`liminf alpha_n >= 0.3258530333538241...`

with update weight `p=0.0971801303973218...`.  This gains about
`5.63291603e-6` over the already optimized `t=1` theorem.
Proof:
`evidence/NOTE_2026-09-23_TILTED_PAIRED_FIELD_LOWER.md`.
Scalar regression:
`tests/test_tilted_paired_field_lower.py`.
Original convergence remains OPEN.

## 2026-09-23: optimized paired-field lower bound

The September 17 paired-field theorem proved the cap-independent limiting
mean-update inputs but froze the update weight at `p=1/10`. Optimizing the
same proved inequality exactly gives

`liminf alpha_n >= B_* = 0.3258474004377944...`

at
`p_*=0.097102496812...`, an unconditional increase of
`6.6449822202e-6` over the previous bound. The closed form is

`B_*=e0-f0/2+0.5*sqrt(f0^2+(f0-2e0)^2)`,

with `e0=kappa/2`, `f0=sqrt(kappa*(2/3+kappa/2))`,
`kappa=2/pi`. Same-order regularization removes the fixed cap exactly as
before. No new premise, family assumption, or finite census is used.
Proof: `evidence/NOTE_2026-09-23_OPTIMIZED_PAIRED_FIELD_LOWER.md`.
Original convergence remains OPEN.

## 2026-09-23: finite interior gap and mean-update correction

`evidence/NOTE_2026-09-23_BOOLEAN_INTERIOR_GAP.md` gives the cap-free finite
bound `Phi(A)-|Q_A(z)| >= epsilon^2 k^3/(96 Phi(A))` for `k>=2`
epsilon-interior coordinates. Its short product proof retains both
one-sided extrema: `max Q_B * max(-Q_B) >= k^3/96`. Principal restriction
and symmetric perturbation inside the cube then give the interior gap.
The layer-cake corollary is
`sum_i(1-|z_i|) <= 1+3[96 Phi(A)(Phi(A)-|Q_A(z)|)]^(1/3)`.

For the existing mean update at `0<=p<=1/2`, let k_sigma count its changed
coordinates (keep the old sign at zero local field), and let
`eta=average_sigma E[k_sigma^3 1_(k_sigma>=2)]/n^3`. The finite inequality is

`(1+p^2)alpha >= (1-p)^2 e+p(1-p)f+p^2 eta/(24 alpha)`.

The added term is new in this update bound. The older asymptotic cubic
one-sided estimate in the September 6 archive is explicitly reused as
prior context, not claimed as a new pairing route. The new direct proof
works at every subset size without a spectral cutoff. It does not supply
the archived missing linear posterior estimate or a one-vertex row that
controls all near-maximizers. No lower-bound constant was retuned.

NUKA ran the new serial algebra check once: 15 checks passed, exit 0.
Full command, hashes, staging path, raw result, and author-review scope
are in `evidence/boolean_interior_gap_20260923/`. There is no live job.
Only local algebra was computationally checked; the analytic theorem is
author-reviewed, without independent human or proof-assistant review.
This supporting result required no new major-milestone backup.

Next unresolved implication: quantitative control of `e`, `f`, and `eta`
under actual repeated updates, or an independent cross-order comparison.
Equation (9) alone can be used for non-Gaussian laws, but gives no field
dynamics. The later September 24 successor note adds a separate finite-time
field estimate; long-time control is still missing. Original convergence
remains OPEN; the canonical lower bound is the latest value recorded above.

## 2026-09-23: coherent excess is pinned at the doubling constant

For every signing, \(m_{2n}\le\Psi(A)+n\), by the Seidel block
\([[A,A+I],[A+I,-A]]\). Combined with \(\liminf\alpha_n>0\), this forces
\[
\limsup\Psi(A_n)/m_n\ge 2\sqrt2
\]
for exact minimizers, and \(\Psi\le 2m_n+Cn\) fails infinitely often for
every fixed \(C\). Claude `deep_review` (`claude-opus-5-5`, effort `max`)
returned PASS-WITH-NOTE, `do_not_branch`. Since \(m_n=\Theta(n^{3/2})\),
\(\limsup\Psi/m_n\le 2\sqrt2\) is the same statement as
\(\Psi\le 2\sqrt2\, m_n+o(n^{3/2})\). That upper bound is sufficient for
the doubling estimate and is not proved. Summability of the error is a
stronger demand and still does not, alone, close existence.

OpenAI `suggest_direction` (`gpt-6-astra`) on the next step: attack the
Paley gaps. Prove \(\gamma_q\le\gamma_p+\varepsilon(p)\) for every prime
\(q\ge Q(p)\), with \(\varepsilon(p)\to0\) independent of \(q\). A liminf
seed then forces the Paley limsup and liminf to agree, hence existence,
without a value. It said not to treat the \(\Psi\) rate or the factor-3
ray alone as sufficient, because a fixed-factor bound with a vanishing
error can still oscillate. Claude's direction call at Opus 5.5 / max
timed out at 680s and returned no verdict.

Restriction gives only the local half of that comparison. For odd primes
\(p<q\), with \(n=p^2+1\) and \(N=q^2+1\),
\[
\gamma_q\le\gamma_p+\tfrac12\Bigl(
\sqrt{1-1/N}-\sqrt{1-1/n}\,(n/N)^{3/2}\Bigr).
\]
A fixed rise \(\delta\) forces \(N/n\ge 1+(4/3)\delta+o(1)\). Consecutive
Paley gaps therefore satisfy \(\limsup(\gamma_{p_{k+1}}-\gamma_{p_k})\le0\).
The same majorant tends to \(1/2\) as \(q/p\to\infty\), so monotonicity
of \(m_n\) does not prove a tail bound \(\varepsilon(p)\to0\) independent
of \(q\). Note: `evidence/NOTE_2026-09-23_PALEY_GAP_MODULUS.md`.
Test: `tests/test_paley_gap_modulus.py`.

OpenAI `deep_review` (`gpt-6-astra`) of the closure strategy returned
BLOCK on one sentence: an increment \(\delta_n=\Theta(\sqrt n)\) does not
by itself produce a non-summable \(\alpha\)-error. The neutral increment
is \(m_n((1+1/n)^{3/2}-1)\). The strategy is the one-vertex extension
bound \(\delta_n\le m_n((1+1/n)^{3/2}-1)+r_n\) with
\(\sum r_n n^{-3/2}<\infty\). That forces \(\alpha_n\), hence \(\gamma_p\),
to converge. S1 and S3 remain sufficient side routes. Doubling alone does
not.

The finite form \(\Psi\le 2m_n+2n\) is already false. The matrix
`evidence/psi_minimizer_excess_20260923/A8_psi40.txt` has \(\Phi=10=m_8\)
and \(\Psi=40\). A census of the \(2^{21}\) first-row-positive switching
representatives found 4200 classes at \(\Phi=10\), none with
\(|Q-2Q_T|>20\). Note:
`evidence/NOTE_2026-09-23_PSI_MINIMIZER_EXCESS.md`.
Test: `tests/test_psi_minimizer_excess.py`. Limit OPEN.

## 2026-09-21: actual-Gibbs covariance floor

The author-reviewed supporting proof is
`evidence/NOTE_2026-09-21_ACTUAL_GIBBS_COVARIANCE_FLOOR.md`.
Its conditional-score identity gives the all-directions matrix bound
`Cov(X) >= D^2/[1+||J||op+2 max_i sum_j J_ij^2]`,
`D=diag(E sech^2(h_i))`. Combining it with actual edge-optimality
controls both half-product phases and the unsigned symmetric Gibbs law.
Whole-row replacement plus a verified density comparison extends the
matrix floor to each actual single-row cavity tilt. The older scalar
row-response result is explicitly reused, not republished as new.

NUKA ran the new serial symbolic check once: twelve identities passed,
exit 0. Full command, input hashes, result, and author-review limits are in
`evidence/actual_gibbs_covariance_floor_20260921/`. No signing census,
unchanged test suite, or old family scan was run. Unfinished pre-existing
untracked work was left untouched. This supporting lemma did not require
a new major-milestone backup; prior checkpoints remain preserved.

Next unresolved implication: a lower bound on the signed internal/cross
pressure-defect integral. The new LOWER covariance bounds do not give an
upper fluctuation bound or control a growing collection of pinned rows.
Keep all operator-norm dependence and optimizer hypotheses. No original
convergence result or improved lower-bound constant is claimed.

## 2026-09-21: correct unsupported asymptotic exclusions

The September 19 operator upper bound does not exclude a sub-half Boolean
norm for plus-I. Its valid conclusion is only that the coarse certificate
`(sqrt(2)||B||op+1)/(2sqrt(2m))` is always at least 1/2 for `m>=2`.
Larger operator norm weakens this certificate, not necessarily the actual
construction. The three construction gaps 2,4,6 do not prove an all-orders
formula or bound the optimal gap from above. CORE §8 and the Paley notes
now distinguish an upper bound on a construction from a lower bound on
the optimum. No closed family scan is restarted.

The September 20 finite shell fixtures cannot exclude an asymptotic
comparison with a Dini error: any finite exceptional set can be covered
by a nonincreasing finite-support remainder. The Monte Carlo threshold
grid also does not certify an infimum over every real threshold. These
scope errors are corrected in the shell note. Its numerical receipts
are preserved, not reclassified as exact asymptotic counterexamples.

These are proof-status corrections, not a new convergence theorem.
The original goal remains convergence, and the paired-field lower bound
is unchanged. Historical entries below are superseded where they make
the corrected exclusions.

NUKA verification: the one changed scalar test
`test_minimal_op_input_gives_certificate_above_half` passed by direct
invocation on its three retained scalar inputs; exit 0. The unchanged
random-signing test and other suites were not rerun. Fresh staging:
`/tmp/mo-scope-check-20260921.Rd9fTlnz`. Staged/local test SHA-256:
`5d61c2a3e8e23c922abc2f96c6c92a3aa000b3974d6a68d35d2edfdc9d7c7b86`.
The general certificate inequality and finite-support Dini argument are
proved in the corrected notes; this small regression does not prove them.
This supporting correction is not a major milestone or destructive edit,
so no new large-drive snapshot was taken. Prior backups remain intact.

## 2026-09-19: direction 2 — discrete-derivative superlevel (started)

2026-09-20 (gpt-6-astra exchange run): numerical evidence challenges the
zero-error energy-shell bound \(W\le 2\sqrt2\Phi\) on recorded exact
minimizers (C5, Paley6, plus-I C5, \(B_{13}\)); the widths were estimated,
not certified exactly. Linearized midpoint \(\mathbb E\mathcal M\)
tracks \(W\) and is also above target. The shifted-threshold samples
approach \(\Psi(A)=\Phi([[A,A],[A,-A]])\) at \(n=5,6\) (12 and 18),
still above \(2\sqrt2\Phi\) on the tested grid. This is not a certified
real-threshold infimum. Φ-drop from a global minimizer is empty.
Identity \(\Psi=\max|2Q-4Q_T|\) stands. The slack
\(|Q-2Q_T|\le\Phi+n\) is exhaustive through order 7 and **false at
\(n=8\)** (plus \(K_4\), rest minus: \(|L|=28>\Phi+n=24\)). On that
signing the centered threshold beats \(2\sqrt2\Phi\) in samples, and
\(h\to\infty\) is worse. Doubling is an \(\inf_h\) at finite \(h\), not
\(\Psi\). `evidence/NOTE_2026-09-20_PSI_COHERENT_PAIRING.md`. Limit OPEN.

OpenAI path-choice: superlevel structure, not Fourier/cut-norm and not
flag algebras. Proved D1–D14. D10 uses a maximizer of \(Q\), not \(|Q|\);
write \(M_+=\max Q\). D14: at \(p=5\), \(m=13\), every Q-maximizer with
\(M_+=22\) has a minus triangle, so \(\Gamma\ge6\ge4\) and
\(\Phi(K)\ge63\ge61=\Phi(C_{26})-4\). Proof: nauty geng enumerated all
163477 unlabeled triangle-free \(\Delta\le6\) graphs with \(e\ge28\);
zero satisfied the Q-max cut inequalities. OpenAI math_review PASS
after a BLOCK on the false \(|Q|\)-maximizer form. Remaining Case B:
\(M_+\le20\) at \(m=13\) (need \(\Gamma\ge8\); the known block attains
equality) and all \(p\ge7\). Limit OPEN.
Note: `evidence/NOTE_2026-09-19_SUPERLEVEL_DISCRETE_DERIVATIVE.md`.
Tests: `tests/test_superlevel_discrete_derivative.py`. Limit OPEN.

## 2026-09-19: exact Phi(K_50)=169 on nuka RX 9070 XT

hipBLAS gfx1201 full projective cube (\(2^{49}\) states, 8311 s):
\(\Phi(K(B_{25}))=169\) exactly. Paley \(C_{50}=175\). Certified undercut
by \(6=p-1\), so \(m_{50}\le169\) and \(\gamma_7\ge0.01697\). Same binary
smoked n=10 \(\Phi=13\) and n=26 \(\Phi=61\). This is still
a finite construction gap, not an asymptotic classification. Receipt:
`evidence/k50_nuka_gpu_20260919/`. Limit OPEN.

## 2026-09-19: Paley-gap attack — spectral scope corrected September 21

The missing inequality is still unproved. The estimate
\(\|K(B)\|_{\mathrm{op}}\le\sqrt2\|B\|_{\mathrm{op}}+1\)
gives \(\Phi(K)/n^{3/2}\le\tfrac12+o(1)\) for near-min-op B;
this upper bound does not exclude an actual smaller limit. A larger
operator norm only weakens the certificate. The three certified undercuts
fit \(p-1\), without proving that formula. Known beaters have 2–3 odd local-field
values and \(A^2\) off-diagonals in \(\{0,\pm4\}\). Matrix Aut (AΓL with
square multiplications) has commutant dimension 2 on \(V_+\), so Schur
does not prove the Max+ frame identity. CORE §4 \(u_{ij}\)-correction is
\(<10^{-3}\) on the n=26 beater. OpenAI `suggest_direction` (after one
timeout): fourth-order non-Gaussian rounding on \(D=A^2-(n-1)I\);
Gibbs interpolation; affine-line amplification (not excluded by the
displayed spectral upper bound). These are suggestions, not new dispatch
authority or a restart of closed families. Note:
`evidence/NOTE_2026-09-19_PALEY_GAP_ATTACK.md`. Tests:
`test_plus_i_opnorm_bound`, `test_beater_magnitude`,
`test_paley_Vplus_commutant`. Limit OPEN.

## 2026-09-19: plus-I lift is the n=10 and n=26 Paley-beater

K(B)=[[B, B+I],[B+I, -B]]. K(5-cycle)=m_10=13. K(m_13-minimizer)=61,
which *is* the n=26 record (not a Paley matching). Paley-F_25 lift to
n=50 has ||K||_op=√61 and **exact** Φ=169 vs Paley 175 (nuka GPU).

## 2026-09-19: why γ_p is not closed

Gaussian CORE §4 is saturated at conference (u_ij=0). Lipschitz plus
small F is false as a route: the n=26 Φ=61 undercutter has switching
distance 122 from Paley, A^2 off-diagonal in {0,±4} with six nonzeros
per row. Max+ can be killed while Φ rises (160 flips, cube max 107).
The remaining object is an almost-conference family in the Paley-op
shell with ρ bounded away from 1. See
`evidence/NOTE_2026-09-19_BEATER_SHELL.md`.

## 2026-09-19: cluster set is Paley n=p^2+1

CORE §8 (corollary of §5 + ρ=1): existence of lim α_n is equivalent to
convergence of γ_p = (Φ(C)-m_n)/n^{3/2} on n=p^2+1. If γ→0 then L=1/2;
if γ→c>0 then L=1/2-c; two cluster points of γ would prove divergence.
Certified: γ_3=0.06325 exact; γ_5≥0.03017 from m_26≤61. No uniform c>0
construction, no o(n^{3/2}) gap proof. Do not reopen gap-2 covers.
Next: a construction with γ≥c>0 on this sequence, or an o(n^{3/2}) bound
on Φ(C)-m_n along it — not another 2n residue census.

## 2026-09-19: n=9 zero-error two-half diamond fails

The directed-half-cut minimax `min_R B(A,R)` on an exact `m_9=12`
witness is **36**. CP-SAT with 86 workers: `B<=32` and `B<=34` are
INFEASIBLE (~3 min each); ILS attains 36. Target `2√2·12≈33.941`, so
the zero-error form of (6.13) fails at n=9. Orders 7 and 8 still pass
(existing two-half geometry, not rerun). Normalized excess sequence
`+0.42,+0.26,−0.19,−0.01,+0.08` at n=5..9 does not stay negative.
Dini `n^{3/2}` still covers the gap of 2. See
`evidence/NOTE_2026-09-19_TWO_HALF_N9_ORIENTATION.md`.

## 2026-09-19: residue (6.20) finite census; honest X cards

Uncommitted work checked on soulkiller and nuka. Soulkiller main had the
two 2026-09-18 cross-transfer handoffs, the reverted-but-kept 2026-09-15
lower-bound note (leave untouched), and `check_real_domain.py`. The
`mo_*.py` sweep scripts were in `/home/nick/`, not the repo; they are now
under `evidence/cross_transfer_20260918/`. Nuka main matched those two
handoffs only. Nuka `quadratic-minmax-limit-leftover-work` still has dirty
k7/p13 Paley-orbit files on `codex/leftover-moment-attack` — E1/residual
route, not reopened.

Finite census of Prop 6.6 residue (6.20): on exact minimizers
`m_5=4`, `m_6=5`, `m_8=10` the residue is 55%/91%/51% of folded pairs and
the Paley-skew `R` misses the diamond by `0.42/0.53/0.34` in units of
`n^{3/2}`. High-α random signings have sparse residue and typically hold.
See `evidence/NOTE_2026-09-19_RESIDUE_620_FINITE_CENSUS.md`. This is not a
doubling proof. Next implication: an `A`-dependent bound of `x^T R y` on
(6.20) for optimizers, or emptiness for large n (already false at n=5,6,8).

X-thread cards in `x-cards/` no longer claim `L=1/2`. Regenerated 2026-09-19
from `scripts/render_x_twopager.py` and `scripts/render_x_lemmas.py`.

OpenAI referee `suggest_direction` on (6.20) timed out once this session
(Codex 180s). Do not treat that miss as a Claude consult.

## 2026-09-17: new cap-independent paired-field lower bound

The new proof `evidence/NOTE_2026-09-17_PAIRED_POLYNOMIAL_FIELD_LOWER.md`
gives `liminf alpha_n >= B = 0.3258407554555742... > 13/40`, with
`B=[81 kappa/2+9 sqrt(kappa(2/3+kappa/2))]/101`, `kappa=2/pi`.

New mathematics: split the actual polynomial-phase sign covariances as
`C_s=C_0+s 2kappa M/(1+q)+E_s`, with `||E_s||_F=O_L(1)`, retain the
PSD even tail, and pair the two local variances using
`(M^3)_ii^2<=q[(M^4)_ii-q^2]`. The resulting field lower is independent
of fixed L. Reusing scalar Gaussianization and the already-completed
Boolean-norm mean update gives the displayed B. Existing same-order
regularization removes L by taking n to infinity before the cap.

Root reviewed the complete analytic chain. NUKA ran the new nine-check
exact scalar/polynomial certificate once, all passed, exit 0. No signing
or family census was run. Proof SHA-256:
`1f4ddcc4eb7f1098ccc480165834fbd784b763ab1ecc7734d0361d7698383a3c`.
Checker SHA-256:
`73fda9a3a7c8dd87831e9eec40cb22e6ce1ca958e7e10c3fe3250cfefb4840e9`.
The receipt and detailed author-review scope are in
`evidence/paired_polynomial_field_20260917/`. This is not independent
human review or formal verification of the entire proof.

Nick clarified that the September 17 revert was requested to remove
duplicate work, not to reject the lower-bound result. Do not interpret
its commit-message paraphrase as a mathematical retraction or permission
to rerun completed work. The prior untracked September 15 note/checker
remain untouched; the old update is an input, not a new contribution.

Convergence remains OPEN. The next unresolved implication is a genuine
cross-order comparison, such as a lower bound on the integrated optimized
pressure defect; this theorem does not supply one. Do not spend a new
campaign retuning the last decimal of B. A separate all-real-domain
checker was drafted for Soulkiller but not run (Z3 absent in default
Python); it is outside this commit and not evidence. No owned mesh
research process was left running.

Verified major-milestone checkpoint (before publication):
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20260917T053401Z-ec5a643658a3-paired-field-global-lower.CFqifY`.
It covers HEAD `ec5a643658a3c8cb74174679fd4f31f483d34aa4` plus the full
uncommitted tree, including the new proof and all untracked work. Actual
mount: `/dev/sda2`, ext4, read-write; bundle, archives, source comparisons,
unchanged refs/status, and checksums passed. SHA-256 of `SHA256SUMS`:
`7ffc45fde203f19bd89b438e85d7af907699371c171bc549746ee3c877e89556`.
NUKA result SHA-256:
`73b0b787df8def4686675cd4804563b62c33843545a32b794fe74a2731212c32`.
This receipt paragraph was added after the snapshot. No earlier backup was
overwritten or deleted.

## 2026-09-12: session summary — closures, m_38 <= 109, nuka ops

**Conditional spectral bridge diagnostic (finite only):** for the fixed
order-four `Phi=4` source, exhaustive enumeration of all 65,536 cross
signings gives conditional value 10 and 184 conditional minimizers, all with
`||B||op <= 2 sqrt(2)`.  The controller and Soulkiller JSON receipts agree
(SHA-256 `0b23ae0975aa6063282f097b0221fb95a9feb876703f18d910b7d47ba22e354f`).
This is evidence for, not a proof of, the unproved asymptotic conditional
spectral bridge; see `evidence/conditional_spectral_bridge_probe_20260912/`.
For the `Phi=4` order-five negative-cycle source, an 88-worker Soulkiller
CP-SAT solve proves conditional value 13; one returned minimizer has
`||B||op=3.3722813232690143` and independently replays on the controller.
This is one finite witness only; see `evidence/conditional_spectral_bridge_n5_20260912/`.
For the order-six `Phi=5` source, the complete 36-bit, 4,096-pair
88-worker CP-SAT model proves conditional value 18; its returned witness has
`beta(B)=14` and `||B||op=1+sqrt(5)`, independently replayed on controller.
Again this is one finite witness only; see `evidence/conditional_spectral_bridge_n6_20260912/`.
For the order-seven `Phi=9` source, the complete 49-bit, 16,384-pair
88-worker CP-SAT model proves conditional value 21; its returned witness has
`beta(B)=21` and `||B||op=2 sqrt(3)`, independently replayed on controller.
The n=5--7 normalized one-witness operator ratios are 1.508, 1.321, and
1.309; descriptive only, not an asymptotic bridge. See
`evidence/conditional_spectral_bridge_n7_20260912/`.

**New finite records and closures since 2026-09-11:**

- `m_16 <= 30` (tie intermediate; `m_16 in [27,30]`). The order-16 completion
  "witnesses" claiming 30 were RETRACTED (zero off-diagonal entries; not
  signings); clean-seed completion floor is 32. Two distinct valid `Phi=30`
  order-16 objects exist (tie intermediate; nuka16 source). The S15
  one-vertex gap is closed: exact optimum 30, reproducing the tie
  intermediate entrywise via a different code path.
- `m_19 <= 39` (one-vertex extension of the 18-winner; witness landed and
  cross-verified on both GPUs).
- **`m_38 <= 109`** — explicit Paley conference evaluation `Phi(C38)=109`,
  improving the spectral bound 115.58 and the coherent-lift 121; verified on
  V100 and RX 9070 XT. Conferences: C14=21, C18=33, C26=65 (record 61
  stands), C30=75 (=record), C38=109. Two-block theorem verified at q=25, 37;
  the `block = m_k` pattern breaks beyond k=9 (blocks 30>20, 47>39).
- **Exhaustive diagonal-lift closures**: order 16 min 32 over all 256
  diagonals (12 attain), order 18 min 39 over 512 (46), order 20 min 40 over
  1024 (2 attain — family exactly closed at its record). Orders 28/30/32/36/38
  sampled: `D=I` optimal-so-far everywhere (order-38 anchor 121 = the archived
  coherent-lift value, cross-validated).
- **One-vertex scans 20->24**: 46, 44, 49, 53, 56 — records 21-24 matched
  EXACTLY by extensions of the 20/21/22/23 winners ("tight chain"
  42->44->49->53->56; the better order-20 object (40) extends to 46 —
  extension quality is not monotone in source value). Bank winners are
  DISTINCT objects from the scanned extensions (same values). The 24->25 scan
  (bank 60) is the open shot.
- ILS floors at ALL records 16-21 under the linear-response machinery; the
  wide-GEMM reformulation gives 100x-class passes (order-36 pass: 2-5 s).
  Tools landed: `scripts/hunt.py`, `scripts/lift_opt.py`,
  `scripts/exhaustive_lift.py`, `scripts/comp_sweep.py`,
  `scripts/paley_conference_eval.py`.

**Nuka ops (important):** the `amd_cupy` wheel is ROCm 7.2.4-soname-locked
(cannot use the installed ROCm 10.0 at `/opt/rocm/core-10.0`; no ROCm-10
cupy wheels are published). Full-array cupy reductions (max/sum/argmax) are
100-450x slow on gfx1201 under the 7.2 stack — use two-stage row reductions
(`av.reshape(-1,4096).max(axis=1).max()`) or hipcc/hipBLAS (ROCm 10: wide
sgemm 0.766 ms/call). The V100 remains ~2x faster than the 9070 XT on these
GEMM shapes. Turn wall-clock budget raised to 7200 s in
`~/.codewhale/config.toml` (backup `config.toml.bak-20260912`).

**Status:** the convergence question is OPEN as before (bracket unchanged);
the finite frontier is saturated under all current methods. Best known:
16:30, 17:32, 18:33, 19:39, 20:40, 21:44, 22:49, 23:53, 24:56, 25:60,
26:61, 28:70, 30:75, 32:80, 36:108, 38:109.

**Historical repo-state note:** the statement below reflects the September 12
session only. It is not a current publication instruction; commits on the
active research mission are normally pushed under the standing agreement.

## 2026-09-11: structural Paley lift family closed as an asymptotic route

The [family study](evidence/paley_structural_lift_family_20260911/README.md)
answers the two questions the earlier structural-lift artifact left open.
A field-generic `GF(q)` construction reaches the fourth and last enumerable
order `q=9` (order 20, exact `Phi=40`), and all four exact points fit
`Phi=N(N+12)/16` exactly. The fit is false: `K^2=(2q+1)I+2(C(+)C)` gives the
exact all-orders bound `Phi(K)<=(q+1)sqrt(2q+1+2 sqrt q)`, violated by the
fit at `q=25` — the first order past the four it was read off. Normalized,
that bound decreases to `1/2` from above, so the family never certifies below
`1/2`; mesh witnesses for every prime power `q=1 mod 4` up to `q=197`
(order 396) give `Phi>=0.468 N^(3/2)` with no downward trend, so it cannot
certify below about `0.47` either. Six independent deep shards agree on
`Phi=222` at order 60 against the fit's 270.

Do not re-run this family for a better constant, and do not restore the
"scalable mechanism" framing: the ceiling and the floor are now both known.
The useful transferable object is the `K^2` identity, which applies to any
`B=C+I` cross block over a conference `C`. Soulkiller, jellyfin, NUKA and
orin all ran; no GPU was needed.

## 2026-09-11: cone/correction integration on actual signings

The [finite mesh experiment](evidence/fixed_repair_path_20260911/README.md)
integrates the imported cone solver and correction-cycle driver with exact
Boolean norm acceptance. Cone-ranked integral pairs escape two of ten
single-edge stalls (22 to 20), outperforming two fixed proposal controls;
only one input reaches 18 under every method. Separately, exhaustive
repair scheduling excludes a no-overshoot bridge for the archived fixed
two-repair witness: optimum normalized peak is 17/32. Soulkiller did the
parallel work; NUKA independently replayed the paths and corrections.
No all-orders comparison follows. Do not rerun these same inputs as a new
search; the missing implication is uniform defect/repair control with order.

The separate full order-4 canonical-gap diagnostic in
`evidence/fixed_repair_path_20260911/` finds no numerical zero-gap cross
completion for an exact source minimizer: observed minimum relative gap is
1/42 across all 65,536 blocks. It is an SDP numerical diagnostic, with raw
primal residuals and independent exact structural replay, not a theorem.

The imported cone/correction pattern was then applied directly to that
same finite numerical majorizer residual, not merely to a Boolean-norm toy.
Across all 65,536 cross blocks, cone-ranked integral repairs improved the
relative gap at 65,046 starts (mean reduction 0.0772162), ahead of the
index-pair (64,754; 0.0712843) and seeded random-pair (64,776; 0.0725753)
controls. Soulkiller used 88 workers and NUKA independently replayed all
262,144 reported endpoints and aggregates. The complete compressed output
and exact scope are in `evidence/fixed_repair_path_20260911/majorizer_gap_repair_README.md`.
This is finite floating-SDP method evidence only: no zero-gap block, exact
certificate, optimizer premise, or all-orders implication follows.

Updated 2026-09-06. Start with `CORE.md` and `STATUS.md`.
The original MO limit is OPEN; `L=1/2` is also OPEN.
The reviewed bounds now satisfy `1/pi < liminf alpha_n <= limsup alpha_n <= 1/2`.

## Low-quota stop, 2026-09-06 09:17 UTC

The user reported only 3% quota remaining. New hunts were stopped; preserve
the [growth checkpoint](evidence/original_mo_growth_checkpoint_20260906/README.md)
and its archive before resuming. It records the exact two-extension method,
finite source-dependent traps, the exact Phi64=248 matrix certificate,
reverse-entry exclusions, and the final exact two-old-edge repair witness.
The proposed delayed-repair path DP was NOT launched. No global convergence
argument was obtained. Do not restart a broad maze or treat finite progress
as a demonstrated route to solving the original problem.

## Latest checkpoint: broad compute campaign

Research commit `902539250598fd21e78a1d9a1f6dbf0233ed0f16` was pushed to
`origin/main` and verified remotely. The one major large-drive backup is
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20260906T053702Z-902539250598-strict-floor-broad-campaign.bzktfR`.
It covers that exact research HEAD, the strict-1/pi theorem, all four raw
campaign packages, and the full repository/history. Archive comparison,
bundle verification, checksums, and unchanged-source checks passed.
The backup receipt SHA-256 is
`30d03c8dfaeb295218ee5ef1f603c21d801e21ac0ca9b4829d7d20accb265ede`;
see [publication.json](evidence/original_mo_broad_campaign_20260906/publication.json)
for complete provenance. This navigation/receipt update is later metadata,
not an additional research result. The research snapshot's focused status
and documentation gate passed 38 tests in 2.11 seconds.

The [campaign handoff](evidence/original_mo_broad_campaign_20260906/README.md)
and its [hash/count manifest](evidence/original_mo_broad_campaign_20260906/manifest.json)
preserve the final two-GPU/100-worker run, started from
`6bcd7d46f307d0e55141244daa3e58044f32cf55`. At least 28,555,014 exhaustive
candidate-score evaluations were recorded; these are calls, not globally
distinct signings. All owned search jobs completed naturally.

Four self-contained archives include sources, seed snapshots, retained raw
candidate data, profiles, witnesses, exact replays, and explicit provenance
limitations. In particular, recoverable CPU-v1 counts are lower bounds,
heuristic spin maxima are not upper bounds, and rejected kernel diagnostics
are not accepted results. Independent field-update enumeration verified
norms 61 at order 26 and 80 at order 32. The campaign README gives the exact
replay command and explains why the new finite data do not imply convergence.
Unpublished analytic scratch in the independent archive is not a reviewed
theorem artifact; the last reviewed global strengthening remains the strict
1/pi lower at the starting commit. Do not restart unchanged censuses.

The next target is still an all-orders convergence or nonconvergence
argument, through any valid route. In the optional amplification route,
sampled lifting performance and an additive-n finite audit supply no uniform
near-minimizer comparison or Dini error. The existing coherent counterfamily
already excludes an all-source version based only on order-scale bounds.

## Preservation and reset

The previous residual worktree, including all 48 uncommitted files, is
preserved at `archive/2026-09-05-paley-research`:
`ad8c6920412af0b3c23629afe2a9e95060c5471e`.
The separate 22-file dirty main snapshot is preserved at
`archive/2026-09-05-main-local-edits`:
`c2e13218cceb7e1fb36de8f2625bf4c4a7c0a606`.
The active checkout is `/home/nick/quadratic-minmax-limit`, branch `main`.
See `ARTIFACTS.md` for the exact scope and replay of historical documents.

The canonical entry documents no longer enforce Paley residual (ii),
gap-two optimality, a conjectured value, or a particular amplification
construction. The original-problem status is separate from route-local
predicates. Valid local results retain their stated scope and evidence.

## Next mathematical work

The [cap-free source milestone](evidence/original_mo_cap_free_source_global_gap_milestone.json)
preserves two reviewed original-source extensions. Section 8 of the
[all-law tail theorem](evidence/NOTE_2026-09-06_ALL_LAW_SECOND_MOMENT_TAIL_GAIN.md)
proves an unspecified eventual uniform gap above 1/pi for ALL complete
symmetric zero-diagonal signings. It proves neither convergence nor a
numeric gap; F_1(1) bounds only the excluded saturation sequence.
For M=A/sqrt(n), the same note gives `liminf alpha(A)>=2/5+7/55000`
if EVERY fixed C'>5/3 has only o(n) eigenvalues with |lambda(M)|>C'
and `limsup tr|M|/n<=4/5`. No operator cap or full limiting law is needed.
The [cap-free near-flat theorem](evidence/NOTE_2026-09-06_ORIGINAL_SOURCE_NEAR_FLAT_CAP_FREE_GAIN.md)
retains `5kappa/8+16/3125>2/5+3/1100` from the FULL law
`(9/25)delta_0+(8/25)(delta_(5/4)+delta_(-5/4))` alone, kappa=2/pi.
The gain uses the full original source and Boolean rounding, with fixed
smoothing first and n->infinity before smoothing is removed. Do not infer
a fourth-moment bound, a uniform tail rate, or covariance control for the
unsmoothed update. Preserve prior records; global order comparison remains OPEN.

The new [cross-spike/bulk upper milestone](evidence/original_mo_cross_spike_bulk_upper_milestone.json)
contains an [arbitrary-profile ORIGINAL-target region](evidence/NOTE_2026-09-06_WHOLE_PROFILE_CROSS_BULK_UPPER.md).
Use ACTUAL K=[[A,B],[B^T,-A]], positive diagonal D with D+/-K>=0,
S=tr D=O(n^(3/2)), and `delta=S tr(D^(-1))/(2n)^2-1->0`.
Evaluated cells have ORIGINAL internal energies p=q_A=0, common cross
energy c, and representatives chosen within the final refined cells.
Put W=D_L^(-1/2) B D_R^(-1/2), u_n=2c/S, m_n=tr(W^TW)/n.
If `liminf u_n>=7/8` and, for every fixed R in (9/10,1), only o(n)
singular values of W exceed R, then the centered-sign base process obeys
`limsup [E max_cell X_z-2sqrt(2)Phi(A)]/n^(3/2)`
`<=2/sqrt(5)-2sqrt(2)/pi<0`.
Completeness supplies limsup m_n<=1/2; CORE's actual lower
`Phi(A)>=n sqrt(n-1)/pi` supplies the ORIGINAL target. No alpha=2/5 premise,
full limiting spectral law, diagonal optimality, or top-radius convergence
is assumed. This is a bulk condition: low-rank operator outliers remain.
The [actual-radius metric](evidence/NOTE_2026-09-06_ACTUAL_CROSS_RADIUS_SHELL_UPPER.md)
is valid for every actual cell. The [spike-mass extension](evidence/NOTE_2026-09-06_LOW_RANK_CROSS_SPIKE_MASS_UPPER.md)
retains the state's spike mass inside the Boolean remainder and pays for
Gaussian projection and weighted conditioning; its allocation theorem
also applies to general weighted fields under its low-rank/dispersion premises.
For the zero-source weak middle law (delta_0+delta_(4/5))/2 and x^TWy/n->4/5,
it gives limsup E max_cell X_z/(2n^(3/2))<=14/25 without top-radius control.
The wider liminf u_n>=4/5, limsup m_n<=2/5, bulk<=9/10 region is an alpha=2/5
diagnostic comparison, not a uniform ORIGINAL-target result below that scale.
All recorded cell/padding errors remain. The trace cap, dispersion, bulk,
and high-u premises are not derived for arbitrary conditional optimizers;
other internal-energy cells and original convergence remain OPEN.

The separately classified [actual central-cell boundary](evidence/NOTE_2026-09-06_ACTUAL_CENTRAL_CELL_LINEAR_WIDTH_BOUNDARY.md)
now shows why improving the CENTERED all-cell linear-field bound cannot
finish this route: actual central cells saturate normalized field width
sqrt(kappa*w), for any feasible D, without dispersion or trace-cap premises.
This is NOT a lower on the Gaussian cross process. At source scale alpha,
a shifted-sign field-upper argument necessarily needs w<=2alpha^2/kappa;
centered w=1 fails for alpha<=1/2. Next address biased central/active-cell
competition or sharpen the cross-process comparison, not another centered
linear-field metric. The scoped upper corollaries above remain valid.

The newer [all-law source-gain milestone](evidence/original_mo_all_law_source_gain_milestone.json)
contains the [uniform adaptive gain](evidence/NOTE_2026-09-06_ALL_LAW_ADAPTIVE_NUCLEAR_GAIN.md).
For ACTUAL complete symmetric zero-diagonal A, the two caps
`limsup ||A||op/sqrt(n)<=5/3`, `limsup tr|A|/n^(3/2)<=4/5` imply
`liminf Phi(A)/n^(3/2)>=35/88+3/1250=2/5+7/55000`.
No limiting spectral law or diagonal homogeneity is assumed; the update
probabilities adapt to actual local fields on the same Boolean source.
The [two-moment transfer](evidence/NOTE_2026-09-06_TWO_CROSS_MOMENT_SOURCE_NUCLEAR_TRANSFER.md)
uses ACTUAL K=[[A,B],[B^T,-A]], positive diagonal D=diag(D_L,D_R)
with D+/-K>=0, and `delta=tr(D)tr(D^(-1))/(2n)^2-1->0`.
Put W=D_L^(-1/2) B D_R^(-1/2), Y=WW^T, and retain the FULL moments
`m_D=tr(Y)/n`, `Delta_D=tr[Y(I-Y)]/n`.
If EVERY accumulation point (m,Delta) belongs to
`R={9/25<=m<=1/2, 0<=Delta<=m[4sqrt(m)-3sqrt(1-m)]^2/25}`,
a common large original principal source supplies both caps above;
its norm comparison transfers the same strict lower back to A.
No full cross or internal law, extra trace cap, optimal diagonal, or
active-face premise is required. A simple sufficient condition is
`liminf m_D>=2/5`, `limsup Delta_D<=1/1600`, with delta->0 retained.
The [endpoint-law transfer](evidence/NOTE_2026-09-06_CROSS_ENDPOINT_SOURCE_NUCLEAR_TRANSFER.md)
is preserved as the Delta=0 special case. The older near-flat theorem
below keeps its larger gap under its narrower law hypothesis.
The ACTUAL source operator cap and paired diagonal-dispersion/moment
premises are not established for arbitrary optimizers; the paired field
is not replaced. No mathematical run was used. Other source regions,
the all-cell implication, and original convergence remain OPEN.

The latest reviewed actual-source milestone (2026-09-06) is
`evidence/original_mo_original_source_strict_gain_milestone.json`.
Its full proof is
`evidence/NOTE_2026-09-06_ORIGINAL_SOURCE_NEAR_FLAT_STRICT_GAIN.md`
(SHA-256 `7726b89e1c39429cde75ff887b981cbd3cf831adb17b04f20193a3c6dbb35298`).
For ACTUAL complete symmetric zero-diagonal signings A, assume
`limsup ||A||op/sqrt(n)<=5/3` and the FULL empirical eigenvalue law
of A/sqrt(n) tends to
`(9/25)delta_0+(8/25)(delta_(5/4)+delta_(-5/4))`. Then, kappa=2/pi,

`liminf Phi(A)/n^(3/2)>=5kappa/8+16/3125>2/5+3/1100`.

This is an ORIGINAL same-order quadratic-norm lower bound. It uses a
robustly normalized positive spectral projector, uniform higher-chaos
mean variance at least 1-kappa-o(1), and trace-of-square first-chaos
alignment. The Gaussianization extension proves a joint limit of ONE
local field and ONE distinguished Gaussian input coordinate, uniformly
over rows; it does not claim a growing-dimensional joint field limit.
An actual independent-coordinate Boolean update with FIXED probability
1/10 improves the positive phase. Its penalty retains the actual 5/3
operator cap, not the limiting nonzero atom 5/4. Weak empirical flatness
does not imply exact finite-order flatness, a large exact kernel, or
absence of spectral outliers. The distribution-free scalar support is
`evidence/NOTE_2026-09-06_ORIGINAL_SOURCE_LOCAL_UPDATE_SCALAR_GAIN.md`
(SHA-256 `7de99c4bbf997fc25eafa2742cb55c220dc13fdf29d0b1ae535358ea8c73f155`).

The separate cap-free transfer is
`evidence/NOTE_2026-09-06_NEAR_SCALAR_INTERNAL_FLAT_LAW_TRANSFER.md`
(SHA-256 `f65ce2200fd926ba969c9bc5bbaf8ecec8a79b8d228e0f17865fc56c9d9775a8`).
For the ACTUAL paired K=[[A,B],[B^T,-A]], take ANY positive diagonal
D=diag(D_L,D_R) with D+/-K>=0. If
`delta=tr(D)tr(D^(-1))/(2n)^2-1->0` and the FULL actual law of
H_L=D_L^(-1/2) A D_L^(-1/2) tends to
`chi_*=(9/25)delta_0+(8/25)(delta_(3/4)+delta_(-3/4))`,
one common original principal A_J, q=|J| with q/n->1, has the
law at 0 and plus or minus 5/4 for A_J/sqrt(q),
limsup ||A_J||op/sqrt(q)<=5/3, and satisfies
`Phi(A_J)/q^(3/2)<=Phi(A)/n^(3/2)+o(1)`.
Completeness and the full second moment force dbar/sqrt(q)->5/3,
dbar=tr(D)/(2n); no separate trace cap or trace optimality is needed.
No cross-law or active-state condition is required. The auxiliary
source only lower-bounds the original norm and never replaces the
paired covariance, cross block, or active field.

Composition excludes the specified ACTUAL near-scalar internal-law
regime with Phi(A)/n^(3/2)->2/5 underlying the strengthened formal
profile below. The older formal certificate boundary remains correct
for its explicitly listed relaxation, which did not include this new
original-source entry constraint; no actual signing was supplied there.
The following older checkpoints are retained as history. Neither small
delta nor chi_* is proved for arbitrary candidate extremizers. Other
actual profiles and the remaining all-cell implication still require
work; unchanged trace-only scans do not establish those implications.
No mathematical run was used. Original convergence remains OPEN.

The latest paired milestone is
`evidence/original_mo_weighted_cross_gain_boundary_milestone.json`.
It completes the weighted transfer previously marked unpublished in
the older scalar-gain checkpoint below, which is retained as history.
Its two proof sources are
`evidence/NOTE_2026-09-05_NEAR_SCALAR_CROSS_SPECTRAL_GAIN.md`
(SHA-256 `ec911854e59788fabbb4e189d47849acedff15a1c80dbd9225a373a49e62d1f9`)
and `evidence/NOTE_2026-09-05_STRENGTHENED_TRACE_PROFILE_BOUNDARY.md`
(SHA-256 `903ac72c78c60706fbcfef09e50abeda0a18fe05976e3efab89d65becdbfccf1`).

For the ACTUAL paired signing K, ANY positive feasible D is allowed
with the SEPARATE cap S=tr D<=C N^(3/2), N=2n. Put dbar=S/N,
delta=S tr(D^(-1))/N^2-1, and let nu be the FULL actual squared-
singular-value law of W_D, including zeros. With m=integral y dnu,
v_2=integral y^2 dnu and g_kappa=sqrt(kappa)-kappa, kappa=2/pi,
uniformly for 0<=delta<=1/512 the actual original cross norm satisfies

`beta(B)/(n dbar)>=kappa v_2/m+g_kappa m`
`-[25kappa C^2+6g_kappa]delta^(1/3)-R_C(n)`, R_C(n)->0.

Here m>=1/(2C^2). No trace optimality, small canonical gap, maximum
diagonal bound or global unweighted operator cap on B is assumed.
A balanced complete submatrix is only an auxiliary ORIGINAL-norm
lower bound; interlacing and congruence return its second and fourth
singular powers to the full original nu. It never replaces W_D,
the covariance, source, or active cell. The uniform marginal CLT
prerequisite and its tail envelope are retained; no finite-n rate is claimed.
For the SEPARATE actual active conditions p=q_A=0 and c=Phi(K),
the same lower holds for u_D=c_D/n with an additional 2sqrt(delta)
loss. Thus near-flat full weighted laws exclude u_D=kappa+o(1)
in this fixed-cap, delta-to-zero branch, without the earlier operator cap.

The paired FORMAL diagnostic then tests a changed profile:
alpha=2/5, f=4/3, u=4/5, m=9/25 and
nu=(16/25)delta_0+(9/25)delta_1. Its specified full/source/cross
conditions, INCLUDING the new entry gain, all pass. Nevertheless the
same reference functional has U_s(t)>71/125>2sqrt(2)/5.
Adding the full ORIGINAL drift z f/2 keeps the certificate above
the target for EVERY signed metric and shifted Gaussian threshold,
including endpoints. One global supporting-line inequality supplies
the squared target margin 41/15625; the kappa enclosure was reused.

This is a lower bound on the FORMAL UPPER certificate, not on actual
Gaussian width or a Boolean norm. No complete signing or actual active
optimizer realizing the profile is supplied. The transfer theorem is
not retracted, and the earlier formal obstruction retains its scope.
A next attempt must add source-entry, Boolean-active-state, frame or
conditional-optimality information, or change the upper argument;
unchanged trace-only threshold/metric scans do not supply that step.
Small delta for optimizers and the all-cell original upper remain open.
No new mathematical run was used. Original convergence remains OPEN.

The latest actual-entry restriction is
`evidence/original_mo_complete_cross_flat_spectral_gain_milestone.json`
and `evidence/NOTE_2026-09-05_COMPLETE_CROSS_FLAT_SPECTRAL_GAIN.md`
(SHA-256 `b30903b22c0b602464a864b78b59be6827bb0c110e6cc382c753f3ea0a16fb20`).
For an ACTUAL n by n complete sign matrix B, choose the SEPARATE
unweighted operator bound d>=||B||op and put
`m=n/d^2>=m_0>0`, `epsilon=1-tr[(B^T B)^2]/(n^2 d^2)`.
Uniformly in these data as n tends to infinity, with kappa=2/pi,

`beta(B)/(nd)>=kappa+(sqrt(kappa)-kappa)m-kappa epsilon-o_(m_0)(1)`.

Here 0<=epsilon<=1-m. Exact flatness of all nonzero singular values
at d is equivalent to epsilon=0; exact or asymptotic flatness therefore
forces a strictly positive leading-order gain over kappa for fixed m_0.
The proof retains the actual complete-entry higher-Hermite variance gain
and supplies its necessary Gaussianization bridge: mixed contractions,
a Gamma fluctuation bound and a characteristic-function equation prove
a uniform scalar absolute-moment lemma. Uniform second moments and an
L2 Hermite-tail estimate justify the limit passage. This is not an
absolute-moment inference from variance alone or a growing-dimensional
joint column CLT. No finite-n error rate or mathematical run is claimed.

For the SEPARATE actual active conditions p=q_A=0 and c=Phi(K),
one has c=beta(B); at scalar scale d the same lower applies to u=c/(nd).
Consequently the earlier FORMAL flat cross endpoint with u=kappa is
excluded in this actual scalar, bounded-operator setting. The formal
trace-relaxation certificate obstruction remains valid on its own stated
relaxation; it is not an actual-signing counterexample.

The unweighted d>=||B||op and m>=m_0 hypotheses are NOT obtained here
from small dispersion delta or trace control of a diagonal majorizer.
Transfer to the actual near-scalar weighted cross law is the next
unpublished implication, being treated separately. This note neither
replaces W_D nor evaluates every active cell, and original convergence
remains OPEN. Preserve the older scoped proofs and their exact premises.

The latest actual coupling and formal certificate boundary are recorded in
`evidence/original_mo_source_cross_trace_boundary_milestone.json` and
`evidence/NOTE_2026-09-05_SOURCE_CROSS_NUCLEAR_TRACE_BOUNDARY.md`
(SHA-256 `106cc8ae8bb4e2d7f4024f18ffc8114e123299a276005b7ce31ebab3ab74e556`).
For ANY positive feasible D, let N=2n, dbar=tr(D)/N,
delta=tr(D)tr(D^(-1))/N^2-1, alpha=Phi(A)/n^(3/2), and let nu be
the ACTUAL squared-singular-value law of W_D, with mean m. The finite
source/cross inequality is

`integral sqrt(1-y)dnu >= [kappa sqrt(m)/(2alpha)](1-1/n)/(1+delta)`
`-sqrt[(2N/dbar^2)(2delta+delta^2)]`, kappa=2/pi.

This needs no trace cap, optimal diagonal, small canonical gap, or active
cell. Its O(sqrt(delta)+1/n) consequence keeps the original matrices;
the direct nuclear transfer requires no auxiliary trimming.

The SAME note also identifies a FORMAL limitation of the listed trace/block
relaxation. At alpha=2/5, f=4/3, u=kappa and
nu=(1-m)delta_0+m delta_1, m=9kappa^2/16, the retained full/source/cross
moment inequalities and block contraction all pass. Nevertheless EVERY
shifted Gaussian sign threshold and signed ellipsoid metric, including
endpoint limits, has formal drift-plus-certificate value above the target
sqrt(2)alpha. The full ORIGINAL drift z f/2 is retained, with
z=|2Phi_Gauss(h)-1|; the certificate's noise term is bounded below by
sqrt(1-z^2)L_0, L_0^2=40501/125000>8/25.

These formal parameters are not realized by complete signings or actual
active Boolean states in this note. A lower bound on this UPPER certificate
is not a lower bound on actual Gaussian width or the original norm.
The next step within this route is an additional actual entry/active-state
constraint, or a different upper argument, beyond the listed trace data.
Do not repeat threshold/metric scans on the unchanged relaxation. The pi
enclosure was reused analytically; no new mathematical run was needed.
Original convergence remains OPEN; this is not a signing counterexample
or an impossibility theorem for all methods.

The latest delta-only normalization is
`evidence/original_mo_delta_normalization_milestone.json` and its proof
`evidence/NOTE_2026-09-05_NEAR_SCALAR_DIAGONAL_SPECTRAL_NORMALIZATION.md`
(SHA-256 `c679c9155845aa2b51c55e72b781a72f7122f27cb4b2d7c8be69fec178172fd2`).
It permits ANY positive feasible D with the SEPARATE cap
`S=tr D<=C N^(3/2)`: neither trace optimality nor small canonical gap
is required. With dbar=S/N, r=(N-1)/dbar^2 and mu_j the j-th absolute
moment of the ACTUAL full weighted contraction T, it proves

`2Phi(K)/S>=max{kappa(1+r)mu_3/(2r),kappa r/mu_1}`
`-O_C(delta^(1/3)+N^(-1/2))`, with `mu_2=r+O(delta^(1/3))`.

The proof's principal signing is only an auxiliary ORIGINAL-norm lower
bound. Interlacing and congruence transfer its moments back to the FULL
actual T, including exceptional coordinates. It never replaces the
source, covariance or W_D. The finite phase and nuclear inequalities
are (4.3) and (5.2); no mathematical execution was needed.
For EXACT scalar D, mu_3=r(1-gamma), so the phase term remains useful
at positive gamma where the previous masked-gap estimate was vacuous.
That identity is not silently imposed on near-scalar D with outliers.

The same lower transfers to u_D=c_D/n only on the separately active
original face p=q_A=0, c=Phi(K)>=0, at error 2sqrt(delta). Small delta
is still a hypothesis, not established by source or conditional
near-minimality. The next use must couple actual full and cross spectra
at the actual norm scale, rather than enlarge scalar D and recover the
old attenuation loss. Smaller-normalization and all-cell width estimates
remain open, as does the original convergence problem.

The latest evaluated small-gap package is
`evidence/original_mo_small_gap_evaluation_milestone.json`:

- `NOTE_2026-09-05_FULL_SDP_GAP_ORIGINAL_PHASE_BOUND.md`
  (SHA-256 `1d36878bdd157be36b1e935f0e92a0e977cbbabb1bbf23784a645860ac1142c0`)
  constructs two ACTUAL unit-diagonal PSD Gaussian phases with the same
  coordinate normalization. Subtracting their ORIGINAL quadratic energies
  gives the coefficient kappa/2 directly, not through beta(K)<=4Phi(K).
  Here D is trace-optimal for the FULL SDP, S=tr D=tau(K), q=N-1,
  and gamma=(S-tr|K|^3/q)/S. Under a fixed original norm cap,
  `Phi(K)>=kappa S/2-O(N^(3/2)sqrt(gamma)+N^(5/4))`.
  Its finite bound retains the actual weighted mask loss. It is vacuous
  for gamma>=1/4; do not reuse it as a complementary large-gap gain.
  The conclusion `u=c_D/n>=kappa-o(1)` additionally needs the ACTUAL
  active pure-cross conditions p=q_A=0 and c=Phi(K), with N=2n.
- `NOTE_2026-09-05_SMALL_GAP_PURE_CROSS_UPPER.md`
  (SHA-256 `035c8e9d042fe8b54773784988356d16ed7c1257f35c470c5c64aa68dd65cfa6`)
  evaluates the actual
  squared-singular-value measure of W_D, including zeros. The exact
  sign-square identity and compatibility give
  `m=integral y dnu(y)=u^2/f_n^2+o(1)`, where c=f_n n^(3/2).
  For standard centered signs, at fixed t=3/5, concavity of A and B's convexity bound
  EVERY actual measure by the algebraic expression (3.5); no Dirac law
  or common extremizing measure is assumed. For
  f_n tending to sqrt(2), gamma tending to zero and the active conditions
  above, the resulting cell upper is
  `limsup E max X_z/(2n^(3/2))<=17677/25000<1/sqrt(2)`.
  The monotonicity argument covers all u>=kappa up to vanishing errors.

Both proofs and their complete review provenance are in the manifest.
Exactly eleven new fixed Fraction comparisons passed one soulkiller run;
result SHA-256
`0ea064435322e698b8e33a4d9bce8ab29156e3cfe013c9885f1f35e205156e41`.
The squared strict margin is `23671/625000000`. The earlier pi enclosure
was reused, not recomputed. The replay artifact is
`python3 evidence/original_mo_small_gap_pure_cross_rational_certificate.py`;
do not rerun unchanged arithmetic merely for another receipt.

This evaluates a previously unevaluated ACTUAL-law diagnostic face, not
the supremum over all coupled original/weighted cells. The general
formula retains f_n; the desired bound is still `F<=2sqrt(2)Phi(A)`.
If Phi(A)/n^(3/2) is below 1/2, the f=sqrt(2) result alone does not meet
that smaller target. The next implications are a bound at the actual
smaller normalization, control of nonzero original internal energies,
and a genuinely complementary positive-gap argument. A norm cap or
optimizer label does not supply small canonical gap. Original all-orders
convergence remains OPEN; none of these route-specific premises is a
necessary condition imposed on every possible convergence proof.

The latest quantified compatibility package is
`evidence/original_mo_gap_compatibility_milestone.json`:

- `NOTE_2026-09-05_FULL_SDP_GAP_WEIGHTED_COMPATIBILITY.md`
  (SHA-256 `3a1367bab1fe73aa24c0edbdb1bb583546e28ae82148f4cf5af749e49b9778f0`)
  uses the canonical primal of the LITERAL complete K and ANY attained
  trace-optimal same-diagonal majorizer D. With S=tr D, q=N-1 and
  g=S-tr|K|^3/q, weighted residual squares are at most 4qg. The exact
  squared Frobenius norm of the inverse-weighted commutator is
  `2(S tr(D^(-1))-N^2)`, giving
  `delta<=4Sg/(qN^2)`. Uniform cube rescaling then proves
  `Phi(K-(S/N)T)<=S sqrt(delta)` for T=D^(-1/2)KD^(-1/2).
  The ORIGINAL source energy errors are at most 2N sqrt(delta), and
  the cross error at most N sqrt(delta), after scaling by S/N.
  No maximum-diagonal bound, nonsingular K, or unique optimum is needed.
  Its original-zero-source corollary compares two individually PSD
  Gaussian fields at O(N^(3/2)delta^(1/4)) cost. The pure-cross field
  retains actual W_D,c_D; its width is NOT evaluated by this corollary.
- `NOTE_2026-09-05_DIAGONAL_MAJORIZER_METRIC_STABILITY.md`
  (SHA-256 `ab473024c6ec7f2c87377c48bdf58a159236dea954f68df30dd6a32716875c1a`)
  applies to ANY actual majorizer D, not only an optimum. Constant field
  diagonal and a nuclear-norm congruence estimate control both exact
  resolvent traces and their cancellation. For 0<=delta<=1,
  `|B_D-B_flat|<=3sqrt(w)N^(3/2)delta^(1/4)/sqrt(1-|eta|)`.
  Its (5.1) transfers the all-ACTUAL-cell upper on each fixed compact
  eta window, with the original drift and old bin/selection errors.
  B_flat is a NUMERICAL reference, retaining actual PSD M_theta and
  actual contraction L_D. The representative's weighted c_D need not
  be constant through a bin, so this is not an exact scalar-I shell
  constraint throughout that bin. Every representative is chosen within
  its FINAL refined original/weighted cell.

Both paths above are under `evidence/`. Complete author, root and
independent reviews are recorded in the manifest. These two analytic
proofs needed no mathematical execution, signing census or optimization;
the previous arithmetic certificates were reused without rerunning them.
No source signing, src module, test or global predicate was changed.

For bounded `S/N^(3/2)`, a relative canonical gap g/S tending to zero
gives delta tending to zero. This is a CONDITIONAL actual regime, not a
property established for every exact original or conditional minimizer.
Do not replace K by a purported contraction K/(S/N), remove its rare
diagonal outliers without accounting for them, or invoke an indefinite
scalar tensor covariance. The metric window must be fixed before its
asymptotic limit; the error is not uniform at |eta|=1.

The live next implications are an evaluated actual weighted trace upper
in the small-gap range and a correctly normalized full-K ORIGINAL-norm
argument for the complementary range. Rectangular beta bounds can lose
an essential factor through beta(K)<=4Phi(K); they cannot silently be
read as a quadratic-norm rounding gain. Neither these route-specific
targets nor the new compatibility bounds prove original convergence.

The latest same-source package is
`evidence/original_mo_weighted_covariance_milestone.json`.
Its four analytic results are:

- `NOTE_2026-09-05_DIAGONAL_MAJORIZER_CROSS_COVARIANCE.md`
  (SHA-256 `0b3921d43d88424457ad2ed777ee158e8ac34c6751c995f0c3b86aee870e95ff`)
  chooses D with D+-K positive for the LITERAL complete block signing.
  The exact cross correlation is `R_D=I+Q(A tensor A-S_B+I)Q`,
  `q_ij=1/sqrt(d_i d_(n+j))`; its operator norm is below three.
  A norm cap supplies `tr D=O(N^(3/2))` and local correlations O(1/N)
  without trimming or changing A,-A,B. The complete weighted Hermite
  decomposition gives an O(n) retained-profile cost; the resulting
  conditional ORIGINAL-norm Gaussian floor has O(n^(16/11)) error.
  The separated even series is used only when epsilon<=1/2; the
  remaining bounded orders are treated separately. Dropping only the
  independent Gaussian variance padding costs O(n).
- `NOTE_2026-09-05_DIAGONAL_MAJORIZER_WEIGHTED_SHELL_UPPER.md`
  (SHA-256 `9aec82a5e808837ea626f2fd85f526cda1fffe883929711dfc2c6f396392f15f`)
  proves exact positive weighted linear fields. Actual representatives
  and width-1/n bins handle real weighted energies with O(sqrt(n))
  comparison error; selecting all original/weighted cells costs
  O(n sqrt(log n)). The same D majorizes the ORIGINAL cross form H_B,
  so D-eta H_B has exact shell radius `tr D-2eta c` using unweighted c.
  Equation (4.6) is the full all-actual-cell upper, with exact two-trace
  field width (4.5). Its weighted feedback c_D and internal p_D,q_D
  remain distinct from the original drift `(p-q)/2+s c`.
- `NOTE_2026-09-05_SCALAR_TEMPLATE_CUBIC_ALIGNMENT.md`
  (SHA-256 `60037f67234fbca8c17ee90bf52c7f4346b24e5f18eb5f2c922ebbd2d9382c2a`)
  proves `j_3>=-1+2s^2/mu` for ACTUAL matched optimal frames.
  For finite `tau(C)=p q`, this strengthens the Gamma UPPER-certificate
  exclusion to `q>=12/5 => Gamma(C)>283/200>sqrt(2)`.
  It crosses q=1+sqrt(2), the particular weak-Dirac diagnostic barrier.
  Section 6 separately stipulates leading energy sqrt(2), derives its
  variable-u expression, and takes n to infinity at fixed eta before
  eta tends to one. It does not infer actual Boolean saturation from
  a Gamma cap or prove arbitrary nonsymmetric attainability.
- `NOTE_2026-09-05_TENSOR_DEFLATION_FIXED_CAP_RATE.md`
  (SHA-256 `22febfa722afb3e18878f23f8e140895da90a3eb41fe0179356b08232d44f27a`)
  constructs actual complete sources under each FIXED norm cap C>1/2.
  Their tensor positive-part Gaussian repair has a uniform-rate lower
  of order n^(3/2)/sqrt(K), for both tensor signs and for the symmetric
  zero-diagonal quadratic norm. The amplitude is fixed before K, then
  n grows. No assertion is made for C=1/2, exact source minimizers,
  adaptively coupled slack and K, or the full A tensor A-S_B+I repair.

All four note paths are under `evidence/`. Each complete proof has an
independent review, with author/root collaboration disclosed in the
milestone manifest. The cubic note adds exactly five rational comparisons,
run once on soulkiller; the previous 28 clipping comparisons are reused.
The replay artifact is
`python3 evidence/original_mo_scalar_template_cubic_rational_certificate.py`.
Do not rerun unchanged arithmetic for another receipt. There were no
signing censuses, numerical optimizations, src-module or predicate changes.

The live unresolved implication is a sharp upper evaluation of the
weighted-shell note's (4.6) on ACTUAL coupled cells, using source and
conditional optimality. In particular its (5.3)-(5.6) retain the explicit
weighted/unweighted Delta_B and internal Delta_A discrepancies; setting
them to zero is not justified by the trace cap. The conditional Gaussian
floor does not supply this upper evaluation. The new covariance avoids
scalar attenuation and the generic deflation loss, but original all-orders
convergence and the proposed sharp dyadic inequality remain OPEN.

The new actual-sign realization package is
`evidence/original_mo_hadamard_template_milestone.json`. Its three complete
proofs passed independent reviews:

- `NOTE_2026-09-05_HADAMARD_SPARSE_FLIP_TEMPLATE.md`
  (SHA-256 `0d2355f94734b4c1e950c1e05c6df75df38b5ce181ba7fce550a4245e11328ed`)
  constructs actual cross sign matrices with flat singular bulk, finite
  outliers and asymptotically scalar-optimal SDP duals. The finite-template
  completion Gamma is an UPPER on their Boolean norm, not an attained value.
- `NOTE_2026-09-05_SCALAR_TEMPLATE_GAMMA_BOUND.md`
  (SHA-256 `bd5997203c52895744a078048e206241996c46ef485e8975d7955b73be41f1c6`)
  uses matched optimal frames and exact quadratic Hermite cancellation
  to prove Gamma>283/200>sqrt(2) when q>=5/2 AND tau(C)=p q for
  the finite template. This excludes that upper certificate, not the
  actual matrices' Boolean cap.
- `NOTE_2026-09-05_HADAMARD_BOOLEAN_ALGEBRA_LOWER.md`
  (SHA-256 `68ce3f2f2a8fa2280208a9e145f508b6c2b2520d81e83185f579aaac89838a5d`)
  modifies the background to fix an entire Boolean algebra. Dense exact
  block-mean grids give a genuine actual lower Lambda_I. For PSD templates
  Lambda_I=Gamma and the actual normalized Boolean norm converges to it.
  With a symmetric POSITIVE top frame, actual liminf>1.524049912 for
  q>=5/2. Bipartite scalar SDP optimality alone is not that hypothesis;
  symmetric dilation changes the template and the actual sign family.

All three note paths above are under `evidence/`. The published rectangular
Bernstein theorem is stated and applied explicitly. One bounded soulkiller
run verified 28 exact rational comparisons for the clipping constants;
the later actual lower reuses that result without another run. No matrices
were sampled or enumerated. The live missing implication remains actual
low-norm nonsymmetric attainability and source/conditional-shell compatibility,
or a general upper using those constraints. These constructions are not
conditional optimizers and do not establish original convergence.

The preceding evaluated moment frontier is
`evidence/NOTE_2026-09-05_SCALAR_MOMENT_FEEDBACK_DIAGNOSTIC.md`
(SHA-256 `cc3869aa35b88ae50425c29cb78e3d4ced9b73e24731f54556fbd0b39fab1e9c`).
At the old scalar endpoint, strongest source feedback plus rank-four
repaired positivity gives normalized squared upper `<9/20<1/2`.
The explicit fixed-metric repair-trace bounds require bounded scalar q,
not a conference-scale cap on A. Weak feedback still leaves a uniformly
positive gap for a formal Dirac moment law, even with the entire mixed
rounding family and its exact fourth-moment refinement. This is only a
counterexample to sufficiency of that MOMENT RELAXATION. The law does not
supply the top singular value and optimal Gram of an actual scalar dual,
an actual complete signing, or compatible source and joint-shell data.
Do not turn failure of an upper certificate into an actual width lower.

The literal old Krivine endpoint is already excluded for actual matrices
by [Braverman--Makarychev--Makarychev--Naor, Theorem 1.1](https://web.math.princeton.edu/~naor/homepage%20files/GroKri.pdf).
The explicitly defined `K_G=pi/(2 asinh(1))` in these diagnostic notes is
the elementary Krivine bound, not the exact real Grothendieck constant.
The retained-moment insufficiency theorem is still valid; it is not a
claim of insufficiency after imposing every published constraint. Actual
realizability work must move off that excluded exact endpoint and examine
admissible nearby ratios or a uniform range, not repeat its realization.

The new actual-matrix constraints supporting this evaluation are:

- `NOTE_2026-09-05_CROSS_SINGULAR_MOMENT_ROUNDING.md`: filtered cubic
  rounding with an exact quartic error and a cap-free clipped variant.
- `NOTE_2026-09-05_CROSS_SDP_COMPLEMENTARITY.md`: every optimal diagonal
  is block-balanced; its canonical-primal gap controls weighted residuals.
  Zero gap is equivalent to equal NONZERO singular values and forces a
  scalar optimum. A scalar optimum alone is not the converse.
- `NOTE_2026-09-05_ORIGINAL_PHASE_SPECTRAL_MOMENT.md` and
  `NOTE_2026-09-05_ORIGINAL_PHASE_MOMENT_BOOTSTRAP.md`: actual positive
  and negative source phases yield cubic and nuclear constraints. The
  bootstrap retains `2(n-1)+osc diag(A|A|)` with `O_C(n^(5/4))` ORIGINAL
  norm error under only `Phi(A)<=C n^(3/2)`, without replacing A.
- `NOTE_2026-09-05_CROSS_TENSOR_MIXTURE_SIGN_DEFECT.md`: actual canonical
  negative sign mass is at most half its SDP gap, or one quarter for a
  scalar optimal dual. Tensor mixing yields an explicit limiting curve
  strictly stronger than the cubic-only constraint below beta/tau=2/pi.
  Its `O_(C,t)(n^(5/4))` error requires t fixed before the n limit.

All paths in that list are under `evidence/`. Each complete proof has an
independent review; exact hashes, source aliases and reviewer roles are in
`evidence/original_mo_spectral_rounding_milestone.json`. No numerical
mathematics or signing census was used. The live next step is to exploit
actual optimal-Gram/coordinate and source-cross compatibility, or obtain
a sharper upper using it; optimizing the same weak-feedback moment-only
functional again does not address its now-proved insufficiency. The
original all-orders convergence question remains OPEN.

The underlying Gaussian upper is
`evidence/NOTE_2026-09-05_BOOLEAN_ELLIPSOID_SHELL_UPPER.md`
(SHA-256 `ede1b62a26a636179d918ba84a48d122ab013c38175bdb9cd164bcfd8bfeb9aa`).
For actual PSD C, positive P and nonnegative diagonal E<=P on a Boolean
shell z^T P z=q, it proves the exact completion-square remainder (3),
not merely a uniform sphere-to-cube multiplier. The diagonal-metric
limit is the exact cube width. Equations (12)-(17) completely evaluate
the weaker diagonal-affine specialization, including negative parameters
and singular-metric limiting infima. The stronger two-trace expression
(18) retains a trace with BOTH signs; do not substitute separate upper
bounds into it without checking the combined expression. The actual
cushioned scalar diagnostic improves the old bound but still exceeds
the desired leading constant. An indefinite reference is not a covariance.

The accompanying fixed-internal-block tool is
`evidence/NOTE_2026-09-05_CROSS_ONLY_OPERATOR_REGULARIZATION.md`
(SHA-256 `27d9ab77768e8b7afa2d48d041cf3fe6bf3b66e8b16e481ca12abcf906a28d4f`).
Its exact loss is the two selected A-cut norms plus `2n sqrt(s)`, where
s counts exceptional cross rows and columns. For `||A||<=K_A sqrt(n)`,
the normalized loss is at most `(2+sqrt(2)K_A)sqrt(Lambda C/K)` and
the new cross operator cap is `(K+8)sqrt(n)`. The source A,-A is unchanged.
Near-source selection and subsequent cross regularization have separate
slacks and cross cap `O(epsilon_A^(-4)epsilon_B^(-2))`. Do not transfer
exact optimizer properties to either regularized object or overlook
competition between this cap loss and the evaluated Gaussian gain.

Both complete proofs have independent reviews. Their provenance is in
`evidence/original_mo_boolean_ellipsoid_milestone.json`; the two elementary
scalar-check offloading exceptions are recorded there, not relabelled
as remote checks. The actual all-shell leading comparison remains open.

The current joint-shell package has three independently reviewed proofs:

- `evidence/NOTE_2026-09-05_CONDITIONAL_CROSS_JOINT_SHELL_UPPER.md`
  (SHA-256 `64d68bb2feaa59a8049d6bcc42f3ab94c845249c3088fa618916522412d0a68a`)
  proves the exchange-preserving cushioned field upper and the separate
  masked-cross conditional floor, with raw error `O(n^(16/11))`.
- `evidence/NOTE_2026-09-05_DIRECT_CROSS_COVARIANCE_NORMALIZATION.md`
  (SHA-256 `e4919c8e16461c35efdf2963eaf9fdc1b45c07ccfba33ae1549a07e904f7ac8a`)
  uses the intrinsic cross operator `H=A tensor A-S_B+I`,
  `mu=max(2,||H||)`, and `R_mu=I+H/mu`. The entire threshold covariance
  correction is controlled; `||K||^2<=8 Phi(K)` and an elementary
  conditional norm cap give the same `O(n^(16/11))` Gaussian floor for
  actual cross optimizers over ANY original exact minimizer A.
- `evidence/NOTE_2026-09-05_INTRINSIC_CROSS_JOINT_SHELL_REPAIR.md`
  (SHA-256 `1dcd9b1e76b00887e406e505113c854b80f0661bb3bd69283f6486fb59fa2d53`)
  repairs the intrinsic linear fields by a rank-four PSD correction.
  It proves the genuine upper and retains the leading joint-mismatch
  formula with error `O(n^(5/4))`, uniformly even in vanishing-noise tails.

Use actual attainable `(x^TAx,y^TAy,x^TB_*y)` shells and conditional
optimality to sharpen/evaluate this upper. Do not drop the independent
cushion or mixed exchange term, declare the unrepaired intrinsic field
PSD, or replace conditional optimality by full-order optimality. The
needed leading comparison `F_A^*<=2sqrt(2) Phi(A)+o(n^(3/2))` is not proved.
Even proving a little-o dyadic inequality would not by itself settle
the original all-orders problem. These are optional analytic tools,
not newly mandatory proof architecture. Provenance and backup coverage:
`evidence/original_mo_conditional_joint_shell_milestone.json`.

The new whole-source variational tool is
`evidence/NOTE_2026-09-05_WHOLE_EDGE_SOURCE_PRESERVING_GAUSSIAN_REDUCTION.md`
(SHA-256 `6b22fb3ab1cc878b08fe79b5b57e0e661eaaa792dfc67f850d35db9f1b68bead`).
It uses all UNORDERED original edges and the normalized symmetric
compression `R=(L^2 I-T)/(L^2-1)`, with `T(X)=KXK` compressed to that
edge basis. For n>=3, `0<=R<=3I` for EVERY complete source; at n=2 the
compression is zero and the theorem uses an explicit independent fallback.
The entire even-Hermite correction is handled by a rank-one term and a
four-cycle operator bound. The resulting expected ORIGINAL whole-order
norm error is absolute `O(n^(16/11))`, uniform over deterministic h.

Its full symmetric Gaussian lift removes the diagonal at expected cost
at most `sqrt(n/pi)` and retains the exact augmented replica matrix
`Gamma=<sigma xx^T>`, not a positive-semidefinite substitute. Equations
(25)-(29) prove a negative-current-energy-square variance upper and an
integrated constraint for actual ORIGINAL norm minimizers, with error
`O(n^(16/11))` at `beta=n^(-5/11)`. Both independent complete reads passed.
These are SAME-order constraints. A valid mapping to the required order
upper remains unproved; do not reverse the lower inequality, assume
opposite diagonal blocks for a full optimizer, or treat a shifted
disorder-dependent posterior as another minimizer.

The threshold-optimized extension is now
`evidence/NOTE_2026-09-05_SHIFTED_SIGN_GAUSSIAN_UNIVERSALITY.md`
(SHA-256 `a3ed6d9c3ee73b863c91d069e75baf9973911318a8efe9156ca61e30f55d7e25`)
and `evidence/NOTE_2026-09-05_SHIFTED_THRESHOLD_COVARIANCE_REDUCTION.md`
(SHA-256 `74457650912a515eaf6a209b184e5c1404a13fc48c68464068871ebd61236680`).
The mean-preserving OU proof is uniform in all real thresholds and keeps
every Hermite order and the actual posterior. The even covariance term
is not discarded: its PSD low-rank part has actual Gaussian Boolean-norm
cost `O(Phi(A) sqrt(log(2n)/n))`; the remaining operator error is `O(1/n)`.
Thus ANY exact original minimizer A satisfies the proved one-sided bound
`m_(2n)<=inf_h E Phi([[A,Z_h],[Z_h^T,-A]])+D n^(16/11)`,
where `Z_h=s_h A+2 phi(h)G+sqrt(1-s_h^2-4 phi(h)^2)W`,
`s_h=2 Phi_Gauss(h)-1`, and G has the universal midpoint covariance.
The threshold is fixed before drawing disorder, not chosen adaptively.
Both complete proofs have independent full-read PASS receipts.
The remaining target is an actual evaluated Gaussian upper bound, not
another covariance identity or an unsupported derivative sign.

The underlying zero-threshold rounding reduction is
`evidence/NOTE_2026-09-05_UNIVERSAL_SPECTRAL_MIDPOINT_GAUSSIAN_REDUCTION.md`
(SHA-256 `1fc6f5bbb69038b6ac4ed845d26e0724a0ceb0b5a9d96d01b4554a8e37e6f968`).
For EVERY complete source A with extreme eigenvalues `a,-b`, freely choose
`alpha=(a-b)/2`, `mu=(a^2+b^2)/2`. The exact covariance has operator
norm `(a+b)^2/(a^2+b^2)<=2`, and its arcsine-linearization remainder
is bounded by `(1-2/pi)(2/(n-1)^2+1/(n-1))`. The generic quenched
theorem therefore gives an absolute `D n^(16/11)` expected ORIGINAL
paired-norm error for all sources and all fixed internal energies.
No source regularization is needed: for ANY exact original minimizer A,
`m_(2n)<=E Phi([[A,Z],[Z^T,-A]])+D n^(16/11)`.
The full alpha domain, operator-optimal midpoint and actual-pressure
derivative are proved; operator optimality is not pressure optimality.

The immediate Gaussian upper-bound tools are
`evidence/NOTE_2026-09-05_GAUSSIAN_ENERGY_SHELL_UPPER.md`
(SHA-256 `8bd3507b722d13077cdb47e8eaa47024b8e95144900226ae4e38272795c5c728`)
and `evidence/NOTE_2026-09-05_ONE_PHASE_GAUSSIAN_VARIANCE_UPPER.md`
(SHA-256 `1646f57b060db7fdaf15c2cc8a8766806d2f00297c6749e236d8e814e467bae0`).
The first retains exact source-energy shells and gives a quantitative
one-block width deficit; its central-shell two-field comparison is still
too weak. The second removes the augmented phase at subleading expected
cost and retains the coupled posterior in the actual variance derivative.
The live target is an evaluated Gaussian order upper bound on actual
original minima. Neither a favorable integral sign nor a sufficient
cross-order inequality has been proved. An unspecified little-o dyadic
inequality alone would still not establish convergence.

The following Gibbs-generated-law results remain valid separately. They
are not prerequisites for the freely chosen universal midpoint law.

The new comparison is
`evidence/NOTE_2026-09-05_CORRELATED_SIGN_GAUSSIAN_FREE_ENERGY.md`
(SHA-256 `2e6537d0b1e2c4d8a72cc920e3fee50600d82be32417ba77c733aaedabc141c7`).
Root and both independent complete proof reads passed. For any bounded
Gaussian covariance operator, `n^2` correlated Gaussian signs have the
same quenched critical pressure as their matched Gaussian, up to
`O(n^(17/18))`. The entire posterior and singular endpoint are retained.
The key third central moment is contracted BEFORE taking absolute
values; Gaussian Holder and sign smoothing control the nonsmooth limit.
Covariance matching alone was not the proof.

For canonical sources with `||A||op<=K sqrt(n)`,
`evidence/NOTE_2026-09-05_CANONICAL_COVARIANCE_GAUSSIAN_LINEARIZATION.md`
(SHA-256 `44188dde396587f1d148e01857365b44d1bddbe83d81dc5b085ccee0cdff9854`)
has an exact disjoint-support tensor identity. Its Gaussian covariance
remainder has operator norm `O_K(1/n)`, hence pressure cost `O_c,K(1)`.
The resulting simpler covariance is `(2/pi)Sigma+(1-2/pi)I`.
The remaining live implication is an UPPER comparison of this actual
Gaussian paired pressure against the appropriate optimized smaller-order
endpoint. No such bound has been proved. The new reduction also applies
to sufficiently slowly growing caps (fixed-c error
`O(K_n^4 n^(17/18))`), hence to leading ORIGINAL norm near-minimizers
provided by same-order regularization. It does not assert that every
unregularized or quartic-penalized minimizer has bounded operator norm.

The direct original-norm consequence is
`evidence/NOTE_2026-09-05_EXPECTED_PAIRED_NORM_GAUSSIAN_EQUIVALENCE.md`
(SHA-256 `bff778718c0f357598c035edba4598f2ed67b1c49359c668958afe1c39207df3`).
It compares EXPECTED maximum absolute paired energies with normalized
error `O_K(n^(-1/22))`, with constant `O(1+K^4)`. The auxiliary choices
`c=n^(1/22)` and `epsilon=n^(-1/11)` use the full explicit bounds;
the source covariance-generating temperature is held fixed separately.
Regularizing actual original-norm minima at threshold `n^(1/99)` gives
both objective loss and Gaussian-reduction error `O(n^(-1/198))`.
The next target is therefore a Gaussian doubled-norm upper comparison
on these genuine near-minimizers, not an identification of pressure
surrogates or pointwise closeness of individual cross outcomes.

Work directly with the global optima `m_n`. A genuine advance must compare
orders or otherwise control their normalized oscillation. A construction
checked only on a selected low-norm example need not extend to actual
minimizers. A theorem for every signing under a proved norm cap does apply
to minimizers; neither distinction may be hidden in a hypothesis.

The new same-order reduction is
`evidence/NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md`.
Its SHA-256 is `8a52b7e4f171cc2089a00a6fd288e041d52605f820e49ace419ddd5fe850bec8`;
root and both independent complete proof reads passed.
For every complete signing with `Phi(A)<=C N^(3/2)`, a diagonal SDP
majorizer, vertex trimming and one jointly good random recompletion
give a complete signing at the SAME order with
`||A'||_op<=(K+8)sqrt(N)` and normalized norm increase at most
`2sqrt(Gamma C/K)`, where `Gamma=4pi/log(1+sqrt(2))`.
This applies directly to ORIGINAL norm minima. Bounded-operator
constrained minima therefore approximate the actual normalized minimum
uniformly as the bound increases; an arbitrarily slowly diverging bound
admits leading norm near-minimizers. This is one-sided objective control,
not small `Phi(A'-A)`. The missing implication is a useful order
comparison in this controlled class. Neither bounded operator norm nor
typical restriction has been proved to supply one.

The next regularized comparison is now explicit in
`evidence/NOTE_2026-09-05_QUARTIC_PENALIZED_PROFILE_IDENTITY.md`
(SHA-256 `ad393709abb35ed760986b102e1b86ab4d23c80261efec04f35d03104c821013`).
For the actual minimum of `F_c(M)+lambda tr(M^4)` on the balanced
profile, all edge flips are admissible. Every row obeys
`E_i+8lambda(M^4)_ii+8lambda sum_j M_ij^4<=c^2 d+16lambda d^2`.
Thus the fourth diagonal moments are uniformly bounded. Tensor rounding
and the Boolean norm cap give `sum|Gamma_e|=O_c(N^(3/2))`, uniformly
for `0<lambda<=1`; the diagonal SDP majorizer also bounds `tr|M|^5`.
The exact identity is
`G_N(1)-G_N(0)=c^2/4+lambda(5-9/N)-integral J_N^lambda+O_c(sqrt(N))`.
The error is uniform over `0<lambda<=1`. Each actual penalized flip
gap is nonnegative, has bounded row sums and is `O_(c,lambda)(N^(-1/2))`,
but the mixed weighted gap integral still has no proved favorable sign.
Do not substitute a permutation average for the selected envelope
derivative. Its zero-cross endpoint is twice the penalized HALF-PRODUCT
minimum and is at most twice the penalized symmetric minimum; equality
with the latter is not needed or claimed.

The pressure approximation uses one and the same recompletion in
`evidence/NOTE_2026-09-05_SPECTRAL_REGULARIZATION_PRESSURE_PROFILES.md`
(SHA-256 `2f9f63f603fcae42a952fbae53a2301eaa6b95bbe7bac2e35bcab8997d28d7d7`).
It controls both actual phases for all c in a prescribed compact interval,
with normalized cost `Gamma C c^2/(2K)+O(log(N)/N)`, while retaining
the operator and norm bounds. At fixed c, quartic penalized minima
therefore approximate original symmetric minima within
`O_c(lambda^(1/3))`. Vanishing regularized oscillation would suffice;
it has not been established. The whole-row and multi-edge variational
constraints are now proved in `NOTE_2026-09-05_QUARTIC_PROFILE_ROW_RESET.md`.
The weighted signed force kernel is controlled in
`NOTE_2026-09-05_QUARTIC_FORCE_KERNEL_BOUNDS.md`; the weighted row-tilt
identity does not assert a fourth moment at its endpoint. Independent
coefficient refills in `NOTE_2026-09-05_QUENCHED_BIASED_COEFFICIENT_REFILL.md`
retain the full quenched posterior and exact quartic correction, with
`O(sqrt(N))` replacement error even over all edges. The separate actual
canonical cross law adds at most `(41+88C^2)lambda t n` to the paired
quartic penalty. None of these same-order finite variations supplies
the missing Gaussian endpoint inequality; no new signing census is needed.

The actual-Gibbs structural proofs are
`evidence/NOTE_2026-09-05_NORM_CAP_FIELD_RESPONSE.md`
(SHA-256 `46f6465c9a889dc485b9c24dac6f7fef8849d27271cc86df11b94ab732ed52dd`),
`evidence/NOTE_2026-09-05_EXACT_HALFPRODUCT_SUBCRITICAL_SPECTRAL.md`
(SHA-256 `10dfe02b63aa3c4aa987ce48d4a3e660e90509b43e6a50a1a002ba9ecc1cc522`),
and its strengthening
`evidence/NOTE_2026-09-05_HALFPRODUCT_NEARMINIMIZER_STRUCTURE.md`
(SHA-256 `dccc256d3b7119c666102e54cffe3a2026d31edc1bcd0c4366a15ce92c762f0f`).
A Boolean energy cap gives a positive extensive response to any field
with a positive density of moderate nonzero coordinates, even with
unbounded outside coordinates; the ACTUAL Gaussian posterior is retained.
For EVERY leading half-product near-minimizer at fixed `c/sqrt(N)`,
approximate optimality, eigenvector truncation and sparse pinning prove
`||A||_op=o(N^(3/4))`. Deleting ANY `o(N)` vertices also changes the
full Boolean energy uniformly by `o(N^(3/2))`. Every gap is retained.
These are not exact-minimizer-only properties. Half-product pressure
approaches half the energy WIDTH, not necessarily the absolute norm;
no original-norm transfer or fixed-fraction comparison is inferred.
Complete root and independent reads passed; see
`evidence/original_mo_spectral_structural_root_review.md`.

The singular full-strength criterion is
`evidence/NOTE_2026-09-05_FULL_STRENGTH_SPECTRAL_DEFICIT.md`:
`V_r=tr[-rI-H/mu]_+=o(N)` implies the stated quenched mean failure
and vanishing success probability, not an exponential original-law tail.
The construction-cap example is
`evidence/NOTE_2026-09-05_FULL_STRENGTH_CONSTRUCTION_CAP_HOSTS.md`.
The new subcritical base strengthens this to actual leading HALF-PRODUCT
near-minimizers in
`evidence/NOTE_2026-09-05_FULL_STRENGTH_HALFPRODUCT_NEARMINIMIZERS.md`
(SHA-256 `ad83095163cf8e969e542a6626382dabaa5adb5e2ffce4bfffea274c813b53e4`).
One reused sparse module costs `o(N)` pressure and gives exactly
`V_r=2(1-r)` eventually. This is not an exact-minimum, original-norm
near-minimum or unrestricted selected-outcome exclusion. The separate
`evidence/NOTE_2026-09-05_NUCLEAR_SPECTRAL_BUDGET.md` gives
`Phi(A)>=N^2(N-1)/(pi tr|A|)` and a linear nuclear effective rank under
the relevant objective caps, not spectral flatness. No new mathematical
computation was used in these results.

The actual covariance corollary
`evidence/NOTE_2026-09-05_ACTUAL_GIBBS_COVARIANCE_FLOOR.md` gives a
positive diagonal component of trace at least `chi_c N` in each actual
phase covariance. Thus rank-`o(N)` truncations cannot have `o(N)` tails,
and every integral full cross block has `qbar>=chi_c^2 N^2` under a
fixed Boolean cap. This retires the conditional sublinear-rank/tail
escape at fixed c, not the radial upper comparison, which can be
quadratic as well. The constant is not uniform at zero temperature.

The new unconditional selected-restriction theorem is
`evidence/NOTE_2026-09-05_SELECTED_HALF_RESTRICTION.md`
(SHA-256 `c8a9aa0b8c44fb14f444955fbe3eec8cba8e7f19c01fb8eeb2596418d3416c02`).
Its complete independent root read passed. An explicit odd cycle of
disjoint subsets gives a half-norm restriction at order `2n+1`; a
complementary-phase exchange argument gives boundary error `(n-1)/2`
at order `2n`. Applied to actual global norm minima, these prove
`m_(2n+1)>=2m_n` and `m_(2n)>=2m_n-(n-1)`.
This improves the old fixed-partition/monotonicity estimate, but the
normalized comparison still has factor `sqrt(2)`, not `1+o(1)`.
The missing leading factor is the issue, not the linear boundary error.
Do not confuse selected half-norm restrictions with typical tiny-n
restrictions at the sharper source-normalized threshold.

The exact full-strength identity is
`evidence/NOTE_2026-09-05_FULL_STRENGTH_BOUNDARY_LIKELIHOOD.md`
(SHA-256 `8703433f6118f00dd589d711e9541f558489caa3d13059f8e71405333401fdb2`).
Root and independent complete reads passed. The derivative of the actual
planted log likelihood is a weighted sum of mixed finite differences
under PAIR-DEPENDENT Gaussian boundary laws, and its integral is valid
through singular `rho=1`. An exact actual order-three minimizer refutes
the coordinatewise sign premise; its counterexample context disappears
from the endpoint support. This does not refute the weighted average or
the full-strength finite-step comparison. Retain the boundary support,
full posterior and possible cancellations; the negative prior trace
alone does not control this integral. No computation was used.
The complete root review for both notes is
`evidence/original_mo_boundary_restriction_root_review.md`.

The fixed-strength strengthening is
`evidence/NOTE_2026-09-05_FIXED_WEAK_GAUSSIAN_CUSHION.md`
(SHA-256 `5df7258c4cf99deac09eaeb4a206e1270ffa7add1e49e176b70a4a232eb54d12`).
Root and independent complete reads passed. For ANY latent Gaussian
correlation matrix `S`, conditional independent-sign replacement and
convexity give the actual quenched floor
`[c sqrt(2t) K0-2log2-c^2 t arcsin(rho)/(2pi)]n-o(n)` for covariance
`(1-rho)I+rho S`. Thus a NONEMPTY interval of fixed positive strengths
is excluded at suitable fixed `c,t`, even though its information is
not `o(n)`. Precisely, the gap
`Delta_rho=c(sqrt(2t)K0-1)-2log2-c^2 t arcsin(rho)/(2pi)` must be positive.
The actual centered latent law has `||S||_op<=4n-3` for EVERY generating
host, so the heat-martingale and conditional bounded-difference bounds
make success exponentially rare. Even `exp(o(n))` proposals with these
marginals, including legitimate pre-draw host mixtures, fail; proposals
need not be independent and the internal host may be selected afterward.
This is not a mixture entropy lower bound or an exclusion of `rho=1`.
The complete independent review is
`evidence/original_mo_fixed_weak_gaussian_cushion_exact_review.md`.
No new computation is used. Do not repeat weak fixed-strength sampling
at these parameters or extend this result outside its explicit gap.

The preceding dependent-rounding information theorem is
`evidence/NOTE_2026-09-05_GAUSSIAN_SIGN_INFORMATION_SCALE.md`
(SHA-256 `5846e981204f03230bbfd415443824d1a320840d56b6163267e37ee1b8e5e566`).
Complete proof reads passed. Every sign law satisfies
`D(Q||iid)>=||C-I||_F^2/(4||C||_op)`, with the SECOND-MOMENT matrix
`C=E bb^T`, not a centered covariance absent a mean-zero hypothesis.
For any Gaussian correlation matrix, including singular ones, arcsine
and the Schur product give
`D(sign N(0,Sigma)||iid)>=||Sigma-I||_F^2/(pi^2||Sigma||_op)`.
For the actual centered tensor `H`, `mu=-lambda_min(H)` and
`Sigma_rho=I+rho H/mu`, this implies `Omega(n)` discrete information
at every fixed `rho>0` on norm-capped hosts, including singular `rho=1`.
The proof uses `||A||_op^2<=16Phi(A)` and retains `mu` in the operator
denominator before combining the ratio. No Gaussian determinant upper
bound is used at the singular endpoint. Thus full-strength canonical
rounding is OUTSIDE the low-information exclusion, not proved successful.
On actual half-product minimizers, `rho=o(n^(-1/2))` instead gives
`o(n)` information and is excluded in mean and with substantial success
probability by the following quenched theorem. Strengths outside the new
cushion criterion, the actual Gram--Schmidt law and unrestricted selected
cross blocks remain open. A conditional-law entropy lower
bound must not be extended to arbitrary mixtures over hosts.
No computation is used; the independent general entropy audit is
`evidence/original_mo_entropy_covariance_review.md`.

The preceding iid all-orders cross-block result is
`evidence/NOTE_2026-09-05_IID_QUENCHED_CROSS_OBSTRUCTION.md`
(SHA-256 `97e1aeb3ac25c2570072d9f0ebdb0c4387f739ed3c005ec7b43d30409dd7ade4`).
Root and independent full reads passed. An explicit Gaussian martingale
control in the sourced zero-temperature Parisi formula proves
`P_SK>=K0=4/(3sqrt(pi))>1/sqrt(2)`. A host-free pure-cross pressure lower
bound, Gaussian covariance interpolation, and direct fixed-temperature
Bernoulli replacement give `E F>=(c sqrt(2t) K0-2log2)n-o(n)`.
Against `2R_n<=cn+o(n)`, the gap is positive when
`Delta=c(sqrt(2t)K0-1)-2log2>0`. Bounded differences prove an exponentially
small iid probability of ANY good internal host at such a cross block,
so `exp(o(n))` proposals with iid matrix marginals cannot succeed even
when dependent across proposals. A successful law must have relative
entropy at least `(Delta^2/(c^2 t)+o(1))n` from iid signs.
Thus iid QUENCHED and `o(n)`-information selection are excluded at those
fixed parameters; arbitrary dependent selection is not. The exact
planted-channel identity retains the reverse relative entropy and the
full actual Gibbs prior. No numerical SK constant or new computation is
used. Do not rerun iid samples or confuse this theorem with the earlier
annealed Gaussian-sign obstruction.

The independently reviewed all-orders coefficient results are
`evidence/NOTE_2026-09-05_POSITIVE_CONE_TRUNCATION.md`
(SHA-256 `632adeb92932db37ba1ac218621eb3f7d1b8bd24e8461273abf74a379d79d304`),
`evidence/NOTE_2026-09-05_EXTENSIVE_COEFFICIENT_MOMENTS.md`
(SHA-256 `b07772332265dea635c59a7d293562feedb5c57cb7b66d7850f77c1ffbd4107e`),
and `evidence/NOTE_2026-09-05_POSITIVE_DEGREE_SELECTOR.md`
(SHA-256 `20dae4c37ece2f5c5808595c54941de1b10a241d03b63c4431c76dc373849875`).
The exact central-factorial coefficients are nonnegative. A cutoff at
`k<=K_N=o(N)` loses extensive pressure for fixed `c>pi log2`, even on
actual norm or symmetric-pressure minimizers; the latter require their
separately justified norm cap. In any fixed positive `k/N` band, the
coefficients are within dimension-uniform multiplicative constants of
`E|Q_A|^(2k)/(2^k(2k)!)` for EVERY complete signing. Convergence of the
separately optimized coefficient rates at unbounded fixed `k/N` values
would imply convergence of `alpha_N`, but that transport is still open.
One selected extensive degree per signing already captures log pressure
to `O(log N)`; do not misstate the cutoff theorem as excluding sparse
degree selection. Mixed minimax is legitimate with its quantifiers;
moving a pure minimum through the coefficient sum is not. No new
census or simulation is used by these proofs. The complete independent
review and correction record is `evidence/original_mo_coefficient_quenched_review.md`.

The new fixed-order analytic theorem is
`evidence/NOTE_2026-09-05_EXACT_OPTIMIZED_ORDER_SIX_PROFILE.md`
(SHA-256 `a1469b34118da1bf971c7d53ad0fb8c50525f588a42bf7c4f2dda9b132966fd4`).
Root and independent complete proof reads passed. For ALL `u>=v>=0`,
the minimum of `E cosh(u I+v C)` over complete order-six signings is
`cosh(v)*(3X^2+3Y^2+2Y-4)/4`, where `X=cosh(2u),Y=cosh(2v)`.
For `v>0`, minimizers are exactly `A^2=5I`; there are twelve after
first-row-positive switching normalization. The proof compares every
coefficient on `X=1+p+q,Y=1+q`, not a finite grid. Its success uses the
candidate's exactly quadratic polynomial: low-moment comparisons do NOT
control higher positive candidate coefficients at larger orders.
Along `u=c sqrt((2-t)/6),v=c sqrt(t/6)`, the optimized endpoints cross
exactly once for positive `c`, and
`f6(c,2/17)-f6(c,0)=((sqrt(17)-4)/sqrt(3))*c-log(2)+o(1)` as `c->infinity`.
Thus no temperature-uniform bounded interior excursion holds even at an
actual global optimum. This does not refute a fixed-`c` small-oh order
comparison or convergence. The finite-temperature maximum is not asserted
to occur at `2/17`; the exact left derivative at `t=1` is positive.
Do not rerun the same catalog/grid or treat fourth moments alone as an
all-orders extension. A new argument must control the actual higher
coefficients, selected finite-step pressure, or another order comparison.

The latest finite-step theorem is
`evidence/NOTE_2026-09-05_FINITE_STEP_ROUNDING_ANNEALING.md`
(SHA-256 `058cdd3e17972be45a664b21e720fafd44c744194c2e8f3bcb37e818d474ee0a`).
The full proof passed root and independent reviews. Its Gram--Schmidt
bound retains `log E_nu exp((gamma^2/2) v^T G^-1 v)`; replacing this
log moment generating function by the average quadratic form is invalid.
For ALL `G>0,diag G<=1`, the resulting proxy has floor `c^2 t n/4`.
A separate Gaussian entropy-tilt proof gives the ACTUAL canonical
Gaussian-sign annealed floor `c^2 t n/(2pi)-o(n)`, uniformly over hosts
and admissible centering, with no covariance operator-norm hypothesis.
Here `c,t` are fixed as `n` grows. Since `2R_n<=cn+o(n)`, the respective
annealed certificates cannot give the needed small-oh finite-step
comparison when `c>4/t` or `c>2pi/t`. The Gaussian claim concerns
`log E_B exp F_B`, not `E_B F_B` or `min_B F_B`. The actual Gram--Schmidt
law is not excluded. The preceding local second-moment theorem survives.
Do not optimize the same quadratic proxy or substitute annealing for
selected-outcome control again; shrinking steps and different laws remain
outside the stated obstruction. No finite sample proves this theorem.

The preceding integral construction is
`evidence/NOTE_2026-09-05_INTEGRAL_CROSS_BLOCK_COVARIANCE_ROUNDING.md`
(SHA-256 `c02bcc4d73ca58ba701b80a1fd73fa1c54f928effd5a62fe77daa9925c7d5c01`).
Root and two independent agents checked the complete proof. With actual
opposite-temperature covariances `U,V`, define
`qbar(B)=(tr(B^T U B V)+tr(B^T V B U))/2`, allowing all `n^2` entries
of `B` to be independent choices of signs, including its diagonal.
The complete-sign Gaussian construction proves
`min_B qbar(B)<=n^2-8(a_A')^2/(pi ||A||_op^2)`.
Its sharper form uses the exact negative spectral edge of the centered
tensor matrix; scalar entrywise arcsine is justified by disjoint entry
types, not matrix functional calculus. The host is fixed during rounding.
General Gram--Schmidt covariance rounding additionally gives integral
spectral-tail bounds and retains fixed coordinate squares through diagonal
shifts. The conference-form scalar-shift optimum is not a limitation
theorem for all diagonal shifts or all rounding methods.
The general comparison `min_B qbar(B)<=2a_A'/beta+o(n^2)` remains open;
the sufficient low-effective-rank case is not established for minimizers.
Even that endpoint bound would not control the integrated balanced path.
No new computation is used by these analytic theorems.

The preceding analytic method check is
`evidence/NOTE_2026-09-05_NEAR_MINIMIZER_OPPOSITE_PHASE_COUNTERFAMILY.md`
(SHA-256 `8130ca8c0af67d9976f71f086a79607d0b7b640b1e5c35ba6eb08d87e81324f7`).
Its complete proof passed root and independent review. For fixed `c>0`
and every sufficiently large `N`, paired modules can be planted into an
arbitrary old signing while changing every spin energy by at most
`O_c(N^(11/8))`. Conditional entropy costs only the new vertices;
Rademacher averaging retains the full Gibbs feedback. A simultaneous
thermal/operator event and exact even-module covariance decomposition give
`tr(A U A V)=Omega_c(N^(9/4))`. Choosing an old norm minimizer gives norm
excess `O_c(N^(11/8))`; separately, choosing a half-product minimizer at
the SAME raw `beta=c/sqrt(N)` gives pressure excess `O_c(N^(7/8))`.
Both are leading-order near-minimizers, not merely correct-scale hosts.
They need not be the same family and are not edge-local half-product
minima. Do not extend the counterexample to exact minimizers, or treat
this moment condition as necessary for convergence. No computation is
used in the all-orders proof.

The preceding analytic method check is
`evidence/NOTE_2026-09-05_FULL_ROW_CAVITY_COUNTEREXAMPLE.md`
(SHA-256 `54de76afacf34c7443ece9f5a34c42ef32d741b6fa381a7f5b9412675a1b331f`).
Root and independent full reads passed; no computation was used. A positive,
exchangeable, even arbitrary cavity has a strict minimizing sign row up to
global reversal, yet its actual row-tilted second and fourth moments grow
at least as `sqrt(d)` and `d^(3/2)` at fixed critical row scale. Every subset
replacement and the complete row-noise hierarchy holds. Thus these
inequalities alone cannot prove the desired bounded tilted moments.
No actual quadratic-host realization was supplied. Do not relabel this
as an Ising counterexample or make bounded moments mandatory for convergence.

An independently derived local endpoint calculation retains actual phases.
Let `A` minimize `a_A(beta)=(log Z_+(A)+log Z_-(A))/2`, where
`beta=c/sqrt(n)`, and let `U,V` be its two phase covariance matrices.
The earlier coherent admissible choice in the paired family `A,-A`,
with cross block `B=A+D` and a fair independent signing of its diagonal, gives
`f_(2n)'(0+)<=-beta a_A'(beta)/2+(beta^2/4)(tr(A U A V)+n)`.
The exact derivative minimizes over ALL active block pairs and cross
signings; pairing with the negative is only an admissible upper bound.
The integral construction above allows other cross blocks; this coherent
trace condition is not required for that enlarged choice.
The trace comparison that would bound this derivative above by `o(n)` is unproved.
Even such an endpoint derivative bound would not by itself control the
whole interpolation. The formula is analytic; the fixed-order numerical
check below neither proves nor refutes an asymptotic small-oh comparison.

The preceding two analytic results are
`evidence/NOTE_2026-09-05_ADAPTIVE_PERTURBATION_CORRELATIONS.md`
(SHA-256 `054063ac00e2fda45b676fc9a257cb901f43627e83cf31ce0e061b7c8816bb5f`)
and `evidence/NOTE_2026-09-05_OPTIMIZED_GAUSSIAN_SWITCH_MEASURE.md`
(SHA-256 `9c5090ddf4e1b43222716182ce5de3c51216ad87cb6f216d4bcd3ea70571fa0a`).
Both complete proofs passed root and independent review; they have no
new finite-check coverage. For arbitrary fixed additive edge noise `E`,
edge-local sign optimality gives `sum |Gamma_e|<=4k tanh(beta)+||E||_2^2`,
with rowwise and balanced-profile versions. The physical edge flip is
`-2A_e`, not `-2(A_e+E_e)`. The sharper alternative is
`sum |Gamma_e|<=2k tanh(beta)+Phi(E)`, also groupwise. Thus Gaussian noise
`E=epsilon G` preserves signed Frobenius diffuseness whenever `beta->0`
and `epsilon=o(sqrt(N))`, including bounded noise and arbitrary edge-local
adaptive selections. At fixed critical `c` and bounded `epsilon`, the
balanced-path squared-correlation error is `O_(c,epsilon)(sqrt(N))`.
No corresponding bounded-noise row-operator improvement is claimed.

For `Psi(G)=min_A log E_(sigma,x) exp(sum u_e(A_e+epsilon G_e) sigma x_i x_j)`,
the weak Hessian is the selected smooth Gibbs covariance minus a PSD
switch measure `M`. Its standard-Gaussian-weighted trace is at most
`epsilon^2 ||u||_2^2+epsilon sqrt(2(N+1)log 2)||u||_2`, hence `o(N)`
for critical profiles and vanishing `epsilon`. The proof keeps optimizer
adaptation throughout; an exact order-two cusp shows why switches cannot
simply be dropped. Mixed variance paths need a bounded relative velocity
for this trace estimate. Changing deterministic weights still produces
`sum u'_e A_e Gamma_e`; a heat identity does not remove that term.
The physical-noise-coordinate switch bound is divided by `epsilon^2`.
Do not claim that bounded covariance transport supplies different
deterministic block endpoints or a cross-order comparison.

The coordinatewise switch identity also gives, for GLOBAL Gaussian
envelope minima, `E L_g<=2K_g tanh(u_g)+epsilon^2 u_g K_g`. This is
distinct from the Boolean-energy bound for arbitrary edge-local choices.
The exact changing-profile derivative is
`sum u'_e E[A_e Gamma_e]+epsilon^2 sum u_e u'_e E(1-Gamma_e^2)`
minus `sum (u'_e/u_e) m_e`, where `m_e` is the Gaussian-weighted
diagonal switch mass. The first term remains uncontrolled, even when
monotone variances make switching favorable. In the noiseless case the
signed normalized edge-flip-gap sum differs from the previous `D_N(t)`
by at most `c^4`. A martingale sign-flip generator therefore reproduces
that defect; it does not supply its sign or another independent obstacle.

The preceding analytic result is
`evidence/NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md`
(SHA-256 `96d2675bd0cf1ee48e962b2974a2b8649afc487454a3912044ee1e737c53a9a5`).
Its full integration passed two independent reads. It proves uniform
sparse near-flat rounding, a common diffuse near-maximizing ensemble for
global norm minimizers, and actual signed Gibbs diffuseness for pressure
minima. Along the specified balanced two-block path, the exact formula is
`f_N(1)-f_N(0)=c^2/4-integral D_N+E_N`, with
`|E_N|<=c^3 sqrt(N)/2+c^4/6`. The shared-sign endpoint is exactly twice
the minimum half log-product of the one-sided partition functions, hence
`f_N(0)<=2P_(N/2)(c)`. A lower bound `integral D_N>=-o(N)` would give
dyadic pressure subadditivity; it has not been proved. Do not require
endpoint equality for that direction, and do not treat a bare dyadic
small-oh estimate as all-orders convergence. No pressure minimizer is
silently identified with a norm minimizer.

The added local corollaries give a rowwise signed operator bound and a
bounded cavity exponential normalizer. Slow cooling of pressure minima
produces asymptotically norm-optimal sources with actual near-maximizing
Gibbs ensembles. The missing unsigned star-fluctuation estimate does not
follow from these signed bounds or from the cavity normalizer alone.
These corollaries are analytically reviewed, not new finite-check coverage.

The previous fresh analytic result is
`evidence/NOTE_2026-09-05_INDUCED_OPTIMIZER_RESTRICTIONS.md`
(SHA-256 `ab65d46bb48627170344219850131aa77ed9cbe9d152e143346a7fec71d42409`).
Root and independent review checked the full proof. For `n -> infinity`,
`n^2=o(log N)`, the complete induced signing law has explicit total-variation
control. Every smaller signing occurs, but uniform restrictions have
typical normalized norm at least `(2/3)*sqrt(2/pi)>1/2`.
The failure result extends to `exp(o(n))` samples with uniform marginals,
even when dependent. Do not omit the growth/scale or marginal hypotheses.
Do not confuse existence of an `m_n`-optimal restriction with existence of
one matching the source constant; the latter comparison remains open.

Do not automatically resume residual (ii), the old equation (33), a skew
ansatz, or a finite-prime census. They are optional archived avenues, not
the definition of progress. Before revisiting one, name the changed
premise and the implication for the original question.

## Verification

The order-six optimized-profile runs are recorded in
`evidence/original_mo_optimized_profile_mesh.json`. A single NUKA exact
integer/Fraction run covered all 1,024 switching-normalized signings and
all 64 spin states, produced 23 joint signatures and 22 nonnegative
polynomial difference certificates, and passed 3,397 checks in `0.184`
seconds. An independent V100 run produced all joint histograms and the
prescribed 455 floating-point profiles in `2.938` seconds. A separate
NUKA comparison of the already stored outputs, without re-enumeration or
pressure replay, matched all 20,480 histogram entries exactly and passed
3,285 checks. Floating-point near-minimizer tolerances do not classify
exact ties or derivatives. All three runs exited 0 once; worker absence
was verified. Full result JSONs, the GPU array archive, reviewed sources,
exact commands and raw/preserved hashes are retained. The analytic theorem
does not depend on any of these computations and concerns only order six.

The new finite-step mesh run and independent replay are recorded in
`evidence/original_mo_finite_cross_mesh.json`. Soulkiller's V100 evaluated
8,192 canonical Gaussian-sign cross blocks, 8,192 independent blocks,
and the two coherent references on ONE fixed order-six conference host,
using all 4,096 spin pairs at 20 prescribed `(c,t)` profiles. This is
neither a new host-minimizer census nor an exhaustive cross-block search.
NUKA independently enumerated all 16 order-two cross blocks and the
four-point Gaussian support, then replayed the selected order-six GPU
pressures with full direct spin sums. Sample minima are only upper
bounds; sample log means need not approximate rare-event annealed values.
The V100 run completed once in `4.249` seconds, exit 0. NUKA passed
1,105 order-two formula checks and 480 checks on 160 selected order-six
cases; maximum CPU/GPU pressure difference was `7.11e-15`. This replay
checks the pressure and endpoint, not the GPU's `qbar` values. Both
workers exited normally and absence was verified. At all 20 order-six
profiles the best Gaussian sample is index 1067; exact signed-permutation
algebra identifies it with the known `A-I` construction for every
temperature and step; the complete identity is in
`evidence/NOTE_2026-09-05_SAMPLED_CROSS_BLOCK_ORBIT.md`
(SHA-256 `98923ba2cf14f71b71511b7896734028a48d1c029866fcc88592c40d820da1aa`).
Thus this sample found no new noncoherent winner,
not an exhaustive proof of optimality. Do not enlarge the same sample
without a changed mathematical premise.
The finite results are not all-orders evidence, and no larger sample
or unchanged successful run is required for a cleaner receipt.

The new fixed-order opposite-phase probe ran on soulkiller's V100
(`2.434` seconds, exit 0) and independently on NUKA CPU (`0.603` seconds,
22,528 checks, exit 0). It examined 1,024 switching-normalized order-six
signings at exactly `c=0.5,1,2,4,8`; no larger census was run. CPU used
64 spin states and covariance traces, while CUDA used 32 antipodal representatives
and direct squared bilinear moments. Their candidate values agree within
`2.85e-14` in `T`; all five profiles have the same 12 numerical minimizing
signings. Floating-point comparisons are not a rigorous optimizer
classification. The positive finite virial gaps at the tested `c=1,2,4,8` do not refute
an asymptotic small-oh allowance, and this check is not evidence for the
all-orders planted theorem. Both workers exited normally and absence was
verified afterward. Exact commands, source hashes, results, tolerances,
and cleanup receipts are in `evidence/original_mo_opposite_phase_n6_mesh.json`.

One new soulkiller run of
`scripts/original_mo_weighted_pressure_n4_check.py` passed 7,110 formula
checks, exit 0, with one CPU worker. Its scope was exactly order four,
64 signings, 16 spin states, and six prescribed weight/temperature
profiles. This is a finite regression of the new pressure identities,
not a larger-order census or theorem certificate. The exact command,
reviewed proof input, input hashes, full log, and live preflight are in
`evidence/original_mo_weighted_pressure_regression.json`. There was no
rerun of unchanged mathematics. The all-orders claims rest on the proofs.

The reviewed technical reset replay on soulkiller passed 40 tests in
44.83 seconds: the new global registry, both independence directions,
legacy route aliases, and three existing wrapper regressions. It ran in
`/tmp/original-mo-reset-replay.W2zk3m` with explicit files and one worker.
The separate documentation replay checks the final entry documents and
retained proof scopes. Its result, both exact commands, input manifests,
and log hashes are recorded in
`evidence/original_mo_route_reset_regression.json`.

The earlier diagonal work's receipt is
`evidence/original_mo_diagonal_regression.json`: 65 technical tests and
17 documentation tests passed across two runs after three missing staging
inputs were supplied. It is not a verification of the present reset.

No convergence claim may be accepted merely by toggling a Boolean or by
closing optional-route checkboxes. A complete reviewed proof is required.

## 2026-09-12 late: duplication audit (user-flagged) and the live route

The user flagged that the day's completion-discrepancy work duplicated
existing material. Audit confirms it: `NOTE_2026-09-01_RG2_EQUAL_ENDPOINT_
PALEY_SHIELD.md` (and its successors on the multiplier-two ray) already
contains the cross-term floor, the independent-budget obstruction, the exact
residual reduction (its eq. (14)), an equal-endpoint doubling frame, a
balanced near-conference skew construction with a PROVED Dini-summable error,
and three geometric shields. The 2026-09-12 framework note now carries a
prior-art notice marking its weaker status. The live route per the program's
own documents is the RG2 equal-endpoint diamond on the residual (14) at
multiplier two (multiplier three remains necessary beyond), with the
Paley principal embedding and degree-balancing reversals as the degrees of
freedom to choose. Read `ARTIFACTS.md`, the RG2 note, and the multiplier-ray
notes BEFORE any new computation on this problem.

## 2026-09-12 night: NS-technique port executed at n=26 — exact negatives (do not repeat)

User-directed: the imported Navier--Stokes techniques were executed at full strength
(stress set = complete tied-maximizer band; exact scoring; correction cycle) on the
verified order-26 record signing (norm 61). Exact outcomes: every single flip -> 63
(all 325); every pair -> 65 (all 52,650); best triple -> 67 (all 5,668,650 evaluated);
CP-SAT exact: no k-flip repair reaches <= 59 for k = 1..8 (k=1,2 cross-validated by
brute force; k=9 UNKNOWN at cap). The record is repair-rigid to depth 8. The transfer
is bookkeeping (stress set / correction cycle), not an engine, and has no path to the
asymptotic question. Do not re-run these techniques as a route to E(1) or L.
Artifacts: `evidence/ns_port_n26_undercut_20260912/` (README, receipts.txt, results.json,
scripts, band data).

Also landed this session: `evidence/NOTE_2026-09-12_paley_fourier_identity.md`
(exact Fourier identity for the Paley cube-max, one-class rho=1 criterion, explicit
Cx = p x cylinder family as a cross-check of the k=1 stratum; no prop number, no
status change).

## 2026-09-12 late: outer-layer pair-cover defect

`NOTE_2026-09-12_OUTER_LAYER_PAIR_COVER_DEFECT.md` adds all-orders
identities for the actual one-edge witness layers.  An opposite-sign outer
pair leaves at least `b/2+M/2-(eps_plus+eps_minus)/4` edges uncovered on its
Hamming cut, where `b=d_H(x,y)(n-d_H(x,y))`; in particular outer-two
witnesses have cut size at least `M-2`.  A same-sign pair leaves the analogous
defect `a/2+M/2-(eps_x+eps_z)/4` on its agreement side, where
`a=binom(n,2)-b`.  Thus every pair type has a certified uncovered set, and
no one positive/one negative pair covers every edge when `M>2`.  The exact
sign identities were exhaustively regressed through order four on the
controller and independently replayed on NUKA.

This is a structural strengthening of the edge-flip witness statement, not
the required outer-layer multiplicity theorem: a larger diffuse family may
still cover all edges.  It does not supply the Banaszczyk cover condition,
the RG2 residual diamond, multiplier three, or convergence.

## 2026-09-12 late: homogeneous three-witness extension

The same outer-layer note now gives a genuine multi-state obstruction.  If
three positive states cover every edge by their one-edge witness sets, then
their errors obey
`eps_x+eps_z+eps_w >= 3M-3n/2`; the identical assertion holds for three
negative states.  Hence three same-sign outer-two witnesses cannot cover
every edge once `M>n/2+2`.  The proof is an exact three-energy expansion on
the four signature cells of the two relative sign vectors, followed by the
convex lower bound on the common-agreement edges.  Controller exhaustive
tests through order four and an independent NUKA replay passed.

At this point the homogeneous calculation alone did not address mixed-sign
triples or the RG2 witness-family / rounding gap.

## 2026-09-12 late: mixed triple closure

The same note now closes the apparent three-state mixed-sign exception.
For one positive and two negative outer states, the edge region on which both
relative products are negative is forced to have the positive-gauged sign
`-1` by a putative cover.  The exact four-state Walsh identity with
`w=x circ y circ z` then gives
`eps_x+eps_y+eps_z >= 2M+4N_{--}`.  The sign-reversed statement covers two
positive and one negative state.  Hence no mixed outer-two triple covers all
edges if `M>3`.  Combined with the homogeneous result, no triple of
outer-two witnesses can cover all edges once `M>n/2+2`.

Controller exhaustive algebraic regression through order four and an
independent NUKA replay passed.  This is a cardinality-four lower bound for
any such cover, not the required growing-family theorem; arbitrary larger
mixed families remain the live gap.

The identities retain quantitative mass: a homogeneous outer-two triple
leaves at least `M/2-n/4-1` jointly uncovered edges, and a mixed outer-two
triple at least `M/4-3/4` (with an additional positive term from its
double-negative signature region).  This is the first route toward a
growing-cover lower bound, but no capacity theorem prevents a fourth witness
from covering those sets.

For an exactly four-state cover, the corresponding eight-state Walsh identity
forces its prescribed relative-signature class to contain at most one edge at
the outer-two scale.  This is a signature-collapse condition, not a
four-witness exclusion: a vertex-cell support can avoid one matching of the
signature cube.  Controller exhaustive order-three algebra and independent
NUKA replay passed.  The formerly proposed transport/capacity continuation
was retired on 2026-09-13: it is not a convergence criterion and must not be
treated as a live research queue item.

## 2026-09-13: user-stopped repetition; no Hadamard restart

Nick flagged repeated Hadamard work and directed that the route stay closed.
The detour rebuilt the Sylvester `H-diag(H)` family already present in the
September 6 campaign archive. The archive member is
`original-mo-campaign-root.Z0Um0rAh/original_mo_symmetric_hadamard_trades.py`
inside `evidence/original_mo_broad_campaign_20260906/independent_and_hadamard.tar.gz`,
SHA-256 `f8f038f7e047f58959901eaac7f567ec2909633ab76ddd18734126d901aaaed0`.
The existing amplification losses are in `solution.md`, Proposition 7.2
and Section 13. The one-edge witness limitation is in
`NOTE_2026-09-02_BEST_RESPONSE_EDGE_FLIP_NO_GO.md`, Section 3.

The newly created construction module, test module, standalone proof note,
independent verifier, and result receipt were removed from the active tree.
The earlier committed pair/triple identities are retained, but their proposed
growing-cover continuation is not a convergence criterion. Do not reinterpret
the preceding chronological entries as authorization for another Hadamard
family scan or small-cover detour. No new global milestone was achieved.

All five removed files remain recoverable in the verified pre-removal backup:
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20260913T003015Z-a5337eec5fd5-four-cover-route-closure.V0ZWS9`.
Covered HEAD: `a5337eec5fd58a8cb8dfae4a861c6e45c2f80fe2`, plus the full
then-uncommitted tree. SHA-256 of `SHA256SUMS`:
`17a307b3399dbb768255c2e3a9774dfb925c6fa619fc6dbf14577705971e70a6`.
No second backup is needed for this correction. The actual unresolved task
remains convergence of `m_n/n^(3/2)`; a next attack needs a specific
unproved implication checked against linked trees and archived results first.

Infrastructure correction from Nick: Horus has replaced Lucky as the
DNS-only node; Horus is excluded from compute dispatch. ARTIFACTS and the
mesh manual now reflect this.

## 2026-09-13: bounded counting entropy is a direct all-orders reduction

For `E_n=binom(n,2)` and `C_n(t)` the number of labeled signings with
`Phi(A)/n^(3/2)<=t`, the new note
`evidence/NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md` proves that for every
fixed `0<delta<=1`, all sufficiently large `n` have at least
`exp(n^2 h(delta^2/64)/8)` signings at norm at most
`m_n+delta n^(3/2)`. This uses independent Bernoulli edge flips around an
arbitrary signing, the existing Bernstein bound, and a Shannon entropy
argument. It is not a finite signing census and makes no family assumption.

Thus `s_n(t)=log(1+C_n(t))/E_n` satisfies
`liminf alpha_n=inf{t:limsup s_n(t)>0}` and
`limsup alpha_n=inf{t:liminf s_n(t)>0}`. Convergence of `s_n(t)` on a dense
set of thresholds is therefore sufficient for the original convergence
question. The remaining implication on this direct route is a cross-order
comparison or convergence theorem for these bounded disorder entropies; no
such result is claimed. This route does not reopen Hadamard, finite census,
or the retired outer-witness continuation.

NUKA ran the two real-algebra cutoff counterexample queries once with
Z3 5.1.0: both are `unsat`, recorded in
`evidence/bernoulli_counting_entropy_20260913/result.json`. That receipt
checks only the explicit scalar constants, not the probability or entropy
proof. The historical September 2 rate criterion is updated to remove its
unnecessary unique-threshold premise.

## 2026-09-13: positive-temperature correction to the gauge precision claim

Section 4.1 of `evidence/NOTE_2026-09-02_UPSTREAM_RELATIVE_GAUGE_BRIDGE.md`
corrects the earlier conversational assertion that the remaining Navier
transfer necessarily requires absolute integer-level occupancy cancellation.
It combines the existing pressure/norm sandwich with the exact partition
normalization `E_g Z_g=Z_A Z_B Z_C`, using all three blocks at the same raw
inverse temperature and including the block sign `tau` in the gauge.

If a selected gauge has model value `ell_g` with
`log rho_g<=ell_g+N epsilon` and
`sum_i log Z_i+ell_g<=beta T`, then
`Phi(Y_g)<=T+N(log 2+epsilon)/beta`. For both optional multiplier rays,
bounded `epsilon` and `beta=[log(n+1)]^2/sqrt(N)` give the explicit
`O(1/log(n+1)^2)` Dini-summable error budget. The leading model inequality
and its remainder bound at these growing scaled temperatures are still
unproved. A fixed-temperature estimate with uncontrolled temperature
dependence does not meet this criterion. No all-orders completion or
unconditional composition improvement is claimed.

NUKA ran one serial, exact polynomial normalization check on one fixed
`3+3` source signing, covering its 32 gauges. The identity held as a Laurent
polynomial; omitting `tau` broke it. Exact rational norm-sandwich checks
also passed. This did not repeat the finite connected-layer or repair
campaigns. Evidence: `evidence/relative_gauge_temperature_20260913/`;
result SHA-256
`70a35b1ff14cb26105ff571cc56d557b0e0fbf82b0a87ac3c8bd964615e98d50`.
Root reviewed the analytic derivation; the finite check is not independent
human review. This supporting correction did not require a fresh major
milestone backup. Current mathematical status remains OPEN; the next
unresolved implication on this route is the pair of inequalities (11).

## 2026-09-13: reverse-KL gauge selection reduction

The same normalized gauge partition density yields a second exact
all-orders sufficient condition, now in Section 4.2 of
`evidence/NOTE_2026-09-02_UPSTREAM_RELATIVE_GAUGE_BRIDGE.md`. Let
`P_beta=rho_g U` be the gauge-tilted law. Then
`I_beta=D(U||P_beta)=-E_U log rho_g`, so a gauge has
`log rho_g<=-I_beta`. Consequently, if
`I_beta>=log Z_A+log Z_B+log Z_C-beta T`, the associated block has
`Phi<=T+N log(2)/beta`.

At `N=r n`, `r=2,3`, and `beta=log(n+1)^2/sqrt(r n)`, this has the explicit
Dini-summable normalized error `r^(3/2)log(2)/log(n+1)^2`; therefore the
two Section 4 ray instances would prove convergence. This is a reduction,
not a bound: `E rho=1` yields only `I_beta>=0`, whereas the target may
require order `N log(n+1)^2` reverse KL. Existing finite connected-layer
checks and covariance estimates do not prove that scale. No finite campaign
was run or restarted for this result.

## 2026-09-13: uniform reverse-KL tripling criterion is impossible

`evidence/NOTE_2026-09-13_UNIFORM_GAUGE_TRIPLING_OBSTRUCTION.md` supersedes
the preceding entry's designation of the uniform reverse-KL bound as an
open target. For a free order-k block and pinned order-m block, it proves
`E_g Phi(Y_g)>=Phi(B)+s a_m+(k-s)a_(m+s)` for every `0<=s<=k`, where
`a_j=E|sum_(i=1)^j epsilon_i|`. Pin a maximizing state, align the first
`s` free spins with the random cross field, then correct the others. The
quadratic interaction within the corrected set cancels exactly under
the global block-sign average; no Gaussian post-update closure is assumed.

At `k=n,m=2n,s=floor(n/2)`, the added cost tends to
`(2+sqrt(5))/(2sqrt(pi))` after division by `n^(3/2)`. CORE's existing
`limsup alpha_n<=1/2` bounds the target allowance by
`(3sqrt(3)-2sqrt(2))/2`. Their difference exceeds `1/100`, with an exact
rational certificate. Uniformly for all cross seeds and optimal internal
blocks, the average norm therefore exceeds the tripling target by at
least `n^(3/2)/200` for all sufficiently large n.

The reverse-KL hypothesis is exactly the uniform average-pressure bound;
at the proposed temperature it fails by order `n log(n+1)^2`. Fixed
`O(N)` slack and the stated positive fractional-moment bounds cannot fix
it. Retire this criterion; do not restart its covariance or positive-moment
variants. Selected good gauges, negative moments, and nonuniform laws are
not excluded by this theorem and are not claimed solved or newly justified.

NUKA checked one new fixed `4+4` strategy fixture: 64 exact conditional
cancellations (24 nonvacuous at fixed block sign), 832 valid strategy
outcomes, and mean score `43/4`. It also checked the rational constant
certificate. Receipt: `evidence/uniform_gauge_tripling_obstruction_20260913/`;
result SHA-256
`850c0cfe49ed64614a7b586dc4b8f4d9939f1d774286737527a2fd3638dc84ab`.
Root reviewed the all-orders proof; the finite computation is corroboration,
not independent human review. The original limit remains OPEN. The next
unresolved implication in the retained gauge route is the selected-gauge
bound in Section 4.1, not the retired uniform reverse-KL condition.
