# Current mathematical status

Audited 2026-12-21. The original MO limit is OPEN. Research resumed on 2026-12-29.
The [audit](AUDIT.md) separates completed results, [quantitative proof
benchmarks](docs/audit/benchmarks.md) and [unresolved work](docs/audit/routes.md).
The [one-page proof map](GOAL.md) explains the active question.
The [research log](RESEARCH_LOG.md) tracks active and paused attempts.
The [paper](paper/quadratic-minimax.pdf) and [short writeup](paper/README.md)
collect the main findings and the proposed deletion test.

**Current comparison.** For $L=\liminf\alpha_n$ and $H=\limsup\alpha_n$,
the [author-reviewed bounds](CORE.md) are $B_\infty\le L\le H\le1/2$.
December drafts would narrow this to $0.455319<L\le H<0.49978$.
No argument here establishes either $H=L$ or $H>L$.

**29 December, pause.** The [weighted reference](evidence/NOTE_2026-12-29_CAPPED_WEIGHTS.md)
has an iterated limit $G_\infty\le R\le L$ in the new drafts.
The [centered estimate](evidence/NOTE_2026-12-29_WEIGHTED_CENTERED_FIELDS.md)
also covers arbitrary signed regular graphs of growing degree.
An upper bound $H\le R$ for complete signings would suffice for
convergence. No transfer to equal magnitudes is known
here. The [two obstructions](evidence/NOTE_2026-12-29_VARIANCE_OBSTRUCTIONS.md)
exclude moment preservation alone in the indicated regimes.
Independent review is pending. See the [handoff](HANDOFF.md) for
the next comparison and the finite-attainment restriction.

**29 December, rounding Gaussian changes of law.** A
[variation argument](evidence/NOTE_2026-12-29_DESIGN_BEFORE_NOISE.md)
and [a covariance trace test](evidence/NOTE_2026-12-29_ROUNDING_TILTED_MEANS.md)
give a comparison to the minimum over actual signing corners for
any specified edge means and a correlated noise law with an entropy
cost. The error per spin vanishes for negative powers $p=o(n)$
at fixed spin coupling. It need not vanish at order $n$. This
draft concerns rounding at a single order and awaits review.

**29 December, random edge laws.** The [stopped-spin draft](evidence/NOTE_2026-12-29_STOPPED_SPINS.md)
and [weighted lower tail](evidence/NOTE_2026-12-29_RANDOM_PRESSURE.md)
reach any fixed gap below the ordinary random value for the
pressure or maximum. For flat complete profiles, changing the edge
law at relative entropy $o(n^2)$ cannot reduce the leading value.
The result uses external input on the scalar Parisi minimizer and
awaits independent review. A lower-tail upper bound cannot show that
a single signing exists below a specified threshold.

**29 December, pressure minimized over signings.** The
[exact-minimum draft](evidence/NOTE_2026-12-29_HARD_PRESSURE.md)
gives a common order limit for sufficiently small spin couplings
uniformly in the balanced interpolation, with no averaging over
signings. It uses a [deterministic entropy bound](evidence/NOTE_2026-12-29_MOMENT_VARIATIONS.md)
and [its extension](evidence/NOTE_2026-12-29_NEGATIVE_INTERACTIONS.md).
The estimate is local in coupling. The high-coupling comparison
needed for the hard maximum remains unproved. Independent review
is pending.

**29 December, centered Boolean prices.** The
[new witness and estimate](evidence/centered_prices_20261229/README.md)
place the best centered triangle-independent coefficient strictly
between $0.455319$ and $0.463265$. Only the lower bound transfers
to the original minimax problem. The [proof](evidence/NOTE_2026-12-29_CENTERED_PRICES.md)
awaits independent review.

**29 December, centered Gaussian path.** A
[new draft](evidence/NOTE_2026-12-29_CENTERED_PATH.md) reduces the
supremum of all finite centered tests to one path optimization,
gives a uniform approximation in the number of rounds, and an
entropy formula for its quadratic-end slope. This gives a one-sided
constraint on both order envelopes. Independent review is pending.

**29 December, uniform endpoint formula.** The
[field information draft](evidence/NOTE_2026-12-29_UNIFORM_FIELD_CHANNEL.md)
gives a dimension-independent first-order approximation for the log
moment minimum using near-optimal boards and plays. Fixed-order
derivatives can fail to pass to growing orders on a constructed
sub-half family. Order comparison for the actual minima is unresolved.
Independent review is pending.

**29 December, an alternative construction.** The [two-layer draft](evidence/NOTE_2026-12-29_TRANSPOSE_LATTICE.md)
has asymptotic normalized operator norm one. At any allocation width
a sequence reaching one half must leave a positive share of energy
outside the best $q^{1/8}/100$ transformed entries per site and layer.
No full-score separation is claimed. Independent review is pending.

**29 December, fixed-width allocation.** The [interval draft](evidence/NOTE_2026-12-29_INTERVAL_SHUFFLES.md)
gives $\limsup_n\min_A W_w(A)/n^{3/2}<1/2$ for every fixed $w$.
Its width-one estimate gives a uniform relative loss on every principal
subset of the constructed boards. The strict gap can depend on width.
Independent review is pending.

**29 December, independent site arrays.** The [path expansion](evidence/NOTE_2026-12-29_INCIDENCE_GRAM.md)
separates a construction for sparse masks from the full objective.
Independent arrays give at least $\sqrt3/\pi-o(1)$ with high probability
for sources fixed first. The calculation is specific to those arrays
and awaits independent review.

**29 December, varying source signings.** For $n\to\infty$ with
$n=o(\log q)$ the [transversal design draft](evidence/NOTE_2026-12-29_TRANSVERSAL_ALLOCATIONS.md)
bounds the full score on $nq^2$ spins below by
$\min_A W_*(A)/n^{3/2}-o(1)$ even with arbitrary sources on the
lines. For a mask of at most $k=o(q)$ coefficients at each site
the optimal cross score equals $\min_A W_k(A)/n^{3/2}+o(1)$.
This solves a restricted comparison, pending independent review.
The full upper estimate and the comparison to $L$ are separate.

**29 December, overlap.** The [conditional estimate](evidence/NOTE_2026-12-29_UNSIGNED_OVERLAP.md)
gives a near-winning law with $\|\mathbb E xx^T\|_F=o(n)$ when
$W-m_n=o(n^{3/2})$. Its weighted estimate for $\mathbb E sxx^T$
uses no such hypothesis. This draft concerns a law chosen at one
order. Independent review is pending.

**29 December, field-dependent activation.** The [draft](evidence/NOTE_2026-12-29_TERNARY_ACTIVATION.md)
gives a lower bound $0.47274+0.22944|\tau|-o(1)$ for the normalized
fractional packing $W_1$ on bounded-score sequences, with
$\tau=\operatorname{tr}(A^3)/n^{5/2}$. The triangle-independent
coefficient for centered Boolean rules is below $0.46832$. This is
a method comparison. Neither number changes the Boolean bounds above.

**29 December, width and field comparisons.** The
[attempt register](RESEARCH_LOG.md#29-december-2026--can-increasing-allocation-width-hide-a-fixed-gain)
separates exact finite-width detection, uniform relative approximation
and field restrictions on near-winners. These drafts do not change the
bounds above. The [uniform estimate](evidence/NOTE_2026-12-29_AFFINE_COMPRESSION.md)
is $0\le W_*-W_k\le C k^{-1/8}\Phi$, so a positive limiting relative
gain must already appear at some fixed width along a subsequence.
[43 checks](evidence/affine_width_20261229/result.json) cover finite
identities. The proofs await independent review.

**25 December, affine residuals and core obstructions draft.** The
[affine-residual obstructions draft](evidence/NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md)
proves that nonnegative diagonal prices in (8)–(9) of the affine-line
allocation bound never lower the main allocation term below $W_*(A)$,
identifies $W_{1,s}(A)=P_s(A)$ with Bondareva–Shapley core nonemptiness
(certifying $W_1(C_6)=6$, $W_3(C_6)=63/10$ and $W_1(A)>\Phi(A)$ on every
exact Boolean minimizer at orders $5\le n\le10$ and $n=14,15$, with
$W_1(A)/n^{3/2}>1/2$ on all exact minimizers of orders $7,10,15$), proves
a smoothed-Gaussian variational lower bound on the polynomial-cutoff
small-coefficient residual giving $D_s(0)\ge(2/\pi)V_s(A)$ and explicit
subset-price floors, and constructs bounded-norm near-minimizers with
$a(A)\le L+0.99t$ whose width-one triangle packing forces both
$\liminf_{q\to\infty}a(B)$ and the priced bound (8)–(9) above $L+1.21t$.
Independent review is pending.
[61 checks](evidence/affine_residual_obstructions_20261225/result.json).
The original MO limit stays OPEN, and no change is made to the audited
bounds or proof registry.

**24 December, cross-order envelopes draft.** The
[cross-order envelopes draft](evidence/NOTE_2026-12-24_CROSS_ORDER_ENVELOPES.md)
proves two-endpoint order-price selection (forcing sub-tangent deletion
caps and super-tangent extension floors along sequences approaching
*both* $L$ and $H$ under oscillation), eliminates the exponential $2^p$
duplication factor on $\kappa$-price-regular moment boards to give
uniform pointwise contact-amplitude convergence $|x_i|\to1$ as
$p\to\infty$, reduces inequality (8) of the vertex-budget draft to
$\kappa$-price-regular pairs macroscopically separated from flat
conference plateaus, and transfers the fixed-fraction repair obstruction
via sparse rounding to rule out near-optimal shortcuts for the averaged
deletion tests in quadratic shrinkage, unique correlations, moment prices
and transverse-field energy. Independent review is pending.
[76 checks](evidence/cross_order_envelopes_20261224/result.json).
Inequality (8) stays unproved, and no change is made to the audited
bounds or proof registry.

**23 December, contact projections draft.** The
[contact-projections draft](evidence/NOTE_2026-12-23_CONTACT_PROJECTIONS.md)
proves the four contact-floor estimates recorded in the Astra note below
(with the simultaneous floor bound holding on every signing), establishes
quadratic endpoint conference rigidity with quantitative stability, proves
exact weak-transport hinge duality
$\overline{\mathcal T}_+(\mu_n\mid\mu_m)=\sup_{h>0}[S_n(h)-S_m(h)]_+$
linking (8), (9) and compact height intervals in the vertex-budget draft,
computes $F_t(C_6)=(3\sqrt5)^{1-t}5^t$ in closed form, and exhibits
coexisting separated contact marginals at first-order conference crossovers
($7.48\times10^{-7}<t_*(10)<5/7$ at order ten). Independent review is
pending. [93 checks](evidence/contact_projections_20261223/result.json).
Inequality (8) stays unproved, and no change is made to the audited bounds
or proof registry.

**23 December, Astra.** A direct `gpt-6.3-astra` call at effort
`ultra` returned UNCERTAIN. It did not prove \(H=L\) or \(H>L\).
The unreviewed contact-floor estimates are in
[that note](evidence/NOTE_2026-12-23_ASTRA_CONTACT_FLOORS.md).
The earlier same-day gluing suggestion was `gpt-6.1-sol` and is not
this consult. No change to the audited bounds or proof registry.

**23 December.** The five literature leads queued on 22 December do
not bound the coupling excess in (9) of the vertex-budget draft.
Inequality (8) stays unproved. One referee suggestion, almost
subadditivity of \(m_n/\sqrt n\) with an error \(K\sqrt{r+s}\), is a
sufficient comparison whose triangle-inequality proof is the existing
cross-block obstruction. No change to the audited bounds or proof
registry. The original MO limit is OPEN.

**22 December, paused.** The [vertex budget draft](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md)
gives an interpolation and a sufficient comparison in (8). That
inequality is unproved. The [finite checks](evidence/moment_comparison_20261221/)
are complete. No change to the audited bounds or proof registry.

**21 December, final comparison.** The [block deletion draft](evidence/NOTE_2026-12-21_LOCAL_OPTIMA.md)
bounds the fraction of cheap repairs for all block sizes on one board.
It has separate conclusions for local and global minimizers and awaits
independent review. [At order 15](evidence/repair_targets_20261221/),
13 of 15 deletions require five edits to preserve the normalized score
and six to reach 21. The remaining two need none. The example leaves
the best choice of deletion available. No change to the bounds.

**21 December, after the audit.** The [repair cost draft](evidence/NOTE_2026-12-21_REPAIR_COST.md)
gives an obstruction for consecutive Boolean minimizers under uniform
deletion. The [sparse sample draft](evidence/NOTE_2026-12-21_SPARSE_EDITS.md)
handles both orientations below $2/\pi$ with a quadratic edit budget
at sufficiently small sampling fractions. The [moment draft](evidence/NOTE_2026-12-21_MOMENT_PRICES.md)
gives positive upper and lower multiples of $\sqrt n$ for increments
of an approximating game. Its lower coefficient falls short of the
one needed in (10). All three await independent review. The audited
bounds and the proof registry are unchanged.

**20 December, information in a deletion.** [Four new source
papers](evidence/NOTE_2026-12-20_PREPRINT_DELTA.md) suggested ways
to compare choices made after observing the signs. The [finite
certificate](evidence/preprint_delta_20261220/) finds a one-bit
rule using four signs that reaches the order-ten target throughout
$[31/512,33/512]$. Three adaptive inspections fail at the left
endpoint. [At large orders](evidence/NOTE_2026-12-20_PARITY_PRICES.md),
selecting only a vertex by $d=o(n/\log n)$ product questions can
improve the best fixed choice by only $o(\sqrt n)$ at fixed noise.
The [protected comparison](evidence/NOTE_2026-12-20_PARITY_REPAIRS.md)
also permits repairing the survivor. The [entropy comparison](evidence/NOTE_2026-12-20_COMPLETION_REPAIRS.md)
keeps track of information already credited. The required saving
at exact minima has yet to be shown. All new analytic results are
drafts for review.

**17 December, coordinated edits draft.** A [single spin
law](evidence/NOTE_2026-12-17_COORDINATED_EDITS.md) prices overlapping
pairs with no loss in passing to disjoint moves. On
[complete signings approaching the minimum](evidence/NOTE_2026-12-17_NEAR_MINIMUM_PAIRS.md),
the pair estimate saves order $\sqrt n$ at positive temperature
on a set where each single flip hurts. This leaves the question
of how much can be saved on an actual restriction of an optimum.

**17 December, transverse field draft.** A [variation
penalty](evidence/NOTE_2026-12-17_TRANSVERSE_FIELD.md) on spin amplitudes
approximates the hard game with normalized error at most
$2/(3K)$. It gives an exact spectral deletion test and a
[finite comparison](evidence/transverse_field_20261217/) of three ways
to evaluate or bound it. The eventual inequality (7) still
requires a proof at minimizing signings.

**17 December, survivor comparison draft.** Allowing a quadratic
charge for [reducing every magnitude](evidence/NOTE_2026-12-16_SHRINKAGE.md)
gives an arbitrarily accurate approximation with a common
scale in the deletion step. In [two variants](evidence/NOTE_2026-12-16_UNIQUE_CORRELATIONS.md)
the correlations are unique. The [response identity](evidence/NOTE_2026-12-17_ROW_RESPONSE.md)
measures exactly how much the player recovers when the designer
can readjust the remaining edges. Bounding this recovery in
(8) of the correlation note would suffice for convergence.

**Real pressure, pending review.** The [small coupling theorem](evidence/small_c_pressure_20261217/)
computes the limiting pressure at every fixed $0<c\le2^{-16}$
with $0<128e^4\lambda c^2\le1$. It yields an [exact rate](evidence/NOTE_2026-12-17_PRESSURE_COUNTS.md)
for counting signings by their pressure in an interval of the
lower tail. The [planar formula](evidence/NOTE_2026-12-16_PLANAR_SERIES.md)
agrees there and fails for large $c$ at fixed $\lambda$.
[112 checks](evidence/small_c_pressure_20261217/result.json).

**Pressure radius, pending review.** The [finite radius](evidence/NOTE_2026-12-16_PRESSURE_RADIUS.md)
is asymptotic to $1/\sqrt n$, with [first correction](evidence/pressure_radius_20261216/).
A [second law](evidence/NOTE_2026-12-16_MATCHED_PRESSURE_COEFFICIENTS.md)
can match a positive fraction of the coefficients up to order
$n^2$ and change the pressure by a fixed amount. [40 checks](evidence/pressure_radius_20261216/checks/result.json).

**Pressure coefficients, pending review.** For a smoothed choice
of orientation, [each fixed Taylor coefficient](evidence/NOTE_2026-12-16_PRESSURE_SERIES.md)
converges, with exact polynomials in board size through degree 20.
For the usual choice the coefficient at degree 18 diverges.
The bound (2) needs estimates of the functions at real arguments.
[37 checks](evidence/pressure_series_20261216/checks/result.json).

**Sparse samples, pending review.** For any host with
$\Phi(A)=O(N^{3/2})$ and a uniform $k$-set with $k\to\infty$
and $k=o(N)$, [the draft](evidence/NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md)
gives convergence in mean absolute deviation of each normalized
oriented maximum to the independent fair signing constant $g$.
It also gives $m_N-m_{N-k}\ge(g-o(1))k^{3/2}$, smaller in order
than $k\sqrt N$. [49 checks](evidence/sparse_sample_universality_20261216/result.json).

**The value of observing the rows, pending review.** At fixed
positive $h$ the [comparison in (7)](evidence/NOTE_2026-12-16_GAIN_FROM_OBSERVING_ROWS.md#3-a-strict-block-comparison)
has a strict excess of order at least $t\sqrt n$ on the ordinary
growing block with bounded threshold and on the modified single
deletion with any threshold. The new table alone therefore
misses the uniform target. [60 checks](evidence/gain_from_observing_rows_20261216/result.json).

**Mean absolute fields, pending review.** [Equation (10)](evidence/NOTE_2026-12-16_FOLDED_TRANSFER.md#4-a-block-and-actual-reversals)
allows keeping a reward for every spin while moving half the
row variance to the surviving edges. It holds for the whole
block with a summable normalized error along the deletion steps.
The interaction of the deterministic fields with the surviving
board remains unresolved. [61 checks](evidence/folded_transfer_20261216/result.json).

**Single-row obstruction, pending review.** At fixed positive
noise the [new estimate](evidence/NOTE_2026-12-16_ROW_REMAINDER.md#6-what-this-rules-out)
rules out using a transfer fraction bounded away from zero in
the earlier all-orders field test for the modified single
deletion. It also rules out its refinement using only (11).
The change in the survivor score must be kept along the path.
The block extension is conditional. [58 checks](evidence/row_remainder_20261216/result.json).

**Moving the noise, pending review.** The [cut comparison](evidence/NOTE_2026-12-16_CUT_COMPARISON.md)
moves variance from deleted rows to the surviving edges while
retaining the contribution of the rows' mean signs. For actual
reversals the error fits the summable comparison for a growing
block or for one row with an extra scalar resolving the overall
sign. Section 5 isolates the required field gain. Its size at
small noise is unknown. [64 finite checks](evidence/cut_comparison_20261216/result.json).

**Finite test.** For the [marked order-ten game](evidence/marked_row_20261216/),
all fractions of transferred variance give strictly decreasing
margins at both rates, with and without the scalar. The starting
optimum is the same in both games. The smaller optimizer changes.
The calculation covers both deletion types and the continuous
interval of fractions. [Independent checks](evidence/marked_row_20261216/checks/result.json).

**Playing the deletion game.** [Exact finite laws](evidence/deletion_game_20261215/)
through order 10 give an interval around $1/16$ where every deletion
of the unique minimizing class needs four edits to reach the target
without slack. [Sampled results through order 32](evidence/deletion_game_20261215/README.md#how-much-hindsight-buys)
separate a fixed choice from hindsight. The [switch draft](evidence/NOTE_2026-12-16_ROW_SWITCHES.md)
accounts for the recovery at each change of winner. Section 4 rules
out paying for every switch separately by a pointwise weight-tail
comparison while retaining bounded normalized scores.

**Partial information, pending review.** [Two-round trials](evidence/early_flips_20261216/)
separate the exact conditional optimum from a rule based on single
prices. The [first-round bound](evidence/NOTE_2026-12-16_EARLY_FLIPS.md)
permits a vertex choice after an early round in the same-rate
comparison. [Adding a fee for deterministic edges](evidence/NOTE_2026-12-16_PROTECTED_EDGES.md)
keeps their maximum degree small at every optimizer and permits
chosen sign overrides after that early round. No sufficient saving
is known in the resulting comparison.

**Near winners, pending review.** After fixed independent noise,
the [counting draft](evidence/NOTE_2026-12-16_NEAR_WINNERS.md)
bounds the log of the expected number of deficit-$D$ contenders by
$O_q(\log^2 n+D^{2/3}\log n)$. Smoothing the maximum at temperature
$n^{1/7}$ fits inside the allowed single-deletion error. The
[two-row argument](evidence/NOTE_2026-12-16_COMMON_COORDINATES.md),
[sparse comparison](evidence/NOTE_2026-12-16_SPARSE_COORDINATES.md)
and [rare-edge count](evidence/NOTE_2026-12-16_RARE_EDGES.md)
give a common exceptional set of mean size $O((D+1)\sqrt{n/q})$.
At fixed $q$, if no single edit helps on a chosen survivor, a
saving of $\epsilon\sqrt n$ takes at least $c_{q,\epsilon}n$ edits
fixed before the noise. These bounds still allow substantial
recovery at deficit $D\asymp\sqrt n$.

**Selecting edits, pending review.** [Single exchanges](evidence/NOTE_2026-12-16_LOCAL_EDITS.md)
give an $O_q(r/\sqrt n)$ error against even the best fractional
repair at budget $r$. The proof tests all moves at the same
current signing. The response rule at a stopping point certifies
the resulting upper bound. The size of the saving remains unknown.

**Transfer to a single order, pending review.** For $t=o(n)$
[the new comparison (2)](evidence/NOTE_2026-12-15_FLIP_TRANSFER.md)
bounds $m_{n+t}-m_n$ by $M_q(n)-m_n+O(t\sqrt n)$ at a specified
$q\asymp t/n$. Its §4 identifies three equivalent smallness conditions
for random extensions at scale $n\sqrt t$. These would still fall
short of the coefficient in the [deletion test](GOAL.md).
[47 checks](evidence/flip_transfer_20261215/result.json).

**Sharper noise dependence, pending review.** For any template
the [new row comparison](evidence/NOTE_2026-12-15_EDGE_ROW_COMPARISON.md)
bounds the expected cost of adding $t\le n$ fair vertices after
independent flips by $O(\min\{t\sqrt{n/q},n\sqrt t\})$. This holds
also for the increments of the smoothed minima $M_q$.
The first estimate improves the earlier grouping and entropy
bounds as $q$ decreases with $t=o(nq)$. The initial flips still
cost up to $4\sqrt q\,n^{3/2}$ on a minimizing input.
[51 checks](evidence/edge_row_comparison_20261215/result.json).

**Sparse edge noise, pending review.** For every template and
$nq\to\infty$, the [entropy calculation](evidence/NOTE_2026-12-15_NOISY_ENTROPY.md)
gives subexponentially many spins within $n$ of the maximum
in probability. Its separate second-moment argument gives
expected fair row cost $O(n(nq)^{-1/4})$. These statements
are about the perturbed signing. The initial flips can cost
more than the saving. [36 checks](evidence/noisy_entropy_20261215/result.json).

**Agreement under edge noise, pending review.** The
[resampling argument](evidence/NOTE_2026-12-15_SPIN_AGREEMENT.md)
gives one set of $O(\sqrt{n/q})$ exceptional vertices in expectation
outside which every spin within two points of the maximum agrees
up to reversal. For $o(\sqrt n)$ deficit, fixed $q$ and bounded
expected normalized score, all contenders have sublinear distance
from one winner up to reversal, with high probability. This second
estimate allows different sets of exceptional vertices.
[28 checks](evidence/spin_agreement_20261215/result.json).

**After independent sign flips, pending review.** At every fixed
$q\in(0,1/2]$, the [new draft](evidence/NOTE_2026-12-15_NOISY_EXTENSION.md)
bounds the expected increase in the Boolean maximum by
$O_q(t\sqrt n)$ for $t\le n$ fair new vertices after flipping
old signs at rate $q$. It also bounds the logarithm of the number
of spins within $o(n^{3/2})$ of that maximum by $o(n)$ in mean,
for bounded normalized starting scores. The smoothed minima are
within $4\sqrt q$ after normalization of the original minima.
This does not give square-root increments at zero noise.
[37 checks](evidence/noisy_extension_20261215/result.json).

**Restoring and adding rows, pending review.** The
[common-temperature argument](evidence/NOTE_2026-12-15_COMPLETION_COSTS.md)
integrates over the missing signs. Under oscillation, restoring
any deleted block is cheap and adding a new one expensive in
the precise sense of (8). Both statements hold together on
one weighted population. Equation (13) bounds the lower tail
of the interaction of two blocks drawn independently given
the same base. The bias cancels in this last comparison.
[14 checks](evidence/completion_costs_20261215/result.json).

**Weights on signings, pending review.** The
[adaptive comparison (6)](evidence/NOTE_2026-12-15_SIGNING_PRICES.md)
uses one conditional entropy per edge. Under oscillation, (9)
must hold on exponentially many signings near the lower limit.
It allows every deletion in a fixed fractional range, followed
by edits with few possible preimages. Section 5 constructs
abundant low-score laws for which the mean score increase on
deleting a vertex dominates the entropy correction.
[28 checks](evidence/signing_prices_20261215/result.json).

**Random edges between halves, pending review.** For an $m$ by $m$
matrix $B$ of fair independent signs, the
[iterated spin test](evidence/NOTE_2026-12-15_ITERATED_LOWER_TAIL.md)
gives $\Pr\{\max_{x,y}x^TBy\le z m^{3/2}\}\le\exp(-c_z m^2)$
eventually at every fixed $z\lt 2K$, with $K\gt0.76275$.
Even when both interiors are chosen after $B$, the full absolute
maximum dominates this cross score. Since $\sqrt2\lt 2K$, reaching
$1/2$ at order $2m$ costs a positive fraction of the entropy of
the cross block. The value of $c_z$ is unspecified.
[19 exact checks](evidence/iterated_lower_tail_20261215/result.json).

**Quadratic lower tail, pending review.** For every $z<2/\pi$ the
[path and entropy bound](evidence/NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md)
gives $\Pr\{\Phi(A)\le z n^{3/2}\}\le\exp(-c_z n^2)$ eventually for
independent fair signs. At $z=1/2$ take $c_z=1/750$, or $1/30000$
even with the first half's internal signs fixed arbitrarily. Equation
(2) covers arbitrary laws on a dense set of free edges. This sharpens
the old linear exponent throughout the range of the two endpoints.
Existence of the rate as an extended real number at thresholds between
them would still require a cross-order argument.
[22 exact checks](evidence/quadratic_lower_tail_20261215/result.json).

**Changing the surviving edges, pending review.** At the common
temperature the [deletion calculation](evidence/NOTE_2026-12-15_DELETION_REPAIR.md)
gives one spin law satisfying (7) simultaneously on all remaining
edges. At most $tn/K$ edges can exceed the single-flip threshold
under that adjusted law. This controls the cost of changing the
distribution, with no lower bound of the required size yet on
the combined saving. [24 checks](evidence/deletion_repair_20261215/result.json).

**Boolean deletion with edits, pending review.** The
[diagonal price](evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md)
gives a necessary condition under oscillation. On a sequence tending
to $L$, minimizers of (2) have operator norm at most
$\sqrt n(\log n)^2$ and retain (7) even for edited restrictions.
At fixed order they minimize the Boolean maximum against any change
of fewer than $(\log n)^2/2$ edges. A bound on the saving in the
opposite direction for one edited restriction would suffice.
[25 exact checks](evidence/diagonal_prices_20261215/result.json).

**One temperature at a selected order, pending review.** The
[cubic penalty](evidence/NOTE_2026-12-15_CUBIC_TEMPERATURE.md)
keeps a common temperature for additions, replacements and deletions
and preserves optimality for the symmetric pressure. Under oscillation
it gives a signed bias in (8) and a subtraction of the relative
entropy per vertex in (9). The proof also gives an unconditional
comparison with a vanishing error of uncontrolled sign and rate.
[23 finite checks](evidence/cubic_temperature_20261215/result.json).

**Testing the new tensor comparison, pending review.** The
[family 385 scan](evidence/NOTE_2026-12-15_PREPRINT_DELTA.md)
derives the exact loss of information for two restored rows.
Column flips preserve all absolute minors of the restored block
while changing its interaction with the base. For a block of size
$\lfloor n/5\rfloor$ this can change the normalized maximum by more
than $0.017$ even starting with an exact minimizer, for large $n$.
This measures the range over competing extensions of the same base.
It gives no gap between optimal values at different orders.
[17 finite checks](evidence/preprint_delta_20261215/result.json).

**Gaussian comparison, pending review.** With unit marginal variances
the [paired Gaussian pressure](evidence/NOTE_2026-12-15_UNIT_VARIANCE.md)
has the exact limiting minimum (2) at every fixed inverse temperature.
Equation (4) recovers the Boolean pressure. Its density correction
changes sign even on a single conference matrix, so the Gaussian
bound does not transfer by deleting that term.
[17 finite checks](evidence/unit_variance_20261215/result.json).

**All pairs of deletions, pending review.** The [two-spin score proof](evidence/NOTE_2026-12-15_FLIP_SCORES.md)
gives a dimension-independent operator cap for $A/\sqrt n$ at
edge-local minima of the half-product pressure at fixed critical
temperature. This strengthens the [September global result](evidence/NOTE_2026-09-05_EXACT_HALFPRODUCT_SUBCRITICAL_SPECTRAL.md).
In (7) all double deletions enter the same covariance matrix.
Applying it at a second temperature in (11) gives the spectral
restriction $\|A\|_{\rm op}\le80\sqrt n(\log n)^4$ in a necessary
test under oscillation. Exact optimality there is for the sum
of two pressures, with a common signing. No slope estimate in
the needed direction follows yet. [19 finite checks](evidence/flip_scores_20261215/result.json).

**Weighted cut code, pending review.** The
[code ratio](evidence/NOTE_2026-12-15_WEIGHTED_CUT_CODE.md) includes
the minimization over signings. Its spectral minimum is attained at
a cut. Formula (4) separates the exact two-vertex extension into two
sign choices on complementary supports. Controlling their common
split at the required price remains unresolved.
[15 finite checks](evidence/weighted_cut_code_20261215/result.json).

**Tensor prices, pending review.** [Paired wires](evidence/NOTE_2026-12-15_TENSOR_PRICES.md)
recover both one-sided maxima from Euclidean prices. The all-spectral
wire comparison (1) uses the four-point inequality from the linked
preprint. The independent routing proof (2) costs at most $n\log_2 3$
extra bits for any tensor power. [17 finite checks](evidence/tensor_prices_20261215/result.json)
cover cuts, the matching inequality and simultaneous use of wires.
The power acts on fixed sites. A transfer to new vertices still needs
a choice of one signing working against every cut.

**Random restrictions, pending review.** The new
[sampling draft](evidence/NOTE_2026-12-16_MASKED_FIELDS.md)
puts the inclusion bit in the spin test. On **every** host, a
uniform $t$-set with $t\le0.763N$ has probability at most $\exp(-ct)$
of scoring at most $t^{3/2}/2$ for all large $t$. Equation (6)
and the intermediate host argument give
$(m_N-m_{N-t})/t^{3/2}\ge K-o(1)$ for $t\to\infty$, $t=o(N)$,
where $K>0.76275$. The [14 checks](evidence/masked_fields_20261216/result.json)
cover constants and finite identities. The earlier
[walk estimate](evidence/NOTE_2026-12-14_WALK_RESTRICTIONS.md)
controls both orientations for uniform subsets up to a small fixed
fraction of the host. In (8) the small-block coefficient for
$(m_N-m_{N-t})/t^{3/2}$ is at least $2\sqrt{2/\pi}/3-o(1)$ when
$t\to\infty$ and $t=o(N)$. Equation (9) rules out the average
one-vertex deletion shortcut for general near-minima. The
[13 finite checks](evidence/walk_restrictions_20261214/result.json)
test the walk and pressure identities. Best deletion on exact
minimizers remains a separate question.

**Improved lower bound, pending review.** The
[fixed orientation formula](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md)
retains the signed triangle contribution in the Gaussian argument
of Rob Sneiderman with Astra 6.3. Equation (4) optimizes all the
orthonormal functions for a prescribed mean. Our
[change to the terminal decision](evidence/NOTE_2026-12-14_TERMINAL_REGION.md)
gives $g>0.4552$ and $h>0.19$. The [integer calculation](evidence/centered_fields_20261214/result.json)
encloses the scalar quantities. The graph expansion and limiting
argument await independent review. For $t=o(N)$ the resulting
deletion estimate (6) still has scale $t^{3/2}$.

**A local comparison, pending review.** The
[vertex price draft](evidence/NOTE_2026-12-14_VERTEX_PRICES.md)
selects orders approaching the lower endpoint under the hypothesis
of a gap. At these orders one price compares the minimum with every
smaller and larger order. Estimate (7) charges the missing edges
when changing a block of rows. A sufficient step is (9) for one
choice of the block size, or the deletion bound following (10).
Neither is proved. [16 finite checks](evidence/vertex_prices_20261214/result.json)
cover examples and identities. The all-large-multiples approach
remains a separate sufficient condition.

**Improved upper bound, pending review.** Retaining the
[first split](evidence/NOTE_2026-12-15_FIRST_SPLIT.md) gives
$H<0.49978$ using 1025 groups of pairs. This sharpens the
[directed shuffle](evidence/NOTE_2026-12-14_DIRECTED_SHUFFLES.md)
draft at 2049 groups. The [integer bound](evidence/first_split_20261215/result.json)
covers the scalar inequalities on 273 boxes, with
[14 checks](evidence/first_split_20261215/tests.json). The passage
to large orders still depends on the earlier receiving estimate.

**Affine lift, pending review.** The [allocation proof](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md)
gives a sharp cross-score formula when retaining $q^{o(1)}$
coefficients per site at order $nq^2$ for fixed $n$. On the signed
five-cycle this can exceed the old scalar maximum and stays strictly
below the vector optimum. Equations (8)–(9) give an upper comparison
for $H$ with a remaining term on lines of small coefficients.
The [finite checks](evidence/affine_allocations_20261214/result.json)
do not bound that term.

**Earlier lower bound, pending review.** The [martingale construction](evidence/NOTE_2026-12-14_MARTINGALE_GRID.md)
gives a new coefficient $G>0.4153$ for the lower bound and the
December 13 deletion comparison. The [integer receipt](evidence/martingale_grid_20261214/result.json)
certifies the integral estimate. Independent review of the realization
argument and the earlier Gaussian expansion remains necessary.

**Coupling to the field, pending review.** The
[signed-disagreement bound](evidence/NOTE_2026-12-14_SIGNED_DISAGREEMENTS.md)
improves the eventual one-vertex cost to $0.9544n$ and the cost of
$t\to\infty$, $t=o(n)$ to $(\sqrt{2/\pi}-0.0073)n\sqrt t$,
still above the neutral scale. Its independent finite-order decoder
shows that the signed difference determines a maximum and minimum
uniquely at even order and up to one bit at odd order.

**All-order packing, pending review.** The
[rounding proof](evidence/NOTE_2026-12-14_CONSTRAINED_EDGE_ROUNDING.md)
gives an extension estimate (8) with the subspace chosen after seeing
the source. For $10^5\log(en)/n\le\delta\le1/4$ every sufficiently
large exact minimizer also admits more than
$\lfloor e^{10^{-4}n\delta}\rfloor$ spins within normalized deficit
$6\sqrt\delta$, with separation (11) and collective improvement bound
(13). This requires no monotonicity of the minimum. It leaves open
the upper bound on the interaction with new vertices.

**Upward comparison via prediction, pending review.** The
[prescribed-mean estimate](evidence/NOTE_2026-12-14_PREDICTABLE_SPINS.md)
gives an entropy loss of at least $0.052n-o(n)$ near the maximum.
It improves the previous draft's eventual bounds on $m_{n+1}-m_n$ to
$0.9818n$ and on $m_{n+t}-m_n$ to
$(\sqrt{2/\pi}-0.00205)n\sqrt t$ for $t\to\infty$, $t=o(n)$.
Both still exceed the neutral scale $t\sqrt n$.

**Integrated November findings.** [All branches](evidence/branch_integration_20261214/README.md)
are included. The [quartic note](evidence/NOTE_2026-11-12_QUARTIC_RESONANCE.md)
gives $\Phi(C_{198})=1373$ and verified witnesses for 80 prime windows.
Its prime-power extension for the two coherent lifts awaits review.
The [Mathon matrices](evidence/NOTE_2026-11-13_PALEY_PHASE_MODEL.md)
have score 147 at order 46. These give upper bounds on the minima.
The [order-16 bracket](evidence/seidel-quadratic-limit-scratch-2026-11-04/INTEGRATION_STATUS.md)
remains $m_{16}\in\{28,30\}$. [ARTIFACTS.md](ARTIFACTS.md) indexes
the two quarantined branches.

**Variance comparison, pending review.** Under the strict upper bound,
[Section 6](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md) proves
that even sharp per-cell variance charges in (11) leave a strict
gap above the unrestricted upper endpoint in (13).

**Replication below one half, pending review.** The
[replication proof](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md)
constructs complete signings that transport the entire old normalized
linear action on repeated spins with vanishing operator error. Selected
sources and enlargements approach the same score strictly below $1/2$,
while the source vector score stays strictly above $1/2$. Section 5
compares every source to every sufficiently large multiplier with
a charge strictly below one times the within-cell variance in the
doubled normalization. For minimizers the charge at zero means alone
prevents this bound from proving convergence without further input.
There is no new unconditional numerical bound here.

**Fourier lifts, pending review.** In the
[quadratic Fourier construction](evidence/NOTE_2026-12-14_FOURIER_SIGN_GRAMS.md),
mixed-direction signs recover every real correlation matrix as the
fiber order grows at fixed source order. The cross maximum tends to
the vector optimum, and no internal filling can push the full score
below that asymptotic value. Optimizing in this family gives $1/2$
in the iterated limit. On a single complete signing of order 125 the
[exact checker](tests/test_fourier_sign_grams.py) certifies a directional
maximum of 996 and a mixed witness of 1008. Neither statement is a
lower bound on the minimum over all signings of those orders.

**Orthogonal lifts, pending review.** The
[threshold counterexample](evidence/NOTE_2026-12-13_ORTHOGONAL_LIFT_GAP.md)
applies to $d$ copies rotated independently at each vertex, including
common Hilbert space embeddings. For any $c>\liminf\alpha_n$ it gives
arbitrarily large sources below $c$ whose every such sign lift scores
strictly above $c$, even with small uniform quadratic rounding error.
It concerns actual maxima. It does not rule out selecting special
sources or prove nonconvergence.

**Local comparisons, pending review.** For any exact minimizers at
dyadic orders, a positive fraction of doublings admit a
[large set of equal-score spins](evidence/NOTE_2026-12-13_COST_OF_LOCAL_COMPARISON.md)
on which every fixed disjoint-group odd map typically loses a constant.
Recovering the score in expectation requires $\Omega(n^{3/4})$ bits
of mutual information about the input under the uniform law on this set.
This also limits compositions of one-vertex comparisons. Sharpness holds
in the bounded-score class. The scalar convergence problem is unaffected.

**Stable-state packing, pending review.** The
[partial coloring argument](evidence/NOTE_2026-12-13_STABLE_PACKING_AND_ROUNDING.md)
works at the exact neutral threshold. Every nondecreasing step forces
a family of stable states separated even after an arbitrary projection
of the specified rank loss. Section 5 gives unconditional occurrences
below that threshold, robust to edits of old edges. The upper estimate
at the square-root scale remains conditional on the geometry of the
stable states. The [checks](tests/test_stable_packing_and_rounding.py)
cover deterministic parts of the proof.

**Upward comparison, pending review.** The
[conditional entropy argument](evidence/NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md)
gives $m_{n+1}-m_n\le(549/550)n$ eventually. For $t\to\infty$,
$t=o(n)$, it gives $m_{n+t}-m_n\le(\sqrt{2/\pi}-1/30000)n\sqrt t$.
The proof bounds the fraction of spins within $o(n^{3/2})$ of the
maximum by $\exp(-n/135+o(n))$. The [finite checks](tests/test_entropy_and_extension.py)
cover conditional identities, flips and arithmetic. The bound still
exceeds the scale needed for a summable extension argument.

**Deletion and near-maximizers, pending review.** The
[deletion proof](evidence/NOTE_2026-12-13_DELETION_AND_PACKING.md)
gives a strict normalized decrease at a smaller order unless the
high-scoring states have both large Hamming packing number and
independent high/low choices of absolute local fields. For every large
$N$, at least $N/20$ orders in $(N,4N]$ must have both properties at
every deletion scale in the stated window. This uses the reviewed
bounds alone. Nothing so far excludes this behavior at more than one
limiting height. The [checks](tests/test_deletion_and_packing.py)
cover finite identities and the numerical margin in the count.

**Proposed numerical upper bound.** The [signed shuffle proof](evidence/NOTE_2026-12-13_GAUSSIAN_SHUFFLE_BOUND.md)
gives $\limsup_n\alpha_n\le 0.499999$. Its second estimate is
$\limsup_n F(n)/n^{3/2}\le0.995$ for the unrestricted square bilinear
signing problem. Both use the December 12 construction. Neither
fixes a starting order. The [arithmetic checks](tests/test_gaussian_shuffle_bound.py)
cover the scalar inequalities. Independent review is pending.

**Proposed lower bound.** The [adaptive Gaussian proof](evidence/NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md)
gives $\liminf_n\alpha_n\ge g>0.407162113429$. The two December 13
drafts together would put all subsequential limits in
$(0.407162113429,0.499999]$. Both await independent review.

The same argument gives $m_N-m_{N-t}\ge(g-o(1))t^{3/2}$ for
$t\to\infty$ with $t=o(N)$. Section 6 covers all deletion fractions.
Section 7 gives $P_+P_-\ge(K^2-o(1))n^3$ for every signing, with
$K^2\approx0.145451$. Only the scalar integral for $g$ uses the
[integer certificate](scripts/adaptive_gaussian_floor.py).
The upper comparison of actual minima remains open.

**Paley gap correction.** The [order-26 and order-50 witnesses](evidence/NOTE_2026-09-19_PALEY_P2_CLUSTER.md)
give raw gaps of at least 4 and 6. So the statement “the gap is at most
two for every prime $p\ge5$” is false. An eventual bound allows finite
exceptions. See [the distinct quantifiers](docs/audit/routes.md#paley-and-the-historical-propositions).

**Asymptotic E(1) has a proposed disproof.** The [strict upper bound](evidence/NOTE_2026-12-12_STRICT_UPPER.md)
gives $\limsup_n\alpha_n\le 1/2-c$ for an unspecified absolute $c>0$.
At $n=p^2+1$, the [exact Paley value](evidence/PROOF_rho_eq_1.md)
is $np/2$. Thus the normalized gap has liminf at least $c$ on these
orders alone. Both asymptotic optimality and an eventual gap-two
inequality would fail. Independent review is pending. Keep the reviewed
bounds and the global completion registry unchanged during review.

The [Paley proof](evidence/NOTE_2026-12-12_PALEY_SATURATION.md) gives
Theorem E(2) for all admissible prime powers, with $\rho_*=1$, and
computes the covariance at every energy level. The [Fourier bound](evidence/NOTE_2026-12-12_ABELIAN_FOURIER_BOUND.md)
extends qualitative saturation to all symmetric conference matrices
with a translation-invariant core over a finite abelian group. A fixed
improvement below $1/2$ requires changing a positive fraction of the
edges even if a vanishing fraction of vertices is replaced.
These two arguments also await independent review. Together with the
new bound they would put every large-order minimizer a positive fraction
of edges away from such cores and extend the Paley gap to all admissible
prime powers.

## Earlier results through 2026-09-28

The
[deficit-aware transform certificate](evidence/NOTE_2026-09-26_DEFICIT_TRANSFORM_CERTIFICATE.md)
implements the handoff's next discriminator with both stable phases,
positive deficits, exact transform sections, and Boolean sign recovery.
All 13 small exact regression tests passed once on an external CPU host on
September 28, using hashed inputs and one worker. The
[raw receipt](evidence/deficit_transform_20260928/regression.json) includes
the command, input hashes, full test log, and exit status. No recorded
research matrix was evaluated by that test run. A subsequent, separate
full-deficit K15 run saved the complete 340-class stable skeleton, then
hit the 20,000-facet cap in the first transform (0.906 seconds, exit 2).
Its [receipt](evidence/deficit_transform_20260928/k15-result.json) is
inconclusive about extension feasibility. No row or summable-error bound
was obtained; the saved states must be reused rather than re-enumerated.

The September 27
[balanced-core criterion](evidence/NOTE_2026-09-27_BALANCED_CORE_HYPERGEOMETRIC_EXTENSION.md)
and [local-lemma criterion](evidence/NOTE_2026-09-27_LOCAL_LEMMA_BALANCED_CORE_EXTENSION.md)
give additional sufficient one-vertex constructions. The first uses a
global sum of hypergeometric tail bounds; the second uses overlap between
impure signature classes. Sparse overlap can make the local-lemma test
succeed when the global sum fails, but neither sufficient test uniformly
dominates the other. No core satisfying either criterion with a uniformly
summable excess has been proved for the required minimizers.

New September-2026 discrepancy input attacks the CROSS-ORDER gap:
[evidence/NOTE_2026-09-24_KOMLOS_ONE_VERTEX_EXTENSION.md](evidence/NOTE_2026-09-24_KOMLOS_ONE_VERTEX_EXTENSION.md)
applies the new Guo--Fang--Lu Komlós theorem with constant
`3 sqrt(2 pi)` to the exact stable-state one-vertex reduction.  If
`Xi_A(r)=sum_active 1/(D_A+r)^2 <=1/(18 pi)`, then an actual incident
sign row extends A with increment strictly below r.  At the exact neutral increment
`r_n=m_n[(1+1/n)^(3/2)-1]`, this gives
`alpha_(n+1)<alpha_n`.  A Dini-summable excess gives convergence.
Conversely, EVERY nondecreasing normalized step now forces
`Xi_A(r_n)>1/(18 pi)` for every exact minimizer, hence more than
`r_n^2/(18 pi)=(alpha_n^2/(8 pi)+o(1))n` active stable antipodal classes
within raw deficit `n-r_n` of the edge. Thus any failure of convergence must encounter this linear-degeneracy obstruction infinitely often. This is the first current use of
this month's Komlós breakthrough directly on the n-to-n+1 bottleneck.
It does not yet prove the required reciprocal-square mass bound.

New tie-resolved arbitrary-depth theorem:
[evidence/NOTE_2026-09-24_TIE_RESOLVED_INFINITE_LADDER.md](evidence/NOTE_2026-09-24_TIE_RESOLVED_INFINITE_LADDER.md)
uses the freedom at zero local-field best-response ties to strengthen the
ACTUAL successor count recursion from `mu'>=p^2 mu` to the exact finite
all-orders `mu'>=p mu` for every n. The field-noise and energy recursions
survive unchanged. This gives an explicit scalar recursion for arbitrary
fixed update depth. More importantly, every finite-depth certificate with
positive disagreement has a further admissible update whose new mean bound
is strictly larger. Starting beyond the current `B_2` certificate produces
an infinite strict hierarchy
`B_2 < B_tie = x_2 < x_3 < ... < B_infty <= 1/2`,
and `liminf alpha_n >= B_infty`.
Each rung is proved at fixed finite depth before the scalar supremum is
taken, so no infinite-time stochastic limit is assumed. This removes the
previous finite-depth stopping point of the lower-bound mechanism. It still
does not prove convergence or a cross-order estimate.

New fixed two-step ACTUAL successor gain:
[evidence/NOTE_2026-09-24_TWO_STEP_SUCCESSOR_GAIN.md](evidence/NOTE_2026-09-24_TWO_STEP_SUCCESSOR_GAIN.md)
feeds the positive disagreement of the first non-Gaussian successor into
one further arbitrary-law mean update. For a second probability `v`,
the exact lower envelope is
`T(t,u,v)=D(t,u,v)/C(u,v)`, with
`C=1+v^2+(1-v^2)u^2` and
`D=(1-v^2)A+v(1-v)G`.
Taking the supremum proves
`liminf alpha_n>=B_2>B_opt`; the later tie-resolved theorem strengthens
this to the strictly larger infinite-depth scalar certificate `B_infty>B_2`.
The strict inequality is analytic: at a one-step maximizer, the second-step
slack is an explicit quadratic in `v` with a strictly negative minimum.
A numerical locator is about `0.3258669876`; the exact supremum is the
canonical theorem. This is fixed-time progress, not long-time convergence.

New optimized actual-successor envelope:
[evidence/NOTE_2026-09-24_OPTIMIZED_SUCCESSOR_ENVELOPE.md](evidence/NOTE_2026-09-24_OPTIMIZED_SUCCESSOR_ENVELOPE.md)
frees both the fixed Gaussian tilt and the ACTUAL partial-flip probability.
For each fixed `99/100<=t<=1`, the both-phase source gives the explicit
changed-coordinate floor
`H(t)=min(1/4, atan(sqrt(beta(t))/C(t))/pi)>1/5`.
Combining the successor-noise theorem with the sharp deficit closure yields
an exact two-parameter lower envelope `L(t,u)`, and therefore
`liminf alpha_n>=B_opt=sup L(t,u)>B_noise`; the later two-step theorem
strengthens this to `B_2>B_opt`.
The strict improvement is analytic: the exact angle already beats the
coarse `1/5` floor at the old parameters, and the old update weight is
not stationary for the successor-corrected envelope. A numerical locator
is about `0.3258669873`; the exact supremum, not that decimal, is the
canonical theorem. Convergence and cross-order control remain OPEN.

New ACTUAL successor control and stronger lower bound:
[independent flip noise](evidence/NOTE_2026-09-24_SUCCESSOR_FLIP_NOISE.md)
proves, for arbitrary source laws and fixed independent partial-flip
probability `0<p<=1/2`,
`mu'>=p^2 mu` under its old-sign tie convention and
`f'-2e'>=4p sqrt(p(1-p)/3) mu^(3/2)-O_p(n^(-1/2))`.
The later tie-resolved theorem improves the count factor to `p` for every n.
The estimates are finite and cap-free, with no Gaussian successor assumed.
Combined with the new initial `mu_0>=1/5-o_L(1)` and sharp deficit
closure, they give the earlier `B_noise`; the later optimized envelope
strengthens this further to `B_opt>B_noise>B_both>B_int>B_tilt`.
The exact new lower constant is in CORE Section 4. These are analytic
author-reviewed results; the new remote scalar checkers remain unexecuted.
Fixed-time repeated-update floors now exist, but decay exponentially in
the number of updates. No long-time energy conclusion or cross-order
comparison has been established; the completion registry remains empty.

New BOTH-phase initial source control:
[the residual-variance identity](evidence/NOTE_2026-09-24_BOTH_PHASE_DISAGREEMENT.md)
retains both disagreement angles and proves
`mu_0>=1/5-o_L(1)`, `eta_0>=1/125-o_L(1)`.
This improves the earlier eta floor eightfold and alone gives `B_both`.
The successor argument uses this initial count floor, not an unsupported
reapplication of Gaussianization after updating.

Earlier source-specific eta control (now strengthened above):
[the paired-disagreement floor](evidence/NOTE_2026-09-24_PAIRED_DISAGREEMENT_FLOOR.md)
proves `eta>=1/1000-o_L(1)` for the initial tilted paired Gaussian phases,
uniformly at each fixed operator cap with a cap-independent lower constant.
The interior correction and the existing cap removal consequently give
`liminf alpha_n>=B_int>B_tilt`, with the exact expression in CORE Section 4.
This was an analytic author-reviewed supporting result. A subsequent
[user-reported scalar check](evidence/paired_disagreement_floor_20260924/USER_REPORTED_CHECK.md)
has limited floating-point/exact-rational scope; no independent proof
review or post-update Gaussian law is claimed.
The [current-gap review](evidence/REVIEW_2026-09-24_CURRENT_GAP.md) distinguishes
this positive source estimate from the missing repeated-update and
cross-order arguments.

New stable-skeleton geometry:
[evidence/NOTE_2026-09-23_STABLE_SKELETON_GEOMETRY.md](evidence/NOTE_2026-09-23_STABLE_SKELETON_GEOMETRY.md)
shows that if two states are stable in the same orientation and differ on
`t` coordinates, then every differing coordinate has oriented local field
at most `2(t-1)`; equivalently the disagreement set lies inside the light
set `{i:w_i<=2(t-1)}`.  Hence a stable state with margin `h` is Hamming
separated from every other stable state by at least
`1+ceil(h/2)`, and the number of stable states within radius `r` is
bounded by the binomial volume supported on its `2(r-1)`-light
coordinates.  This adds deterministic packing structure to the stable-state
one-vertex reduction.

New exact one-vertex reduction:
[evidence/NOTE_2026-09-23_STABLE_STATE_EXTENSION_REDUCTION.md](evidence/NOTE_2026-09-23_STABLE_STATE_EXTENSION_REDUCTION.md)
proves that for every proposed new row `a`,
`Phi(A+a)=max_{sigma,x sigma-stable}[sigma Q_A(x)+|a.x|]`.
Any oriented state with a negative local field can be flipped to raise
or preserve the extension score because the quadratic energy gain is at
least 2 while `|a.x|` can fall by at most 2.  Thus all unstable Boolean
states are removed exactly from the one-vertex problem.  The previous exact
binomial-tail row criterion now sums only over antipodal one-flip-stable
states, a strict strengthening of the all-state criterion.

New sharp pointwise edge-stability law:
[evidence/NOTE_2026-09-23_POINTWISE_DEFICIT_DISAGREEMENT.md](evidence/NOTE_2026-09-23_POINTWISE_DEFICIT_DISAGREEMENT.md)
proves that for any oriented Boolean state with deficit
`D=alpha*n-Q` and weighted synchronous best-response disagreement
`R=sum_bad |(Mx)_i|`,
`R <= D+sqrt(2 alpha n D)`.
This is the exact optimization of the full mean-update interpolation family,
not a new approximation.  At the O(sqrt(n)) near-edge scale it forces
`R=O(n^(3/4))` pointwise, with no law or operator cap.  Averaging recovers
the exact optimized closure
`alpha >= e-f/2+0.5*sqrt(f^2+(f-2e)^2)`, so the earlier
`alpha>=e+(f-2e)^2/(16 alpha)` bound is now secondary.

New cap-free posterior closure: the
[adaptive best-response theorem](evidence/NOTE_2026-09-23_ADAPTIVE_BEST_RESPONSE_CLOSURE.md)
shows that for any two actual phase laws,
`alpha >= e + (f-2e)^2/(16 alpha)`, equivalently
`0<=f-2e<=4 sqrt(alpha(alpha-e))`.
It comes from an actual randomized partial Boolean best-response update
whose conditional energy gain is at least `R^2/(4 alpha n)`, where `R`
is the total changed local-field mass.  It needs no operator cap, Gaussian
closure, or lower bound on the Hamming number of changed coordinates.
This does not by itself raise the tilted numerical lower bound, but it
supplies a new distribution-free relation between the two repeated-update
quantities that were previously uncontrolled.

New supporting lemma: the [finite Boolean interior gap](evidence/NOTE_2026-09-23_BOOLEAN_INTERIOR_GAP.md)
proves `Phi(A)-|Q_A(z)| >= epsilon^2 k^3/(96 Phi(A))` when at least
`k>=2` coordinates of z have `|z_i|<=1-epsilon`. It needs no spectral
cap or optimizer assumption. Consequently, near-extremal fractional spins
of low-norm signings have only `o(n)` total coordinate softness. The
existing mean-update inequality gains an explicit nonnegative term
depending on the cube of the number of changed coordinates. The proof
acknowledges the archived asymptotic cubic estimate; it does not rebrand
that pairing route as new. NUKA passed 15 exact algebra regressions.
No new numerical lower bound, post-update Gaussian closure, order
comparison, or convergence theorem is claimed.

New supporting lemma: the [conditional-score covariance floor](evidence/NOTE_2026-09-21_ACTUAL_GIBBS_COVARIANCE_FLOOR.md)
proves `Cov(X) >= diag(E sech^2(h_i))^2 / K(J)`, where
`K(J)=1+||J||op+2 max_i sum_j J_ij^2`. Actual pressure optimality
then gives explicit unsigned covariance floors; a global half-product
minimum also gives a matrix floor throughout its actual single-row cavity
tilt. The denominator retains the operator norm: no fixed cap is assumed
for every optimizer. NUKA passed twelve symbolic local-algebra checks.
This is a lower susceptibility estimate, not an upper fourth-moment bound
or the missing signed cross-order pressure-defect comparison.

Scope correction: the plus-I operator estimate limits a coarse upper
certificate; it does not exclude a definite improvement in the actual
Boolean norm. Also, the September 20 small-order shell observations do
not exclude an asymptotic or Dini-summable comparison. The relevant notes
now retain these quantifiers. No family scan is reopened. A uniform lower
bound \(m_{p^2+1}\ge\Phi(C)-o(n^{3/2})\) would suffice for the particular
value 1/2; it is not required for convergence to some other value.

The n=26 Paley-beater \(\Phi=61\) is the plus-I coherent lift
\(K(B)=[[B,B+I],[B+I,-B]]\) of an \(m_{13}=20\) signing. The same lift of
the 5-cycle is exact \(m_{10}=13\). At n=50 the Paley-\(\mathbf F_{25}\)
lift has spectrum \(\pm\sqrt{61},\pm\sqrt{41},\pm1\) and **exact**
\(\Phi=169\) against Paley 175 (nuka RX 9070 XT hipBLAS, 8311 s).
See [the lift note](evidence/NOTE_2026-09-19_PLUS_I_COHERENT_LIFT.md)
and `evidence/k50_nuka_gpu_20260919/`.

CORE §8: along \(n=p^2+1\), Paley saturates \(\Phi=\tfrac12 n\sqrt{n-1}\),
the sequence is ratio-dense, and
\(\liminf\alpha_n=\tfrac12-\limsup\gamma_p\),
\(\limsup\alpha_n=\tfrac12-\liminf\gamma_p\).
Existence of the original limit is equivalent to convergence of the Paley
gap \(\gamma_p=(\Phi(C)-m_n)/n^{3/2}\). Not a proof of either side.
See [the cluster note](evidence/NOTE_2026-09-19_PALEY_P2_CLUSTER.md).

New finite orientation fact (not a proof): an exact `m_9=12` signing
has `min_R B(A,R)=36>2√2·12`, so the **zero-error** doubling diamond
fails at n=9 (CP-SAT `B≤34` infeasible). It holds at n=7 and n=8.
See [the n=9 note](evidence/NOTE_2026-09-19_TWO_HALF_N9_ORIENTATION.md).

Finite residue-(6.20) census (not a proof): on the exact minimizers
`m_5=4`, `m_6=5`, `m_8=10`, the unshielded Paley-skew set occupies
55%, 91%, and 51% of folded pairs, and the Prop 6.6 `R` misses the
mixed-state diamond by `0.42`, `0.53`, and `0.34` in units of
`n^{3/2}`. High-α random signings are the opposite (sparse residue,
diamond typically holds). See
[the census note](evidence/NOTE_2026-09-19_RESIDUE_620_FINITE_CENSUS.md).
This does not close multiplier two. X-thread cards in `x-cards/` now
state OPEN rather than `L=1/2`.

Improved unconditional lower bound: retaining a fixed tilt
\(0<t\le1\) in the September 17 paired Gaussian phases gives a stronger
cap-independent field estimate.  The exact one-parameter theorem is in
[evidence/NOTE_2026-09-23_TILTED_PAIRED_FIELD_LOWER.md](evidence/NOTE_2026-09-23_TILTED_PAIRED_FIELD_LOWER.md).
The explicit rational choice `t=993/1000`, followed by exact optimization
of the Boolean update weight, proves
`liminf alpha_n >= 0.3258530333538241...`.
This improves the already optimized `t=1` value
`0.3258474004377944...` by about `5.63291603e-6`, and the original
September 17 `p=1/10` constant by about `1.227789825e-5`.
The strict improvement is analytic: the envelope derivative at `t=1`
is negative.  No new family assumption, finite census, or cross-order
premise is used.  A regression for the scalar constant is in
`tests/test_tilted_paired_field_lower.py`.  This is a stronger
unconditional asymptotic lower bound, not convergence or a finite-order
cutoff.

Scope correction, 2026-09-13: relative-gauge composition does not universally
require integer-level occupancy precision. Section 4.1 of
`evidence/NOTE_2026-09-02_UPSTREAM_RELATIVE_GAUGE_BRIDGE.md` gives a
positive-temperature certificate: at `beta=[log(n+1)]^2/sqrt(N)`, a
one-sided `O(N)` error in the whole log density gives an
`O(1/log(n+1)^2)` normalized norm error with vanishing dyadic Dini tails.
Its leading gauge inequality and uniform remainder control are unproved.
A single-fixture exact polynomial check on NUKA corroborates the partition
normalization only; see `evidence/relative_gauge_temperature_20260913/`.
Section 4.2's uniform reverse-KL criterion is now ruled out, not merely
unproved. `evidence/NOTE_2026-09-13_UNIFORM_GAUGE_TRIPLING_OBSTRUCTION.md`
proves that the uniform mean norm exceeds its tripling target by at least
`n^(3/2)/200` for every sufficiently large order and every cross seed with
optimal internal blocks. Its positive-moment restatement fails too. This
does not exclude one good gauge or change the open status of Section 4.1.

New all-orders reduction, 2026-09-13: for every fixed `delta>0`, every
sufficiently large order has exponentially many signings within
`delta n^(3/2)` of `m_n`. Consequently the bounded disorder counting entropy
`log(1+C_n(t))/binom(n,2)` detects `liminf alpha_n` and `limsup alpha_n`;
its convergence on a dense set of thresholds would prove convergence of
`alpha_n`. This is an unconditional abundance theorem and a sufficient
criterion, not the requested cross-order entropy convergence. The two scalar
cutoff inequalities have a NUKA Z3 receipt in
`evidence/bernoulli_counting_entropy_20260913/`; the proof and scope are in
`evidence/NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md`.

The recent outer-layer witness lemmas have not supplied a cross-order
implication. The September 13 Hadamard detour repeated archived construction
work and was removed from the active checkout at Nick's direction. No new
global research milestone is claimed. The known Hadamard amplification losses
are recorded in `solution.md`, Proposition 7.2 and Section 13; the existing
one-edge witness limitation is in
`evidence/NOTE_2026-09-02_BEST_RESPONSE_EDGE_FLIP_NO_GO.md`, Section 3.

Focused follow-up, 2026-09-11: the exact order-14 Paley one-vertex scan
found its best extension value 27; this matches the separately certified
`m_15=27` table but is source-specific.  The new exact order-28 Paley
two-block cone-repair diagnostic used the imported stress-cone ranking on a
seeded cross block. The one-witness seed-731 pass stalled at norm 94, so the
corrected ranker retained exact tied maximizers. Soulkiller then ran 22
independent seeds with 88 total workers; 19 strictly improved, and the best
complete-cube result was norm 90. NUKA independently replayed that retained
block. This gives only `m_28<=90`, not a cross-block optimum, a general
construction, or an all-orders implication. See
`evidence/paley_one_vertex_extension_20260911/` and
`evidence/paley_two_block_cone_repair_20260911/`.

Focused follow-up, 2026-09-12: explicit Paley conference evaluations (exact
complete-cube norms, replayed on both GPUs): `Phi(C14)=21` and `Phi(C18)=33`
(builder validation against the known values), `Phi(C26)=65` (the order-26
record 61 stands), `Phi(C30)=75` (= the recorded order-30 value), and
`Phi(C38)=109` — an **explicit new order-38 upper bound `m_38<=109`**,
improving the general spectral conference bound 115.58 and the coherent-lift
value 121. The nonsquare-multiplier two-block structure is verified for the
prime-power cases q=25, 37; the block norm equals `m_k` only at block orders
7 and 9, not beyond. Completion-construction sweeps (about 1,800
noise-generated cross-block candidates at source orders 10-14) do not improve
any record: best-found-over-target ratios 1.14-1.36 relative to
`2 sqrt(2) m_n`, corroborating the midpoint-law ceiling readings. See
`evidence/NOTE_2026-09-12_CONFERENCE_EVALUATIONS.md`.

The separate structural Paley lift `B=C+I` is much stronger at the tested
order: exact complete-cube evaluation gives `Phi=70` at order 28 and
therefore `m_28<=70`.  NUKA HIP/CPU replay agrees. At the next available
Paley order, NUKA HIP and an independent Soulkiller 88-thread CPU enumeration
give `Phi=108` at order 36, hence `m_36<=108`. These are three finite points
(`q=5,13,17`) of one explicit family; they do not yield a formula, an
asymptotic bound, or convergence. See
`evidence/paley_structural_lift_20260911/`.
The same multi-active cone repair, started directly from the order-28
structural block, found no lowering one-, two-, or three-entry move among its
696 ranked exact candidates. This is a finite local-neighborhood result only.

That structural lift family is now closed as an asymptotic route. A fourth
exact order `q=9` (a non-prime prime power, order 20, `Phi=40`) was reached
with a field-generic construction, and all four exact points `18,40,70,108`
satisfy `Phi=N(N+12)/16`. That formula is false. The identity
`K^2=(2q+1)I+2(C(+)C)` gives `||K||=sqrt(2q+1+2 sqrt q)` and hence the exact
all-orders bound `Phi(K)<=(q+1) sqrt(2q+1+2 sqrt q)`, which the formula
already violates at `q=25`, the first order past the enumerable range. The
family grows like `N^(3/2)`, not `N^2`, and its normalized spectral bound
decreases to `1/2` from above, so it never certifies a constant below `1/2`.
Explicit witnesses computed on the four-node mesh for every prime power
`q=1 mod 4` up to `q=197` (order 396) give `Phi(K)>=0.468 N^(3/2)` at every
tested order with no downward trend, so the family cannot supply an upper
bound constant below about `0.47`. See
`evidence/paley_structural_lift_family_20260911/`. This bounds one algebraic
family; it does not bound `m_N` below or bear on the value of the limit.

There is no reviewed proof of convergence or nonconvergence. The value
`1/2` is unproved. These statements are independent of the status of the
optional Paley research program.

## September 6 finite compute checkpoint

The [2026-09-06 broad CPU/GPU campaign](evidence/original_mo_broad_campaign_20260906/README.md)
preserves at least 28,555,014 exhaustive candidate-score evaluations using
two GPUs and 100 CPU workers. Explicit order-26 and order-32 matrices have
independently verified norms 61 and 80. Counts are calls, not globally unique
matrices or equivalence classes; larger-order heuristic bounds and corrected
diagnostics are separately labelled. All owned campaign jobs finished.
This is a finite evidence checkpoint, not an asymptotic theorem. The global
status and reviewed bounds below are unchanged.

## What is established

`CORE.md` gives the route-neutral definitions and proofs. In particular,
`m_n` is nondecreasing, consecutive `alpha_n` differences tend to zero,
the limit-point set is an interval, and

`13/40 < B_tilt < B_int < B_both < B_noise < B_opt < B_2 < B_infty <= liminf alpha_n <= limsup alpha_n <= 1/2`,
where the exact constants are defined in CORE, Section 4.

The lower bounds extend the September 17 paired-field result above. The
older qualitative source-gain corollary remains valid; CORE's finite
1/pi proof is unchanged. Convergence is not proved.

The upper bound uses conference constructions, not their optimality.
Ratio-dense transfer and two-multiplier Dini amplification are valid
conditional tools; neither supplies its missing hypothesis automatically.

The new [selected-half restriction theorem](evidence/NOTE_2026-09-05_SELECTED_HALF_RESTRICTION.md)
also proves `m_(2n+1)>=2m_n` and `m_(2n)>=2m_n-(n-1)`.
These unconditional bounds use deterministic phase coloring and selected
subsets of actual larger-order minimizers. They improve ordinary
restriction monotonicity but still leave a normalized factor `sqrt(2)`;
they do not establish sharp proportional restriction or convergence.

## What changed at the reset

Residual (ii) is parked as an optional route-local open lemma. Its former
status as an unavoidable obstacle was a bookkeeping error. The same applies
to treating an E1/bi-tight conjunction as an if-and-only-if test for the
original limit. An eventual gap-two bound is stronger than the asymptotic
optimality needed to transfer the value `1/2`. The literal all-prime bound
has [finite counterexamples](docs/audit/routes.md#paley-and-the-historical-propositions).
Convergence to an unspecified value does not require choosing this route.

The active global proof registry is `src/original_mo_status.py`.
`src/e1_main_chain_status.py` retains separate optional-route diagnostics.
Historical proof notes, scoped local theorems, and exact certificates remain
available; unproved bridges have not been promoted or declared false.
See `ARTIFACTS.md` for the preserved branches and terminology.

## Earlier source estimates and open comparisons

The [cap-free source milestone](evidence/original_mo_cap_free_source_global_gap_milestone.json)
contains the [all-law tail theorem](evidence/NOTE_2026-09-06_ALL_LAW_SECOND_MOMENT_TAIL_GAIN.md).
For ACTUAL complete symmetric zero-diagonal A, put M=A/sqrt(n).
At any fixed C>=1, `tr[M^2 1_(|M|>C)]/n->0` gives the original
gain `liminf[Phi(A)/n^(3/2)-F_C(tr|M|/n)]>=0`, with no actual operator cap.
Its bulk-rank corollary needs only o(n) eigenvalues beyond EVERY fixed
C'>5/3 and `limsup tr|M|/n<=4/5`, and gives `liminf alpha(A)>=2/5+7/55000`.
The existing cubic bootstrap supplies tail control on any violating
bounded-objective subsequence; no full spectral-law limit is required.
The [cap-free near-flat theorem](evidence/NOTE_2026-09-06_ORIGINAL_SOURCE_NEAR_FLAT_CAP_FREE_GAIN.md)
needs only the FULL M-law `(9/25)delta_0+(8/25)(delta_(5/4)+delta_(-5/4))`
and retains `liminf alpha(A)>=5kappa/8+16/3125>2/5+3/1100`, kappa=2/pi.
Full-source smoothed means pay the outlier energy before original
Boolean rounding. The universal strict 1/pi corollary excludes saturation;
F_1(1) is not a universal floor. The source regions above remain sufficient,
not necessary; no all-cell comparison or convergence theorem follows.
Earlier capped statements and historical records below retain their scope.

The [cross-spike/bulk milestone](evidence/original_mo_cross_spike_bulk_upper_milestone.json)
and [whole-profile proof](evidence/NOTE_2026-09-06_WHOLE_PROFILE_CROSS_BULK_UPPER.md)
give a strict ORIGINAL-target upper for an entire actual pure-cross class.
Take K=[[A,B],[B^T,-A]], positive diagonal D with D+/-K>=0,
S=tr D=O(n^(3/2)), and `delta=S tr(D^(-1))/(2n)^2-1->0`.
The evaluated final cells have ORIGINAL p=q_A=0 and common c=x^TBy.
Set W=D_L^(-1/2) B D_R^(-1/2), u_n=2c/S, m_n=tr(W^TW)/n.
If liminf u_n>=7/8 and every fixed R>9/10 has only o(n) singular
values of W above R, then
`limsup [E max_cell X_z-2sqrt(2)Phi(A)]/n^(3/2)`
`<=2/sqrt(5)-2sqrt(2)/pi<0`, for the centered-sign base Gaussian process.
The proof uses the completeness bound limsup m_n<=1/2 and CORE's actual 1/pi
source lower, not alpha=2/5. No full spectral-law limit, trace optimality,
or convergence of the largest singular value is needed.
The [actual-radius metric](evidence/NOTE_2026-09-06_ACTUAL_CROSS_RADIUS_SHELL_UPPER.md)
and [low-rank spike allocation](evidence/NOTE_2026-09-06_LOW_RANK_CROSS_SPIKE_MASS_UPPER.md)
retain the original source, covariance, and cell radius. The latter pays
for Gaussian projection and conditioning while retaining Boolean spike mass;
its general weighted-field theorem is not restricted to zero-source cells.
Its zero-source weak-middle-law corollary gives
limsup E max_cell X_z/(2n^(3/2))<=14/25 at x^TWy/n->4/5 without radius convergence.
The wider bulk<=9/10, liminf u_n>=4/5, limsup m_n<=2/5 region is diagnostic at alpha=2/5.
Evaluated corollaries retain the fixed trace cap, delta->0, and ORIGINAL
p=q_A=0; existing cell/padding errors are controlled, not discarded.
The bulk/high-u/dispersion premises are not established for all conditional
optimizers. Other cells and original convergence remain OPEN.

The [actual central-cell companion](evidence/NOTE_2026-09-06_ACTUAL_CENTRAL_CELL_LINEAR_WIDTH_BOUNDARY.md)
proves that the maximum of actual linear-field cell widths, divided by
2n^(3/2), tends to sqrt(kappa*w). No trace cap, dispersion, or optimality
is needed. Thus the CENTERED linear-field upper cannot reach the target
at alpha<=1/2; a shifted-sign version necessarily needs w<=2alpha^2/kappa.
This is an architecture boundary, NOT a lower on the Gaussian cross
process or an obstruction to other proofs. The next upper work concerns
biased central/active-cell competition or a sharper cross-process comparison.

The [all-law source-gain milestone](evidence/original_mo_all_law_source_gain_milestone.json)
and [adaptive proof](evidence/NOTE_2026-09-06_ALL_LAW_ADAPTIVE_NUCLEAR_GAIN.md)
prove for ACTUAL complete symmetric zero-diagonal A that
`limsup ||A||op/sqrt(n)<=5/3` and `limsup tr|A|/n^(3/2)<=4/5` imply
`liminf Phi(A)/n^(3/2)>=2/5+7/55000`, without a limiting spectral law.
The [two-moment transfer](evidence/NOTE_2026-09-06_TWO_CROSS_MOMENT_SOURCE_NUCLEAR_TRANSFER.md)
needs ACTUAL paired K=[[A,B],[B^T,-A]], positive diagonal
D=diag(D_L,D_R) with D+/-K>=0, and
`delta=tr(D)tr(D^(-1))/(2n)^2-1->0`.
For W=D_L^(-1/2) B D_R^(-1/2), Y=WW^T, retain the FULL actual
moments `m_D=tr(Y)/n` and `Delta_D=tr[Y(I-Y)]/n`.
If every accumulation point satisfies `9/25<=m<=1/2` and
`0<=Delta<=m[4sqrt(m)-3sqrt(1-m)]^2/25`, the same original-source
gap follows via a common large principal source. In particular
`liminf m_D>=2/5`, `limsup Delta_D<=1/1600` suffice with delta->0.
No full cross/internal law, separate trace cap, diagonal optimality,
or active state is assumed. The [endpoint transfer](evidence/NOTE_2026-09-06_CROSS_ENDPOINT_SOURCE_NUCLEAR_TRANSFER.md)
remains the Delta=0 case; the older near-flat theorem keeps its larger
gap at its narrower law. The source operator cap and paired dispersion/
moment premises remain conditional, and the paired field is unchanged.
The region is sufficient for exclusion, not necessary; prior formal
certificates retain their listed scope. No mathematical run was used.
Other regions, the all-cell implication, and original convergence remain OPEN.

The [original-source strict-gain milestone](evidence/original_mo_original_source_strict_gain_milestone.json)
adds a reviewed ACTUAL source-entry restriction beyond the older formal
relaxation below. For complete symmetric zero-diagonal A with
`limsup ||A||op/sqrt(n)<=5/3` and FULL empirical law of A/sqrt(n)
tending to `(9/25)delta_0+(8/25)(delta_(5/4)+delta_(-5/4))`, it proves
`liminf Phi(A)/n^(3/2)>=5kappa/8+16/3125>2/5+3/1100`, kappa=2/pi.
The proof improves an actual positive Gaussian phase by a FIXED 10%
independent-coordinate Boolean update on the original source. Its
uniform Gaussianization is joint only for one local field and one
distinguished input coordinate, not all fields simultaneously. The
stronger higher-chaos mean and trace-of-square alignment are retained.
The update penalty uses the actual 5/3 operator cap; the weak-law atom
5/4 is not an operator bound or an exact finite-order flatness claim.

The separately reviewed internal-law transfer needs only an ACTUAL
paired K=[[A,B],[B^T,-A]], ANY feasible positive diagonal
D=diag(D_L,D_R) with D+/-K>=0, dispersion
`delta=tr(D)tr(D^(-1))/(2n)^2-1->0`, and FULL actual H_L law tending to
`chi_*=(9/25)delta_0+(8/25)(delta_(3/4)+delta_(-3/4))`, where
H_L=D_L^(-1/2) A D_L^(-1/2). A common original principal source
supplies the 5/3 cap and the law at 5/4; completeness determines the
scale without a separate trace cap, trace optimality, cross law, or
active-state premise. Its norm comparison transfers the same strict
lower to the original Phi(A)/n^(3/2). No paired covariance, cross
block, or active field is replaced.

Thus the specified ACTUAL near-scalar internal-law regime at objective
2/5 is excluded. The older strengthened FORMAL certificate calculation
is still valid for its explicitly retained relaxation, which omitted
this new source-entry information; it was never an actual-signing
counterexample. Its checkpoint below is preserved as history. Small
dispersion and this internal law are not established for arbitrary
extremizers; other profiles and the all-cell implication remain open.
No mathematical run was used, and original convergence remains OPEN.

The [weighted cross gain and strengthened formal boundary](evidence/original_mo_weighted_cross_gain_boundary_milestone.json)
complete the weighted transfer marked unpublished in the historical
scalar-gain checkpoint below. For ANY positive feasible D of the ACTUAL
paired K, with N=2n and the SEPARATE cap S=tr D<=C N^(3/2), let
dbar=S/N, delta=S tr(D^(-1))/N^2-1 and m,v_2 be the first two
moments of the FULL actual squared-singular-value law of W_D.
With kappa=2/pi and g_kappa=sqrt(kappa)-kappa, for delta<=1/512,
`beta(B)/(n dbar)>=kappa v_2/m+g_kappa m`
`-[25kappa C^2+6g_kappa]delta^(1/3)-R_C(n)`, uniformly R_C(n)->0.
No trace optimality, small canonical gap or global unweighted operator
bound on B is needed. The balanced complete block is only an auxiliary
norm lower; the original full measure and covariance remain unchanged.
On the SEPARATE actual p=q_A=0, c=Phi(K) face, u_D=c_D/n has
the same bound with another 2sqrt(delta) loss. Since m>=1/(2C^2),
near-flat full weighted laws force a positive leading gain above kappa
when delta tends to zero; small delta is still a hypothesis.

The accompanying FORMAL profile alpha=2/5, f=4/3, u=4/5,
m=9/25 and nu=(16/25)delta_0+(9/25)delta_1 passes the specified
strengthened full/source/cross inequalities, including the new gain.
Its SAME drift-plus-ellipsoid reference certificate nevertheless exceeds
71/125>sqrt(2)alpha for every signed metric and shifted threshold,
including endpoints; the full original drift is kept. The supporting-
line proof has squared target margin 41/15625 and uses no new run.
These are formal trace data, not a complete signing, a Boolean norm,
an actual active optimizer or a lower bound on actual Gaussian width.
Thus the gain alone does not close this strengthened relaxation.
Additional actual source/active/frame information or another upper
argument is still needed, along with the remaining all-cell work.
The older proofs are preserved; original convergence remains OPEN.

The [actual complete-cross gain](evidence/original_mo_complete_cross_flat_spectral_gain_milestone.json)
adds an actual-entry restriction beyond the retained cubic cross bound.
For an ACTUAL complete n by n sign matrix B and a SEPARATELY given
d>=||B||op, let m=n/d^2>=m_0>0 and
epsilon=1-tr[(B^T B)^2]/(n^2 d^2). Uniformly as n tends to infinity,
`beta(B)/(nd)>=kappa+(sqrt(kappa)-kappa)m-kappa epsilon-o_(m_0)(1)`.
Here kappa=2/pi, and epsilon=0 is exactly flatness of the nonzero
singular values at d. Exact or asymptotic flatness forces a strict
leading-order gain over kappa when m stays bounded below.
A self-contained uniform marginal Gaussianization argument, including
all mixed contractions and the absolute-moment/tail passage, converts
the actual higher-Hermite variance gain into this norm bound. It does
not use variance alone, a joint limit of all columns, or a mathematical run.

On an ACTUAL pure-cross active state p=q_A=0, c=Phi(K)=beta(B),
the scalar ratio u=c/(nd) has the same bound. Thus the earlier formal
flat endpoint u=kappa is excluded only in this actual scalar,
bounded-operator context. Neither small diagonal dispersion nor a trace
cap is assumed to supply the required unweighted operator bound.
The weighted transfer is a separate next implication, not a published
consequence here; the all-cell comparison and original convergence
remain OPEN. The earlier formal-relaxation obstruction is preserved.

The [actual source/cross coupling](evidence/original_mo_source_cross_trace_boundary_milestone.json)
proves a finite cap-free inequality for every positive feasible D and the
ACTUAL cross law nu. With alpha=Phi(A)/n^(3/2) and m=integral y dnu,
its consequence as diagonal dispersion delta tends to zero is
`integral sqrt(1-y)dnu >= kappa sqrt(m)/(2alpha)-O(sqrt(delta)+1/n)`.
No optimality, small canonical gap, active cell, or source replacement is
needed for that coupling; its exact finite error is retained in the proof.

The same note gives a FORMAL trace/block relaxation at alpha=2/5,
f=4/3, u=kappa and m=9kappa^2/16 that passes the specified full/source/
cross moment bounds. Its drift-plus-ellipsoid certificate exceeds the
correct target sqrt(2)alpha for every shifted Gaussian sign threshold
and signed metric, including endpoints. The full original drift remains.
The formal data do not supply an actual signing or an active Boolean
optimizer, and the result is not a lower bound on actual Gaussian width.

The current trace-only certificate therefore needs additional actual
entry/active-state information or a different upper argument. No new
mathematical run was used; the existing pi enclosure was reused.
This scoped obstruction does not resolve the original inequality or
original convergence, which remain OPEN.

The [delta-only normalization](evidence/original_mo_delta_normalization_milestone.json)
extends the original-norm spectral lower to positive canonical gap.
For ANY feasible positive D with the SEPARATE cap S=tr D<=C N^(3/2),
let r=(N-1)/(S/N)^2 and mu_j be absolute moments of the ACTUAL full
weighted contraction. As delta tends to zero it proves
`2Phi(K)/S>=max{kappa(1+r)mu_3/(2r),kappa r/mu_1}`
`-O_C(delta^(1/3)+N^(-1/2))`, and `mu_2=r+O(delta^(1/3))`.
Its auxiliary principal submatrix only lower-bounds the original norm;
the actual full spectral measure, covariance and cross block are retained.
Trace optimality and small canonical gap are not required, but small
diagonal spread is NOT inferred from near-minimality. The paired use
retains the separate active original-zero-cell conditions. This reviewed
analytic bound still needs actual full/cross spectral coupling and the
all-cell width estimate; it does not prove original convergence.

The [evaluated small-gap package](evidence/original_mo_small_gap_evaluation_milestone.json)
adds a correctly normalized ORIGINAL-phase bound and an actual-law upper.
For D trace-optimal for the FULL SDP, S=tr D=tau(K), two positive
phases of the same full signing give, under a fixed original norm cap,
`Phi(K)>=kappa tr(D)/2-O(N^(3/2)sqrt(gamma)+N^(5/4))`, kappa=2/pi.
The finite bound is vacuous for gamma>=1/4. Small gap and the SEPARATE
active original conditions p=q_A=0, c=Phi(K) imply `u=c_D/n>=kappa-o(1)`.
For the ACTUAL squared-singular-value measure of W_D,
`m=u^2/f_n^2+o(1)`, c=f_n n^(3/2). For standard centered signs, the
concavity and convexity bounds at the fixed
metric t=3/5 evaluate its two-trace upper for every actual measure, not
a formal Dirac choice. When f_n tends to sqrt(2), the active small-gap
cell satisfies `limsup E max X_z/(2n^(3/2))<=17677/25000<1/sqrt(2)`.
Eleven predetermined exact Fraction comparisons passed once on soulkiller;
the earlier pi certificate was reused without a rerun.

The smaller-f formula, other original internal-energy cells, and positive
canonical-gap sources are still unresolved. In particular the intended
conditional bound `F<=2sqrt(2)Phi(A)` is not replaced by an absolute
sqrt(2)n^(3/2) bound when the original normalized minimum is below 1/2.
The two fully reviewed proofs are conditional advances, not a proof of
original convergence or a claim that all optimizers have small gap.

The [canonical-gap compatibility package](evidence/original_mo_gap_compatibility_milestone.json)
now controls the actual weighted/unweighted discrepancy in a quantified
small-gap regime. For ANY trace-optimal full-signing diagonal D, with
`S=tr D=tau(K)` and `g=S-tr|K|^3/(N-1)`, it proves
`delta=S tr(D^(-1))/N^2-1 <=4Sg/((N-1)N^2)` and
`Phi(K-(S/N)D^(-1/2)KD^(-1/2))<=S sqrt(delta)`.
This gives uniform actual source/cross energy compatibility without
a maximum-diagonal bound. On an ORIGINAL zero-internal-energy cell,
the weighted field is within `O(N^(3/2)delta^(1/4))` of a separately
positive pure-cross field that still uses the actual weighted cross block.
For `0<=delta<=1`, the all-shell metric theorem also bounds the exact
two-trace expression's change by
`3sqrt(w)N^(3/2)delta^(1/4)/sqrt(1-|eta|)`.
Its scalar-I reference is a compared numerical functional retaining
the ACTUAL covariance and contraction, not a scalarized source law.
The eta window is fixed before taking the small-gap/large-order limit.
Both proofs passed complete independent reviews; no mathematics was rerun.

A norm cap bounds the normalized diagonal trace but does NOT here prove
the canonical gap small for original or conditional optimizers. Even in
the small-gap range, the remaining actual weighted trace supremum has
not been evaluated. That evaluation and a correctly normalized argument
for the complementary gap range are live targets, not established
conditions necessary for every convergence proof. Original convergence
remains OPEN.

The [same-source weighted covariance package](evidence/original_mo_weighted_covariance_milestone.json)
replaces scalar tensor normalization by a diagonal majorizer of the
literal complete block signing. Its Gaussian covariance is positive,
has unit diagonal and operator norm below three, and leaves A,-A and
the cross drift B unchanged. Under an original norm cap, the full
weighted Hermite correction and shifted-sign comparison give
`O(n^(16/11))` expected ORIGINAL norm error. This applies to every
actual conditional cross optimizer without a separate source operator cap.
The weighted linear-field theorem then proves positive comparison fields,
a polynomial-cell reduction for real weighted energies, and an explicit
two-trace upper using the SAME diagonal and the ORIGINAL cross-energy
shell. The live missing step is to evaluate that upper on actual coupled
original/weighted cells. Its displayed Delta_B and internal Delta_A terms
are not known to vanish or have a favorable sign.

Two additional reviewed results constrain the routes into that comparison.
For finite scalar-optimal templates `tau(C)=p q`,
[cubic frame alignment](evidence/NOTE_2026-09-05_SCALAR_TEMPLATE_CUBIC_ALIGNMENT.md)
strengthens the completion-certificate exclusion to
`q>=12/5 => Gamma(C)>283/200>sqrt(2)`. This crosses the restricted
weak-Dirac diagnostic barrier but does not turn Gamma into an actual
Boolean lower or infer its separately stipulated energy.
The [fixed-cap deflation construction](evidence/NOTE_2026-09-05_TENSOR_DEFLATION_FIXED_CAP_RATE.md)
gives actual source signings under EVERY fixed cap C>1/2 for which
the tensor positive-part Gaussian repair costs at least a positive
multiple of `n^(3/2)/sqrt(K)`, including after symmetric restriction
and diagonal removal. It rules out faster uniform fixed-cap repair
rates, not such rates at exact minimizers or for the full coupled
cross covariance. Five new rational comparisons were offloaded once;
the previous 28-comparison clipping certificate was reused, not rerun.
These four analytic results do not prove original convergence.

The [actual Hadamard-template package](evidence/original_mo_hadamard_template_milestone.json)
now realizes a flat singular bulk and finite outliers with asymptotic
scalar SDP optimality in complete cross sign matrices. Its finite Gamma
completion is only a Boolean UPPER certificate. Matched-frame rounding
proves Gamma>283/200 for q>=5/2 and scalar-optimal finite templates
tau(C)=p q, without turning that failure into an actual Boolean lower.
A modified invariant Boolean algebra supplies a
separate actual lower Lambda_I, identifies the actual limit exactly for
PSD templates, and excludes the small Boolean cap for its symmetric
positive-top-frame family at q>=5/2. Symmetric dilation preserves the
finite-template ratio but changes the actual family. All three complete
proofs passed independent reviews; their clipping constants share one
28-comparison remote exact-rational certificate. General nonsymmetric
attainability, conditional optimality and source compatibility remain
unproved. No conclusion about original convergence follows.

The [spectral rounding package](evidence/original_mo_spectral_rounding_milestone.json)
now constrains the actual original source, cross singular moments, and
optimal SDP diagonal. The original-phase bootstrap needs only an original
norm cap, with `O(n^(5/4))` norm error. Tensor-mixture rounding gives a
strictly stronger necessary relation between the Boolean/SDP ratio and
the canonical spectral gap, also without a separate operator-cap premise.
The [evaluated scalar diagnostic](evidence/NOTE_2026-09-05_SCALAR_MOMENT_FEEDBACK_DIAGNOSTIC.md)
puts the old strongest-feedback case below target after imposing repaired
positivity. Weak feedback still admits a formal moment law for which the
entire metric-optimized two-trace/Jensen bound misses target. That law is
not a constructed signing, optimal Gram or shell, and this is not an actual
Gaussian-width counterexample. The next information needed by this route
is actual optimizer/coordinate and source-cross compatibility beyond these
moments, or a stronger upper that uses it. All six proofs passed independent
reviews; neither this diagnostic nor the moment constraints prove convergence.

The [Boolean ellipsoid upper](evidence/NOTE_2026-09-05_BOOLEAN_ELLIPSOID_SHELL_UPPER.md)
now retains an explicit expected Boolean-coordinate penalty in the
Gaussian completion-square bound. It gives a stronger shell bound, recovers
the exact cube width at a diagonal metric, and completely evaluates its
diagonal-affine scalar specialization, including endpoint infima and the
actual independent Hermite cushion. The evaluated scalar diagnostic
improves the prior comparison but still misses the sharp leading target;
the exact covariance traces and attainable joint shells remain relevant.
The [cross-only regularization theorem](evidence/NOTE_2026-09-05_CROSS_ONLY_OPERATOR_REGULARIZATION.md)
keeps A,-A literally fixed and retains the two internal boundary penalties
incurred by cross-strip deletion. It gives a vanishing cap error for a
bounded-operator source, with explicit near-optimizer slacks. It does not
give the same uniform assertion for every exact original minimizer, and
its cap loss cannot automatically be absorbed into the current Gaussian
gain. Both complete proofs passed independent reviews. These are scoped
analytic advances, not a sharp all-shell comparison or convergence proof.

The [conditional joint-shell upper](evidence/NOTE_2026-09-05_CONDITIONAL_CROSS_JOINT_SHELL_UPPER.md)
now compares the actual Gaussian cross proposal with linear fields while
retaining the full exchange covariance and independent Gaussian cushion.
Its joint mismatch deficit uses all three attainable energies, with no
independence assumption on the maximizing signs. A separate masked-cross
proof gives the correctly directed conditional-optimizer Gaussian floor.
The [direct cross normalization](evidence/NOTE_2026-09-05_DIRECT_CROSS_COVARIANCE_NORMALIZATION.md)
uses `mu=max(2,||A tensor A-S_B+I||)` and gives `0<=R_mu<=2I`.
For any actual conditional cross optimizer over fixed A,-A, its Gaussian
floor has error `O(n^(16/11))` whenever `Phi(A)=O(n^(3/2))`; in particular
this holds for every exact original order-n minimizer. No conference-scale
operator bound is assumed. The [intrinsic joint-shell repair](evidence/NOTE_2026-09-05_INTRINSIC_CROSS_JOINT_SHELL_REPAIR.md)
restores positive comparison fields by an explicit rank-four PSD term
and preserves their leading joint-mismatch upper at error `O(n^(5/4))`,
uniformly in the threshold. All three complete proofs passed independent
reviews. The live step is a sharp evaluation using attainable shells and
conditional optimality; `F_A^*<=2sqrt(2) Phi(A)+o(n^(3/2))` is NOT proved.
Neither that optional dyadic target nor these reductions alone establishes
original all-orders convergence. The global status remains OPEN.

The [whole-edge optimizer constraint](evidence/NOTE_2026-09-05_WHOLE_EDGE_SOURCE_PRESERVING_GAUSSIAN_REDUCTION.md)
now rounds every unordered edge of the source at its ORIGINAL order.
The correctly normalized symmetric compression of `I-K tensor K/L^2`
has covariance operator at most three for every source at order at least
three; order two has an explicit independent-edge fallback. A universal
four-cycle bound controls the entire even-Hermite correction, giving
absolute expected ORIGINAL norm error `O(n^(16/11))`, uniform in the
threshold, without any source norm or operator cap.
For exact ORIGINAL norm minima this supplies a same-order Gaussian lower
constraint and an integrated CURRENT-posterior inequality with the same
subleading error. The full symmetric lift accounts for the diagonal as
one common scalar; the variance upper retains a negative source-energy
square and signed overlap subtraction. No pressure-minimum substitution
is used. The missing step is a valid order-transport upper comparison;
the same-order inequality cannot be reversed to supply it.

The [shifted-sign comparison](evidence/NOTE_2026-09-05_SHIFTED_SIGN_GAUSSIAN_UNIVERSALITY.md)
now preserves arbitrary deterministic threshold means and controls ALL
Hermite orders, uniformly in the threshold. Its expected ORIGINAL norm
error is still `O(n^(16/11))` under a bounded latent covariance operator.
The [shifted-threshold covariance reduction](evidence/NOTE_2026-09-05_SHIFTED_THRESHOLD_COVARIANCE_REDUCTION.md)
retains the even-Hermite correction as explicit PSD low-rank Gaussian
noise, bounds its Boolean-norm cost, and reduces the actual threshold
law to `Z_h=s_h A+2 phi(h)G+sqrt(1-s_h^2-4 phi(h)^2)W`.
For ANY exact original minimizer A this proves
`m_(2n)<=inf_h E Phi([[A,Z_h],[Z_h^T,-A]])+D n^(16/11)`
with an absolute constant. The infimum is over deterministic thresholds
chosen before the disorder. It has not been evaluated at the required
leading constant; no sign of the mean/noise derivative is asserted.
Both complete proofs passed independent reviews. The original limit
remains OPEN.

The new [universal spectral-midpoint reduction](evidence/NOTE_2026-09-05_UNIVERSAL_SPECTRAL_MIDPOINT_GAUSSIAN_REDUCTION.md)
removes the source operator-norm hypothesis for a freely chosen rounding
law. If the source eigenvalue extremes are `a,-b`, choosing
`alpha=(a-b)/2` and `mu=(a^2+b^2)/2` gives `0<=Sigma<=2I` for EVERY
complete signing. The exact Gaussian covariance remainder is `O(1/n)`
with an absolute constant. Thus the normalized expected ORIGINAL paired
norm error is `O(n^(-1/22))` uniformly over all sources, including ANY
exact minimizer of `m_n`, with no regularization. In particular,
`m_(2n)<=E Phi([[A,Z],[Z^T,-A]])+D n^(16/11)` for every source A.
This is a proved one-sided Gaussian reduction, not an evaluated upper
bound in terms of `m_n` or a convergence theorem. The freely selected
midpoint is not asserted to be generated by a source Gibbs temperature.

The [energy-shell upper bound](evidence/NOTE_2026-09-05_GAUSSIAN_ENERGY_SHELL_UPPER.md)
reduces this actual Gaussian maximum to constrained one-block widths,
with an absolute `O(n sqrt(log n))` remainder for the midpoint law.
Its explicit energy-mismatch width deficit does not close the central
shell comparison. The [one-phase reduction](evidence/NOTE_2026-09-05_ONE_PHASE_GAUSSIAN_VARIANCE_UPPER.md)
costs only `O(sqrt(n))` pressure or `O(n)` raw expected norm, and its
Gaussian differential upper bound retains the CURRENT posterior energy
product and mean-overlap subtraction. The required integrated upper
comparison remains unproved. All three proofs passed complete independent
reads; no computation or signing census was used.

The new [correlated-sign Gaussian comparison](evidence/NOTE_2026-09-05_CORRELATED_SIGN_GAUSSIAN_FREE_ENERGY.md)
proves a genuine quenched-pressure equivalence, with error
`O(n^(17/18))=o(n)` for `n^2` cross coefficients at critical scaling.
It retains the full Gibbs posterior, permits singular latent covariance,
and requires only a fixed covariance-operator bound. The proof includes
the sign-smoothing estimate, not merely covariance matching.
For bounded-operator source signings, the
[exact canonical covariance linearization](evidence/NOTE_2026-09-05_CANONICAL_COVARIANCE_GAUSSIAN_LINEARIZATION.md)
then replaces the matched Gaussian by covariance
`(2/pi)Sigma+(1-2/pi)I` at an additional `O(1)` pressure cost.
The estimates also cover sufficiently slowly growing operator caps,
so the same-order regularization supplies genuine ORIGINAL-norm leading
near-minimizers to which the Gaussian reduction applies. The remaining
Gaussian endpoint upper comparison is unproved. No cross-order theorem
or source symmetric/half-product identification is asserted.

The [expected ORIGINAL paired norm corollary](evidence/NOTE_2026-09-05_EXPECTED_PAIRED_NORM_GAUSSIAN_EQUIVALENCE.md)
uses the explicit temperature-dependent errors, not a fixed-temperature
limit exchange. Its normalized expected maximum-absolute-energy error
is `O_K(n^(-1/22))`, uniformly over fixed internal energies, with constant
`O(1+K^4)`. Same-order regularization with threshold `n^(1/99)` gives
genuine original-norm near-minimizers for which both the normalized
objective loss and the Gaussian-reduction error are `O(n^(-1/198))`.
This is an expectation comparison; the doubled Gaussian norm is not yet
bounded by the smaller-order optimum at the required leading constant.

The [same-order spectral regularization](evidence/NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md)
works directly for the ORIGINAL norm objective. Every norm-capped host
has a complete signing at the same order with operator norm at most
`(K+8)sqrt(N)` and normalized norm increase at most
`2sqrt(Gamma C/K)`, where `Gamma=4pi/log(1+sqrt(2))`.
Operator-constrained optima thus approximate the actual norm minimum
uniformly as K increases. This is one-sided objective approximation,
not uniform perturbation control. Order transport in that class remains
unproved; the theorem does not itself imply convergence.

The [same-filler pressure extension](evidence/NOTE_2026-09-05_SPECTRAL_REGULARIZATION_PRESSURE_PROFILES.md)
preserves both actual phase pressures over an entire compact temperature
interval. The [quartically penalized profile](evidence/NOTE_2026-09-05_QUARTIC_PENALIZED_PROFILE_IDENTITY.md)
then permits every sign flip and approximates the original symmetric
pressure minimum within `O_c(lambda^(1/3))` after normalization.
Actual row optimality bounds every diagonal fourth moment; the norm
majorizer supplies a bounded fifth moment and signed Gibbs control.
The balanced identity has the exact penalty remainder `lambda(5-9/N)`
and an `O_c(sqrt(N))` error uniform for `0<lambda<=1`.
Its mixed internal/cross edge-gap integral remains unproved. Bounded gap
row sums and vanishing individual gaps do not establish its sign.
These are independently reviewed analytic results, not order transport
or identification of symmetric and half-product pressure minima.

The [whole-row and multirow reset budgets](evidence/NOTE_2026-09-05_QUARTIC_PROFILE_ROW_RESET.md)
now retain both the actual deleted law and the full tilted law; their
tail and relative-entropy statements are distinct. The
[quartic-force bounds](evidence/NOTE_2026-09-05_QUARTIC_FORCE_KERNEL_BOUNDS.md)
give a uniform operator bound for the actual weighted SIGNED Gibbs
kernel, not either unsigned phase covariance. The
[weighted row-tilt identity](evidence/NOTE_2026-09-05_WEIGHTED_ROW_TILT_FOURTH_MOMENT.md)
does not assert an endpoint fourth-moment bound. Independent
[quenched coefficient refills](evidence/NOTE_2026-09-05_QUENCHED_BIASED_COEFFICIENT_REFILL.md)
have `O(sqrt(N))` Bernoulli/Gaussian replacement error even over all
edges, with the exact quartic correction retained. Separately, the
[actual canonical full-strength law](evidence/NOTE_2026-09-05_FULL_STRENGTH_QUARTIC_PENALTY.md)
adds only `O_C(lambda n)` to the paired quartic penalty. None of these
finite variations bounds the remaining Gaussian endpoint pressure.

The [actual-Gibbs response](evidence/NOTE_2026-09-05_NORM_CAP_FIELD_RESPONSE.md)
and [leading half-product near-minimizer structure](evidence/NOTE_2026-09-05_HALFPRODUCT_NEARMINIMIZER_STRUCTURE.md)
prove `||A||_op=o(N^(3/4))` and uniform `o(N^(3/2))` Boolean-energy
change on deletion of ANY `o(N)` vertices. The actual complement phases,
unrestricted outside fields and all near-minimizer errors are retained.
These are independently reviewed all-orders theorems. The objective is
half-product pressure, whose zero-temperature slope is half the energy
width, not necessarily the absolute norm. No fixed-fraction comparison
or original-norm identification is supplied.

The [full-strength near-minimizer example](evidence/NOTE_2026-09-05_FULL_STRENGTH_HALFPRODUCT_NEARMINIMIZERS.md)
has actual leading half-product near-minimality and exact spectral
deficit `2(1-r)`. Its canonical singular cross law fails in mean and has
vanishing success probability, not an asserted exponential tail. This
does not settle the law on exact minima, on original-norm near-minima,
or for unrestricted selected outcomes. The [nuclear budget](evidence/NOTE_2026-09-05_NUCLEAR_SPECTRAL_BUDGET.md)
separately forces a linear-size spectral bulk, not operator flatness.
No new numerical experiment was used.

The [full-strength boundary identity](evidence/NOTE_2026-09-05_FULL_STRENGTH_BOUNDARY_LIKELIHOOD.md)
retains the exact pair-dependent Gaussian boundary law and the entire
posterior covariance integral, including its singular endpoint limit.
An analytic order-three actual minimizer disproves a coordinatewise
sign premise, not the averaged comparison; the offending boundary
context is absent at the endpoint itself. The full-strength weighted
comparison remains open. Complete independent proof reads passed.

The [fixed-strength weak-rounding theorem](evidence/NOTE_2026-09-05_FIXED_WEAK_GAUSSIAN_CUSHION.md)
extends the vanishing-strength exclusion to a NONEMPTY interval of fixed
positive strengths. Conditional Gaussian replacement, removal of the
conditional mean by convexity, and a variance interpolation give the
actual pressure floor
`[c sqrt(2t)K0-2log2-c^2 t arcsin(rho)/(2pi)]n-o(n)`.
When its excess over `cn` is positive, the actual centered law has
exponentially small probability of any successful internal host, even
one selected after the cross block. Uniform Gaussian concentration covers
every generating host, and `exp(o(n))` such proposals fail without an
independence assumption. This does not use low sign-law information and
does not exclude the singular full-strength `rho=1`. The complete proof
passed independent review; no new computation or sampling was used.

The [Gaussian-sign information theorem](evidence/NOTE_2026-09-05_GAUSSIAN_SIGN_INFORMATION_SCALE.md)
separates two dependent-rounding regimes. For any sign law with second
moment matrix `C`, its relative entropy from iid signs is at least
`||C-I||_F^2/(4||C||_op)`. Gaussian arcsine and Schur-product identities
extend this to singular Gaussian-sign laws. For the actual centered
construction `Sigma_rho=I+rho H/mu`, every fixed `rho>0`, including the
singular canonical `rho=1`, has `Omega(n)` information on norm-capped
hosts. Therefore the low-information exclusion below does not apply to
full-strength rounding. Conversely, `rho=o(n^(-1/2))` has `o(n)`
information on actual half-product minimizers and fails the finite-step
comparison in mean and probability at the stated fixed parameters.
These are independently reviewed all-orders results, not a proof of
success or failure of the full-strength law or of the original limit.

The [iid quenched cross-block theorem](evidence/NOTE_2026-09-05_IID_QUENCHED_CROSS_OBSTRUCTION.md)
now controls the ACTUAL average log pressure, not only annealed proxies.
An explicit admissible Parisi control gives `P_SK>=4/(3sqrt(pi))`;
Gaussian covariance comparison and a direct Bernoulli replacement prove
a host-free pressure floor. At the stated sufficiently large fixed `c,t`,
even choosing the internal host after seeing the cross block cannot make
`exp(o(n))` iid-marginal proposals succeed. Any successful proposal law
needs relative entropy `Omega(n)` from independent fair cross signs.
This does not exclude unrestricted dependent selection or the earlier
full-strength Gaussian-sign law. These are independently reviewed
all-orders proofs, with no new simulation or finite census.

The [positive-cone cutoff theorem](evidence/NOTE_2026-09-05_POSITIVE_CONE_TRUNCATION.md)
proves that retaining only degrees `k<=o(N)` loses a positive normalized
pressure at fixed `c>pi log2`, including actual optimizers. It does NOT
exclude a sparse selection of extensive degrees. The
[extensive coefficient comparison](evidence/NOTE_2026-09-05_EXTENSIVE_COEFFICIENT_MOMENTS.md)
identifies the full coefficients with high even moments up to
dimension-uniform factors. The
[degree-selector identities](evidence/NOTE_2026-09-05_POSITIVE_DEGREE_SELECTOR.md)
retain minimization/maximization order; a genuine mixed exchange costs
only `O(log N)` in pressure, while a pure exchange has the stated spin
entropy cost. Their scalar coefficient-rate convergence would suffice
for the original limit, but no cross-order transport is proved.

The [exact optimized order-six profile](evidence/NOTE_2026-09-05_EXACT_OPTIMIZED_ORDER_SIX_PROFILE.md)
is an independently reviewed analytic theorem for every temperature and
every point of the balanced `3+3` path. A coefficientwise polynomial
comparison gives its global minimum over ALL complete order-six signings;
for positive cross weight, equality holds exactly at `A^2=5I`.
Its endpoints cross once as temperature varies, but its interior excursion
above the starting endpoint grows linearly in `c` as `c->infinity`.
This excludes a temperature-uniform bounded excursion, not a fixed-`c`
small-oh comparison as the order grows. The candidate polynomial is
quadratic only at this order; no all-orders higher-coefficient comparison
has been established. Independent NUKA integer certificates and V100
histograms agree exactly, with finite evidence recorded separately in
`evidence/original_mo_optimized_profile_mesh.json`.

The [finite-step rounding and annealing theorem](evidence/NOTE_2026-09-05_FINITE_STEP_ROUNDING_ANNEALING.md)
is proved and independently reviewed. It extends Gram--Schmidt rounding
to an integral finite-step pressure bound, keeping the exponential inside
the actual spin expectation. For fixed `c>0` and `0<t<=1`, every such
quadratic moment-generating-function proxy is at least `c^2 t n/4`.
Separately, the actual canonical Gaussian-sign annealed pressure is at
least `c^2 t n/(2pi)-o(n)`, uniformly over complete hosts. Against the
optimized paired endpoint `2R_n<=cn+o(n)`, these certificates fail at
`c>4/t` and `c>2pi/t`, respectively. This does not exclude a good selected
cross block, the average log pressure, the actual Gram--Schmidt law,
vanishing step sizes, or another order comparison. The finite mesh check
is recorded separately from the all-orders analytic proofs.

The [integral cross-block rounding theorem](evidence/NOTE_2026-09-05_INTEGRAL_CROSS_BLOCK_COVARIANCE_ROUNDING.md)
is proved and independently reviewed. For every complete signing with
actual Gibbs covariances at opposite temperatures, it selects an integral
cross block with phase-averaged squared bilinear cost
`min_B qbar(B)<=n^2-8(a_A')^2/(pi ||A||_op^2)`.
The Gaussian construction uses the exact negative spectral edge of a
centered tensor matrix and an entrywise arcsine identity. Separate
covariance-rounding bounds retain fixed coordinate squares and spectral
tails; a stated low-effective-rank hypothesis suffices for the local
endpoint comparison. That hypothesis is not established for minimizers.
The general radial comparison and the integrated order comparison both
remain unproved. These are integral construction bounds, not convergence.

The [near-minimizer counterfamily](evidence/NOTE_2026-09-05_NEAR_MINIMIZER_OPPOSITE_PHASE_COUNTERFAMILY.md)
is proved and independently reviewed for actual complete quadratic hosts.
For every fixed `c>0` and all sufficiently large `N`, it gives
`tr(A U A V)=Omega_c(N^(9/4))` at `beta=c/sqrt(N)`, with either norm excess
`Phi(A)-m_N=O_c(N^(11/8))` or half-product pressure excess
`a_A-R_N=O_c(N^(7/8))`. These are two potentially different families.
Thus even leading-order near-minimality does not imply the proposed
quadratic trace bound. The constructed hosts fail edge-local half-product
optimality; exact global-minimizer and actual edge-local trace bounds are
not refuted. This is not a cross-order comparison or a convergence result.

The [full-row cavity counterexample](evidence/NOTE_2026-09-05_FULL_ROW_CAVITY_COUNTEREXAMPLE.md)
shows that even the complete family of row-replacement inequalities does
not imply bounded tilted second or fourth moments for arbitrary symmetric
cavity measures. Its measure has full support and a strict minimizing row.
It has not been realized as an actual quadratic Ising cavity; it is not
a counterexample to a signing, a pressure comparison, or convergence.
This rules out proving the missing moment bound from row optimality alone.

The [adaptive-perturbation theorem](evidence/NOTE_2026-09-05_ADAPTIVE_PERTURBATION_CORRELATIONS.md)
extends the signed correlation estimates to actual noise-adaptive
pressure minima. With the perturbation held fixed during sign flips,
even bounded Gaussian noise preserves signed Frobenius diffuseness in mean
and probability, uniformly along the balanced profile, by a Boolean-energy
norm refinement. This does not assert bounded-noise row-operator control.
The independently reviewed
[Gaussian switch-measure theorem](evidence/NOTE_2026-09-05_OPTIMIZED_GAUSSIAN_SWITCH_MEASURE.md)
retains the negative optimizer-switch measure in the weak Hessian and
bounds its entire Gaussian-weighted trace by `O_c((epsilon+epsilon^2)N)`.
These remove two genuine obstacles to optimized Gaussian smoothing.
They do not turn a change of deterministic block coefficients into a
heat derivative; dividing by the noise scale can destroy the small error.
The exact mean-profile derivative retains its deterministic term, and
the stochastic sign-flip reset is the previous defect up to `O_c(1)`.
No new computation was used for these two analytic results.

The [global-optimizer variational theorem](evidence/NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md)
is proved and independently reviewed. Sparse rounding controls the whole
shrinking near-sign class; global norm minimizers admit one common
near-maximizing signed-state ensemble with small aggregate correlations.
Actual edge-local symmetric-pressure minima also have small signed Gibbs
correlations, uniformly along the specified two-block weight profile.
The exact optimized-path identity isolates a signed defect imbalance.
Its needed integral bound is unproved; endpoint equality is not required
for the correctly directed dyadic subadditivity implication. These are
structural theorems, not an all-orders comparison or a convergence proof.

The [induced-restriction theorem](evidence/NOTE_2026-09-05_INDUCED_OPTIMIZER_RESTRICTIONS.md)
is proved and independently reviewed. For `n -> infinity` with
`n^2 = o(log N)`, every `n`-vertex signing occurs in every source signing
of norm `O(N^(3/2))`. Nevertheless, a uniform restriction typically has
normalized norm at least `(2/3)*sqrt(2/pi) = 0.531923...`; for globally
optimal sources, `exp(o(n))` uniform-marginal samples cannot preserve the
source's leading constant with probability bounded away from zero.

This proves that smaller-order optimal restrictions exist, not that their
constant matches the source. The latter remains precisely an unproved
cross-order comparison. The theorem excludes only the stated sampling
method and scale, not biased selection or other order comparisons.

Compare different orders using the actual global-minimizer property,
without assuming a Paley model, a limiting value, or a prescribed lift.
Any claimed convergence proof must control the normalized optimum, not just
an arbitrary low-norm signing or a typical induced restriction.

No all-orders comparison with sufficient error control is established.
Finite exclusions and moment identities do not change that status.
