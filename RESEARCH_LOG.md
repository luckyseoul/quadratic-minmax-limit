# Current attempts at the convergence comparison

Start with the [one-page proof map](GOAL.md). This working index of
attempts began on 14 December 2026.
The goal is $H=L$ or $H>L$ for the actual minima. [CORE](CORE.md)
and [STATUS](STATUS.md) distinguish reviewed claims from drafts.
[HANDOFF](HANDOFF.md) gives the history and [the prior audit](evidence/PROPOSITION_DEDUP_AUDIT_2026-08-30.md)
indexes earlier propositions. This page covers the current attempts.
It is not an exhaustive history.
The [21 December audit](AUDIT.md) consolidates the earlier work and
the [verification record](docs/audit/README.md). Work resumed on 29 December.

## How to avoid a repeat

Identify an attempt by the quantity being optimized, the quantifiers
and the inequality needed. Check the nearest entry here, then search
the underlying notes, code, other worktrees, branch heads and archives
for that implication. A different parameter name, faster device or
larger sample does not change it. Record the new ingredient or the
reason to put it aside. For a run, link the inputs and outcome and
retain failures that affect the conclusion. The same entry can be
updated in place as evidence changes.

## 29 December 2026 — Can small entries replace constant magnitude?

**Critical scale.** For $p$ proportional to the order, even
preserving edge means and variances under the tilt cannot give
the previous rounding result for every spin law. Use identical
triples for one free row and a correlated Gaussian on
each triple. For the actual complete game at zero centers,
permute and switch disjoint copies of the [five-vertex example](README.md#a-game-on-five-vertices)
and add a small Gaussian. Check which comparison fails after
including the entropy fee. Both obstructions point to a need
for genuinely small entries and more than arbitrary spin laws.

**New question.** Keep rows of squared norm one, bound entries
by $\delta$, and take a disjoint-copy infimum at fixed $\delta$
before letting $\delta$ decrease. Can the constraint of **equal**
magnitudes be recovered as $\delta\to0$? The
[signed regular estimate](evidence/NOTE_2026-09-02_SIGNED_REGULAR_ARCSINE_RIGIDITY.md)
is a lower bound on a discrete subclass. Reuse the
[weak-coupling proof](evidence/NOTE_2026-12-29_HARD_PRESSURE.md)
and the [September cross covariance](evidence/NOTE_2026-09-05_INTEGRAL_CROSS_BLOCK_COVARIANCE_ROUNDING.md)
without assuming that a real cross direction is an integral
signing. For the new game, exact repetition permits varying real
directions within and between any copies. Seek necessary conditions
on the least attainable pressure per spin, strong enough to
recover a flat signing. Checked the audit, code, notes, worktrees,
branch tips and archive for prescribed second moments, equal
row norms, entry caps, sparse copies, weighted matrices, continuous
cross variations, row spheres and regular supports.

**Which price?** The archived 17 December draft on equality
in a thermal edge test imposes separate scalar penalties at a
prescribed sign cell. The [diagonal price](evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md)
uses a semidefinite majorizer. A sharp entry cap here would charge
only a weighted sum of the errors at the saturated edges. Instead
take a penalty proportional to $\sum_{i<j} M_{ij}^4$ **entrywise**,
with row squared norms one, and use exchanges of squared masses.
The [September quartic](evidence/NOTE_2026-09-05_QUARTIC_FORCE_KERNEL_BOUNDS.md)
is the trace of a matrix power. Checked the archive for scalar
fourth penalties, cap multipliers, zero edges, sign-and-amplitude
stationarity and common cross prices. Target a size-independent
upper bound on the prices, including negative edge derivatives,
and an operator bound for the signed correlation matrix.

**Weighted field calculation.** The old [centered fields](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md)
proof counts unrestricted labels using equal magnitudes and a
global scalar norm. Here the order may be arbitrarily large
relative to the inverse entry cap. Use the [two-spin argument](evidence/NOTE_2026-12-15_FLIP_SCORES.md)
at a fixed half-product minimum of each magnitude profile for an
operator bound.
In the seed diagram it is important to **average over the root**.
Do not replace an arbitrary internal edge by its largest entry
in an operator estimate. Re-root at an endpoint of an edge outside
a sparse spanning subgraph, then freeze that label. Count edges
inside blocks with no cut vertex. For the unsigned bound one can
also use parity of the orientation coin. Checked traffic
moments, Euler tours, graph contractions, cut vertices, tree
packing, weighted fields, simple sign diagrams and real rotations
against the prior record. This is a new uniform estimate for
weighted arrays, with no change of the centered test or constant.

**Test for large blocks.** The second variation on two copies at
a finite attainer need not be uniform in the block order. Compare
a positive fraction of paired rotations across many copies instead.
Keep the marginal counts of the two output magnitudes at each site
and let the entire joint spin law respond. The
[directed shuffle](evidence/NOTE_2026-12-14_DIRECTED_SHUFFLES.md),
[scalar replication](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md)
and [orthogonal lift obstruction](evidence/NOTE_2026-12-13_ORTHOGONAL_LIFT_GAP.md)
concern complete signings and a different loss on rounding. Here
the target is a necessary inequality, with error only the gap per
site to the weighted infimum, valid at all orders for arbitrary
symmetric paired changes of a site's amplitude. Checked paired
rotations, orthogonal mixing, marginal pressure and field variance
in the prior record. No claim of Boolean amplification.

**At the pause.** The [weighted graph estimate](evidence/NOTE_2026-12-29_WEIGHTED_CENTERED_FIELDS.md)
and [capped problem](evidence/NOTE_2026-12-29_CAPPED_WEIGHTS.md)
give $G_\infty\le R\le L$ and a variational test conditional on
finite attainment over all orders. The [counterexamples](evidence/NOTE_2026-12-29_VARIANCE_OBSTRUCTIONS.md)
close the indicated unrestricted covariance comparisons. The test
for large blocks above is unproved. The price estimate for the
signed correlation has a constant growing with the penalty.
A box constraint alone and independent sign rounding charge the
missing squared mass at the coordinate variance upper bound, with
no saving shown. None of these steps implies $H\le R$. Require
a quantitative route to the complete signing comparison before
expanding the weighted problem further.

## 29 December 2026 — Free edges up to the random optimum

**Target.** Does the $n^2$ lower-tail estimate survive at *every*
fixed threshold below the mean of the corresponding random spin
problem, for both a maximum and the full pressure? This would
identify the fully random end of the Gaussian variation even for
growing negative powers. The [15 December proof (2)–(5)](evidence/NOTE_2026-12-15_ITERATED_LOWER_TAIL.md)
used one sequence of updates, reaching $K$ on the complete graph.
A polynomial expansion using the switching symmetry would require
bounds summable over degrees. The symmetry constraint alone is
standard in [disorder chaos](https://arxiv.org/abs/0907.3381).
[The older SK fluctuation paper](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-low-temperature-Sherrington-Kirkpatrick-free-energy-limiting-law-September-24-2026/build/sections/01-introduction.tex)
compares two Gaussian disorders. Its displayed variance estimate for
the overlap does not give the $O(1/n)$ needed by the transfer here.
Dropped this path before implementing a count.

**Reusable input found.** The shifted product in the September
[full-support paper](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Full-support-of-the-zero-temperature-Sherrington-Kirkpatrick-order-parameter-September-27-2026/build/consequences.tex)
is exactly (3) of the December proof, up to indexing and smoothing.
This is an older preprint in the checked tree, separate from the eight
new papers. Checked the audit, notes, scripts, archived work and
drafts for the full-support transfer, message passing, temperature
terms, pressure lower tails, entropy and Gaussian projections. For
positive temperature the missing contribution is the free energy
of the spins **after** generating the random means. Seek a trial
law with the prescribed means, high enough entropy and squared
correlation sum $O(n)$. The weak-coupling entropy proof does not
cover the whole positive-temperature range directly.

**New construction.** Use the positive-temperature diffusion in
[the September QAOA appendix](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/QAOA-attains-the-SK-ground-state-energy-in-the-thermodynamic-first-limit-September-25-2026/build/sections/07-positive-temperature.tex)
and [Lopatto v4](https://arxiv.org/pdf/2607.11756v4). Keep the
binary entropy term instead of bounding it by $\log 2$. Above the
last support point, stop at an independent time of survival
$(1-t)/\mathbb E[1-m_t^2]$ and round the mean using a fresh uniform
seed. The stopped martingale has second moment $t$ throughout.
Prove monotonicity via the density divided by $\cosh$ and preserve
the entropy by withholding the rounding seed at each vertex until
its own batch. Smooth the terminal spin for the derivative bound
and compare entropies by integrating only the withheld seed. The
weighted version should apply along the entire September profile.
Use tree summation in the squared coefficients, then charge every
extra edge to the largest coefficient. This allows comparing any
Gaussian, fair sign or mixed independent input with a fixed
deterministic shift. For a matching upper bound use the Gaussian
comparison only on profiles with the required quadratic-form sign.

**Outcome and stop rule.** [Scalar proof](evidence/NOTE_2026-12-29_STOPPED_SPINS.md)
and [transfer proof](evidence/NOTE_2026-12-29_RANDOM_PRESSURE.md).
The draft gets $P(b)$ for each fixed $b>0$ and $P_*$ for maxima.
The cost on the normalized value is at most
$\epsilon+C_\epsilon d\sqrt{D_{\rm KL}/n}$ for largest edge weight
$d$, with constants also depending on $b$ for pressure. Arbitrary
**fixed** offsets, a random cross block with adaptive interiors
for the absolute objective, and all sublinear negative powers
on the balanced path are covered. Independent review of the proofs
and the stated use of the external scalar inputs is pending.
[Soulkiller](evidence/stopped_spins_20261229/result.json) passed
19 finite checks including quadrature at $q=0$, enumeration of
batch entropy, weighted linear histories and the change of law.
Stop optimizing the random threshold on complete profiles. It is
already the mean limit. For the minimum the remaining issue is
law changes with cost proportional to $n^2$, including possible
empty support. See §6 of the transfer proof.

## 29 December 2026 — Gaussian variation before the signing choice

**Implication to test.** Starting with the symmetric spin pressure
at fixed coupling $b$, vary the edge variances in a Gaussian integral
of a **negative power** of the partition function. Minimize its
negative log over signings *after* integration. Seek control of
the resulting squared correlations when the unperturbed signing
changes. In particular, can one take a small noise limit uniformly
and keep the variance derivative under control at large $b$?

**Prior work.** The [switch measure](evidence/NOTE_2026-09-05_OPTIMIZED_GAUSSIAN_SWITCH_MEASURE.md)
is for choosing signs after seeing the Gaussian. Its equation
(19) still includes both the mean change and the switch measure.
The [Gaussian smoothing in December](evidence/NOTE_2026-12-16_SMALL_C_ORIENTATION.md)
is a mean of a continuously extended oriented pressure at weak
coupling. The [unrestricted quadratic edit](evidence/NOTE_2026-12-16_UNIQUE_CORRELATIONS.md)
works at fixed scale and has an enlargement cap at variable scale.
The [outer signing law](evidence/NOTE_2026-12-15_SIGNING_PRICES.md)
takes a negative power with respect to the fair signing itself.
Checked the record including soft minima, negative powers, heat
averages, unlimited enlargements, Stein kernels, variance profiles,
clipping and optimizer switches in notes, audit, scripts, branches,
worktrees and archived drafts.

**Scaling warning.** A small Frobenius error alone does not permit
entrywise clipping. In a partition into $\sqrt n$ groups of
$\sqrt n$ vertices each, an extra unit on all within-group edges
has Frobenius norm $O(n^{3/4})$ and score of order $n^{3/2}$.
Here the gradient formula for the conditional Gaussian mean puts
an *entrywise* cap on the shifts when the negative exponent is
$o(\sqrt n)$. This still allows a diverging exponent and an
increasing variance. The comparison needs a joint choice of scales.

**First estimate.** For $F=-p^{-1}\log\mathbb E_g Z(J+g)^{-p}$,
a Gaussian of any fixed diagonal covariance, write $\Gamma_e$
for the conditional signed spin correlation and average under the
tilt. The Hessian diagonal is
$1-(p+1)\mathbb E\Gamma_e^2+p(\mathbb E\Gamma_e)^2\ge0$ by
log concavity. The ordinary flip test on $F$ controls the mean
correlations at an exact minimum. It leaves the variance term
multiplied by $p+1$. Compare a change of deterministic amplitude
with the same change of variance in the Gaussian *using the
curvature of $F$ itself* in the flip test. The September
switch-measure formula does not do this.

**Uniform route.** The [quenched biased refill](evidence/NOTE_2026-09-05_QUENCHED_BIASED_COEFFICIENT_REFILL.md)
uses third derivatives of $\log Z$. The negative power needs
moments under the law tilted by $Z^{-p}$. The Hessian identity
above gives sub-Gaussian concentration about the tilted mean
on the $1/\sqrt p$ scale by shifting that coefficient. Thus
$\partial^3 F=O(\sqrt p)$ uniformly. Keep the $p$ times square
of the mean in the heat derivative. Bound its sum using group
positivity and a cap on the excess *relative to* the signed
amplitude.

**Compensating the mean.** Hold the product of the variance
fraction and the negative power fixed. Differentiating the power
adds relative entropy. The mean under the Gaussian tilt is given
by integration by parts and its squared displacement is paid for
in full by this entropy. The zero-variance endpoint is the
unrestricted quadratic edit at a specific scale. Check both
directions of the endpoint comparison. Reviewed the earlier
perturbation bounds and checked for the product schedule, quadratic
enlargements, Moreau envelopes, clipping and entropy compensation
also outside the main checkout.

**A different endpoint.** Constrain the tilted edge law to keep
its original means. This removes the enlargement issue without
introducing a clipping cap. Reuse the single-edge convexity and
the September sign symmetry, and check separately which curvature
appears in the variance and flip derivatives. Searched also for
Gaussian mean constraints, conditional refills and Legendre
transforms before developing this alternative.

**New rounding test.** In the constrained law first fix all
coordinates except one and then compare the constrained values on
the other coordinates as functions of that one mean. The Gaussian
conditional law on the other coordinates no longer has the required
means. Can the comparison be made in the *reverse* direction by using
an ordinary Gaussian tilt on the remaining coordinates? Checked also
for sequential rounding, projection errors, low-rank Hessian modes
and conditional predictions, including archived drafts. The older
[adaptive Gaussian rounding](evidence/NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md)
rounds **spins**.

**Sequential route parked.** With a constraint only on unconditional
means the later means can move after the first replacement.
Requiring zero conditional mean at every step discards most of the
freedom. In that case Taylor comparison from last coordinate to
first compares to the ordinary Gaussian with a cost for changing
the conditional variances. This is different from the conditional
row law of [star fourth](evidence/NOTE_2026-12-20_STAR_FOURTH.md).

**New comparison.** Use the dimension argument from [constrained
edge rounding](evidence/NOTE_2026-12-14_CONSTRAINED_EDGE_ROUNDING.md#1-a-finite-rounding-lemma)
on the *optimized negative Gaussian moment with fixed means*.
Optimize a continuous cube of centers, giving each edge variance
equal to its missing squared amplitude. Retain only the small
eigenvalues of the mean Hessian, and compare their trace to the
heat derivative. Need the second derivatives when the variances
also change with the center, including the effects of the mean
constraint. Checked partial coloring, integral cross covariance,
adaptive and constrained rounding, covariance of the errors,
edge-wise martingales and Hessian projection in the prior record.
The September input is about rounding one quadratic model.
Here the target is simultaneous control of the actual log partition.

**Trace test found.** Use the covariance $C$ of the tilted
Gaussian itself on the unsaturated coordinates as a weight for
the positive second derivative test. With $K$ the mean Hessian
and $H$ that of the unconstrained power at the shifted mean,
$CK=VH$. This pays the entire off-diagonal correction. Control
the mixed derivatives as spin covariance and covariance of
projection residuals. Need a proof uniform down to zero remaining
variance, including for a single row. This uses the same dimension
principle as 14 December but does not discard any directions.

**Result.** [Design before noise](evidence/NOTE_2026-12-29_DESIGN_BEFORE_NOISE.md)
gives (1), (9)–(13) and the projection formula (15).
[Covariance rounding (1)](evidence/NOTE_2026-12-29_ROUNDING_TILTED_MEANS.md)
gets a true signing to error per unit variance
$O(\min(1,\sqrt{1+p}\max a_e))$. The proof uses domination of the
tilted covariance by the diagonal matrix of original variances.
A proposed trace estimate against an arbitrary positive matrix
using only its trace fails on the all-ones example in §2.
Seventeen [Soulkiller checks](evidence/rounding_tilted_means_20261229/result.json)
verify quadrature identities and derivatives, including changes
of both means and variances and a rank-one spin law. The analytic
proofs are drafts for independent review.

**Stop rule.** The entropy correction at the varying power
starts with unrestricted quadratic editing. Do not use that
endpoint as the signing minimum without (12) or a further
argument. For $p=o(n)$ at bounded coupling use the covariance
rounding bound directly. At the critical scale the target is a
different estimate retaining dispersion under the tilted law,
or an explicit low-cost interpolation across orders.

## 29 December 2026 — Exact signing minima at weak coupling

**Target.** For $M=A/\sqrt{n-1}$ study
$\min_A\log\mathbb E_x\cosh(bQ_M(x))/n$ and the corresponding
half-product at *fixed* $b>0$, with no entropy term on signings.
Is their limit $r(b)$ from the [unit-variance problem](evidence/NOTE_2026-12-15_UNIT_VARIANCE.md)
on a positive interval? Aim also for the balanced profile in
[the September comparison](evidence/NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#5-uniform-control-on-the-balanced-two-block-path).
The [December 17 limit](evidence/small_c_pressure_20261217/) fixes
the outer inverse temperature and its hypothesis prevents sending
that parameter to infinity at fixed $b$. The conditional row in
[the spin calculation (7)](evidence/NOTE_2026-12-16_SPIN_CAVITY.md#2-a-covariance-identity-and-a-scalar-diagonal)
uses random signs from that law. A deterministic lower estimate
must replace this averaging. Checked for deterministic cavity
bounds, variance profiles, exact minima at weak coupling, unit
variance, spectral cost and block relabeling in notes, audit, code,
worktrees, branch tips and archived drafts.

**Discarded label swap.** For opposite groups exchange the two
vertex labels in the magnitudes at an optimum with signs held
fixed. By optimality the change in log partition is nonnegative.
It equals the mean change in the exponent under the original
Gibbs law plus relative entropy from that law to the new one.
Averaging over transpositions leaves row-sized entropy in the
one-pair comparison and also compares the derivatives in magnitudes
instead of their squares. The first variation alone has no useful
sign. No scouting runs on permutations.

**New estimate to try.** Interpolate in an external Gaussian field,
subtracting its covariance from the coupling, so the final spins
are independent. Test the resulting evolution equation by the
unit-variance Gaussian functional with the variances now equal
to $1-m_i^2$ and with the exact binary cost of the means. Its
Hessian error involves *entrywise squares* of the fitted off-diagonal
matrix. Control their concentrated part by the old spectral loss
and their diffuse part by a truncated fourth moment along the
field evolution. Use convexity and the December 16 linear response
estimate to handle high spectral outliers before interpolation.
Searched for stochastic localization, entropy with prescribed
covariance, inverse susceptibility and deterministic field
interpolation. The random-row and fixed-order power expansions
do not provide this estimate.

**Entropy version.** Work at raw first and pair moments, with
$V_{ii}=1-m_i^2$ and covariance $V+VBV$. For small hollow $B$
one can realize the moments exactly by shifting each mean by
$\pm V_{ii}/2$ with signs of correlation $4B$ off diagonal.
The Gaussian benchmark plus the independent binary cost has
a tractable Hessian. Choose martingale increments of the pair
moments minimizing its quadratic form given the increments of
the means. Then the *off-diagonal inverse covariance* has zero
martingale part. A choice of variance for the mean increments can
simultaneously force $B$ to have drift $-B$ and the inverse
covariance off diagonal to decay in operator norm. This tests a
uniform entropy estimate independent of the objective signing.

**Correction to try.** A covariance $I\pm tM$ alone loses by
concavity of $\log(1-t^2x)$ in $x$ at a nonflat spectrum. The
inverse-covariance correction has to be retained. For a signing
with large outliers, try building the outlier part first with
conditionally independent signs of small means and charging the
*mutual information* of the hidden Gaussian along with their
conditional binary entropy. A bound on the conditional entropy
alone loses at first order in the size of the spike.

**Updated comparison.** In the pressure variables $h,J$, let $F$
be the Legendre transform of the trial entropy. The exact pressure
$p$ and $F$ have gradients given by actual and trial moments
respectively. Under a simultaneous field and coupling perturbation
$dh=\Lambda m\,dt+\Lambda^{1/2}dW,\ dJ=-\Lambda\,dt$, with
$m=F_h$, the drift of $p-F$ is the difference of the covariance
and the inverse effective Hessian, contracted against $\Lambda/2$,
less $\|\Lambda^{1/2}(p_h-m)\|^2/2$. Exponentiation cancels the
latter term. Seek a decaying bound on the drift and quadratic
variation of the entrywise absolute-cube sum at *this* evolution.

**Decision.** A finite variation at a maximum suffices. It avoids
a pathwise tail bound. [Moment variations](evidence/NOTE_2026-12-29_MOMENT_VARIATIONS.md)
give the cubic comparison (3). For the lower bound with negative
eigenvalues of order one, try the entropy variation only, with
fixed diagonal $3/2$ in (7). Bound the row norm of the off-diagonal
precision by its inward derivative. Prove realizability directly by
the same argument on linear separating functionals. Handle large
positive eigenvalues by a latent Gaussian and the log likelihood of
a linear decoder. This permits a scalar comparison that uses both
orientations on the same eigenvalue. The earlier idea of simply
capping the operator norm and using the tangent to the pressure
loses at the outliers.

**Result.** [Theorem 1](evidence/NOTE_2026-12-29_HARD_PRESSURE.md)
gives the hard signing minimum of the finite-temperature spin
pressure to leading order at all sufficiently small positive
couplings. [The asymmetric entropy bound](evidence/NOTE_2026-12-29_NEGATIVE_INTERACTIONS.md)
and an information estimate for a clipped Gaussian cover the
spectral outliers using the December 15 edge test at an exact
half-product minimizer. The two-sided estimate on a conference
matrix supplies the upper comparison. This proves the integrated
September estimate in this regime. The [17 moment checks](evidence/moment_variations_20261229/result.json)
and [22 pressure checks](evidence/hard_pressure_20261229/result.json)
cover finite formulas only. The drafts await independent review.

**Stop rule.** Do not tune the smallness constant or try to
continue $r(b)$ unchanged. Its limiting slope conflicts with the
December strict upper construction. The missing information is
the *order dependence* of the correction when the spin distribution
departs from the Gaussian prediction. Any continuation using this
principle has to retain that correction.

## 29 December 2026 — A price at one time and the terminal price

**Target.** Bracket the supremum in [the path formula (3)](evidence/NOTE_2026-12-29_CENTERED_PATH.md#2-the-path-problem)
at infinity. The earlier [Boolean ceiling (10)](evidence/NOTE_2026-12-29_TERNARY_ACTIVATION.md#4-a-strict-separation-from-centered-boolean-plays)
prices two prefixes in the Gaussian correlation clock. Here use
the *predictor* clock. A conditional uniform rank prices the absolute
difference and a function of the prefix prices the square of its
conditional mean. Optimize the clipped response exactly when the
modified Gaussian suffix is increasing. Compare its cost on all
remaining prefixes with its two-price upper bound. Checked the
predecessors, audit, branch and working texts, including the
archived drafts, for conditional rank prices, suffix rearrangements,
clipped duals and nested prefix optimization. Any numerical trials
are scouting only.

**Initial scout.** With one cut near $r=0.790$, the two-price
relaxation gave about $0.46326$ in floating point. The suffix
rank subtraction is slightly nonmonotone there. Its expression
for the absolute difference is a one-sided estimate. Do not
treat that candidate as feasible. The first parameter box also
limited a multiplier to $0.24$ and the next run removed that cap.
For the lower test split the path into two normal increments and
compute the full prefix projection over each using a separate
Hermite expansion. The convex hull in [the December 14 test](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md#3-optimizing-the-tests-exactly-at-fixed-mean)
then prices the cumulative budgets on both intervals. Searched
for prior two-interval projection tests and conditional Hermite
budgets. The earlier [terminal perturbation](evidence/NOTE_2026-12-14_TERMINAL_REGION.md)
retained the old predictors unchanged.

The clipped rank rules all fell below the old Boolean benchmark with
prefixes restored. Best of those three was about $0.4527$. Leave
that parameter sweep parked. Next differentiate the active segments
of the cumulative budget hull with respect to the entire table of
conditional means. Check the new proposal against the Hermite test at
higher resolution. The index search included hull sensitivities,
conditional threshold gradients and two-interval optimization. An
increase in a discretized objective needs a separate lower certificate
to say anything about $L$.

**Result.** The [finite witness and two-price bound](evidence/centered_prices_20261229/README.md)
give $0.455319<G_\infty<0.463265$ pending review of the
[proof](evidence/NOTE_2026-12-29_CENTERED_PRICES.md). The lower
calculation uses the original table with integer enclosures and
65,536 actual prefix constraints. No numerical optimum is assumed.
The table improves the draft signing bound and the coefficient
in the December 14 comparison (6). **Park** grid refinement and
extra prices as a route to convergence. Even an exact value of
$G_\infty$ leaves the missing upper comparison for the original
minima. Return only with such a link or a rule outside this class.

## 29 December 2026 — What is the best quadratic-end slope of a centered test?

**Target.** In the [per-coordinate moment game](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md)
give a universal lower comparison tight to first order within the
entire [centered field class](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md)
as $t\downarrow0$. This would constrain the slope of the actual
minimum in every growing order. Reuse the signed expansion and the
nested projection budget. The separate fixed-board derivative does
not allow orders to tend to infinity first. Checked for the moment
version of adaptive centered tests, martingale terminal entropy,
prefix variance, Gaussian shifts and quadratic endpoint estimates in
the audit, code, working texts and archived branches. Test whether
a seed plus one Gaussian is extremal or whether adapting the seed
variance can strictly reduce the entropy cost of a full quadratic
score. This concerns the endpoint where convergence is known, not
the Boolean-end method ceiling.

**New comparison.** Use the predictor correlations $a_j$, not the
field correlations $b_j$, to set the clock. The linear part of the
reward then uses just the total normal increment. Allow a conditional
terminal distribution on the Gaussian path. A shared quantile couples
continuations after every prefix simultaneously, making the prefix
inequalities convex in the conditional distributions. At a uniform
grid, move independent bridges into the seed. Test a seed mixture
to pay for the one-step lag in all prefixes at once. Searched for
uniform numbers of rounds, these prefix inequalities, clock changes,
quantile and path couplings in the earlier audit, worktrees,
branches and archives. The December 14 convex test held the direction
fixed and did not bound the number of directions or rounds.

**Computational implication.** The path inequality applies to all
finite tests at once. Check (5)–(8) on finite conditional
distributions, and the quadratic-end perturbation. Before searching
for a Boolean rule, check for conditional rank prices at several
prefixes. The earlier two-coordinate change tests one terminal
decision. The new target is a lower certificate by a convex
optimization with a certificate for the *gap to the whole class*,
not another search over the threshold list. A numerical optimizer
alone will not enter a bound.

**Result.** [Path proof](evidence/NOTE_2026-12-29_CENTERED_PATH.md)
and [16 checks](evidence/centered_path_20261229/result.json).
Equal predictor correlations at $k$ rounds achieve a fraction
$(1+1/k)^{-3/2}$ of the class supremum for every $2\le p\le\infty$.
A finite convex program with a bin error works at infinity. The
slope of the class optimum at the quadratic end is the attained
minimum (9), strictly below the single-round entropy loss.
The discrete tests check the construction. The class gives a
one-sided estimate on the actual minima. For high precision,
the bin path count in (7) is prohibitive. Next exploit the nested
absolute differences in the dual **before** enumerating paths.

## 29 December 2026 — Can all internal edges share the orthogonal routing?

**Target.** A sequence with normalized spectral norm tending to one
and a uniform **relative** loss on ternary inputs would settle the
width supremum by [the first-level conversion](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#5-a-bound-uniform-in-the-number-of-arguments).
Rechecked the audit, repository, branch, worktree and archival texts
on tournaments, streams, internal blocks, sparse fields, orthogonal
completion and group splits. The [interval proof](evidence/NOTE_2026-12-29_INTERVAL_SHUFFLES.md)
uses random signs within each group. Splitting according to near-unit
Fourier coordinates does not by itself cure this. Some very small
coefficients can follow an internal field at many sites, despite
their low expense in squared amplitude. Test a different routing
with an even number of groups. Couple opposite groups to carry
their missing within-group edges on the same orthogonal map, while
retaining a mixing bound on sparse inputs. The previous two-layer
proof does not use these intervals.

**Reserved channels parked.** Orthogonality on a stream reserved for
the missing edges alone cannot force separation. A split tree admits
the inverse image of one leaf with constant absolute entries and
hence ternary inputs after scaling. The behavior on that stream
would need an additional estimate. Do not count a completion by
itself as a loss.

**Follow-up for the two-layer construction.** Check if random
signed permutations of the transformed coordinates at each site
rule out a near match. Use the column sample bound in the earlier
[entry](#29-december-2026--can-an-involution-give-a-uniform-gap)
on all magnitude scales, comparing the description length of
**attainable** arrays against the cost on the independent orbits.
A density tending to zero on physical sites and a density tending
to zero on transformed coordinates are distinct cases. Checked
the worktree and archived texts for the orbit, sampling, entropy
and sparse-reconstruction statements. A single scale or the entropy
of the unconditioned input list alone is insufficient.

**Sampling test.** For a conference basis with columns scaled to
signs, apply a polynomial $P$ with $P(x)=x$ at $x\in\{-1,0,1\}$
and $P^{(j)}(x)=0$ for $1\le j\le3$ there. A multilinear
unbiased estimate from masked coordinates would need to control
terms with repeated indices. Compare these with the tilted
characteristic function and the low-order moment test of
[the transpose note](evidence/NOTE_2026-12-29_TRANSPOSE_LATTICE.md).
A Taylor cancellation alone gives no list bound before controlling
these repeated indices and all coefficients beneath the cutoff.

**Stopped for the moment.** The polynomial estimator has a repeated
index issue and still needs a simultaneous list bound in the presence
of small coefficients. Poisson superposition of packets restores
unit second moments, but the rare integer jumps are compatible with
branchwise independence as recorded below. A new test should address
that compatibility directly.

**Internal cancellation test.** Use two layers and pair coordinates
as in [interval shuffles](evidence/NOTE_2026-12-29_INTERVAL_SHUFFLES.md).
Take internal signing $J$ on a further tensor factor. Put it on a
layer diagonal on the sending side and the negative off-diagonal
layer swap on the receiving side. The normalized two-layer sum and
difference interchanges these forms. Keeping the extra tensor factor
fixed under the remaining shuffles makes the mixed terms in the
square vanish. Checked archival and working texts for conjugate
blocks, signed routes, internal edge cancellation and symmetric
completion. Need to exclude sparse ternary eigenvectors after this
change. A spectral bound alone cannot do this.

**Stop rule.** The conjugation identity for the layer matrices
does not supply a complete signing. Leaving a tensor factor
literally fixed in the other shuffles leaves zero entries there.
Even a flat realization would still need the sparse separation.
For a pair of integer inputs, their sum and difference have a
common parity. Independent outputs would force constant parity,
which does not preclude marked Poisson jumps each following one
branch. This is the earlier obstruction. Park the additional
wiring until a condition excludes such routing.

**Separate review correction.** In the working draft on fixed-order
endpoint capacities, the last formula in Theorem 2(3) uses a minimum
over boards tied at the quadratic endpoint. For a finite minimum of
functions $b-tK_A+o(t)$ tied there, the negative right derivative
is $\max_A K_A$ over the ties. A minimum would require a separate
equality of all those slopes. The sign at the Boolean end is
different, as in the [uniform formula (8)](evidence/NOTE_2026-12-29_UNIFORM_FIELD_CHANNEL.md).
The separate unfinished files have been left intact.

## 29 December 2026 — Can the signed law alone remove the width hypothesis?

**Stopped at a missing implication.** Rechecked
[unsigned overlap, §§3–5](evidence/NOTE_2026-12-29_UNSIGNED_OVERLAP.md)
against the field channel, the audit, the stable subspace test,
Gibbs covariance results and the working and archived texts on
conditional means. If $M=A/\sqrt n$ has bounded operator norm,
$\Gamma=\mathbb E sxx^T$ has $\|\Gamma\|_F=o(n)$ and
$h_i=s x_i(Mx)_i$, then
$\mathbb E (h\odot x)x^T=M\Gamma$ has the same Frobenius estimate.
Replacing $h$ by a deterministic positive diagonal here would give
the unsigned bound. Neither positivity nor a lower cutoff justifies
it. Even for a scalar sign $X$ with probabilities $2/3,1/3$, giving
the two signs weights $1,2$ makes $\mathbb E hX=0$ and
$\mathbb E X=1/3$. This is a warning about that inference, not a
signing counterexample. The new formula bounds the cost of field
variation but supplies no vanishing bound on the variation itself.
Resume this step only with control of that dependence or a way of
using the weighted correlations directly.

## 29 December 2026 — Can the Boolean endpoint be taken uniformly over orders?

**Target.** Estimate the moment optimum of
[contact spread](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md) at
$t=1-2/p$ with error $o(\Phi/p)$ uniform in **all** orders and
signings, using only the Boolean field profiles and their score
deficits. This would pass through a changing minimum and through
order-limit envelopes. The separate working draft on endpoint
capacities gives the fixed-order derivative via exact winners.
A shrinking interval of validity at each fixed board is insufficient.
Checked the audit, working draft, archived and current texts for
field channels, information radii, deficit penalties, capacity,
moment linearization, near-winner and price estimates. Reuse
[September's pointwise disagreement](evidence/NOTE_2026-09-23_POINTWISE_DEFICIT_DISAGREEMENT.md)
for the negative field mass and [diagonal prices](evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md)
for dimension-independent tails and quadratic remainders. The
new term to test is the information in a mixture of normalized
positive fields *minus* the expected deficit at the moment scale.

**Outcome.** [Uniform formula, (1)–(9)](evidence/NOTE_2026-12-29_UNIFORM_FIELD_CHANNEL.md)
and [13 checks](evidence/uniform_field_channel_20261229/result.json).
Keeping positive fields **without** normalizing and choosing best
signs at each vector of clipped magnitudes removes the need for the
September estimate. At $h=2/p$, the error in log score is
$O(h^2\log^2(1/h))$ uniformly. On fixed sequences, near-winner
information gives the terminal slope. On minimizing, two different
orders of the board and play cutoffs bound the possible slopes.
The five-class example in §4 disproves uniform interchange with exact
winners even below half. It makes no claim of minimizing. Do not
repeat exact-winner censuses for this purpose. The missing step is
control of the board choice at the same scale as the play deficit,
or a direct comparison of the penalized quantities on different orders.

## 29 December 2026 — Can an involution give a uniform gap?

**Implication under test.** Construct a signing with operator norm
at most $(1+o(1))\sqrt N$ while retaining (2) of
[the interval proof](evidence/NOTE_2026-12-29_INTERVAL_SHUFFLES.md)
with any fixed positive loss. Then [the first-level conversion (5)](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#5-a-bound-uniform-in-the-number-of-arguments)
gives the strict upper bound at all widths, without (18). In the
interval construction an arbitrary small coefficient can follow
the internal field. Estimating it by Cauchy–Schwarz and charging
only quadratic Fourier mass does not give the required constant.

**New mechanism.** In two layers of $q$ sites each, transform each
of the $q$-spin vectors by a separate nearly flat orthogonal basis.
Apply the normalized sum and difference to the two resulting matrices
and transpose both. These commute, giving a symmetric involution.
On the two transformed matrices $D,E$, near equality requires
$E\simeq\pm\sqrt2\,D^T-D$. The transpose alone allows a single
pair of rows to match. The new constraint forbids that elementary
solution. Checked archived and working texts for site swapping,
two layers, transposed couplings, lattice and sparse concentration,
the commutator audit and the affine lift. There is no requirement of
a commuting symmetric and skew pair in this test. The remaining
problem is a *uniform* relative distance including small inputs.

**Checks to keep.** If the two layer bases are independent signed
permutations of well-distributed orthogonal rows, a vector supported
on a fixed number of transformed rows has a limiting independent-sign
description. An exact ternary linear form on those signs has
half-integer coefficients, incompatible with the displayed irrational
relation at any nonzero edge. This requires control of the *remaining*
energy. Independently resampling signed columns to predict large
locations from an input of density $p$ can be costed by conditioning
the sample to land with the correct sign on that input, with probability
$(p/2)^s$ for $s$ samples. The per-threshold estimate cannot be
added over an unbounded number of scales without an extra bound.
Increasing a fixed number of subgroups still lets a sparse input
use one branch. Poisson sums alone do not resolve this. If jumps
route independently by branch, marking Poisson events gives exactly
independent children even under changed rates. No general claim of
incompatibility follows from those independence tests.

**Quantitative test.** Use the distinct-root estimate from the
affine construction through degree eight. For a ternary input
close to a row sum $Z$, control $(Z^3-Z)^2$ by clipping where
$Z$ is large, using the low degree of the residual itself. Test
the integer lattice by the characteristic function at $2\pi$.
This should work for a small constant times $q^{1/8}$ rows per
site, uniformly in relative mass. Checked for prior cubic residual,
half-lattice, ternary saturation, moment and sparse row tests.
The previous norm-price and allocation arguments do not enforce
the irrational relation across connections.

**Result and stop rule.** [The two-layer draft](evidence/NOTE_2026-12-29_TRANSPOSE_LATTICE.md)
proves (2) for $k\le q^{1/8}/100$ using the low-degree multiplication
bound and the characteristic function. Equation (9) puts at least
$10^{-10}$ of the transformed mass outside those masks in any
allocation approaching saturation. [18 checks](evidence/transpose_lattice_20261229/result.json)
passed. Improving this positive constant alone would not exclude
saturation. The remaining case is a positive share of energy beyond
the masks. Treat the choice of bases and the distribution of that
energy as the variables still available.

## 29 December 2026 — Does the allocation minimum also fall below one half?

**Implication under test.** Is $\limsup_n\min_A W_*(A)/n^{3/2}<1/2$?
Reuse [the shuffle and corner](evidence/NOTE_2026-12-12_STRICT_UPPER.md)
and the majority costs in [the common price estimate](evidence/NOTE_2026-12-29_AFFINE_FIELD_PRICES.md).
Dense separation is charged per play there. Allocation may divide all
mass among plays of vanishing density. The new target is a loss
proportional to total mass across such plays. Checked the audit,
working trees, archives and drafts for sparse support bounds, matching
splits, column sampling, masks, thinning and superposition.

**Guardrails.** Randomly adding independent signed packets can give
unbounded integer coordinates. The bounded-support step in §1.3 of
the shuffle proof no longer follows. Sparse inverse predictions at
a split might force pairs of equal magnitudes, but these pairs can
concentrate entirely in one child. Also, an error small at sufficiently
low density cannot simply be compared with a constant selected *after*
the dense cutoff. Don't count any of these as a separation theorem.

**Change of construction.** Instead reuse [the directed shuffle](evidence/NOTE_2026-12-14_DIRECTED_SHUFFLES.md#1-a-complete-signing)
with $2K+1$ groups. Its external edges alone have factor
$\sqrt{2K/(2K+1)}<1$. When a play has ternary vertex entries,
the magnitudes sent and received in a pair exclude simultaneous
units and require simultaneous halves. Test whether their mutual
information pays for the internal variance, including plays of
arbitrarily small support by a separate sparse bound. The earlier
complementary support identity used Boolean inputs. Checked the
audit, archives and drafts for partial supports, internal sign
costs, receiving estimates and first-level stability. For continuous
packets, the [width-independent estimate (6)](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#5-a-bound-uniform-in-the-number-of-arguments)
controls the squared error of rounding. Its coefficient alone need
not absorb the linear response of the internal edges.

**Pooling check.** The 15 December exploratory wiring entry already
suggested interleaving offsets. In the two-source version of the
first stage, pair up streams with a common pool of $K/2$ final
destinations. Disjoint short odd cycles of such pairs look useful
against sending every half-entry down one branch. But two distinct
odd components are impossible. Each outside vertex receives from
an even number of vertices in each component, since a pool gives
it two arcs or none. Counting the arcs between two odd components
in both directions would give even parity for an odd product.
Keep this obstruction when considering the cost of routing.

**New test.** In the cyclic tournament, group the $K$ offsets
into $D$ intervals of $B=K/D$ offsets. Each absolute interval
occurs at exactly $D$ senders. Pool the streams *before* splitting
to its $B$ destinations. Take $\sqrt K\ll D\ll K$. If many
half-valued sending groups route nearly all their energy down one
branch, their streams have order $D$ mean square, while *the entire
interval* has receiving capacity $B$ in group units. Seek a mixing
cost of order at least $1/D$ per such group, to dominate a cost
polynomial in $\log K$ divided by $K$. Searched for intermediate
pools, cyclic intervals, shared destinations, tournament rectangles
and split costs. The 15 December entry lacked the load comparison.
Coupling the two sending branches internally instead fails the
zero-cost test when exactly one of each two entries is active.

**Result and stop rule.** The [interval proof](evidence/NOTE_2026-12-29_INTERVAL_SHUFFLES.md)
puts the internal edges entirely on the sending coordinates. The
smoothed coupling (11) must sample partners conditionally on **noisy**
inputs. Coupling before adding the noise could recover dependencies
that the estimate discarded. The half-integer lattice test and the
pool capacity together give (10), hence a relative gap for *every*
ternary subset and for the allocation minimum at every fixed width.
[32 finite checks](evidence/interval_shuffles_20261229/result.json)
passed. No nearest-target replacement or four-coordinate wiring is
needed. The latter with four whole senders would require indegrees
zero or three inside that four-set. This is impossible for a tournament.

For the width supremum, (18) needs a tilt growing at least with the
inverse square of the grid size in this proof. Then (19) needs a
larger $K$, and (22) loses its uniform gap. Neither taking widths
one by one nor adding the existing compression error closes this.
Reopen only with control of the residual for arbitrarily small entries
or another width-independent argument.

## 29 December 2026 — Can the array for sparse supports work at full density?

**Implication.** The empirical arrays in
[the transversal draft, (12)](evidence/NOTE_2026-12-29_TRANSVERSAL_ALLOCATIONS.md#6-the-game-keeping-any-vanishing-fraction-of-coefficients)
work for masks of width $o(q)$. For the full score test whether
random row signs at sites with nonorthogonal rows create a strict
gap above $1/2$, uniformly in the choice of sources fixed first.
Reuse the paired Gaussian sign identity and the separate source
on each line. The proposed extra field goes through an intermediate
site using two **different** lines and the row Gram matrix there.
Checked the archived and working trees for such fields, random
site and incidence signs, Gram defects, polynomial rounding and
arcsine linearization. The older one-line Gaussian test and tilt
by the whole board omit the restriction on the intermediate site.

**Result and stop rule.** [The new draft](evidence/NOTE_2026-12-29_INCIDENCE_GRAM.md)
gives $\sqrt3/\pi-o(1)>0.551$ for the full objective with high
probability at $n\to\infty$, $n=o(\log q)$, for every prescribed
choice of sources and simultaneously for all fillings. The very
same independent arrays with a common width-$k$ minimizing source
work for $k=o(q)$ in (10) of the preceding proof.
[31 checks](evidence/incidence_gram_20261229/result.json) passed.
Do not extrapolate sparse support approximation to the full game,
or test more independent row samples. Near-isometric arrays have
different row correlations. A deliberate selection depending on
the realized arrays is also outside this argument.

## 29 December 2026 — Can changing the source on each line prevent allocation?

**Implication.** Replace the specially placed
slopes of [December 14, §4](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths)
by arbitrary transversal designs with a separate source signing on
each line. Is the average oriented allocation still attainable?
The packet matching in that proof required identical sources and
base-$K$ digits. The new test randomizes the available coefficients
at sites, then rounds a weighted matching with small pair codegrees.
Checked the audit, notes, branch and working archives for varying
sources, placements, fractional hypergraph matching and nibble
rounding. The old packing counts alone do not certify placement or
the effect of arbitrary within-site edges.

**Additional test.** For the game retaining up to $k$ rows per
site, can the designer match this obstruction when $k=o(q)$?
The December 14 universal directions argument has the term
$k^r/\sqrt q$. Here choose the sign array by empirical approximation
on all sparse supports, charge the row errors with the common source
diagonal, and optimize the source itself. Checked for earlier sparse
row support-function and random-array comparisons. This would need
a separate step for unrestricted spins.

**Result.** The [transversal draft](evidence/NOTE_2026-12-29_TRANSVERSAL_ALLOCATIONS.md)
proves the weighted lower bound (2) by matching with slot and
line capacities. Pairwise independence of site labels and a
two-deletion argument then give (3) for the unmasked game for all
$n\to\infty$, $n=o(\log q)$. No bound on the site arrays is required
there. In that range (11) also determines the optimum with arbitrary
masks of width $k=o(q)$ up to vanishing absolute normalized error.
[36 finite checks](evidence/transversal_allocations_20261229/result.json)
passed. Independent review is pending.

**Stop rule.** Randomizing placements or changing the source from
line to line within this range cannot beat the minimum allocation
value to leading order. No further sparse-mask experiments are
needed. A positive result via these designs needs control when a
positive fraction of rows is used **and** source orders with
$\min_A W_*(A)/n^{3/2}\to L$. The second condition does not require
exact Boolean optimizers. Different growth regimes need their own
matching or upper estimates.

## 29 December 2026 — Can the two signs hide large overlaps?

**Implication.** For complete signings within
$o(n^{3/2})$ of $m_n$ with $W-\Phi=o(n^{3/2})$, find a probability
law of near-winning plays with $\|\mathbb E xx^T\|_F=o(n)$.
The [September variational argument](evidence/NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#2-one-common-near-maximizing-ensemble-for-a-norm-minimizer)
gives the **signed** version. [Field comparison (6)](evidence/NOTE_2026-12-29_AFFINE_FIELD_PRICES.md#3-how-far-can-the-fields-of-two-plays-differ)
applies to the same orientation only. The new steps are
sparse flips on weak sites, weighting opposite-sign overlaps by the
two maximizing fields, and damping each coordinate before rounding
to handle large weights. The Gibbs covariance **lower** estimates
concern a different law and direction. Checked the audit, code,
notes, separate worktrees, branch tips and archived text for these
distinctions.

**Result.** [Draft (1)](evidence/NOTE_2026-12-29_UNSIGNED_OVERLAP.md)
gives mean squared normalized overlap
$O_C((W-m_n)/n^{3/2}+n^{-1/8})$ and a support deficit governed by
$\Phi-m_n$ and rounding alone. Weighted signed bound (2) works
unconditionally. [Section 5](evidence/NOTE_2026-12-29_UNSIGNED_OVERLAP.md#5-a-weaker-hypothesis-involving-only-boolean-plays)
isolates a weaker sufficient assumption on the Boolean caps.

**Parked.** A proposed proof that a vanishing cutoff leaves few
weak fields repeated [December 13, §6](evidence/NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md#6-local-fields-of-individual-witnesses).
Use that estimate directly in §5. The new §2 needs a *fixed positive*
cutoff. The [Gibbs trace counterfamily](evidence/NOTE_2026-09-05_NEAR_MINIMIZER_OPPOSITE_PHASE_COUNTERFAMILY.md)
does not address the law here. A bound on mean squared overlap
$\epsilon$ controls mass on $k$ directions only by
$\sqrt{k\epsilon}$ via Cauchy–Schwarz. Extending this to larger
subspaces would need extra control on field errors or a different
variational estimate. The [old subspace test](evidence/NOTE_2026-12-13_STABLE_PACKING_AND_ROUNDING.md)
may change witnesses with the subspace. No change to the order
comparison follows from this law alone.

## 29 December 2026 — Field-dependent activation in a fractional packet

**Implication.** A centered field test with a ternary terminal
$R$ of activity $\rho>0$ gives a universal lower bound
$W_1(A)/n^{3/2}\ge g/\rho-o(1)$. A coefficient exceeding the limiting
Boolean score at a sequence would rule out allocation tightness there.
The activity is decided **after** the fields. Reuse the one-vertex
expansion and nested projection in
[centered fields](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md).
[Masked fields](evidence/NOTE_2026-12-16_MASKED_FIELDS.md) instead
requires a given independent subset. The [older adaptive mask](evidence/original_mo_all_law_adaptive_nuclear_gain_author_review.md)
modifies a Boolean play at a spectral cost. Neither uses the payoff
per expected occupied vertex of a freely chosen ternary packet.

**Result and stopping rule.** The [activation draft](evidence/NOTE_2026-12-29_TERNARY_ACTIVATION.md)
gives $W_1/n^{3/2}\ge0.47274+0.22944|\tau|-o(1)$ on bounded-score
sequences. [Two arithmetic certificates](evidence/ternary_activation_20261229/)
cover the fixed rule and the constants in upper estimates. In this
method the triangle-independent payoff per active vertex is at most
$0.49125$ for ternary rules and less than $0.46832$ for Boolean rules,
including arbitrary disjoint terminal rules using common predictors.
A candidate obtained by freely maximizing over cuts was rejected
because it need not satisfy the prefix variance constraint. Reopen
only with a new term, a method outside the centered predictor class,
or a Boolean benchmark the existing rule can cross. Further threshold
optimization does not settle the comparison.

**Duplicate check.** Searched the same branch and archive index as
the width entry for terminal masks, ternary rules, activation after
sampling, field-dependent inclusion, prefix variance bounds and
joint Gaussian clipping. Prior field calculations are reused above.
A separate
relaxation of the actual site remainder by all PSD matrices spending
the unspent second moments reproduces the diagonal charge already in
[affine allocations §6](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#6-the-open-comparison)
if that charge covers the full quadratic form. It gives no bound on
the extra dependencies. Park that version.

## 29 December 2026 — Can increasing allocation width hide a fixed gain?

**Starting point.** Main at `405b067` asks whether $W_*/\Phi\to1$
on actual minimizers along orders tending to $L$. The
[December 14 program](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md)
takes the width limit at a fixed board. The
[December 25 obstruction](evidence/NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md)
uses a fixed excess over $L$ or finitely many orders. Neither settles
the exchange of the width and order limits. The following entries
track distinct quantifiers. All are drafts pending review.

| Question | New argument and status | What would move it forward |
|---|---|---|
| Can bounded width detect every **strict** gain? | [Balanced extra vertex](evidence/NOTE_2026-12-29_AFFINE_WIDTH.md). The first strict gain can require width $m-1$ at order $m+1$. Its ultimate excess tends to $1/\pi$ in raw units. | Park this example. The relative gap vanishes and the score is of order $m^2$. Do not extend the width census. |
| Can unbounded width alone hide a **fixed relative** gain? | [Compression](evidence/NOTE_2026-12-29_AFFINE_COMPRESSION.md). Redistribute small coefficients by support functions, then group packets using common random signs. The uniform error is $O(k^{-1/8})\Phi$. | Prove the fixed-width statements on the same sequence of exact minimizers, or exhibit a fixed-width gap there. |
| What must hold if there is no relative gain? | [Field prices](evidence/NOTE_2026-12-29_AFFINE_FIELD_PRICES.md). Shared prices for all majority widths control same-sign field differences. At large moment exponent, one play per orientation captures the first-order response if $W_*/\Phi\to1$. | Need evidence at actual limiting orders. Distinct signs need separate plays. Mere nonuniqueness of near-winners does not give field separation. |
| Which outside material changed? | [New methods and pinned sources](evidence/NOTE_2026-12-29_PREPRINT_DELTA.md) from `25d68c0` to `0364b3e`. Eight additions and one correction. | Compare only later changes from the new head. No arithmetic theorem assumed here. |

**Duplicate check.** Searched current texts, all local and fetched ref
tips, detached or preserved heads `e6ab7bd`, `ad8c692`, `c2e1321`,
the order-16 worktree, neighboring drafts and archived texts under
`evidence/`. Queries paired the allocation or packet invariant
with uniform width approximation, redistribution, majority costs,
near-winner field profiles and moment budgets. The closest results
are the fixed-board placement theorem, the first-level deficit bound
and the width-one core test linked above. The vector lower bound
$2V_s/\pi$ was already known on the lift. Recovering it *inside*
$W_{*,s}$ is a different statement. Do not add the two contributions.
No old search or certificate was rerun. The search index deduplicated
4,396 texts by content, with a 16 MB per-text cutoff. Negative keyword
hits are a routing check, not a proof of novelty.

**Review.** [43 new checks](evidence/affine_width_20261229/result.json)
passed. The first packing estimate omitted the interaction of the
collision rate and the number of available slots. The draft retains
only the exponent $1/8$ after both are charged. The mixture argument
uses two-sided clipping and charges the moment added by the lower
cutoff. A bare conditional Jensen step after applying a floor would
be invalid. Further progress needs a property of actual minimizers
or a bound on the dependent coefficients of real sites.

## 25 December affine-line small-coefficient residuals, Bondareva–Shapley cores and near-minimizer obstructions

[Affine residual obstructions](evidence/NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md)
analyzes the open priced upper bound (8)–(9) in §6 of
[affine allocations](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md)
(pending independent review):

* Level-1 Walsh Bessel inequality and $[-1,1]$-valued coordinate tests
  give $\frac12\sum_i d_i+W_{k,s}(d)\ge\max(W_{k,s}(0),\max_{y\in[-1,1]^n}[sQ_A(y)+\frac12\sum_i d_i(1-y_i^2)])\ge W_{1,s}(0)\ge P_s(A)$
  for all $d\in[0,\infty)^n$. At width $k=1$, Bondareva–Shapley LP duality
  identifies $W_{1,s}(0)=P_s(A)$ with nonemptiness of the core of
  $S\mapsto P_s(A[S])$. Every Boolean-attaining conference matrix
  (including Paley square orders $n=q^2+1$) has $W_1(C_n)=W_*(C_n)=\Phi(C_n)$,
  whereas $C_6$ ($\Phi=5$) has $W_1(C_6)=W_2(C_6)=6$ and $W_3(C_6)=63/10$
  (via $5|Q_{C_6}(v)|\le 7(b_1+3b_2)$ on $\{-2,\dots,2\}^6$), and every
  exact Boolean minimizer at orders $5\le n\le10$, $C_{14}$ ($W_1=49/2$)
  and the stored order-15 exact minimizer ($W_1=61/2$) has $W_1(A)>\Phi(A)$
  (with $W_1(A)/n^{3/2}>1/2$ on all exact minimizers of orders $7,10,15$).
* Partitioning fiber $i$ into $(1-u_i)q$ deterministic row-$0$ sites and
  $u_i q$ clipped-Gaussian line sites concentrates all active lines inside
  $R_{q^{-\beta}}(X)$ ($0<\beta<1/4$ in general, $0<\beta<1/2$ on permuted
  Paley site arrays) and proves
  $\liminf_{q\to\infty}\max_x D_{q^{-\beta},s}(x)\ge\max_{u\in[0,1]^n,\Sigma\succeq0,\Sigma_{ii}=1}[\frac{2}{\pi}\sum_{i<j}sA_{ij}u_i u_j\Sigma_{ij}-\frac12\sum_i d_i u_i]$.
  Hence $D_s(0)\ge(2/\pi)V_s(A)$ never vanishes, every fiber completion
  $B\in\mathcal S_{nq^2}$ satisfies
  $\liminf_{q\to\infty}a(B)\ge\max(W_*(A)/n^{3/2},(2/\pi)v(A))$, and
  achieving $\Phi(A)+\varepsilon n^{3/2}$ in (8)–(9) requires
  $\sum_{i\in S}d_i^{(s_*)}\ge(4/\pi)V_{s_*}(A[S])-2\varepsilon n^{3/2}$
  for all $S\subseteq[n]$.
* Planting a weak five-class $C_5$ block alongside a spectrally
  regularized near-minimizer gives bounded-norm signings $A\in\mathcal S_n$
  with $a(A)\le L+0.99t$ yet $W_1(A)/n^{3/2}\ge L+1.21t$ via the five
  cyclic balanced $3$-class subsets in either orientation (and
  $W_1(A_n)/n^{3/2}\ge(1-\eta/5)/2>(1-\eta)/2+o(1)$ on the signings of
  [scalar replication](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md)).

[Staged Soulkiller verification](evidence/affine_residual_obstructions_20261225/result.json)
passed 61 checks across 24 workers. Whether an infinite sequence of
**exact** global minimizers $\alpha_{n_j}\to L$ can close
$(W_*(A_{n_j})-\Phi(A_{n_j}))/n_j^{3/2}\to0$ remains open.

## 24 December cross-order envelopes, price-regular contacts and deletion obstructions

[Cross-order envelopes](evidence/NOTE_2026-12-24_CROSS_ORDER_ENVELOPES.md)
addresses the cross-order selection gap recorded after the order-ten
conference crossover in
[contact projections](evidence/NOTE_2026-12-23_CONTACT_PROJECTIONS.md)
and tests near-optimal shortcuts on the averaged deletion benchmarks
(pending independent review):

* Two-endpoint order-price selection proves that for any oscillating
  nondecreasing $n^{3/2}$-scaled sequence $M(k)$, shifted upper-envelope
  maximizers of $\mu(k)\mp c/\log k$ yield upper-limit sequences
  $\mu(N_j)\to\overline\mu$ with sub-tangent deletion cap
  $M(N_j)-M(N_j-t_j)\le(3M(N_j)/(2N_j)-c\sqrt{N_j}/(\log N_j)^2(1-o(1)))t_j$
  and $\mu(K_j)\to\overline\mu$ with super-tangent extension floor
  $M(K_j+1)-M(K_j)\ge M(K_j)[(1+1/K_j)^{3/2}-1]+c\sqrt{K_j}/(\log K_j)^2(1-o(1))$,
  alongside global lower-envelope support with curvature $\underline\mu/5$.
* Extending the single-deletion bounds of
  [moment prices](evidence/NOTE_2026-12-21_MOMENT_PRICES.md) to
  $\epsilon=0$ ($F_t(A)$) and using the AM–GM Gaussian cap
  $C(t)=2^t\|G\|_p^2\le p+2$ ($B(t)\le 4\log(4/(1-t))$), any
  $\kappa$-price-regular board has $d_{\max}\le\kappa p\bar d$ and
  pointwise contact-coordinate lower bound
  $|x_i|\ge[(1-1/n)^2/(4\kappa p(p-1)(2p+1)f_{\mathrm{norm}}^2)]^{1/(p-2)}\to1$
  as $p\to\infty$ (whereas the $(2^p-1)$ duplication floor stalled at
  $1/2$).
* Applying two-endpoint selection to the integrated monotone functional
  $\mathcal W(k)=(1-s_1)^{-1}\int_{s_1}^1 M_t(k)\,dt+\epsilon_0\int_0^1 M_t(k)\,dt$
  together with Markov rearrangement $\int_E B\le 4\delta(1+\log(4/\delta))$
  and a last-exit Grönwall estimate reduces inequality (8) of
  [contact spread](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md) to the
  domain $\mathcal D_{N,m}(\kappa,\delta)$ where $f_N(t)-f_m(t)\ge 2\delta$,
  $f_m(t)\le\log(1/2)-\delta$ (forcing $\|A_m-C\|_{\rm op}\ge(1-e^{-\delta}-o(1))\sqrt m$
  against every flat conference plateau signing $C$), and both orders are
  $\kappa$-price-regular.
* Folding $h_e>1\mapsto 2-h_e$ and rounding $C/(1+\delta_{\mathrm{var}})$
  transfers the fixed-fraction bound of
  [repair cost](evidence/NOTE_2026-12-21_REPAIR_COST.md) to
  [quadratic shrinkage](evidence/NOTE_2026-12-16_SHRINKAGE.md),
  [unique correlations](evidence/NOTE_2026-12-16_UNIQUE_CORRELATIONS.md),
  [moment prices](evidence/NOTE_2026-12-21_MOMENT_PRICES.md) and
  [transverse field](evidence/NOTE_2026-12-17_TRANSVERSE_FIELD.md):
  optional stopping on $k=\lfloor N/2\rfloor$ exhibits principal
  restrictions of exact global minimizers failing the averaged
  single-vertex deletion threshold by $(\delta/4)\sqrt m$, and penalized
  descent gives $e^{-c_0 t}$ scarcity across all $1\le t\le n/2$ on
  $d_*$-locally-optimal boards.

[Staged Soulkiller verification](evidence/cross_order_envelopes_20261224/result.json)
passed 76 checks across 24 workers. Inequality (17) on
$\mathcal D_{N,m}(\kappa,\delta)$ remains open.

## 23 December contact floors, projection duality and crossovers

[Contact projections](evidence/NOTE_2026-12-23_CONTACT_PROJECTIONS.md)
supplies self-contained proofs (pending independent review) for the four
contact-floor claims saved in
[Astra contact floors](evidence/NOTE_2026-12-23_ASTRA_CONTACT_FLOORS.md),
using $\epsilon$-free $C^2$ contact Hessians and pairing $D_x-sA\succeq0$
with $W+sA\succeq0$ on $\sqrt{n-1}\,e_i\pm sAe_i$ so the cubic term
$\mp se_i^TA^3e_i$ cancels on every signing. It also proves quantitative
conference rigidity at $t=0$, exact 1D weak-transport hinge duality
$\overline{\mathcal T}_+(\mu_n\mid\mu_m)=\frac12\inf_{\zeta\le_{\rm cx}\mu_n}W_1(\mu_m,\zeta)
=\sup_{h>0}[S_n(h)-S_m(h)]_+$ (establishing two-sided quantitative
equivalence between (8), (9) and compact height intervals $[b,U]$ without
$2^p$ loss near $t=1$, and recording that the intended 1D martingale
transport paper `hexagon:2612.00092v2` by Wu and Peng applies only after
convex order holds), contact entropy rigidity, the exact curve
$F_t(C_6)=(3\sqrt5)^{1-t}5^t$ ($\rho_i\equiv3/5$), and coexisting separated
contact laws at Paley square crossovers ($7.48\times10^{-7}<t_*(10)<5/7$
using Theorem 1 stability and the stored $p=7$ rational box certificate).
[Staged Soulkiller verification](evidence/contact_projections_20261223/result.json)
passed 93 checks across 24 workers. Inequality (8) remains open because
value closeness and single-order stationarity do not exclude separated
contact marginals across orders.

## 23 December literature check

Read the five leads named in the 22 December handoff. None bounds
the excess of \(Y=\mathbb E[R_n\mid R_m]\) over \(R_m\) in (9) of
[contact spread](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md).
Gozlan's projection identity needs the Caffarelli density class.
The observable-transport duality assumes a nonempty martingale set.
The spherical Hopf change of variables does not select a Seidel
minimizer. The cited transport identifier is a different paper, and
convex order was not established. Young's partial Hadamard theorem
does not compare minima. Do not reread these for (9).

The one suggested gluing bound on \(m_n/\sqrt n\) is unproved. Its
triangle-inequality route is the recorded cross-block budget gap.
Exact subadditivity already fails at orders \(5+5\). Do not open
another gluing search. Inequality (8) remains the unproved
comparison.

## 22 December pause

Started from verified main at `5fdb560d4028c7f7edfa3dc4a9affcf2bddf6c22`.
[Contact spread](evidence/NOTE_2026-12-21_CONTACT_SPREAD.md) varies
the moment exponent at fixed order. Its derivative involves one
vertex under an optimal play, distinct from predicting successive
rows of a random signing. The dimension-free bound (3) permits
fixed cutoffs. The cross-order inequality (8) is unproved.
The draft has not been independently reviewed.

[Soulkiller checks](evidence/moment_comparison_20261221/) completed.
Park the finite line. The redesigned order-nine class already
appears in the December 15 comparison. No further search is queued.
SHA-256 of the draft is
`90ba206d2692f218fe196bbd06dbb2a5969c7e463e150fe4db7987f6d6ab4796`.
The [check manifest](evidence/moment_comparison_20261221/check.sha256)
has SHA-256
`55f0bdc1d140226b90af129b3a6a2065b452aabfc044893050d220ddf6a21746`.

## 21 December final comparison

**Paused.** [Block deletions](evidence/NOTE_2026-12-21_LOCAL_OPTIMA.md)
use a stopping order and a union bound over permutation suffixes.
Pricing same-order improvements keeps the repair budget under control
and yields a near-minimum with no small improving edit. Requiring exact
minimizers on both ends instead gives (5) in every large dyadic interval.
This leaves the possibility of a single good deletion and does not
control changes in the minimum value. The conditional spin comparison
in the preceding repair draft is still a review dependency.

[Finite comparison](evidence/repair_targets_20261221/). The older
order-ten test had positive noise. Here 55,585 Boolean restrictions
initially showed no saving through three edits. At order 14, parity
permits distinct caps 23 and 21. Branching on a violated spin exposed
18 strict differences through radius six, 13 from order 15 and five
from order 16. The final search classified all shortest solutions
for the 13 cases. Two interchangeable vertices explain the extensions.
Do not infer any general optimizer structure. The remaining 115
order-16 cases at this layer are censored for both caps. Reopen only
with a new quantitative comparison of the values, such as the missing
field and residual bound (10) in the [moment draft](evidence/NOTE_2026-12-21_MOMENT_PRICES.md).
The [hash index](ARTIFACTS.md) identifies the files. No active jobs.

**Previous published milestone and verified backup.** The remote main
branch was verified at `8b318c4e8383896a61871efb8211ebb3a923e2e3`.
The full backup covers that commit before the supporting corollary and
finite comparison. It was verified on the storage volume at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261221T181039Z-8b318c4e8383-uniform-deletion-repair.dABINf`.
The SHA-256 of `SHA256SUMS` is
`c90fe77e765b70c4ae0f68487cf7c37c01e6576095fc5f88a35a3d73eee97c3f`.
The SHA-256 of `receipt.json` is
`6c4e4acc2958dd3583b85173211d6f9b5acece5e2124cf4b104fc252dba2b727`.

## 21 December after the audit

Paused after three analytic drafts, based on `c7cc0d1`. They require
independent review. No finite computation or new test run was used.
Searches covered the current notes and code, linked checkout, branch
and archive snapshots, campaign tarballs and the two preserved draft
directories. The older audit remains a dated snapshot.

* [Consecutive optimum repair](evidence/NOTE_2026-12-21_REPAIR_COST.md).
  The masked test supplies a score averaged over masks. Smooth the
  updates in reverse order to bound the spin correlation operator
  **conditional on every mask**. Even an arbitrary choice of edits
  after seeing the set then needs order $k^2$ changes, except on an
  exponentially rare set. The same proof charges biased deletion by
  its entropy cost. This rules out a cheap uniform path through the
  optima, without comparing their values.
* [Sparse restrictions](evidence/NOTE_2026-12-21_SPARSE_EDITS.md).
  Products of sampled columns control a quadratic test chosen from
  those columns. This lets the diagonal resolvent argument apply to
  small restrictions. A bounded spin correlation norm survives
  adversarial edits. The older independent-sign threshold is stronger
  without edits. Do not infer the same threshold after edits.
* [One moment constraint per coordinate](evidence/NOTE_2026-12-21_MOMENT_PRICES.md).
  The approximation is uniform on the same signing. Duplicating a
  cheap vertex gives bounded prices at every exact minimum of this
  game. Both Hessian inequalities apply because each sign has positive
  probability. Equation (12) gains even at zero missing field. The
  coefficient in (14) decays with the exponent. Reopen with a new
  estimate on the **survivor** in (10). The full-board field floor
  applies only to present rows.

**Other checks.** Allowing empty spins with a linear reward for each
absence leaves the all-empty competitor. At zero temperature the full
board cannot beat it once that reward exceeds the mean score per
vertex, below the required marginal price. A forced number of absences
leaves a boundary term. Product budgets that admit a random $k$-set
of active spins of magnitude $(n/k)^{3/4}$ also fail as uniform
approximations. The normalized payoff then equals the sample's
normalized score, which typically exceeds $1/2$ at sparse density.
The earlier successive-row entropy balance was left closed.

## Live comparison

**20 December, observations and adaptive repairs.** The [family 386
scan](evidence/NOTE_2026-12-20_PREPRINT_DELTA.md) compares Git trees
from `d8a83e95` to `25d68c07`. It led to comparisons by redrawing
one input, using a common hidden deletion and retaining the removed
signs in an entropy calculation. [The evidence](evidence/preprint_delta_20261220/)
records 198 distinct passing tests after scoped corrections, the
initial errors and exact calculations on the previously certified
order-ten optimum. SHA-256 of [the manifest](evidence/preprint_delta_20261220/SHA256SUMS)
is `52490a08ca424fcd38ade0ee6a4cd62dd8ac9935444ecb3cb51dce265cc584a8`.

* At $1/16$ three inspections can achieve the slope with a single
  answer bit only if allowed to adapt. A fixed four-edge OR and a
  fixed five-edge parity each work on the whole interval. Both
  sizes are minimal for their respective tests on that interval.
* At fixed positive noise [the price bound](evidence/NOTE_2026-12-20_PARITY_PRICES.md)
  limits what this can do at growing orders. To address a shortfall
  proportional to $\sqrt n$ within the product query budget, seek a
  large collection of repairs or a different observation. Keep the
  [two cut conditions](evidence/NOTE_2026-12-20_NOISE_GRAPH.md) for
  any use of uniform spin stability with arbitrary potentials.
* For [two temperatures](evidence/NOTE_2026-12-20_COMPLETION_REPAIRS.md)
  the unresolved comparison is (8). A credit of order $\sqrt n$
  from recovering information about the removed row might already
  be paid to the signing entropy. Use the exact balance (7).

**Pause, 17 December.** The coordinated edits below were pushed at
`2dac8b97ed26321dd121568e8cc176167fb4e817`. The two evidence hashes
were rechecked at the pause. The [handoff](HANDOFF.md#2026-12-17--pause-after-coordinated-edits)
indexes three pending reviews. The local manifest for the 15 draft
files has SHA-256
`dd827517fda8efa113bdcce7194991eb7188b7fba8b2c710740e4e3078bae409`.
The drafts do not change any bounds or theorem status.

**Coordinated edits, 17 December.** The spin amplitude comparison
was published at `9da39c8191c9d866c2e43a5ced286e9ea1d7206a`.
An [inclusion polynomial](evidence/NOTE_2026-12-17_COORDINATED_EDITS.md#2-rounding-by-a-generating-polynomial)
lets the designer propose edits on overlapping pairs, then
carry out a disjoint subcollection. For pairs there is no
rounding loss at any positive temperature. The unsigned term
in (5) uses the **same** law for all proposals. For larger
groups, charge only conflicts of opposite effects in (4).
A [single vertex](evidence/NOTE_2026-12-17_COMPLETE_PAIRS.md) can have a
$\sqrt n$ pair saving on a set of edges where each individual
reversal hurts. An [attachment to an arbitrary board](evidence/NOTE_2026-12-17_NEAR_MINIMUM_PAIRS.md)
retains this effect across a set of $\Theta(n)$ edges with
$O_\alpha(\sqrt n\log n)$ new vertices. Choosing the original
board optimally gives vanishing normalized error, for either
the hard score or the pressure at $T=\alpha\sqrt n$. The gain
is in the pressure. This does not apply the construction to
an exact minimizer of the larger order. An early version with
all additional spins aligning lacked control of the single-edge
prices. In the proof the probability of an active pair offsets
the combined field. Average completions weighted by their
partition sums to bound its second moment and choose one
completion meeting all requirements. No balanced sign array
is needed. To use these bounds for convergence one still
needs enough gain on a restriction of an exact minimum.

**Evidence.** All 110 finite checks passed on 30 Soulkiller
workers. The [inputs](evidence/coordinated_edits_20261217/inputs.json)
and [result](evidence/coordinated_edits_20261217/result.json) have
SHA-256 `65ac845c4213d5fbb9966a38c20822e0a04b0a2fc222103998ce2a4f3ae70695`
and `6c1a57118652df808ef7d65f4d808fd9edbc5c4a524b06970f20f388429ca254`.
The inclusion probabilities were tested in rational arithmetic.
The spin checks use floating point and include an independent
complete signing with the cliques conditioned to align.
After the checks, replacing a TeX space at the end of a line
in the pair note with a thin space changed its SHA-256 to
`34b486ece5b2951198dcf9ccaafd93cea65c0e76cb51a429caf2ea5d775576bc`.

**Single-spin moves, 17 December.** The survivor formulas were
published at `ad4ba7d47cf37f2fa6bb1cf3f75e1639f2880887`.
A [transverse field](evidence/NOTE_2026-12-17_TRANSVERSE_FIELD.md)
charges squared differences of amplitudes on the spin cube.
At a joint minimum the field strength is comparable to
$\sqrt n/K$ and common across comparisons. Use the Schur
complement (6) for the exact deletion test or (9) for several
rows together. Failure at a row implies the whole family of
tilted field restrictions (12)–(14) on that particular survivor.
Different rows use different laws. For comparison, two independent
spins at half the inverse temperature in a fixed orientation
give disagreement weights proportional to the product of the
two original partition functions on complementary sets. At one
vertex this recovers the old affinity identity. No useful
estimate for larger sets followed from that identity alone.

**Evidence.** The [calculation](evidence/transverse_field_20261217/)
used 32 Soulkiller workers on the stored exact classes. The
[manifest](evidence/transverse_field_20261217/inputs.sha256) and
[table](evidence/transverse_field_20261217/table.json) have SHA-256
`768c4873f52f734f56763ac7bb2207c7187cc4da6d5577622233a3699e8049ee` and
`a985a33dbfbbaad17c503b0ea7b77450b5d71162db2a9a592919fff1d30f6012`.
The initial check failed on a transpose in the block test. All
67 checks then passed with 24 workers and unchanged tolerances.
The [inputs](evidence/transverse_field_20261217/inputs.json) and
[result](evidence/transverse_field_20261217/result.json) have SHA-256
`f3992e3858676c5f5a9326ff503e53b012ae52e02f74ad55c70ebe327a559283` and
`7beff86f1c443fca34af7aeb1fa683fe417ab5fffe59a5b6d1768c9a33b393b6`.
At order seven the first-component restriction misses a saving
that is available in the full test. Retain both components.

**Changing the survivor, 17 December.** The real pressure result
was published at `4c8475cc50cf8c8e295d264e5f13e4e1682cb7c2`.
The [hard comparison (11)](evidence/NOTE_2026-12-16_SHRINKAGE.md#4-what-would-suffice-for-convergence)
chooses the scale of the quadratic penalty jointly with the
signing. The change in edge costs cancels the penalty in the
first-order target. Every erased edge can simultaneously have
its correlation specified in a box by choosing a winning law.
[Two variants](evidence/NOTE_2026-12-16_UNIQUE_CORRELATIONS.md)
give a unique vector of signed correlations, with an exact
price for changing the survivor law in either direction.
At positive temperature the [response (2) and (3)](evidence/NOTE_2026-12-17_ROW_RESPONSE.md)
is an integrated regression error or a centered exponential
moment under the original marginal. Allowing signs to change
also gives the continuous objective (6) by optimizing the
rounding cost at each edge. Its penalty is concave near zero.
A small variance alone need not give a useful exponential
moment. The missing estimate is (8) of the second note, or
a construction giving sufficiently cheap signed corrections
in (7) of the third.

**Evidence.** On Soulkiller 24 workers passed all 76 checks
of independent minimizations, full spin marginals, quadrature,
the centered correction and random rounding. The [staged
inputs](evidence/survivor_response_20261217/inputs.json) and
[result](evidence/survivor_response_20261217/result.json) have SHA-256
`96a56e0dcc002a24b8e1391afdb67b3e491cebc56b9adfa36657f1bdfff4a2cd` and
`a5b052a1f96677011723f4693df59b15b56ffd7e21049ef2f4ab6002c738123f`.
After testing, closing a typesetting brace in (3) changed
the response note digest to
`b4878fa3a70a2fe53d92320c592b99943342d7518b67986eacfffeed2164b195`.

**Real pressure limit, 17 December.** The radius and matching
results were published at `ad2979e99bd11e9cc909588513d8456c187fda28`.
On the original fair sign space the [real limit](evidence/small_c_pressure_20261217/)
now follows for $0<c\le2^{-16}$ and $0<128e^4\lambda c^2\le1$
in a new draft. The signed spin and edge inverse temperatures
are $c/\sqrt n$ and $\lambda n$, respectively, using log spin
sums as the edge objective. A smooth minorant on the sign cube
gives a dimension-independent variance inequality. Two vertex
removals in different laws give a closed resolvent equation.
The admissible root of its discriminant fixes the pressure slope.
The [counting rate](evidence/NOTE_2026-12-17_PRESSURE_COUNTS.md)
uses differentiability in the tilt at fixed $c$. This is a
positive-temperature count, with an interval of accessible
thresholds. The formula for the rate follows by differentiating
the integral. An exploratory symbolic calculation of a second
primitive timed out after 40 seconds. No second primitive is
needed. The test checks the first derivative algebraically.

Separately, identifying the surviving walks with maps on a sphere
gives the [whole limiting series](evidence/NOTE_2026-12-16_PLANAR_SERIES.md).
Its analytic continuation has the wrong growth at large $c$ and
the wrong entropy at large $\lambda$. The [feasibility boundary](evidence/NOTE_2026-12-17_SPECTRAL_BOUNDARY.md)
of the spectral equation is exact. The conditional law may depart
from the equation before that boundary. An atom restores
feasibility but still fails the large-$\lambda$ entropy test.
Do not use either continuation as the real answer. For arbitrary
fixed $c$ the [operator bound](evidence/NOTE_2026-12-16_SIGNING_OPERATOR.md)
still applies to positive fixed smoothing of the orientation. A
lower covariance bound alone cannot justify the second removal.

**Evidence.** The [guide](evidence/small_c_pressure_20261217/)
has SHA-256 `c4b7233c994c9f0e9c5b7334651b53d1bc054675167ae1dba524fd9254b28ddc`.
On Soulkiller the [first inputs](evidence/small_c_pressure_20261217/initial/inputs.json)
and [result](evidence/small_c_pressure_20261217/initial/result.json)
had SHA-256 digests
`a2231d50e6a4d00aca9ec18dcd2aa96d66698018f9bd03b94393d8d470934da4` and
`7032e73deeff31582754d6cdaaba3f690e77a8a1488dd4ee47c7bae61e14adcd`.
Two endpoint checks lost precision under a square root. Factoring
that difference gives exact zero there. With unchanged tolerances
all 112 tests passed on 34 CPU workers. The [final inputs](evidence/small_c_pressure_20261217/inputs.json)
and [result](evidence/small_c_pressure_20261217/result.json) have SHA-256 digests
`c6ebe59d9b2e72aec558351b83deb608620ada4a9e8782be43067a833ff811e1` and
`c203d282100ea25847aac3cc711d2609c7b3f380e70e64ef379e6f67791c8040`.
These include the hashes of all eight new notes. In the earlier
radius certificate the enclosure guide now makes explicit the
check for an enlarged disk. No certificate computation changed.

**Radius and matching, 16 December.** The coefficient theorem was
published at `b750bf3cc43a4da1da2784a340b5ac2ab7cb6f3e`.
For fixed positive $d,\lambda$ the fair pressure has Taylor radius
$n^{-1/2}+a_*/n+o(1/n)$. See [the proof](evidence/NOTE_2026-12-16_PRESSURE_RADIUS.md)
and the [interval certificate](evidence/pressure_radius_20261216/).
A leading eigenvalue close to one gives the only exceptional
case in (4). In (5) its eigenvector forces a quartic integral.
Inside the predicted disk, (8) and (9) control typical and
exceptional signings separately. At a spin zero from the all-positive
board, every affected term in (1) returns with exactly the same
change around a loop. This handles arbitrary positive powers.
[Matching](evidence/NOTE_2026-12-16_MATCHED_PRESSURE_COEFFICIENTS.md)
rules out relying on even $\delta n^2$ exact coefficients and
exponentially accurate relative entropy for a substitute law.
Keep the full law on rare events. Neither result excludes a
real limit near zero or at large arguments.

The radius and matching drafts have SHA-256 digests
`e01b97d8842555a9a888ff7a558575db3bc7f54f41555b98548268485da8f392` and
`85b9784ae885e9c8a6c7323098c6360c5924f9746790a9c66d5a1f1b23f5cb7c`.
The first seed from `python3 -B scripts/pressure_zero_seed.py`
was $1.723503033888+1.851037955019\mathrm i$.
On Soulkiller, `python -B scripts/pressure_zero_certificate.py interval.json`
using python-flint 0.9.0 gave winding one on both rectangles.
The [inputs](evidence/pressure_radius_20261216/inputs.sha256) and
[output](evidence/pressure_radius_20261216/interval.json) have digests
`adf1ad01ad45fd283814056d8bc75ee0a7e84c549dd4bdf5b4697c9b84eb6dbe` and
`468ce7d037937133d28fb2df3b456629a771b82a84f77f47ef3648b1929670c0`.
The [separate inputs](evidence/pressure_radius_20261216/checks/inputs.json) and
[40 checks](evidence/pressure_radius_20261216/checks/result.json) on 24 CPU workers have digests
`d54b8939ed63bfd11abaf4cc2d628e9df5a03d72c94016c638e1791a259407e4` and
`0bbdd3b9940bb7714dfe6d9dc960df874f1d1db37c2e05b3e981825e1679c3ec`.
The binomial tests use all spin counts through order 262144 for
one all-positive board at each indicated order. These checks
do not certify the asymptotic estimates.

**Comparing pressure coefficients, 16 December.** Resumed from
`34bf3f99651b6e58c09843f7e0f5e13bd54ede6e`.
The [two-temperature expression](evidence/NOTE_2026-12-16_PRESSURE_SERIES.md)
now averages the two orientations with exponent $d/n$ after
computing their separate spin sums. For fixed $d,\lambda>0$
the bound (2) reduces the problem to convergence at an unbounded
set of real arguments. The new conclusion is coefficientwise.
Connected components of walks joined by common edges each obey
(5). If they are coupled only by the orientation, parity forces
(7). This suppresses all $d$ terms in the limit. The ordinary
choice $d=n$ fails starting with a term $\lambda^2 n/1296$ at
degree 18. An unbounded real argument still requires control
beyond the fixed coefficients.

**Exact calculation.** The draft SHA-256 is
`0be369d7330eb7ee33a5b3bb6649ff96a16182dbbe2cc979f3874220507ff99c`.
Soulkiller used 44 CPU workers for integer series operations on
the stored switching classes, with no new class search. The
initial sandbox blocked the Python forkserver socket before
any worker started. The same staged input ran outside the sandbox.
The command was

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B scripts/pressure_series.py coefficients.json --workers 44
```

The [inputs](evidence/pressure_series_20261216/inputs.sha256)
and [68 polynomial terms](evidence/pressure_series_20261216/coefficients.json)
have SHA-256 digests
`927149aa3b7b335ded6e0cea2232f95a53af26cd8dc3eb15a7f726b95a33751d` and
`97b851b35216af965e4cb4bdcc20dbc8a501fe716f5b43c805104dc2faf73911`.
The [independent inputs](evidence/pressure_series_20261216/checks/inputs.json)
and [37 checks](evidence/pressure_series_20261216/checks/result.json)
have SHA-256 digests
`6b38b6db65987a174334c2b4c583a4fd9a4e569fd7d9b923a8c9d316b6cf1bc2` and
`218b5109f8a21ae1202c7a1e9f5f99fe02dc321ae5143b00d6e1c19370ef409a`.

**Other attempts this session.** Allowing arbitrary vertex
weights up to one with $\sum_i w_i^{4/3}=n$ admits every larger
board of order $N$ at weights $(n/N)^{3/4}$ with its original
normalized score. This alone gives no rounding to order $n$.
The two-block sign comparison still needs a signed imbalance
estimate when the altered edge is removed to compute its
conditional odds. No size comparison was obtained by either step.

**Sparse random samples, 16 December.** Pausing after the
[comparison with independent signs](evidence/NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md).
The previous milestone was pushed and verified at
`12bdf070b01b05887bce28cd838cd01389bb10fa`.
The earlier small induced law estimate required $k^2=o(\log N)$.
The masked strategy at larger sizes supplied a lower bound.
The new argument compares the optimized score itself for all
$k\to\infty$, $k=o(N)$ under $\Phi(A)=O(N^{3/2})$.

For review, check (4) with the skipped columns restored **after**
the probability bound. A fixed spin estimate cannot handle the
choice after seeing the sample. The penalty in (7) controls
large fields under the full tilted law in (9). After trimming
the host by diagonal price, (11) pays for the exceptional
vertices and (12) pays for adaptively changing the sample in
the entropy argument. A planted clique in §6 prevents the
corresponding exponential upper tail. No claim is made for the
full optimized value at a positive sampling fraction.

[49 finite checks](evidence/sparse_sample_universality_20261216/result.json) passed
on Soulkiller with 12 CPU workers and unchanged staged inputs.
The proof still needs independent review. SHA-256 for the draft,
[test](tests/test_sparse_sample_universality.py), [input manifest](evidence/sparse_sample_universality_20261216/inputs.json)
and result, respectively, is

`a0c75da6fa04bf264b9966dcf1bf07609ac8bb53267a397e5a6ef4b64cf7ae9f`,
`16b2c3e5626b9fcdb01100ad32cfa5e75f07c9b876136ed7ea2b2c217d977203`,
`9f357828702a96ae9b89abd14a84d0589892728e97947cd4385148a64d873192`,
`ce32080f2d5c665ee0ed9bebeae551e0c299580c29b917baff8a7f790abd87cb`.

**Next implication.** The internal score of a typical block
gives only $(g-o(1))k^{3/2}$ in (3). To reach the deletion
criterion, control the interaction with the complement at
scale $k\sqrt N$ after optimizing the surviving spins. Repeating
the internal game on larger sparse samples cannot recover that
factor.

**Value of observing the block, 16 December.** Starting at
`d50dfe78e123e1b5b11de7568f13aa3e291342ca` the first task was to
test whether the new comparison could be sharp to the required
accuracy. [The information calculation](evidence/NOTE_2026-12-16_GAIN_FROM_OBSERVING_ROWS.md)
gives a lower bound (2) on the discarded gain. Use the total
advantage of seeing the rows before choosing the spin. For
threshold zero the deficit identity (3) and the curvature
calculation alone give the bound. For positive bounded thresholds
the projected slope measure and the intercepts exclude vanishing
loss except near one absolute-value function. In (6), increasing
survivor variance has a positive price even in the presence of
the whole table, proved by exploiting large negative fluctuations
with the same flip probability on each tested vertex.

**Retire (12) of the folded comparison with $h$ bounded below**
for the modified single deletion, including all thresholds. This
also covers any bounded number of rows in the modified game and
the ordinary growing block with bounded thresholds. See (14).
For an unbounded threshold and growing block, near equality needs
typical conditional gains much larger than $\sqrt m$ in the
full-transfer path. An edge-price bound on the original signing
does not control the winning spin throughout that path. The
estimate (6) may be used separately. Independent review is pending.

| Record | SHA-256 |
| --- | --- |
| [Draft](evidence/NOTE_2026-12-16_GAIN_FROM_OBSERVING_ROWS.md) | `65a704fe4193a1beef0aa788eb89dba33a032f5a1a33faf938dc603bb6f85a9a` |
| [Inputs](evidence/gain_from_observing_rows_20261216/inputs.json) | `38212add381c501ed625d301131f47daf82ae98039725096707222924d28a9d8` |
| [60 checks](evidence/gain_from_observing_rows_20261216/result.json) | `2976d5633f235a6a9a898490400440088aa21a26a3ae1d18827022809a107915` |

**Keep the mean absolute field at every spin, 16 December.**
Starting from `45226db7b51d391c0e7ee1d5bb7975270166c9e0` use
[the projected curvature](evidence/NOTE_2026-12-16_ROW_REMAINDER.md#3-from-a-rows-gain-to-its-curvature)
while also varying the row mean. The [new comparison](evidence/NOTE_2026-12-16_FOLDED_TRANSFER.md)
keeps $\psi_h$ for all fields and moves half the variance.
The correction in (5) depends on the spin. Bound the field of
each possible winner by its deficit plus the mean gain, then
apply (9). A positive threshold trades the reward at small fields
for a higher transfer rate. The comparison iterates over a block
without estimating the individual deletion losses all at once.

Two orthogonal spins already exclude the full transfer rate with
all rewards unchanged. The implication still needed is a bound
on the field-dependent gain and the survivor excess in (12), or
a direct comparison that recovers any missing gain from the
choice of spin. At small fixed noise the guaranteed constant
from (11) alone is insufficient. Analytic review is pending.

| Record | SHA-256 |
| --- | --- |
| [Draft](evidence/NOTE_2026-12-16_FOLDED_TRANSFER.md) | `c2eb2449a57d28ac5da8ab33268cc5688d66fb5d80a6e2aebb616031b8b8d934` |
| [Inputs](evidence/folded_transfer_20261216/inputs.json) | `88ffe36ff88bb472327bc8648aad2687cd9670f8babb2c09ffbef17958f74e74` |
| [61 checks](evidence/folded_transfer_20261216/result.json) | `5b08fcc838a05c4e2af9683df926abdcd0376218fd9df083e8b87c510702ac99` |

**The lost row contribution, 16 December.** After
`42b1bd901e685b1922943f11180de467d6af6ebb` the question was
whether the strict loss persists at increasing orders. In the
[remainder draft](evidence/NOTE_2026-12-16_ROW_REMAINDER.md) the denominator $m$ in place of $m-1$
leaves exactly the square of the number of changed row products
divided by $m$ at equal orientations. Project this onto the
winning spin of the survivor. The intercepts on the two extreme
lines cancel, turning the slope jumps into a probability law in
(5). Convexity in the mean absolute score gives the differential
inequality (6). An exchange of only the moved variance passes it
to genuine sign reversals with a summable error.

**Put aside the fixed positive transfer test for one row.**
In the modified game the normalized drift from the discarded
amount could not sum if that test succeeded at every large order.
Even crediting the smaller optimum in full and keeping (11)
misses the strict correction from the moving survivor in (19).
The block statement (7) needs a bound on the sum of individual
deletion gains with the other rows present. A comparison using
only the combined gain has no such justification. Minimizing
the normalized expected score over a Bernoulli retention
probability also has the wrong one-sided derivative at full
retention. These restrictions concern these proof attempts only.

The first check of (3) mixed scaled and unscaled constants in
the test for opposite orientations. The initial result digest was
`105cc8eadcf9bf8d9b96dac7dab7fc267cd549809dc0e99bfb0c21c16d7a62bc`.
The [corrected check](tests/test_row_remainder.py) uses the displayed
units and verifies the count independently. Analytic review
remains pending.

| Record | SHA-256 |
| --- | --- |
| [Draft](evidence/NOTE_2026-12-16_ROW_REMAINDER.md) | `b064c9160a9c5a687e8ff4898e57adcce02517b46ec02a9e84c1eef586863c82` |
| [Inputs](evidence/row_remainder_20261216/inputs.json) | `89b266319371ee8594449516e8b3ac396677de9ed6a3ac4c955962a901aa874d` |
| [58 checks](evidence/row_remainder_20261216/result.json) | `38972c57c52af922fd745dd16daebd3f80653779fa3c51256b52ee0d130aae46` |

**All transfer fractions at order ten, 16 December.** Starting at
`fdea83977ff6608c77f80b84b0450b6a140b90e6` we tested whether
(13) in the cut comparison gets easier after moving some noise.
Mark a vertex in the old classes. The [integer table](evidence/marked_row_20261216/counts.npz)
counts every pattern by the two flip counts and both oriented
responses. At both $1/64$ and $1/16$, [interval bounds](evidence/marked_row_20261216/README.md#why-all-intermediate-fractions-are-covered)
show that moving any positive fraction strictly worsens both
the field margin and the margin with survivor credit. The
modified scalar changes the order-nine optimizer. These are
finite statements. A finer grid cannot help on this example.
Any new use of the interpolation should address the discarded
difference between the starting and ending scores.

| Record | SHA-256 |
| --- | --- |
| [Integer table](evidence/marked_row_20261216/counts.npz) | `2d12bdd52bdcee71d94e7337f0e7e5071111ca825ec99a4fc60322d906e78c1e` |
| [Game records](evidence/marked_row_20261216/SHA256SUMS) | `d75b4b04707e0bf83b4ebd96a42a0b6c93b4a6fa607e7bcca8af176441f75af5` |
| [Check inputs](evidence/marked_row_20261216/checks/inputs.json) | `4135efb64f19d689929f28fe7f1b1ba85444829888097283d2a79483b2d8d393` |
| [52 checks](evidence/marked_row_20261216/checks/result.json) | `ee3c71f561c4d79ed99e6ff6f3c0a30ea24ac69e7a6892fa00c781a4cbc6ba09` |

**Moving variance by cuts, 16 December.** After
`93a7993674703399fd4ee9e795ed8d5a751dafb3` the new question was
whether we can keep the deleted rows against the surviving spins
and spend their noise on the smaller board. For additive Poisson
walks with fair steps, comparing all cuts characterizes exactly
which placements increase the expected maximum against every fixed
score. Genuine reversals require a separate derivative at fixed
mean, the near-winner estimate and an adjustment for the overall
sign. The [draft, (10)–(13)](evidence/NOTE_2026-12-16_CUT_COMPARISON.md#5-how-much-must-come-from-the-deterministic-fields)
gives a sufficient field estimate for a block or single vertex.
The transfer credit alone vanishes at small noise. Analytic review
is pending.

The [finite checks](tests/test_cut_comparison.py) include the partition integral,
a sharp degree constraint, the two orientations, the derivative
kernel and the exact excess scalar variance. The next diagnostic
requires remembering a distinguished row in the old game data
to distinguish its flips from the others.

| Record | SHA-256 |
| --- | --- |
| [Draft](evidence/NOTE_2026-12-16_CUT_COMPARISON.md) | `f0e09f7a63d4b24a247447e6a08c953b3d4466d9132debcf6fafcb039e51747f` |
| [Inputs](evidence/cut_comparison_20261216/inputs.json) | `9e8ee42b5c846d8b86b435a1aeb794f707ef9fb2e03796588afab621943408f1` |
| [64 checks](evidence/cut_comparison_20261216/result.json) | `a1ab6c8b182dad96545cafe97801d171654ed943faee1f1a1bbc63bf221ff2a6` |

**Random subsets, 16 December.** After the game push
`c9f1d07745ffc1edb7eec9a0a574781d11cd6fee`, the
[sampling argument](evidence/NOTE_2026-12-16_MASKED_FIELDS.md)
uses the vertex inclusion bit in the earlier centered field
expansion. The signed triangle term remains for each orientation.
Condition on a low score, couple inclusions in order, discard the
vertices with large mismatch probabilities, then apply the diagonal
inequality on the remaining host. This works for arbitrary hosts
in the absolute case. The resulting exponential bound covers
uniform subsets through $0.763N$. For a vanishing fraction, the
coefficient of $t^{3/2}$ in the difference of minima improves to
$K>0.76275$. The [handoff](HANDOFF.md#2026-12-16--stopped-after-the-random-subset-comparison)
records the missing interaction estimate. Analytic review is pending.

The exploratory normal integral guided the choice of parameters.
The [integer calculation](scripts/masked_fields.py) checks the four
rational choices directly. The [tests](tests/test_masked_fields.py)
also cover fixed size conditioning, the triangle loss, and assembly
on all 64 switched representatives at order five with a fixed
positive first row off the diagonal.

| Record | SHA-256 |
| --- | --- |
| [Draft](evidence/NOTE_2026-12-16_MASKED_FIELDS.md) | `e3f9f2bf6a718efc0e2147607b6706814f9c9ad74897930fb32ae4b35a4bcf8e` |
| [Inputs](evidence/masked_fields_20261216/inputs.json) | `9282a05dd767c226be183d8f0e9b45d986dcdc14e9bd873bf07084d486a76fb6` |
| [14 checks](evidence/masked_fields_20261216/result.json) | `868ca548e1a7a9718a9c41a2873908032ddf706b4be5dbaef3ac31f742c3253e` |

**First reversals and protected edges, 16 December.** After
`9fc38dfd2055254ca9af2b7606387ec46defabd7`, the [information draft](evidence/NOTE_2026-12-16_EARLY_FLIPS.md)
bounds the price of choosing the deleted vertex between rounds.
For simultaneous edits it distinguishes seeing first reversals
from seeing only which edges receive fair signs. In §8 undoing
a first reversal has an explicit cost in the original prices.
The [protected-edge comparison](evidence/NOTE_2026-12-16_PROTECTED_EDGES.md)
allows arbitrary first-round reversals to be undone at the
modified optimum. A fixed comparison list pays an auxiliary fee
per edge. Its deviation from its mean is absorbed by the cost
of removing those edits. The [next inequality](evidence/NOTE_2026-12-16_PROTECTED_EDGES.md#6-the-comparison-still-needed)
would have to exhibit the saving. The checks address finite
identities and examples. Both all-orders proofs await review.

| Inputs and checks | SHA-256 |
| --- | --- |
| [Early inputs](evidence/early_flips_20261216/checks/inputs.json) | `91f5d1b3bf2d402d8491e812903d9d1ff837eb13f8acae275b8d45771295adba` |
| [59 checks](evidence/early_flips_20261216/checks/result.json) | `0679f840fdb43b1fdfcc00ac588b3356fe4a40b46f44d1be864de993b5f77748` |
| [Protected inputs](evidence/protected_edges_20261216/inputs.json) | `d88d9640948ee7235c0622c3f7fbf42cb0579286d7d444be1f2f74dda687d241` |
| [37 checks](evidence/protected_edges_20261216/result.json) | `387c534675ee2d550846efae733c585652d9c3ed2ca13d30aa19b9d8fda9c13d` |
| [94 public data files](evidence/early_flips_20261216/SHA256SUMS) | `2b4c854c0fb4bd2a7695311a6b21a0c55f2c221d1ec425a1c598781ff5d2b179` |
| [Exact values](evidence/early_flips_20261216/exact.json) | `f08a151dd9d10c0ab38d7545d766f7d0c6bd591f0536674a1bc379cb66c3b71e` |
| [Summary](evidence/early_flips_20261216/summary.json) | `3aa34a81146e6554f8f6566d0b55dbbc556f522d0c7f0b832a71fb05748eb7ff` |

The [second game record](evidence/early_flips_20261216/) reuses
the exact class polynomials and independent training tables.
All 76 reports reproduced from the compact records. At $q=1/16$
the order-ten exact saving is 2.61970 at first rate $q/10$,
then 2.87101 at $q/4$. The latter clears 2.64577. For orders
15–32, the fitted prices clear the sample slope at 12 orders
at $q/n$ and 18 at $q/2$. Do not treat either the larger first
rate or the stored signings as meeting the asymptotic hypotheses.
The [job log](evidence/early_flips_20261216/runs/jobs.json)
retains the failed Python worker socket setup and the verified
retry without rerunning the GPU.

**Exchange certificate, 16 December.** Building on the pricing
bound pushed at `078137d6ef97c026a1307bdff83d80e38cfb653c`,
[local edits (5)–(7)](evidence/NOTE_2026-12-16_LOCAL_EDITS.md)
handle a budget of $O_q(n/\log^2 n)$ up to the allowed error.
Test the same response on all neighbors of the current signing and
decompose the linear optimum into feasible moves from this one point.
This avoids assuming a noise estimate on a board with fractional
coefficients. The [inputs](evidence/local_edits_20261216/inputs.json)
and [28 checks](evidence/local_edits_20261216/result.json) have SHA-256
`6200a70a51ec4a8fa0fd0c5724312a73747636d12c03e3f9cf40b84d1451ad44` and
`02b87342f9caece487944085258b0208c38fd666ebaa5ac73c607fb2ff007ca1`.
On both deletion types of the exact order-ten example at $1/16$,
no first move helps but the best pair saves a further $0.1406$
to four decimals. The test still needs a lower bound on the
tradeoff between the response deficit and the largest correlations.

**Rare reversals and group savings, 16 December.** The
[proof draft](evidence/NOTE_2026-12-16_RARE_EDGES.md) gives a
$1/\sqrt q$ factor in the exceptional set bound below. This supersedes
§3 of the sparse draft. Counting the rare edges incident to the
exceptional vertices cancels the cost of changing the noise law.
The partition may depend on the board. The new [pricing inequality
(6)](evidence/NOTE_2026-12-16_RARE_EDGES.md#5-one-list-of-prices-for-all-edits-fixed-before-the-noise)
bounds the extra saving from $r$ coordinated edits above the sum of
their individual savings by $O_q(r/\sqrt n)$. The reverse error
has an extra factor of order $r$. Check whether the survivor has
enough individual gains, or whether a change involving order $n$
edges can exploit their interactions. The [inputs](evidence/rare_edges_20261216/inputs.json)
and [52 checks](evidence/rare_edges_20261216/result.json) have SHA-256
`b5af79ef08b04c72a3c66cc31464fec60017cd925c82938f8af3ae0bb489fd29` and
`6e69698307e56a5c43e21ffc85498531c7b189c69f228023d7f2b701ae88b14d`.
These finite tests cover the reversal, degree, amplitude and pricing
steps. The all-orders conclusions await independent review.

**Deletion games, 16 December.** The [experiment record](evidence/deletion_game_20261215/)
starts from §5 of [flip transfer](evidence/NOTE_2026-12-15_FLIP_TRANSFER.md#at-zero-noise)
at `d2dedc927bc247b4b9e1ac8cb04ee687a101798d`. It tests the loss on
one fixed deletion and the value of coordinated changes. Held-out
averages are conditional on the supplied templates. Hindsight
overstates the saving. At order ten an exact calculation makes the
failure of greedy repair concrete. On the entire interval
$[31/512,33/512]$ every first change worsens the expected score,
and four changes are necessary and sufficient. At $1/16$ the best
pair never lies inside such a four. The paired search in the larger
games also selected a symmetry at order 16. Check switching equivalence
before spending new samples on a small apparent gain.

The [manifest](evidence/deletion_game_20261215/SHA256SUMS) for 239
public records has SHA-256
`93f87a76ae32ba03d1630d26cec5e7fbb9fbfac28c7ba7f0447cbe632ffe3ac1`.
The [interval](evidence/deletion_game_20261215/exact/interval.json),
[ranks](evidence/deletion_game_20261215/exact/prefixes.json),
[large boards](evidence/deletion_game_20261215/summary/large.json) and
[pair search](evidence/deletion_game_20261215/summary/pairs.json)
have respective SHA-256 digests
`6c72b89df3904efc0a7e4436db95263188a4a017af6b678c360e6a9c524f48fd`,
`7c3a748744c8ef6a613b8d44b1f6e3f32480f7f924339875d8a5e44c6df0a91e`,
`0c612d8c7c69d9f629b84d6c43ea67033c8110c8b378a1fed30592c6d4364d63` and
`a2a501729c0f63a4feceb642047a63928de0697550caa36c3b7ba0813182236c`.

**Changing the winning response, 16 December.** At breakpoints $t$
in the weight of the deleted vertex the [new identity (1)](evidence/NOTE_2026-12-16_ROW_SWITCHES.md)
splits the slope jump between the cost of responding again and the
full deficit of the surviving response. [Paired trials](evidence/deletion_game_20261215/summary/weights.json)
show that removing exact ties moves substantial recovery into rapid
switches. For a Pareto law (5) isolates what is left at its lower
endpoint. Bounding every possible switch separately via (3) would
force growth of at least order $n^{7/4}$. Use information about
the actual switches at a minimizing template or compare one
coordinated edit. The [inputs](evidence/deletion_game_20261215/checks/inputs.json)
and [61 checks](evidence/deletion_game_20261215/checks/result.json)
have SHA-256 digests
`b9bc4dee9372c11939198a38365828c766402fb5d1a49242fee7c203fb5af560` and
`ed70b80feb79acd7e5642a84121b3cfdf1ff50c7c34a8aa189a0385487220e00`.

**Counting and locating contenders, 16 December.** Exposing the
edges inside a shattered set gives [a bound on the expected
count](evidence/NOTE_2026-12-16_NEAR_WINNERS.md), even with an
independent potential. The entropy estimate of 15 December alone
did not put smoothing below the single-step error. Equation (7)
now permits the smooth minimum itself. [Refreshing just two rows](evidence/NOTE_2026-12-16_COMMON_COORDINATES.md)
gives a common set of exceptional vertices for all deficit-$D$
contenders. [Thinning the tests](evidence/NOTE_2026-12-16_SPARSE_COORDINATES.md)
improves the dependence on $q$ to $1/q$. Four independent sparse
rows keep the earlier fields independent of the next support.
The stronger $1/\sqrt q$ factor for growing deficits required a new argument.
At fixed rate even that would not control full deletions at the
critical $\sqrt n$ scale. Next use [the smooth comparison](HANDOFF.md#next-estimate-to-try)
with a fixed survivor. The [first inputs](evidence/near_winners_20261216/inputs.json)
and [60 checks](evidence/near_winners_20261216/result.json) have SHA-256
`be6e330ef9cf50544cfd67989ded2cb862c9da5a076e5586e32c737de5d857dd` and
`412c9723aaf5e0a824a0d2fbc793185f12d3397beebb712b9c321aebfa890332`.
The [sparse inputs](evidence/sparse_coordinates_20261216/inputs.json)
and [26 checks](evidence/sparse_coordinates_20261216/result.json) have
`5fdc867879d2509cf1ba4bef202648d60cb3d4d41e161e91e8f865f7f9a30dc6` and
`ab95a8da03a0bf55aca56ea8a7521e12e6dc097d8bcb8a5769949f5b6dd41e17`.

**From additive changes to genuine flips, 15 December.** After
`15d0107f57659dace2e62487028f345730c2d100` the
[transfer argument](evidence/NOTE_2026-12-15_FLIP_TRANSFER.md)
removes the initial noise from the extension comparison. A subgroup
average gives the sign of a weighted sum of gaps. A monotone clipped
response pays for the remaining additive perturbation. Integrating
(7) now produces an actual signing drawn by independent flips.
Reuse (9) to count the ties and two-point gaps contributing to this
cost. At orders congruent to one modulo four, every single flip
at an exact minimum raises the score by two. Controlling the time
over which that persists is a separate question. At the larger
scale, the three conditions in §4 describe one issue. A small
answer there would still leave the sharp normalized increment.
The
[input manifest](evidence/flip_transfer_20261215/inputs.json) and
[47 checks](evidence/flip_transfer_20261215/result.json)
have SHA-256 digests
`c75cfe471b7e91181ead3055160c94ff7ed83132151c2c57cb212bddcd5b399a` and
`e55d75b041aa66fc03d4a8ba0f7b7c069934bf232607c2d5b64caca51bfec1f6`.

**Comparing the fair row with old edges, 15 December.** After `f63fd2a6029a3aee1111b53c64b44bcfc9556acb`
the [new comparison](evidence/NOTE_2026-12-15_EDGE_ROW_COMPARISON.md)
resolves the dependence on $q$ left unproved in the agreement entry.
A fixed reference spin can itself move. Instead compare a linear
coordinate to a product with a uniform second coordinate inside
a ball, keeping the deficit. The product tests bound the number
of separated centers at each deficit. Finally, at every stage of
the edge process, the accumulated changes are independent of the
old flips, so the switch bound applies with that potential.
For $q\asymp t/n$ the cost of the initial flips and the row estimate
still balance at $n\sqrt t$. The fixed-$q$ deletion test remains relevant.
The [input manifest](evidence/edge_row_comparison_20261215/inputs.json) and
[51 checks](evidence/edge_row_comparison_20261215/result.json)
have SHA-256 digests
`b593eff0c30d3a13eed3a87072ac25e69a0dc886009f34e5e658fad157d2d9cc` and
`08e2eacf860839db21bb44f1cb115a171a0718c936d8f998361a973a398038fe`.

**Next comparison, 15 December.** The [stopping note](HANDOFF.md#next-estimate-to-try)
gives a sufficient one-vertex inequality (*) at fixed flip rate.
Here is a way to measure its error. For each noisy signing $B$
choose a maximizing orientation and spin $(s,x)$ and set
$$
 h_i=s x_i(Bx)_i,\qquad
 r_i=\Phi(B^{-i})-(\Phi(B)-h_i).
$$
The restricted spin gives $r_i\ge0$, and $\sum_i h_i=2\Phi(B)$.
Since flips commute with restriction, $d_i=\mathbb E(h_i-r_i)$.
For an exact minimizer of $P_q$ it would suffice to prove
$$
 \mathbb E\sum_i r_i\le \tfrac12 M_q(n)
                     + C_q n^{3/2}/\log^2 n .
$$
Indeed averaging would then give one fixed $i$ as required.
This is stronger than (*). It reuses the
[three-quarter threshold](evidence/NOTE_2026-12-14_VERTEX_PRICES.md#5-the-deletion-threshold-as-a-fraction-of-the-hidden-saving)
with all expected scores taken at the same $q$.

**Why keep the minimizer hypothesis.** In the hard-score case of
[the template walk, (12)](evidence/NOTE_2026-12-15_SIGNING_PRICES.md#5-the-entropy-difference-alone-can-miss-the-drift),
$g(T)=P_q(T)/n^{3/2}$. Fix $0\lt\epsilon\lt0.004$ and
$q=\epsilon^2/65536$. At arbitrarily large $n$ some template
has $g(T)\lt L+\epsilon/2$ while the average of $g(T^{-i})$
exceeds $g(T)$ by at least $\epsilon/(30000n)$. Multiplying by
$(n-1)^{3/2}$ puts the average saving at least a constant times
$\epsilon\sqrt n$ below $3P_q(T)/(2n)$, since
$1-(1-1/n)^{3/2}\le 3/(2n)$. This exceeds the allowed error
for that fixed $q$.
This does not exclude a good individual deletion. The comparisons
at two temperatures below concern a different law on signings.

**Sparse noise, 15 December.** Following
`e859d4ec41f5a7f11ad54d8a752c1ead12fa17e4`, the
[entropy and row bounds](evidence/NOTE_2026-12-15_NOISY_ENTROPY.md)
compare two actual Gibbs samples after edge noise. Use (5) to
convert the sum convention to an average. The deficit range in
(4) improves to $o(n^{3/2}\sqrt q)$ under $nq\to\infty$.
For a fair row, (7) uses the **square** of its field at a
maximizing spin. Global reversal disappears from products, but
the exceptional coordinates still cost $O(nb)$ in the square.
This gives a sublinear row estimate even for
$1/n\ll q\ll1/\sqrt n$. Keep the grouping bound for fixed $q$.
No per-step transfer to the original minima follows. The
[input manifest](evidence/noisy_entropy_20261215/inputs.json) and
[36 checks](evidence/noisy_entropy_20261215/result.json)
have SHA-256 digests
`2ec6c8909241fd48f67ad76543616e05453a2b92e447876de2e7477c56750461` and
`f42e2e613f6b7460736b25d333bfe21553568ed42eed19e2b3b089ce7029d581`.

**Agreement after resampling, 15 December.** Building on
`55e1d6d18e026d99096a9e205014a830151aabe6`, the
[new calculation](evidence/NOTE_2026-12-15_SPIN_AGREEMENT.md)
controls every contender with deficit below four by the number
of edges that can switch preferred product. For growing deficits
clip the difference of two constrained optima in the resampling
identity. The argument in (11) uses independent bounded fields
followed by a deterministic translation towards a contender
selected **after** the input noise. A split by a single random
edge could select a nearby contender instead. The direct attempt
to improve the extension cost to $O(\sqrt{n/q})$ is unproved.
Almost global reversals can change many spins with few changed
products. An estimate at deficit a fixed multiple of $\sqrt n$
still needs additional input. The
[input manifest](evidence/spin_agreement_20261215/inputs.json) and
[28 checks](evidence/spin_agreement_20261215/result.json)
have SHA-256 digests
`6b3a9134ba3505ff023268e12c50d60b8b8d3b6f5b315050854d18d1a9dceb7b` and
`a5664365137fcddce30998cf678423b8a9609df415a00440ea727c6cc4e62053`.

**Square-root growth with edge noise, 15 December.** After
`af60c60b39d0f89b60168cfba49beba6c9ec131e`, the
[block construction](evidence/NOTE_2026-12-15_NOISY_EXTENSION.md)
uses the Boolean maximum with independent flips on old signs.
The lazy walk gives a fair sign by conditional expectation even
for biased old rows. Conditional on the masks the output signs
are fair, but the mean identity needs averaging over the masks.
The same comparison controls the spin family at every deficit
through (8) and (11). Fixed noise excludes the bounded-index
case of the [earlier packing obstruction](evidence/NOTE_2026-12-13_STABLE_PACKING_AND_ROUNDING.md)
with high probability. The test still allows sublinear separation.
To transport this progress to convergence keep the same $q$
through a sequence of comparisons of $M_q$. The additive error
in (4) cannot be reintroduced at each step. The
[input manifest](evidence/noisy_extension_20261215/inputs.json)
and [37 checks](evidence/noisy_extension_20261215/result.json)
have SHA-256 digests
`518ffe4551a33a476ef9625467377920d7d75839a134798a74c63e06503877d7` and
`4a3e196b2a3c67529c35daaa2b013258a2a3740b30a6d282c9f3ff10ee034373`.

**Conditional cost of a new block, 15 December.** Building on
`e24e794d2e2cf1a41d6b99083f7480e7f9afa2a3`, the
[two temperatures](evidence/NOTE_2026-12-15_COMPLETION_COSTS.md)
use a cubic in the spin temperature and an inverse cubic in
the edge temperature. The latter remains on scale $1/\sqrt n$
by the quadratic lower tail. Integrating over the missing signs
gives (8)–(9), with the same law at both sides of the selected
order. Two independent extensions of a common base give (12).
The base changes law, which contributes the likelihood ratio
there. The two relative entropies in (10) increase the required
mean difference. This symmetric comparison loses the bias,
so use §5 for the intended one-sided target. The
[input manifest](evidence/completion_costs_20261215/inputs.json) and
[14 checks](evidence/completion_costs_20261215/result.json)
have SHA-256 digests
`e4fbbbeeac646042e90af579fb693acf1714be37a8f0b406dff8e57a1e2445e6` and
`e224cbdbdd06818912fe75e2395d6abea9a2e4a877186345eaa2f5eedf7df99a`.

**Choosing restrictions from a weighted law, 15 December.** After
`664fa9283bff27533a8b2cb44d1348e07fabb55c`, the
[new comparison](evidence/NOTE_2026-12-15_SIGNING_PRICES.md)
applies to the law on signings weighted by their spin pressure.
In (4), conditional probabilities on the lost edges sum to one
with the retained signs fixed. This permits choosing a deletion
and editing the remaining signs after seeing the input. The
centering in (6) makes the average charge exactly zero on designs
with equal pair inclusion. A law obtained by adding independent
noise to a template can have both positive entropy density and
an adverse average deletion drift in (10). It need not have the
specified pressure weights. The remaining test is to offset
the drift on that weighted law, allowing inexpensive changes
in the sense of (7). The [input manifest](evidence/signing_prices_20261215/inputs.json)
and [28 checks](evidence/signing_prices_20261215/result.json) have SHA-256 digests
`7dda38a2e6174fe62e6ed7d398b3030c56a4f7d292d929414d17ced9175e5efb` and
`171e7a22d9f5c31d2d9966ab497cfe31e8855f946158b9e4954e7e6afe1c869d`.

**Stopping point and paper, 15 December.** The
[16-page synthesis](paper/quadratic-minimax.pdf) draws on research
revision `ae0fe04d33e3eb59f887225113b99c3e5ae7b696`, pushed to `main`.
The [short writeup](paper/README.md) includes the build instructions.
The [source](paper/quadratic-minimax.tex) and PDF have SHA-256 digests
`1cdf1bc5c0bfd735b40a9aeaeac4c23dbe0aded53a2449c9cdb70662c413bfa2` and
`3f750be147a49bf06ea91568179f2df270053b81a76dd858ddcc33750664523b`.
Two independent build directories produced identical bytes on this
host. The review of the December estimates remains outstanding.
For the next comparison, keep both signs in equation (14). Seek
one deletion and a common set of edits that reach (13), or a
structural obstruction at an exact minimum of (10). The
[average over vertices near a minimum](evidence/NOTE_2026-12-14_WALK_RESTRICTIONS.md#3-what-this-rules-out-for-deleting-one-vertex)
can fall short. The paper changes no proof status.

**Cross block alone, 15 December.** After
`0222d756eb6a16170e9346649eab7cd032725fb0`, the
[iterated test](evidence/NOTE_2026-12-15_ITERATED_LOWER_TAIL.md) reuses the entropy coupling
at `0bf4d3ae1ac8b50541b28765868fe470943d9afd`. The finite history of
each vertex excludes the immediate return along an edge. In the
fourth moment of its derivative matrix the four marked seed
occurrences connect the whole diagram. This keeps the sum of
squared correlations linear while the coefficient passes
$1/\sqrt2$. The [September cross-block obstruction](evidence/NOTE_2026-09-05_IID_QUENCHED_CROSS_OBSTRUCTION.md)
now holds even for proposals costing $o(m^2)$ in relative entropy.
This rules out a search strategy. It does not supply a comparison
of optimal signings. Resume with the edited deletion in
[the diagonal argument](evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md#3-consequences-for-the-boolean-maximum).
The [input manifest](evidence/iterated_lower_tail_20261215/inputs.json) and
[19 passing checks](evidence/iterated_lower_tail_20261215/result.json) have SHA-256 digests
`9c17b65795a5bb673102afd5c934110a532ee7a379c1b50880f5a8dbedf5b01a` and
`6b7df22a147e146e5d7e2ab2c00e7aa1334acaf81dbae22ab76b8c24d7ed621d`.

**Quadratic lower tail, 15 December.** After the pressure comparison
at `f22df6e4c9d74822b3c93e73c687e10265dde9d8`, the
[new proof](evidence/NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md)
addresses the scale of the [September rate question](evidence/NOTE_2026-09-02_DIRECT_LIMIT_LITERATURE_AUDIT.md).
Couple a uniform signing to an arbitrary law. Build spin correlations
on the uniform side by simple paths. A path of length $l\ge3$ can
contribute only when all its edges precede the tested edge. This
gives (2) and the uniform completion bound in (7). The [old greedy
estimate](evidence/NOTE_2026-09-05_INDUCED_OPTIMIZER_RESTRICTIONS.md)
has an exponent linear in order. A preliminary two-run greedy idea
is superseded by the path proof, which also handles irregular sets
of free edges. The question left is propagation of a nonempty
low-score event. A positive lower bound on its rate permits empty
events. The [input manifest](evidence/quadratic_lower_tail_20261215/inputs.json)
and [22 passing checks](evidence/quadratic_lower_tail_20261215/result.json)
have SHA-256 digests
`aafbc02cb7671a9e4f51a2fd82604fd3d1015a57e3e67df8d612c711598d8cbc` and
`8d1c466c8c0a67f7c03d068032a86245de1ef1ffb3c718a6c9a1e1044ec0e937`.

**Editing a restriction at a common temperature, 15 December.**
Following the Boolean comparison at
`4b65254b7c6a5530fcc81f56c4267bd375e01abc`, the
[pressure calculation](evidence/NOTE_2026-12-15_DELETION_REPAIR.md)
uses edge probabilities from the weighted cut code and the
September pressure flip test. The single optimization in (3)
accounts for interference and supplies the squared strength cost
and relative entropy in (7). Its lower bound is strictly between
the unedited saving and the full optimum on a four-vertex example.
Use (4) for a feasible change attaining the target in §3. Simply
opening the outer maximization in (9) leaves the discrete optimum
unevaluated. The [input manifest](evidence/deletion_repair_20261215/inputs.json)
and [24 passing checks](evidence/deletion_repair_20261215/result.json)
have SHA-256 digests
`cda2310d6aeec92bf9ab2bad44195a2b63b31b1af8d227c68fdaeb3a6106effb` and
`ad2b0ed020401d9558d1a349ed60ec7d212b4a3148306a7868f46b80a7be5f95`.

**Pricing the diagonal, 15 December.** Following the temperature
argument at `ed69a901e03539eaa186ad2d38ba5348d82f67df`, the
[diagonal estimate](evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md)
charges the trace at the same scale as the bias. Restriction acts
on a single certificate. This gives a spectral cap and a Boolean
deletion inequality with room for $O(t\sqrt n)$ edge edits in (7).
Copying a vertex $r$ times charges $r^2$ times its diagonal entry.
The lift of a single edge shows why a linear charge fails. For
progress use the common optimizing signing to find a cheap extension
or an edited deletion saving the neutral price to within the bias.
This is a different objective from both the two-temperature penalty
and same-order trimming. The [input manifest](evidence/diagonal_prices_20261215/inputs.json)
and [25 passing checks](evidence/diagonal_prices_20261215/result.json)
have SHA-256 digests
`6595ec449425bb969baa6df60a6f16c10c30f8d7161588ae564a10800b3c1fc6` and
`7614e28310863f4e9f54443165f7640e283eca1f7358fa63dc92207e224c2534`.

**One temperature across orders, 15 December.** Starting from the
[preprint review](evidence/NOTE_2026-12-15_PREPRINT_DELTA.md) pushed
at `5bfe3c9bc44a3db0c836731b82f3fc126b00fa8b`, the
[cubic temperature comparison](evidence/NOTE_2026-12-15_CUBIC_TEMPERATURE.md)
minimizes the symmetric pressure in energy units plus $K^2 T^3/3$.
The penalty cancels between orders at common $T$. Its derivative
selects the entropy. Equation (4) retains the cost of using that
temperature on each competitor. The missing estimate concerns one
deletion in (9) on an actual minimizing signing with the common
temperature and its prescribed entropy. The reference comparison
at the end shows why a vanishing error without a rate is insufficient.
The [input manifest](evidence/cubic_temperature_20261215/inputs.json)
and [23 passing checks](evidence/cubic_temperature_20261215/result.json)
have respective SHA-256 digests
`027476369188742ddaed68d505b99c06eb72986634466d3b4182b95325a547cd` and
`fcaca10570c40fc340c8bd8d60f9f7d0b978fa0d4659eed4bd46ccd4cd2f566b`.

**OpenAI Math delta, 15 December.** The [scan and proof](evidence/NOTE_2026-12-15_PREPRINT_DELTA.md)
compare `0a7d702` with `d8a83e95f2784780115951f4e26343f0de305676`.
Four manuscripts were added and all 779 earlier preprint directories
were unchanged. Family 385 gives a simultaneous comparison of
measurements and a method for choosing a level before a test. The
local loss on our earlier direct sums of wires is zero. The new
linear measurement on the restored block alone loses all common
column signs. At a supported minimum, completions with the same
block data can differ by at least $n-2-2p$ on every restored pair.
For pressure see (4), including partial revelation of the signs.
Return to this method with a bound on the joint tests with the
base or with a way to exploit optimization over the remaining signs.
The [scan](evidence/preprint_delta_20261215/scan.json),
[input manifest](evidence/preprint_delta_20261215/inputs.json)
and [17 passing checks](evidence/preprint_delta_20261215/result.json)
have respective SHA-256 digests
`b32edf6ad1be0e2dab35bb16f80be21f671a83fde58a1620202baf8161028a25`,
`118e5c5a65090160e7c1a1bf7b2d365d6a7f55b1510aab5890aba04fa26dbebb` and
`43490782f776f945c52ff76f35189347e3c2048db7877b9ec67b2b0902557c15`.

**Unit-variance Gaussian pressure, 15 December.** The
[new calculation](evidence/NOTE_2026-12-15_UNIT_VARIANCE.md) keeps
the coefficients fixed and optimizes two Gaussian covariances with
unit diagonals and a log determinant. This differs from the earlier
random coefficient replacements and the November vector product.
Inverting the two precision matrices together gives the exact
nonnegative derivative difference (3). The proposed direct transfer
by a nonnegative density correction fails at order six. A calculation
using only the expansion at zero also lacks uniform control in order.
Resume this line only with an estimate for the density term in (4)
that retains the other costs on the same signing. The alternative
direct test remains (11) of the two-spin note below.
The [input manifest](evidence/unit_variance_20261215/inputs.json)
and [17 passing checks](evidence/unit_variance_20261215/result.json)
have SHA-256 digests
`88800eb7ff552ee09c2c037fa6aa365d093c1a2eb4179ac82aa6b37fabedaee7` and
`77731858e7eb1c06a1f9999cefa1db25a8b0137b240758918244f98ac1f3b60d`.

**Joint deletion scores, 15 December.** The [two-spin proof](evidence/NOTE_2026-12-15_FLIP_SCORES.md)
after f5603f0 uses a bounded multiplier on the conditional score.
The spectral result in §§1–2 concerns even edge-local minima of the
average of the two log partition functions. This improves on
[sparse pinning](evidence/NOTE_2026-09-05_EXACT_HALFPRODUCT_SUBCRITICAL_SPECTRAL.md).
The exact matrix in (7) retains the joining edge of each pair.
For the original question use (11). One signing minimizes the
sum of two pressures, obeys a polylogarithmic operator bound after
normalization and, under oscillation, has small deletion gains for
every set of size at most $n/2$. The next test is to contradict the
last inequality for one set. The [initial checks](evidence/flip_scores_20261215/initial_result.json)
on [these inputs](evidence/flip_scores_20261215/initial_inputs.json)
failed in two empty restrictions due to float division. Using exact
fractions, [all 19 passed](evidence/flip_scores_20261215/result.json)
on [the revised inputs](evidence/flip_scores_20261215/inputs.json).

**Priority on 15 December.** Compare the cost of simultaneously
restoring two rows to the supported slope, with a split depending
on the base and independent of the spin. At a negatively biased
order, find a deleted pair with gain at least
$3m_n/n-O(\sqrt n/\log^2 n)$, or obtain the corresponding construction
above a positively biased order. This would contradict (3)–(4)
of the [vertex prices note](evidence/NOTE_2026-12-14_VERTEX_PRICES.md)
for sufficiently large fixed bias. A gain in a fixed bound alone
does not yield either comparison.

**Weighted code, 15 December.** The [weighted cut code comparison](evidence/NOTE_2026-12-15_WEIGHTED_CUT_CODE.md)
uses one site per edge and two anchors shared by all sites. A single
ratio now includes the minimum over complete signings. The ordinary
abelian code tensor is invariant under translating the code, so the
weights matter. In (4) the order change is exact, including the joining
edge. An estimate at the scale of the [price comparison](evidence/NOTE_2026-12-14_VERTEX_PRICES.md)
would have to control the two complementary supports. The two-row
cost need not be the product of separate minima even when the joining
edge is removed. [15 tests](evidence/weighted_cut_code_20261215/result.json)
on [these inputs](evidence/weighted_cut_code_20261215/inputs.json).

**Tensor prices, 15 December.** [Fixed-order identities and explicit routing](evidence/NOTE_2026-12-15_TENSOR_PRICES.md)
give a comparison within $n\log_2 3$ bits on any power for a prescribed
signing. The [finite checks](evidence/tensor_prices_20261215/result.json)
use [these inputs](evidence/tensor_prices_20261215/inputs.json).
The wire-only version uses curvature from the November preprint.
The direct-sum version uses integer routing. Neither interchanges
the minimum over signings and the maximum over cuts. A new step
must connect independent choices at different numbers of sites.

**Deletion with the spin reoptimized.** The [vertex-price argument, §§2–5](evidence/NOTE_2026-12-14_VERTEX_PRICES.md)
at `806b2de` reduces a possible gap to two sequences of supported
orders. At the negative bias it suffices to find a deletion saving
$3/4-O(1/\log^2 n)$ of the hidden saving at one allowed block size.
The positive bias gives the alternative of (9) for whole replacement
rows. Quantifiers matter. The two biased orders can differ and one
replacement must work simultaneously against every remaining spin.
See the [finite comparisons](evidence/vertex_prices_20261214/result.json).

**Exact pressure minimum, 14 December.** [The walk note, §4](evidence/NOTE_2026-12-14_WALK_RESTRICTIONS.md#4-the-remaining-pressure-test-on-exact-minimizers)
uses a fixed raw inverse temperature on each window. Under
oscillation, (12) forces the deletion cost to be small on every
row at certain exact minima. The [September row comparison](evidence/NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md)
and [entropy identity](evidence/NOTE_2026-09-05_QUARTIC_PROFILE_ROW_RESET.md)
alone do not preclude that. A next step must use the choice of
the vertex or a property specific to exact optimization.

## What to reuse or put aside

| Attempt | What was obtained | What would change the conclusion |
| --- | --- | --- |
| Direct covariance bound on the symmetric pressure | In the [two-spin argument](evidence/NOTE_2026-12-15_FLIP_SCORES.md), (5) only controls a weighted mean. The less likely phase may evade the estimate. The half-product pressure alone approximates half the energy range. | Section 5 uses an additional warm half-product term. The cold affinity alone may be very small. Applying (8) to that law would need its own lower bound in both phases. |
| First sending split, 15 December | [New entropy calculation](evidence/NOTE_2026-12-15_FIRST_SPLIT.md) gives the draft $H<0.49978$, improving 0.499886 by 0.000106. [273 terminal boxes](evidence/first_split_20261215/result.json) and [14 checks](evidence/first_split_20261215/tests.json). | A construction linked to a near-minimizing input or a matching floor. Further parameter tuning has no known implication for convergence. |
| Alternative wiring, 15 December | A four-coordinate orthogonal split with three nonzero entries per row keeps full sign inputs active. The direct replacement leaves missing edges. Splitting group offsets into digits can interleave pooling with splitting, but no sufficient quantitative cost was obtained. These were exploratory ideas, excluded from the bound. | A complete signing and a lower bound on the extra cost for *all* input types. |
| External tensor and spin-glass papers, 15 December | [The manuscript map](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/CONTENTS.md) lists 748 manuscripts. Families 379 and 382 informed the two tensor notes. Family 222 suggested restoring a pair. Family 234 assumes Haar eigenvectors. Family 076 rounds coefficients after constructing low-defect waves with disjoint intervals on a circle. | No independent-pattern or random-eigenvector premise follows from optimization. Applying the wave construction would need a corresponding low-defect signing with control over the Boolean cube. |
| Direct sum of all signings | Each flattening sees all the summands. Taking the minimum separately per spin would also reverse the order of play. | [Weighted code (1)](evidence/NOTE_2026-12-15_WEIGHTED_CUT_CODE.md) resolves the quantifiers by putting the signing into the cut, with the sum over spins only. |
| Multiplying one-row costs | The two-vertex base in [§3](evidence/NOTE_2026-12-15_WEIGHTED_CUT_CODE.md#3-two-restored-vertices) has strictly negative covariance for the optimal two rows without a joining edge. | Use the actual law at the minimizing base, keeping both complementary supports. |
| Average deletion near the minimum | [Counterexample (9)](evidence/NOTE_2026-12-14_WALK_RESTRICTIONS.md#3-what-this-rules-out-for-deleting-one-vertex) for complete signings, including the actual Gibbs law. The arbitrary-cavity example from September is unnecessary. | Best vertex or exact minimizer. A universal average bound on near-minimizers is false. |
| Uniform draws from a host | [Random subset bound (4)](evidence/NOTE_2026-12-16_MASKED_FIELDS.md#3-an-exponential-lower-tail) covers all hosts for the absolute score. The [walk estimate (1)–(8)](evidence/NOTE_2026-12-14_WALK_RESTRICTIONS.md) retains an explicit finite exponent at small densities. [13 checks](evidence/walk_restrictions_20261214/result.json) on [hashed inputs](evidence/walk_restrictions_20261214/inputs.json). The first harness used a float for an empty walk. The corrected one is rational throughout. | Use signs to select exceptional sets, or address a larger retained fraction. Subexponentially many uniform draws cannot evade the bound through $0.763N$. |
| Fixed sign, centered Gaussian test, `5051c31` | [Two-root expansion and exact optimization at a fixed mean](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md). The deletion gain has order $t^{3/2}$ for $t=o(n)$. | A bound for the interaction of retained and deleted spins on the larger scale $t\sqrt n$. Improving the fixed coefficient alone cannot supply this. |
| Two-coordinate score, `5051c31` | [Rational lower endpoint above 0.45522345](evidence/centered_fields_20261214/result.json) on [these inputs](evidence/centered_fields_20261214/inputs.json). [Draft and upstream credit](evidence/NOTE_2026-12-14_TERMINAL_REGION.md). | Independent review of the signed expansion and analytic inequalities. The exploratory GPU value near 0.4578 used noncumulative probabilities and is discarded. The corrected finite grid did not reach the analytic bound. |
| Menus of whole rows, `578525c` | [Signed disagreement](evidence/NOTE_2026-12-14_SIGNED_DISAGREEMENTS.md) reduces the extension cost to a constant times $n\sqrt t$. | Use each spin's deficit to change the order of the cost. The old worst-case estimate is too large. |
| Replication, `392aa9c` and `9871fd0` | [Prescribing the copied action](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md) succeeds on selected sources. Section 6 rules out the separated variance charge for transferring arbitrary near-minima. | Joint control of the energy of cell means and the residual on the same spin, or a different lift. |
| Affine copies, `79f4f64` | [Exact allocation at subpolynomial width](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md). Even width one can exceed the old maximum. | Control both the allocation and the energy of many individually small coefficients in (8) near $L$. |
| Directed shuffles, `d984a8c` | [Draft upper endpoint below 0.499886](evidence/NOTE_2026-12-14_DIRECTED_SHUFFLES.md). | Relate the construction to arbitrary sources approaching $L$. A new upper constant alone does not compare orders. |
| Critical pressure and disorder averaging | [The common-temperature estimates](evidence/NOTE_2026-09-02_THERMODYNAMIC_INTERPOLATION_GATE.md) leave an extensive gap. [The exact balanced interpolation, (19)](evidence/NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md) retains a signed imbalance. | Control the imbalance at the actual minimum or the exponentially weighted disorder law. The 14 December inverse-partition attempt leaves an edge-removal correction. An interpolation allowing repeated edges also permits cancellations forbidden in the complete signing. No comparison with the required model was obtained. |

## Last major checkpoint

The family 386 comparisons and finite certificates were published at
`025aa90b0e5c4c2ba5656a17e2bfc0796c10ab6d`. The [verification record](docs/audit/README.md#last-research-backup)
gives the backup path, digests and coverage. The December 20 pause
`8f1dc094124fed8b7465b54a23dc60452ed923d7` added only a handoff.
The [two-temperature estimate](docs/audit/benchmarks.md#two-temperatures-and-the-duplicate-calculation)
remains open. No new saving follows from successive-row accounting.

## December 17 pressure checkpoint

The small-coupling pressure limit and the planar formula were published at
`4c8475cc50cf8c8e295d264e5f13e4e1682cb7c2`. The full working tree and
both Git metadata archives compared with the source, the
16-ref history bundle verified and every checksum passed.
The snapshot for this SHA is on `/dev/sda2` at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261217T000827Z-4c8475cc50cf-real-pressure-limit.l3qM6F`.
The SHA-256 digests of `SHA256SUMS` and `receipt.json` are
`1a758301542fa72580a22301c85a6c625c1ad49b0d749e59d39782a9ec00db8f` and
`4ab3097b23926776164b594ae22890afa22cc1d17a2e43e90cb1684c66e7e23b`.

## December 16 sparse sample checkpoint

The [sparse sample draft](evidence/NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md)
and handoff were pushed and verified on `main` at
`4d27fb63824a381ff2a490fe7639c75d73383181`. The full working tree and
both Git metadata archives compared with the source, the
16-ref history bundle verified and every checksum passed.
The snapshot for this SHA is on `/dev/sda2` at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261216T174953Z-4d27fb63824a-sparse-sample-universality.3mSUgh`.
The SHA-256 digests of `SHA256SUMS` and `receipt.json` are
`ebc71d3bdc6b5239e3f18dcf7b51872eac3919555f849f5559951e32244b0859` and
`e8d73ce08cc2e1c0d5a49c63b8f07dffcaa95a3c264620957223b4375a9ae8ef`.

## December 16 row comparison checkpoint

The [cut comparison](evidence/NOTE_2026-12-16_CUT_COMPARISON.md),
[marked deletion certificate](evidence/marked_row_20261216/) and
[row remainder](evidence/NOTE_2026-12-16_ROW_REMAINDER.md)
were pushed and the remote verified through
`45226db7b51d391c0e7ee1d5bb7975270166c9e0`. The full working tree and
both Git metadata archives compared with the source, the
16-ref history bundle verified and every checksum passed.
The snapshot for this SHA is on `/dev/sda2` at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261216T160848Z-45226db7b51d-cut-comparison-marked-game-and-row-remainder.tIywmg`.
The SHA-256 digests of `SHA256SUMS` and `receipt.json` are
`0fed6a43557ae9dd36d38522690d1a93b5dbda901ce16165a71bdb0b46fd7145` and
`3ea9c81d25ba916ec58a3cd7ea38bc0065fcc36e699549b82077c705d6e95539`.

## December 16 two-round game checkpoint

The [two-round game series](evidence/early_flips_20261216/) and
the protected-edge draft reached `main` at
`c9f1d07745ffc1edb7eec9a0a574781d11cd6fee`. All 76 reports
replayed from compact data, and all 12 figure coordinates and
labels match the exact law. The [record above](#live-comparison)
includes public hashes and the next comparison. The complete
worktree, including 76 local raw files and earlier pilot arrays,
and both Git metadata archives were verified against the sources.
The all-ref bundle verified with 16 refs. The backup covers this
SHA on `/dev/sda2` at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261216T053526Z-c9f1d07745ff-two-round-games-and-protected-comparison.6sXEth`.
The SHA-256 digests of `SHA256SUMS` and `receipt.json` are
`6fdda660d807be8f5290f1ccca486a8ace4fa26ca4dc6b7fdccb1cdfe3ae700e` and
`7e085f0f81891cd8bd8a5b602d61f2d9dc97b4594a0d7fa8e3116c8ee281d475`.

## December 16 first game checkpoint

The [game experiments](evidence/deletion_game_20261215/) and the
initial drafts on contenders reached `main` at
`753e05f900129f8fb476510b50fb18d4d8e24a16`. The [log above](#live-comparison)
records the public data and check hashes. All 46 plotted data
markers agree with the exact and sampled tables. The full worktree
including 36 local pilot arrays and both Git metadata archives were
compared against the sources. The all-ref bundle verified with 16
refs. The backup covers the above SHA on `/dev/sda2` at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261216T032015Z-753e05f90012-deletion-game-bank-and-spin-agreement.zRbf6q`.
The SHA-256 digests of `SHA256SUMS` and `receipt.json` are
`b22e21c3542004bec10054c38f6d8260268b2560c1d6b6d97f5eedd84b8ab410` and
`dd71cd9fe89eec39308f2811529ca9cd98c4b06030d3eafb63d4d562d0e59d59`.
The pricing argument and its checks came after this backup. The
remaining target is a fixed survivor with the required expected
saving at an exact noisy minimum.

## December 15 extension checkpoint

The two extension drafts and the [one-page map](GOAL.md) reached
`main` through `d2dedc927bc247b4b9e1ac8cb04ee687a101798d`.
The two [log entries](#live-comparison) include the input and result
hashes from 51 and 47 focused checks on Soulkiller. The outstanding
comparison is the normalized saving after reoptimizing the spins.
The full worktree and Git archives were compared against their
sources and the bundle verified for all 16 refs, including the three
worktree heads. The snapshot covers the above SHA on `/dev/sda2` at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261215T222040Z-d2dedc927bc2-fair-extensions-and-old-edge-flips.R9HFQm`.
The SHA-256 digests of `SHA256SUMS` and `receipt.json` are
`14fb340f4da15516573a51a9c2d4ea06559f02d96919e5fd6370f77f1e399467` and
`08eb51d6db8a6260b3dc8e6fb56b024c5842a1b0d560834ac44ff2f515557e72`.
This receipt entry was added after verification.

## Earlier major checkpoint

The [extension](evidence/NOTE_2026-12-15_NOISY_EXTENSION.md),
[spin agreement](evidence/NOTE_2026-12-15_SPIN_AGREEMENT.md) and
[entropy](evidence/NOTE_2026-12-15_NOISY_ENTROPY.md) drafts were
pushed to `main` through `9d8124be53379083643f1cffc00fce27f5aa7765`.
The five entries above for this session include the input and result
hashes. On Soulkiller the five focused runs passed 28, 14, 37, 28 and
36 checks in chronological order, 143 in total. These finite checks
leave the asymptotic estimates for independent proof review.

The verified snapshot of that research commit covers the full
worktree and Git directories. The bundle includes all 13 named refs
and the three worktree heads. The snapshot is on `/dev/sda2` at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261215T170949Z-9d8124be5337-noisy-square-root-extension-and-spin-agreement.iITbLL`.
The SHA-256 digests of `SHA256SUMS` and `receipt.json` are
`8294bd1cf65fc2784b1ab4220d9f3fa3f2355bfff4aa0f1f9c7c0320e06a41ec` and
`41c1151ba19f9367900d2915c527da907851b9436eda2153c6a2d299dfcb903c`.
This handoff and receipt entry were added after the snapshot.

## Earlier major checkpoint

The [cross-block proof](evidence/NOTE_2026-12-15_ITERATED_LOWER_TAIL.md),
[illustrated paper](paper/quadratic-minimax.pdf) and [writeup](paper/README.md)
are together on `main` at `6bcc51f53c6309dcbdd4837e7f587ad61caeead9`.
The full worktree, Git directories, all-ref bundle and checksums
were verified on `/dev/sda2` at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261215T150757Z-6bcc51f53c63-cross-block-theorem-and-research-paper.NPhIXh`.
The SHA-256 digests of `SHA256SUMS` and `receipt.json` are
`20bd9e2813ad6bb7efddbda26b58e2f86a60e07d0c4c50c619f812436ce31ee1` and
`31511c9f115aa98b13f3e4ef8d306954a964fe1856c642c510398baab32e74c7`. The paper
and test hashes are in the entries above. The joint edit required by
equation (13) on page 14 remains the proposed next comparison.

## Earlier major checkpoint

The [quadratic Bernoulli lower tail](evidence/NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md)
and [README figure](docs/figures/random-completion.svg) were pushed
to `main` at `0bf4d3ae1ac8b50541b28765868fe470943d9afd`. The input and
result hashes are in the entry above. The verified full snapshot at
that HEAD includes the Git directories, all-ref bundle and complete
worktree on `/dev/sda2` at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261215T142852Z-0bf4d3ae1ac8-quadratic-bernoulli-lower-tail.zU68oO`.
The SHA-256 digests of `SHA256SUMS` and `receipt.json` are
`ccfcae3792a72895c12ebc5c4e1fb47a86473e66c47976d845f2f7dcf8f20f4b` and
`ba4482819b2d5bde6c9cf2caf74bf4e013cfb1d005b6da6603eec09e652ee49e`.

## Earlier major checkpoint

The 15 December proof of the spectral bound and joint deletion test
was pushed to `main` at `f2c1d2ae4c3a418a84a9840e659e03882ddc78fa`.
The [input manifest](evidence/flip_scores_20261215/inputs.json) and
[19 passing checks](evidence/flip_scores_20261215/result.json) have SHA-256 digests
`5ace1ffcd03a853b898178983ab109788980718eb49c8a6cbbdc75bbda2e1ca5` and
`cb5bea795c02e760de71178e1f74591eab6062be5f6f9508b3ab87647d90118d`.
The full worktree, Git directories, all-ref bundle and checksums were verified at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261215T041223Z-f2c1d2ae4c3a-flip-score-spectral-bound.v99oPr`.
The SHA-256 digest of `SHA256SUMS` is
`91e8ed360ffd89490f0b70666f69b8b4a536f23b6c9daef5f34113be4ed95e30`.

## Earlier major checkpoint

The 14 December fixed-orientation and terminal-region draft was pushed to
`main` at `5051c31943ac4f6d3deb034cc7336ca9a5977545`.
All 13 finite tests and the separate rational enclosure passed.
The input manifest and result have respective SHA-256 digests
`00490a32609d604f897828915599f432951a1a5ff1aab1060410f8eebee47c19` and
`edca8e9fbc5f2f172a4a8ede1382dc6fadffb27bdef5087cbc51825010bc12b5`.
The full archive, Git metadata, bundle and checksums were verified at
`/mnt/storage/backups/codex/quadratic-minmax-limit-2212b99a4c24/20261214T225012Z-5051c31943ac-centered-fields-4552.wKeZza`.
The SHA-256 digest of `SHA256SUMS` is
`f386901a97ea2b7255fe36a19735423d93adaeb848fe7fbe409d51ff279987b0`.
