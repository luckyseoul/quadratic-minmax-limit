# Quadratic minimax limit

**Does the sequence $\alpha_n$ converge as $n$ grows?** This is
[MathOverflow question 413935](https://mathoverflow.net/questions/413935).
The key difficulty is comparing the best scores at different orders.

**[Research audit · 21 December](AUDIT.md)** · [Proof benchmarks](docs/audit/benchmarks.md) · [Results by route](docs/audit/routes.md) · [Work index (Excel)](docs/audit/work-index.xlsx)

**Status — OPEN, research paused.** The bounds locate all possible
limiting scores. To prove convergence it suffices to show that the
largest possible drop between any two sufficiently late normalized
minima tends to zero. The audit separates that requirement from the
optional strategies below.

**After the audit, 21 December.** A [new proof draft](evidence/NOTE_2026-12-21_REPAIR_COST.md)
shows that deleting uniformly from $2n$ to $n$ while returning to an
optimum requires at least $\eta n^2$ edge changes with high probability,
for some fixed $\eta>0$. This measures how much the signings must change.
Their optimal scores could still be close. [Current handoff](HANDOFF.md)

**[One-page proof map](GOAL.md)** · [Paper (PDF)](paper/quadratic-minimax.pdf) · [Short writeup](paper/) · [LaTeX](paper/quadratic-minimax.tex)

The December 15 paper collects the bounds, proves a new estimate for
random extensions, and explains the case for trying one carefully chosen
deletion. It is a research draft. Convergence and the value of a
possible limit are separate questions.

Give every edge of the complete graph on $n$ vertices a sign $A_{ij}$.
Someone who sees those signs then assigns a spin $x_i=\pm1$ to each
vertex to make the absolute score as large as possible. How small can
you make that worst case?

For a fixed signing, the score and its largest magnitude are

$$
Q_A(x)=\sum_{i\lt j} A_{ij}x_ix_j,\qquad \Phi(A)=\max_x |Q_A(x)|.
$$

Minimize over signings and divide by $n^{3/2}$ to get the sequence

$$
m_n=\min_A \Phi(A),\qquad \alpha_n=\frac{m_n}{n^{3/2}}.
$$

**The question that guides the search.** Can we remove a vertex and
keep three quarters of the average saving after the player chooses
again? [See the move on five vertices](#what-would-prove-convergence)
or [read the precise test and its limits](GOAL.md#one-deletion-that-would-suffice).

[Reviewed results](CORE.md) · [Current status](STATUS.md) · [Research log](RESEARCH_LOG.md) · [Research archive](ARTIFACTS.md)

**December 29 research draft.** Keep the designer's exact minimum.
Give the player's spin assignments more weight when they score
well, using an exponential average. A [new comparison](evidence/NOTE_2026-12-29_HARD_PRESSURE.md)
gives a common limiting curve for this game for all sufficiently
small weights. It also compares equal blocks as the edges between
them are turned on. The original game needs very large weights,
where this curve cannot stay correct if the draft upper bound holds.

**December 17 research draft.** Replace the player's maximum and
the designer's minimum by exponential averages. For a small fixed
weight on the spin score, [the resulting pressure has an explicit
limit](evidence/small_c_pressure_20261217/). A second calculation,
counting graphs drawn on a sphere, gives the same formula. At
large weight the formula grows too slowly to track the original
game. The proof guide explains where each argument applies.

## A game on five vertices

Give the five outer edges sign $+1$ and the diagonals sign $-1$.
An edge changes sign in the sum exactly when its endpoints have opposite
spins. Follow the assignments clockwise from the top.

![For the signed five-cycle, spins + + − − − give seven positive and three negative terms. Ten assignments score −4, twelve score 0 and ten score +4.](docs/figures/five-vertices.svg)

The middle drawing gives $Q=4$. The tally on the right checks every
spin choice for **this signing**, giving $\Phi(A)=4$.

**Could any signing do better?** With independent fair spins, the
average of $Q^2$ is 10 for every signing. Each of the ten squared
terms contributes one, and the cross terms average to zero. Some
integer score must therefore have magnitude at least $\sqrt{10}$,
hence at least 4. This proves [the minimum at order five](CORE.md#2-restriction-and-padding)
is $m_5=4$, so $\alpha_5=4/(5\sqrt{5})$.

## What the bounds say

Let $L=\liminf_n\alpha_n$ and $H=\limsup_n\alpha_n$. Convergence means
**$L=H$**. Both endpoints lie in the reviewed interval below. The second
row shows where both would lie if the December drafts pass review.
A hollow circle excludes the endpoint and a filled circle includes it.

![On the same scale, the reviewed outer interval extends from above 0.325853… through 0.5. The proposed interval is strictly between 0.455319 and 0.49978.](docs/figures/bounds.svg)

**Reviewed.** [CORE §§4–6](CORE.md#4-a-uniform-gaussian-lower-bound)
gives $B_\infty\le L\le H\le1/2$. The plot uses the explicit, slightly
weaker reference $B_{\mathrm{tilt}}=0.3258530333538241\ldots$.
The [infinite hierarchy](evidence/NOTE_2026-09-24_TIE_RESOLVED_INFINITE_LADDER.md)
defines $B_\infty$ as a supremum. It gives $B_2\approx 0.3258669876$
at two steps, and $B_\infty\gt B_2$.

**Pending independent review.** The [two-block lower bound](evidence/centered_prices_20261229/README.md)
and [first split upper bound](evidence/NOTE_2026-12-15_FIRST_SPLIT.md)
give $0.455319\lt L\le H\lt 0.49978$. The finite checks verify parts of
each argument. The passages to arbitrarily large orders still need review.

## What would prove convergence

### How much can we save by removing vertices?

Return to the five-vertex game. Delete vertex 4, at the lower left.
All four terms that disappear were positive. Keep the other spins
fixed and the score falls from 4 to 0. Now let the player choose again.

![On the signed five-cycle, removing vertex 4 drops the score from 4 to 0. Flipping spins 2 and 5 brings it back to 4.](docs/figures/deletion.svg)

The player recovers all four points. Of the 16 remaining assignments,
two score $+4$ and two score $-4$. The **maximum stays at 4**.
This is the obstacle to estimating the saving from a single maximizing
assignment.

How much would we need to save? Choose a maximizing assignment and
the overall sign that makes its score positive. Holding both fixed,
deleting a uniformly random vertex costs $2\Phi(A)/n$ points on average.
Each edge disappears at either of its two endpoints.

At $s=n$, the slope of the curve $s\mapsto\Phi(A)(s/n)^{3/2}$
is $3\Phi(A)/(2n)$. That is **three quarters** of the average loss
above. We want to save nearly this much per deleted vertex after the
player chooses again. The [average can fall short](evidence/NOTE_2026-12-14_WALK_RESTRICTIONS.md#3-what-this-rules-out-for-deleting-one-vertex)
even close to the optimum. The proposed test needs one good choice.

The following estimate would suffice for fixed constants $C,c\ge0$.

$$
\frac{\Phi(A)-\Phi(B)}{t}
\ge \frac{3\Phi(A)}{2n}-\frac{C\sqrt n}{(\log n)^2}.
$$

At every sufficiently large order take one minimizer $A$ of the
[penalized score](evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost).
Find one set of $1\le t\le n/2$ vertices to remove and change at most
$ct\sqrt n$ surviving edge signs to obtain $B$. The same $B$ must
work against all spins. **Finding such a deletion and edit is open.**
[The paper](paper/quadratic-minimax.pdf) explains the logarithmic error
and why this comparison would suffice. It would establish existence
without giving the value.

### Can we build up from a good order instead?

Another sufficient approach starts with orders $n$ along a sequence where
$\alpha_n$ approaches $L$. For each such $n$, build signings on **every
sufficiently large multiple** $dn$ whose normalized scores are at most
$\alpha_n+\varepsilon_n$. The same error must work for all those $d$,
and $\varepsilon_n$ must tend to zero along the chosen sequence.

![The open step is to extend a low score to all large multiples of n. For a target N between multiples, restriction from the next multiple is already proved.](docs/figures/transfer.svg)

For a target order $N$, choose the first multiple $M$ of $n$ at or
above $N$. Deleting $M-N$ vertices cannot increase the unnormalized
maximum. For fixed $n$, the factor $(M/N)^{3/2}$ tends to one. Thus
$H\le\alpha_n+\varepsilon_n$, and letting $n$ grow would give $H\le L$.
See [the restriction proof](CORE.md#5-transfer-along-ratio-dense-subsequences)
and [the missing construction](HANDOFF.md).

### What if the old edges have a little noise?

Take an optimal signing and flip each edge independently with
probability $0\lt q\le1/2$. Call the result $B$. Then add a vertex
with independent fair incident signs to obtain $B^+$. The drafts on
[row cost](evidence/NOTE_2026-12-15_EDGE_ROW_COMPARISON.md) and
[initial noise](evidence/NOTE_2026-12-15_NOISY_EXTENSION.md) give

$$
  \mathbb E[\Phi(B^+)-\Phi(B)]=O(\sqrt{n/q}),\qquad
  0\le\frac{\mathbb E\Phi(B)}{n^{3/2}}-\alpha_n\le4\sqrt q .
$$

The first estimate works even if we start from an arbitrary signing.
It compares the new row with random changes on old edges. At each
orientation, adding a fair sign times two to an edge increases the
expected maximum only if two spin vectors less than four points
below the maximum have different products on that edge.
This gives the square-root scale at each fixed noise level. The
coefficient and the cost of the initial flips still prevent the
desired comparison for the original minima.

Going in the other direction, the [cut comparison draft](evidence/NOTE_2026-12-16_CUT_COMPARISON.md)
moves randomness from a deleted row to the remaining edges.
We can then put the original row back without flips. Its score
against a spin $x$ is the absolute value of the row's dot product
with $x$. How much can the player earn from this row while
keeping most of the score on the smaller board? Section 5 gives
a sufficient target.

In the [order-ten calculation](evidence/marked_row_20261216/) we kept track of
which row was coming back. At $1/16$ in the modified game the row
earns $2.868$ with its noise and $1.987$ when fully cleaned. Even
partial transfers make the margin worse. The calculation measures
how much the comparison loses at this order.

The [remainder draft](evidence/NOTE_2026-12-16_ROW_REMAINDER.md#6-what-this-rules-out)
shows why the loss matters as the order grows. In the modified
one-row game, moving any fixed positive fraction discards a gain
of order $\sqrt n$. The proposed uniform target for that move
is therefore too strong. The direct deletion test above still
allows keeping all the noise on the row.

A [different comparison](evidence/NOTE_2026-12-16_FOLDED_TRANSFER.md#1-a-table-of-rewards)
keeps a table with one entry per surviving spin. Each entry is
the mean absolute field from the deleted row under Gaussian noise.
The player gets to choose from this table after seeing the
smaller board, even as half of that row variance is transferred
to the smaller board. For actual sign flips the comparison has
a [controlled error](evidence/NOTE_2026-12-16_FOLDED_TRANSFER.md#4-a-block-and-actual-reversals).
The table's smallest possible entry alone is too small to finish.

[Seeing the actual rows](evidence/NOTE_2026-12-16_GAIN_FROM_OBSERVING_ROWS.md#1-the-value-of-the-information)
still gives the player an advantage over the entire table and
the extra noise together. At a fixed positive amount of row
noise this missing advantage matters even for a growing block.
A proof along this route would need to retain it.

### What happened when we played the game?

Start with the signing that minimizes the expected score at order ten
when each edge flips with probability $1/16$. Choose a vertex to remove
and any surviving signs to change **before** the flips. In this example
the target saving is 2.646 points, taking the slope with no error term.

![One path initially loses ground and reaches a saving of 2.752 at four edits. The best pair saves 2.591 but no shortest successful repair contains that pair.](docs/figures/deletion-game.svg)

Every first edit makes the result worse. For each deletion, exactly
ten four-edge repairs reach the target, and none uses the best pair.
The [exhaustive calculation](evidence/deletion_game_20261215/README.md#an-exact-four-edit-barrier)
also gives an interval of flip rates where four edits are necessary.
This rules out relying on improving moves in this example.

On larger boards the **timing** of the choice matters. Take one
stored signing at each order from 15 to 32. At flip rate $1/64$,
choose a vertex on training games and keep it fixed for new games.
Compare that with choosing the best vertex after seeing each flip pattern.

![On eighteen stored boards the fixed choice clears the sample target eight times. Choosing in hindsight clears it eighteen times.](docs/figures/deletion-choice.svg)

Only the fixed choice gives a direct comparison of expected scores
on two templates. The [sampled games](evidence/deletion_game_20261215/README.md#how-much-hindsight-buys)
also show [when the player recovers points](evidence/NOTE_2026-12-16_ROW_SWITCHES.md)
as a vertex is removed. The larger signings are examples. The
[proof map](GOAL.md) explains why exact optimization matters.

We can give the player a partial view. Flip each edge in two
independent rounds with the same final rate $q$ as before. Choose
the vertex **between** rounds. At order ten and $q=1/16$, a first
rate of $q/10$ misses the target by 0.026 points. A first rate of
$q/4$ clears it by 0.225.

![Exact order-ten saving above or below target. At rate 1/16 the first tested success is at one quarter. At 1/64 only full hindsight succeeds among the six choices.](docs/figures/deletion-preview.svg)

The [two-round games](evidence/early_flips_20261216/) show how well
the prices of individual sign changes predict a good choice at larger
orders. A [proof draft](evidence/NOTE_2026-12-16_EARLY_FLIPS.md#4-which-comparisons-the-bound-permits)
bounds the advantage of a sufficiently early choice. Applying it
still requires enough saving at a minimizing signing.

## How rare are good signings?

### Can we keep a random part of a good board?

Start with any signed board of size $N$. Keep a uniformly chosen
set of $t$ vertices and all the signs between them. How likely is
the smaller board to score at most $t^{3/2}/2$ against its best player?

The [December 16 draft](evidence/NOTE_2026-12-16_MASKED_FIELDS.md)
gives a probability at most $\exp(-ct)$ for some $c>0$ whenever
$t\le0.763N$ and $t$ is sufficiently large. Even trying a polynomial
number of uniform samples in $t$ then has vanishing chance of success.
The player uses the information about which vertices survived to
choose the spins. A designer could still exploit the signs to
select an unusual set, or delete just one carefully chosen vertex.

For a board with bounded normalized score, a [second draft](evidence/NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md)
goes further when $t$ grows and $t/N$ tends to zero. The best
player gets the same limiting normalized score on a typical
sample as on a board of independent fair signs. This happens
even when the original board minimizes the score. The small
block alone contributes on the scale $t^{3/2}$. Comparing
nearby orders calls for a gain on the larger scale $t\sqrt N$,
so the edges connecting the two parts still matter.

### Can we choose both halves to offset the random edges?

Split $2m$ vertices into equal halves. Draw just the $m^2$ signs $B$
between them independently and uniformly. Choose the two internal
signings $A,D$ **after** seeing $B$. Can those choices keep the
normalized score at or below $1/2$?

For spins $x,y$ in the two halves, put $I=Q_A(x)+Q_D(y)$ and
$C=x^TBy$. The player can reverse the second half.

![The upper and lower off-diagonal blocks are B and its transpose. Reversing y preserves I and negates C, so the larger absolute score is the sum of their magnitudes.](docs/figures/cross-block.svg)

The player can always get at least $\max_{x,y}x^TBy$. To meet the
target, this maximum must be at most $\sqrt{2}\,m^{3/2}$. The
[December 15 proof draft](evidence/NOTE_2026-12-15_ITERATED_LOWER_TAIL.md)
bounds the probability of that event by $\exp(-c m^2)$ for some
$c\gt0$ and all sufficiently large $m$. It even works with any fixed
coefficient below $2K$, where $K\gt0.76275$.

The [December 29 draft](evidence/NOTE_2026-12-29_RANDOM_PRESSURE.md#6-implications-and-boundaries)
reaches every coefficient below $2P_*$, where $P_*$ is the limiting
normalized maximum on a random complete graph. It uses a
[rule for revealing spins](evidence/NOTE_2026-12-29_STOPPED_SPINS.md)
and a theorem about the ordinary Gaussian spin glass. This is a
statement about random blocks. A designer is free to choose a very
unusual $B$.

### When we can give an explicit exponent

Let $P$ be the chance of getting $\Phi(A)\le n^{3/2}/2$ when each
free edge gets an independent fair sign. On the right below, choose
the signs among the first $\lfloor n/2\rfloor$ vertices however you
like, even using the best signing at that smaller order.

![Upper bounds on P for large n. All edges random gives exp of minus n squared over 750. Fixing the first half gives exp of minus n squared over 30000.](docs/figures/random-completion.svg)

The [December 15 proof draft](evidence/NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md)
uses random spins built from paths. It shows that getting a low
maximum costs a positive fraction of the randomness in the edge signs.
This rules out finding a good extension by trying even
$\exp(o(n^2))$ uniform completions with appreciable success probability.
The bounds await independent review.

### How could a rare event decide convergence?

Count the labeled signings with $\Phi(A)\le t n^{3/2}$. The
[counting argument](evidence/NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md)
shows that even a single signing strictly below the threshold by a
fixed margin gives exponentially many nearby examples.

![If L is smaller than H, a fixed threshold strictly between them admits exponentially many signings at infinitely many orders and none at infinitely many others. Below L the count is eventually zero and above H it is eventually exponential.](docs/figures/counting.svg)

There are $2^{\binom n2}$ signings in total. An exponentially small
fraction can still contain exponentially many examples. Ruling out
the middle column would prove convergence. A probability upper bound
alone allows both outcomes in that column.

## Inside the December bounds

### Lower bound · when a second coordinate changes the spin

The lower bound needs a way to find a high-scoring spin assignment
against **every** signing. Start with the
[Gaussian test of Rob Sneiderman with Astra 6.3](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/terminal_flip.tex).
The first coordinate $G$ sets a threshold. Draw a seed uniformly
between $-1$ and $1$. Choose spin $+1$ if the seed is below the
threshold and $-1$ if it is above. A second coordinate $W$ can
override this decision in two small regions.

![The original threshold rises from minus one to plus one. In the upper rectangle the new rule always chooses plus, and in the reflected rectangle it always chooses minus. Everywhere else it keeps the threshold rule.](docs/figures/terminal-region.svg)

Our [decision rule](evidence/NOTE_2026-12-14_TERMINAL_REGION.md)
uses the rectangles shown. Averaging over the seed gives an explicit
cost for changing the decision. The [integer calculation](evidence/centered_fields_20261214/result.json)
puts the resulting score above $0.4552$. The
[graph argument](evidence/NOTE_2026-12-14_CENTERED_FIELDS.md)
explains how that score gives a bound at large orders and how signed
triangles affect the two possible orientations.

The [newer calculation](evidence/NOTE_2026-12-29_CENTERED_PRICES.md)
uses a separate threshold in each cell of a 56 by 56 table. It also
changes how the player uses the information available before each
decision. [Integer bounds](evidence/centered_prices_20261229/result.json)
give a score above $0.455319$ and show that this whole class of
centered tests scores below $0.463265$ before the triangle correction.
The latter number limits the method. Other plays can score higher.

### Earlier lower bound · from real values to signs

The earlier argument uses a martingale, a random
process whose next value has conditional mean equal to its current
value. The plot tracks two probabilities in the
[auxiliary probability table](evidence/martingale_grid_20261214/tails.txt)
before smoothing. Time here counts steps in that table, independent
of the number of graph vertices.

![At step 240, 69.2 percent of the auxiliary grid mass has absolute value above one half. At step 420, 94.1 percent is at the two endpoints. All mass is at the endpoints at step 480.](docs/figures/martingale.svg)

The [integer check](evidence/martingale_grid_20261214/result.json)
certifies an integral above $0.4153$. [The proof](evidence/NOTE_2026-12-14_MARTINGALE_GRID.md)
explains how to turn that integral into a lower bound by correlating
the random choices at different vertices.

### Upper bound · sending and receiving in pairs

The upper bound needs one signing that works against **every** spin
assignment at each large order. Pair the vertices. Equal spins have
nonzero sum and zero difference, so the pair sends. Opposite spins
have zero sum and nonzero difference, so the pair receives.

![In a five-group example, group A sends pieces to B and C and mixes incoming pieces from D and E. The pair’s spin choices determine which role is active.](docs/figures/directed-shuffle.svg)

The example uses five groups for readability. The [updated proof](evidence/NOTE_2026-12-15_FIRST_SPLIT.md)
uses 1,025. Knowing who sends determines who receives. The
[directed shuffle](evidence/NOTE_2026-12-14_DIRECTED_SHUFFLES.md)
uses that information to bound the contribution from edges within
a group. Keeping track of the first split also tells us how often
two sending symbols agree, disagree or vanish. The [integer check](evidence/first_split_20261215/result.json)
covers all these frequencies.
This construction chooses the signing from scratch. It gives no
guarantee of matching a score near $L$.

### Comparing orders · overlapping copies

The [affine lift](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md) starts
with an existing signing. Each old vertex becomes a group called a
*fiber*, containing $q$ sites with $q$ spins each. A line chooses one
site per fiber, making a copy of the old problem. Every two sites in
different fibers share exactly one line.

![Two lines modulo five visit sites 1, 2, 4 and 3, 2, 0 respectively. They share site 2 in the middle fiber, so that site supplies coefficients to both copies.](docs/figures/affine-lines.svg)

A site contributes a coefficient to each line through it. That
coefficient measures how closely the spins at the site match the
line's sign pattern. On the five-vertex signing above, retaining one
coefficient per site gives a limiting maximum of $5$ for the edges
between fibers, in the original score units. Keeping up to three gives
$21/4$. Both exceed $4$. [Equations (4)–(9)](evidence/NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths)
explain what is controlled when the number retained grows, and what
remains open when many small coefficients act together.

## Other comparisons and earlier results

The December arguments below also await independent review.

- [Replication](evidence/NOTE_2026-12-14_SCALAR_REPLICATION.md)
  preserves the normalized score for specially chosen sources below
  $1/2$. It leaves open which sources approach $L$. A separate
  variance bound on the residual loses too much.
- In the [Fourier lift](evidence/NOTE_2026-12-14_FOURIER_SIGN_GRAMS.md),
  unrestricted spins recover the vector optimum on the cross terms.
  Its best iterated value is $1/2$ within this family. An
  [order-125 example](tests/test_fourier_sign_grams.py) shows the gain
  from using several directions in one fiber.
- The December 13 [adaptive Gaussian](evidence/NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md)
  and [signed shuffle](evidence/NOTE_2026-12-13_GAUSSIAN_SHUFFLE_BOUND.md)
  drafts gave $0.407162113429\lt L\le H\le0.499999$. They also bound
  the product of the two one-sided maxima and give an upper coefficient
  of $0.995$ for the bilinear Gale–Berlekamp problem. The
  [December 12 strict upper bound](evidence/NOTE_2026-12-12_STRICT_UPPER.md)
  would rule out asymptotic Paley optimality already at orders $p^2+1$.
- The [deletion argument](evidence/NOTE_2026-12-13_DELETION_AND_PACKING.md)
  forces exponentially many separated near-maximizers at a positive
  fraction of orders and in every putative oscillation band.
  The [local comparison bound](evidence/NOTE_2026-12-13_COST_OF_LOCAL_COMPARISON.md)
  limits what can be recovered by odd functions on disjoint groups.
- For single-vertex extensions, the [signed disagreement estimate](evidence/NOTE_2026-12-14_SIGNED_DISAGREEMENTS.md)
  improves the [conditional entropy bound](evidence/NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md)
  to $0.9544n$ for large orders. This still exceeds the $\sqrt{n}$
  scale. The [stable-state test](evidence/NOTE_2026-12-13_STABLE_PACKING_AND_ROUNDING.md)
  and the [September Komlós criterion](evidence/NOTE_2026-09-24_KOMLOS_ONE_VERTEX_EXTENSION.md)
  give conditional comparisons at that scale.

## Proof status and provenance

[STATUS.md](STATUS.md) separates reviewed claims from drafts.
[ARTIFACTS.md](ARTIFACTS.md) records the September reset, December
branch merges and archived experiments. The longer [solution.md](solution.md),
[proof notes](evidence/) and [theorem checkers](src/) retain results
with their original hypotheses. Paley, residual (ii) and amplification
are optional routes to the question.

The [global proof registry](src/original_mo_status.py) is empty.
A `ReviewedCompletionProof` entry may pin a machine-checked
formalization with `formal_proof_path`, `formal_proof_sha256` and an
optional `formal_verification_note`. This adds provenance to the
existing proof and review requirements. The E1 interface tracks
only its own route.
