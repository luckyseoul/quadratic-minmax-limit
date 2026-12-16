# Playing the deletion game

15–16 December 2026 · [Question](../../GOAL.md) · [Data checksums](SHA256SUMS) · [Run records](runs/) · [Summary tables](summary/)

**What can we learn before the flips?** On the exact order-10
minimizer, every first edit makes the result worse. Yet there are 100
ways to delete a vertex and change four signs that reach the target.
Even the best pair cannot start a shortest repair. At larger orders
a good-looking move often relies on seeing the noise first.

The first section is an exhaustive finite calculation. The later
sections report samples, with exact maximization over spins on each
board. None of the large boards is assumed optimal for the noisy game.

## Rules and units

A template $A$ is a complete signing. Independently reverse each
edge with probability $q$ to get $B$. The responding player sees $B$
and chooses spins to maximize
$F=\Phi(B)=\max_x|\sum_{i\lt j} B_{ij}x_ix_j|$. Write
$P_q(A)=\mathbb E F$. To test the [comparison in the proof map](../../GOAL.md),
choose a vertex and any edits to the surviving template **before**
the test flips. Use the same flips on the surviving edges to compare
the two boards. The expected saving is $P_q(A)-P_q(C)$ for the chosen
survivor $C$. The reference target throughout is $3P_q(A)/(2n)$,
with **no error allowance**. Failing it at one size cannot disprove
a sufficient asymptotic condition with a summable allowance.

For an unedited deletion record the loss $d_i=F-\Phi(B^{-i})$.
The average incident contribution of one old winner is $2F/n$.
Let $h_i^*$ be the minimum such contribution at $i$ over all
winners, and $D_i$ the least full deficit of an extension of a
surviving winner. [The switch identities](../NOTE_2026-12-16_ROW_SWITCHES.md)
give $0\le D_i\le d_i\le h_i^*$ and $D_i=0$ exactly when $d_i=h_i^*$.
The hindsight statistic $\max_i d_i$ allows a different deletion
for every realization. Its average cannot be substituted for the
saving of a fixed choice.

## An exact four-edit barrier

For **every** $q\in[31/512,33/512]$ the same order-10 class minimizes
$P_q$ uniquely up to switching spins and relabeling. Exactly one
order-9 class meets the target. It takes four surviving sign reversals
to get there from **any** deletion of that optimum.

![Savings by number of edits with the full best scores and one successful path.](../../docs/figures/deletion-game.svg)

At $q=1/16$ the full expected score is 17.638468, so the target
is 2.645770. Each deletion saves 2.450542. Delete vertex 0, renumber
the survivors from 0 to 8 in their original order, then reverse
$(0,3),(2,6),(4,5),(6,8)$. These give the path in the figure.
The best results for each number of distinct edits are separate
optimizations, so there is no requirement that the winners be nested.

| Distinct edits after one deletion | Labeled choices | Best saving | Choices inside some successful four | Best possible rank among those choices |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 2.450542 | 1 | 1 |
| 1 | 36 | 2.112156 | 20 | 1–2 |
| 2 | 630 | 2.591175 | 53 | 2–15 |
| 3 | 7,140 | 2.267389 | 40 | 85–124 |
| 4 | 58,905 | 2.751503 | 10 | 1–10 |

The two possible survivor classes give the same table. Ranks include
ties. At two edits there are 33 improving pairs, 20 of which can be
completed in two more moves. The unique best pair cannot. All 360
first moves across the ten deletions worsen the expected cost.
This is a finite obstruction to greedy repair. It does not impose
a lower bound of four at large orders.

**Verification.** [The class enumerator](../../scripts/deletion_game_exact.py)
adds one vertex at a time, fixing its first sign by switching.
A two-color graph has a center with its two spin labels for each
vertex. Labels on different vertices are adjacent exactly when
their product equals the edge sign. A color-preserving isomorphism
permutes centers and optionally exchanges each pair of labels,
precisely the allowed equivalence. The counts from order 4 to 10
are 3, 7, 16, 54, 243, 2,038 and 33,120. The directed edge-change
multiplicities give orbit sizes by detailed balance. They sum to
$2^{d-n+1}$ with $d=\binom n2$ after factoring out switches.

Let $A_k$ sum over the $\binom dk$ subsets of $k$ distinct edge
reversals. Count the choices of the last reversal to obtain
$$
 A_1 A_k=(k+1)A_{k+1}+(d-k+1)A_{k-1},\qquad A_{-1}=0 .
$$
Starting at $C_0=\Phi$ this computes the columns $C_k=A_k\Phi$,
and $P_q=\sum_k C_k q^k(1-q)^{d-k}$. The transpose recurrence
started at a point mass gives the distribution of noisy classes.
Thus [the seven rates](exact/games_10.json) use integer arithmetic
including the joint laws, with denominator $v^d$ for $q=u/v$ and
$n v^d$ when also sampling a vertex. For $q=1/8$ the unique
minimizing class has unflipped score 15, above $m_{10}=13$.

* [Distance](exact/distance.json) uses [breadth-first search](../../scripts/deletion_game_distance.py)
  from all deletion classes. Every quotient path lifts because switches
  and permutations commute with reversals up to permuting the edges.
* [Interval](exact/interval.json) uses [a separate integer calculation](../../scripts/deletion_game_interval.py)
  on the stored polynomials. Put $q=(31+33z)/(512(1+z))$ for $z\ge0$.
  Clear the common denominator $[512(1+z)]^{45}$, first padding
  order 9 by multiplying by $(q+(1-q))^9$. All 46 coefficients
  have strict signs in each required comparison, including the
  two endpoints. For the survivor target, compare $20P_q(C)$
  with $17P_q(A)$. The script independently visits all 667,120
  labeled deletion and edit choices through four changes including
  the ten empty choices. It recognizes the target using a signed
  triangle statistic which occurs just once in the order-9 table.
  It checks every possible matching class for each one-edge comparison.
* [Prefix rankings](exact/prefixes.json) use [full class certificates](../../scripts/deletion_game_prefix.py)
  for the labeled prefixes of the ten repairs per survivor type.
  No shortest-path assumption enters their ranking.

## How much hindsight buys

The [stored boards](large/bank.txt) use one previously scored
signing per order from 15 to 32. [Extraction](../../scripts/deletion_game_bank.py)
reuses the recorded witnesses. On each template and each rate $1/64$
and $1/16$, use a quarter of the draws to select a vertex or jointly
select a vertex and at most one edit. Score the choices on the
remaining three quarters.

![The fixed deletion clears the sample target at eight orders. Hindsight clears it at all eighteen.](../../docs/figures/deletion-choice.svg)

At **each** rate, 8 of the 18 fixed-choice means exceeded their
targets. All 18 hindsight means did. At order 32 and $q=1/64$ the
fixed choice saved $2.984\pm0.032$ versus $5.887\pm0.030$ in
hindsight, a target of 4.431 and a uniform-vertex mean of 3.009.
In 35 of 36 comparisons the joint rule chose no edit. The exception
was order 16 at $1/16$, with a paired gain of $0.122\pm0.015$.
These are descriptive sample comparisons on a selected set of
templates. The figure plots ratios of means. The error quoted here
and below is one estimated standard error.

[The large run](summary/large.json) used 190,464 training and
571,392 held-out draws. The 833,445,888 candidate values in training
share the same draws. Counting one representative per global spin
reversal on each full draw gives 40,955,734,392,832 spin pairs.
The [two-pass implementation](../../scripts/deletion_game_large.cpp)
visits the cube twice. A full winner bounds all survivor scores from
below. For each surviving spin at least one extension has absolute
score at least its surviving score. This justifies the second-pass
cutoff two points below the lowest such bound. The first draw per
cell gets a separate triangular scan including two edited survivors
per vertex.

### Can a coordinated change get past a bad first move?

Use the same trained vertex as above at $q=1/64$ and fresh randomness
at every stage. Include order 10 at $1/16$ with deletion 0 as a control.
[Score all pairs](../../scripts/deletion_game_pairs.cpp) of distinct
surviving edges. Take the best pair even when it worsens the result.
Repeat three times, excluding previously reversed edges. Select among
no edits, the best root single, and the four successive even lengths
by a disjoint validation batch. Retain all six costs on each test draw.

[The totals](summary/pairs.json) are 700,416 training masks,
350,208 validation masks, 700,416 test masks and 9,527,113,728
pair scores. Order 10 selected the best pair and saved
$2.584\pm0.005$, missing the target. Of the 18 larger boards,
17 selected the unedited survivor. The order-16 choice reversed
$(0,5)$ and $(4,5)$ on deleting vertex 15. Its sample gain was
$0.0024\pm0.0023$. Its **exact expected gain is zero** under every
flip rate. To obtain the edited survivor from the original one,
index its rows and columns by
`[0,14,3,2,4,5,7,6,9,8,11,10,13,12,1]` and then switch vertices
5, 6, 7, 10 and 11. [The test](../../tests/test_deletion_game.py)
checks all entries. The joint law of independent flips is invariant
under relabeling, and switching commutes with the flips. This rules
out a gain for the selected changes on these boards. Other paths and
different vertices remain possible.

## What helped in the larger search

The [matched run](summary/matched.json) used 4,096 starts at each
order 15 through 22. Each start shared the initial board across
four [search policies](../../scripts/deletion_game_control.cpp).
All used 3,072 exact board scores. The clean policy used 3,072 moves.
Each noisy policy had 192 moves, each with one clean evaluation and
15 fresh perturbed boards. Rates were $1/64,1/16,1/8$, with the
same random numbers across noisy policies. Each step picked an
eligible edge with lowest total change in the batch, breaking ties
randomly, forbidding recent moves briefly and making periodic random
moves. The outcome was the lowest **clean** score visited. The budget
equalizes the number of scores. The move counts and elapsed times differ.

Soulkiller, Nuka and Jellyfin ran 131,072 searches totaling
402,653,184 score evaluations. [An independent rescorer](../../scripts/deletion_game_rescore.cpp)
checked every record using 68,451,041,280 projective spin states.
Against clean search the lowest-noise policy won 8,182 starts, tied
23,490 and lost 1,096. At order 21 it reached 48 on 1,654 starts
versus five for clean search. At order 18 it reached 37 only 573
times versus 929. Stored witnesses already do better at both sizes.

### Predicting which vertex to delete

At $q=1/64$ take both clean and lowest-noise records from the first
1,024 starts per order without filtering. Use 256 independent masks
per start to select the deletion and one possible edit. Score on
1,024 new masks shared across the two arms of that start.
[This panel](summary/panel.json) has 16,777,216 test outcomes on
16,384 records. The order-16 edited mean in the low-noise arm
was $3.261\pm0.011$, short of the target 3.292.

The [fresh sample](summary/fresh.json) takes the next 512 starts
per order with disjoint streams, adding 8,388,608 held-out outcomes.
For each possible deletion compute the survivor sums $C_j$ defined
above. Predict by minimizing $\sum_{j=0}^k63^{k-j}C_j$, corresponding
to conditioning on at most $k$ flipped surviving edges. Average
uniformly over tied choices for this comparison, including the
256-mask baseline.

| Low-noise arm | One flip | Through two | Through three | 256 masks | Mean tied labels at one / two |
| --- | ---: | ---: | ---: | ---: | ---: |
| 18 | 3.345 | 3.503 | 3.504 | 3.474 | 7.244 / 1.002 |
| 22 | 4.210 | 4.341 | 4.352 | 4.331 | 3.178 / 1.008 |

The three-flip rule beat the 256-mask rule in all 16 order and arm
means. The paired gains were 0.0091 to 0.0299 with standard errors
below 0.0034. Most of the improvement over **one** flip at 18 and
22 comes from pairs. Both survivors have order one modulo four.
At such a survivor that is a clean local minimum, [every single
flip costs two](../NOTE_2026-12-15_FLIP_TRANSFER.md#at-zero-noise).
A one-flip comparison cannot distinguish those survivors of equal
score. For fixed $q$ and growing order the chance of at most three
flips tends to zero, so extrapolation would require a new argument.

[The shell calculation](../../scripts/deletion_game_shells.cpp)
uses a short list of signed spins. At old maximum $m$, reversing a
set of $k$ edges gives each signed spin with old deficit $g$ and
$r$ opposed edges in the set a new score $m-2k+4r-g$. The old
winner ensures a score at least $m-2k$. Only deficits below $4k$
can improve it. For $k\le3$ this needs levels 0 through 10 in steps
of two. The old maximum exceeds 10 on these inputs. Store opposition
as bit sets and intersect them to test simultaneous opposition.

## Where the points come back

In the stored-board experiment, at $1/64$ the mean gain from choosing
among tied winners exceeded the additional gain from old losers at
**all 18 orders**. At $1/16$ it did so at 14. To separate literal ties
from rapid changes, the [weight trials](summary/weights.json) use a
uniformly selected vertex, $q=1/64$, and 126,976 matched triples at
orders 15–26. Each triple shares the board, vertex and independent
integer offsets $z_i$ uniform from $-4096$ through 4096. Use vertex
weights $1+c z_i/65536$ with $c=0,1,4$ and multiply endpoint weights
on each edge. [The integer hull](../../scripts/deletion_game_weights.cpp)
follows the maximum as the chosen weight falls to zero.

No two distinct winning survivor spins up to reversal tied at full
weight in either perturbed group. Yet at order 18, perturbing by at
most $1/16$, the mean interior recovery was $2.311\pm0.014$ points,
of which $2.193\pm0.014$ came while at least three quarters of the
weight remained. At order 22 the mean saving changed from 3.867
to 3.672, a paired change of $-0.195\pm0.005$. The
[weight draft](../NOTE_2026-12-16_ROW_SWITCHES.md#4-why-a-bound-on-each-switch-separately-runs-out-of-room)
explains why controlling each switch separately by a choice of
weight law encounters a divergent normalized score.

## Records and replay

Run the following commands from the repository root in a fresh
staging directory with the files listed by the manifests. The public
checks need Python, NumPy and pytest. The exact class and prefix
generators additionally use pynauty. See [versions and commands](runs/log.json),
[paired weights](runs/weights.json) and [coordinated edits](runs/pairs.json).
Checksums in the run records use the original stage-relative paths.

```sh
p=evidence/deletion_game_20261215
(cd "$p" && sha256sum --quiet -c SHA256SUMS)
python3 -B scripts/deletion_game_report.py "$p"
python3 -B scripts/deletion_game_weight_report.py "$p"
python3 -B scripts/deletion_game_pair_report.py "$p"
python3 -B scripts/deletion_game_interval.py "$p/exact" | cmp - "$p/exact/interval.json"
python3 -B -m pytest tests/test_deletion_game.py tests/test_near_winners.py tests/test_sparse_coordinates.py
```

To rebuild the exact portion with pynauty on Linux, the following
creates a new directory. The last two commands can also use the
retained polynomials.

```sh
python3 -B scripts/deletion_game_exact.py --workers 36 --out data
python3 -B scripts/deletion_game_distance.py data > data/distance.json
python3 -B scripts/deletion_game_prefix.py data > data/prefixes.json
```

* All row masks set bit $j$ of row $i$ for a negative edge. Indices
  start at zero. Edges are in lexicographic order. The numbers
  following `r` in filenames are numerators over 64.
* [Matched records](matched.txt.gz) are sorted by order, replicate
  and rate. Each row gives order, rate, replicate, seed, steps, batch,
  initial score, record score, first record step, final score, then
  the record board. For panel replay extract arms 0 and 1 with
  replicate below 1,024 as `panel.txt` and below 1,536 as `first.txt`.
  Rows 1,024 through 1,535 by replicate give `next.txt` for the shell
  generator. [GPU code](../../scripts/deletion_game.cu) uses CuPy on
  the V100. The first failed array shape check and corrected manifests
  are retained in [the log](runs/log.json). The failure occurred
  before holdout evaluation. [The replay](runs/replay.json) records
  the later explicit return in the shared trainer, the original source
  hash check and 32 byte-identical records after rebuilding.
* [Large-board](large/) training files contain clean survivor costs,
  summed training costs and a line of training count, test count,
  label, sequential move and joint move. The stride for one deletion
  is one plus the number of surviving edges, with zero for no edit
  and one-based edge indices otherwise. Test rows give $F$, count
  of winning reversal pairs, count of varying coordinates after
  fixing the last spin, both-orientation flag, $n$ entries each of
  $d_i,h_i^*,D_i$, then the sequential and joint savings.
* [Paired edits](pairs/) use zero-based edge indices on the survivor.
  Each training step gives the chosen action index followed by sums
  for no edit, all singles and all pairs in order. The last lines
  contain validation choices and costs. Test rows give seven maxima
  for the full board and the six surviving candidates.
* [Weighted records](weights/) contain trial and vertex, then three
  blocks of $F,d_i,h_i^*,D_i$, winner count, piece count, and the
  pairs $(u,v)$ giving internal breakpoints $u/v$ with slope jump
  $v$. Integer scores and slopes are in units of $2^{-32}$. Bins
  start at $0,1/4,1/2,3/4,7/8,15/16$ and exclude the right endpoint.
  The estimated tie term $2F/n-h_i^*$ can be negative at one sampled
  vertex. Its mean over vertices is nonnegative.
* Summary statistics are generally `[mean, standard error]` using
  the sample standard deviation divided by the square root of the
  number of sampling units. Use starts within each arm at each order
  for the panels, independent test draws for fixed boards, and
  within-unit differences for gains. These errors do not account for
  choosing which templates, orders or comparisons to investigate.
* The [exploratory pilot](summary/pilot.json) used 972 trajectories and
  seven stored witnesses, with 384 then 4,096 masks to choose a board,
  8,192 to pick a deletion, 1,536 per step for six sequential edits,
  4,096 to select the path length and 1,966,080 total held-out games
  plus as many fair controls. Its order-16 example at $1/64$ saved
  3.439 after one edit versus 2.555 before. The later unfiltered panel
  shows the danger of extrapolating from this selected case. The
  [selection logs](scoring/) and [raw hashes](runs/scoring.outputs)
  are public. Only the 36 pilot `.npz` arrays are local. Use `--micro`
  on the first report script with these arrays for the extra check.
  The remaining summary tables can all be regenerated from the public
  records.
