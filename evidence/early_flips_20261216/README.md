# Choosing a vertex between two rounds of flips

16 December 2026 · [Proof draft](../NOTE_2026-12-16_EARLY_FLIPS.md) · [Exact values](exact.json) · [Panel summary](summary.json) · [Inputs and commands](runs/) · [Checksums](SHA256SUMS)

**How much of the advantage of hindsight can be predicted?**
Give the player only the first round of sign reversals. On the
18 stored boards at orders 15–32, a rule using just the earlier
single-edit prices improved the paired sample mean over the fixed
vertex in all 72 cases. Some improvements are small relative to
sampling error. At order 31, for example, the early gain at
$q=1/64$ was $0.012\pm0.008$ points.

The total flip rate $q$ stays fixed. The first rate is $a$, then
the independent second rate is $b=(q-a)/(1-2a)$. Two flips cancel.
A first rate of $q/2$ does **not** mean revealing the identities
of half the final reversals. Every game below allows only a vertex
deletion. The prices guide the choice, but no edits are played.

## Exhaustive control

![Exact advantage over the target for six first rates at each of two total rates](../../docs/figures/deletion-preview.svg)

At each total rate, start from the corresponding exact minimizing
signing of order ten. The value at an intermediate board is the
maximum over vertices of the **expected** saving on a fresh
continuation. Average that maximum over all first boards.

| Total rate | Fixed | $q/10$ | $q/4$ | $q/2$ | $3q/4$ | Full hindsight | Target |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $1/64$ | 1.32822 | 1.42186 | 1.55991 | 1.78402 | 2.00159 | 2.21389 | 2.15769 |
| $1/16$ | 2.45054 | 2.61970 | 2.87101 | 3.29873 | 3.78081 | 4.40441 | 2.64577 |

At $1/16$ the first round of rate $q/10$ misses by 0.02607 points.
The next tested rate already clears the target. At $1/64$ only
full hindsight clears it among these six rates. This is the
[earlier four-edit example](../deletion_game_20261215/README.md#an-exact-four-edit-barrier)
with extra information replacing the freedom to change signs.
The target is $3P_q(A)/(2n)$ with no asymptotic slack.

[The exact calculation](../../scripts/deletion_game_preview.py)
uses the original [class polynomials](../deletion_game_20261215/exact/)
and the transposed Hamming shell recurrence for the first-round law.
There are 35 initial optimizer classes counting each order and rate
separately, with six points each. Every row at $a=0$ and $a=q$
agrees with the earlier fixed and hindsight values. All intermediate
rows have the original total score, the correct total probability
and nondecreasing optimal saving. The conditional full and survivor
minima use **rate $b$**. Subtracting their difference diagnoses
the cost of comparing different noise levels. It is not the
same-rate increment.

For one vertex at a time, average its variance over vertices.
At order ten and $q=1/16$, the squared projection onto single
flip bits in the removed row accounts for 25.696% of that variance.
Survivor bits account for 9.243% and higher degrees for 65.061%.
At $1/64$ the corresponding shares are 70.540%, 3.442% and 26.017%
up to rounding. These are unconditional shares. After a small
first rate, degree $k$ is damped by the $k$th power of the factor
in [equation (12)](../NOTE_2026-12-16_EARLY_FLIPS.md#6-how-much-variation-survives-in-two-continuations).

## Independent continuations

We used 261,120 independent first boards and 26,255,360
continuations across 76 combinations of order, rate and split.
Each continuation uses exact spin maximization for the full
signing and every deletion. This amounts to 55,733,643,116,544
spin pairs $\{x,-x\}$ across the full boards, counting one pass.
The same responses can evaluate all deletions.

* The V100 evaluated 20,971,520 continuations on 163,840 first
  boards at orders 10 and 15–18.
* The 76 CPU workers evaluated 5,283,840 continuations on 97,280
  first boards at orders 19–32.
* Order ten uses an exact starting board and exact prices.
  Orders 15–32 use the [stored boards](../deletion_game_20261215/large/bank.txt)
  and independent training tables from the earlier experiment.
  Their optimality at the noisy rates is unknown. The paired
  standard errors condition on these fixed tables and boards.

In each row of the next table, the gain is over the same fixed
choice using the same continuations. Average over orders 15–32
with equal weight. A plus or minus gives one standard error using
independent first boards as the sampling units. The last columns
count orders with strictly positive sample margin over the target.

| $q$ | $a$ | Predicted gain | Price rule gain | Split training gain | Fixed | Price rule |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| $1/64$ | $q/n$ | 0.129 | $0.131\pm0.004$ | $0.073\pm0.006$ | 8 | 8 |
| $1/16$ | $q/n$ | 0.146 | $0.166\pm0.006$ | $0.040\pm0.008$ | 9 | 12 |
| $1/64$ | $q/2$ | 0.888 | $0.972\pm0.008$ | $0.926\pm0.008$ | 8 | 11 |
| $1/16$ | $q/2$ | 0.671 | $0.689\pm0.010$ | $0.674\pm0.010$ | 8 | 18 |

The two splits use fresh samples, so even the counts for the fixed
choice can differ. At the small reveal the price rule gains more
than fitting a fresh choice from half of each board's continuations.
For $q=1/16$, for example, that paired difference is
$0.126\pm0.008$. At the half reveal it is $0.014\pm0.009$.
The held-out sample sizes decrease with order. Even 18 positive
sample margins do not prove an all-orders comparison. At fixed
$q$ the half reveal is outside the range of the analytic transfer.

**How far below the true conditional optimum?** On the order-ten
control the exact gains at $q=1/16$ are 0.16916 and 0.84819.
The price rule achieves $0.16368\pm0.00401$ and
$0.73414\pm0.00898$. The latter shortfall is visible despite the
exact input prices. A prediction based on one bit at a time loses
information about joint reversals.

## Reading the reports

The [GPU](gpu.json) and [CPU](cpu.json) keys `nN-rR-dD` have order
$N$, rate $R/64$ and first rate $R/(64D)$. Each statistic is a
pair of mean and standard error. The top-level `fixed` is a vertex
index starting at zero. The following names occur in `statistics`.

* `fixed` picks the vertex of smallest expected survivor score using
  the earlier training table or the exact order-ten polynomials.
* `early` maximizes [equation (13)](../NOTE_2026-12-16_EARLY_FLIPS.md#6-how-much-variation-survives-in-two-continuations).
  Use zero price for every absent edge and break ties by least
  vertex index. `predicted_gain` is its predicted advantage on that
  same first board. `change` counts a departure from the fixed label.
* `trained` selects using half the continuations, evaluates on the
  other half, interchanges the halves and averages the two results.
  Its expectation is achievable with extra independent simulations
  conditional on the first board. `upper` selects and scores on the
  same continuations. By convexity this overestimates the optimal
  conditional value in expectation. Neither is an exact optimum.
* `hindsight` uses the best vertex for each individual continuation.
  `target` uses the full score on those same draws.
  `capped_margin` truncates the price rule's realized saving to
  $\lfloor\sqrt N\rfloor$ before subtracting the target. The gain
  and margin estimates use paired differences. The standard errors
  omit variation over template selection and training, and there is
  no adjustment for multiple comparisons.

`shared_variance` is the sample covariance of the two half means
across independent first boards, averaged over vertices. Its
expectation is the variance of the conditional mean in (12).
`centered_shared_variance` subtracts the mean across labels first.
`variance` estimates the total variance using the observed second
moment, subtracting the mean product of the two half means and
adding back the shared variance. These estimates can be noisy,
especially at order 32 with just eight continuations per first
board. The summary's mean of variance ratios is descriptive.

## Replaying the measurements

From the repository root, with NumPy and pynauty installed, use
new output paths. The compact records contain all first flip masks
and the statistics needed to replay the two reports and summary.
The hashes of required inputs are in [the replay manifest](runs/replay.inputs).

```sh
D=evidence/early_flips_20261216
mkdir -p /tmp/qml-replay-example
sha256sum --quiet -c "$D/runs/replay.inputs"
python3 scripts/deletion_game_preview_report.py evidence/deletion_game_20261215 "$D/compact" /tmp/qml-replay-example/all.json --report
python3 scripts/deletion_game_preview_summary.py "$D" /tmp/qml-replay-example/summary.json
cmp "$D/summary.json" /tmp/qml-replay-example/summary.json
(cd "$D" && sha256sum --quiet -c SHA256SUMS)
```

[The run log](runs/jobs.json) gives the original commands and hashes.
The `replay` check compared the combined report to the union of
the two reports with exact equality. The full exact calculation
can be run from the earlier class tables using the `exact` command.
The [59 independent checks](checks/result.json) include direct
convolution on labeled boards at order five, the projection and
moment formulas, and the distinction between marks and reversals.

Each [compact file](compact/) stores packed first masks in
lexicographic edge order, the sum of full scores, the two sums
of each deletion saving by half, the sum of squares over all
vertices and continuations, the sum of hindsight savings and
the capped sums per vertex. The original binary data are local
under `data/`. Their [CPU hashes](runs/cpu.outputs) and
[GPU hashes](runs/gpu.outputs) cover the 76 files. They contain
the initial noisy row masks followed by the raw scores and
deletion savings for each continuation. The reducers' input
manifests refer to these files relative to their staging directories.
Their output manifests use `report.json` for `cpu.json` or `gpu.json`.
The initial GPU reduction failed at Python's worker socket setup
before consuming any trials. The retry verified the same inputs
and used a fresh output directory. It required no repeat simulation.
