# Centered Boolean prices and witness

29 December 2026, Soulkiller. All calculations ran in separate
directories with inputs hashed before and checked after each job.
The [integer checker](../../scripts/centered_prices.py) and
[proof](../NOTE_2026-12-29_CENTERED_PRICES.md) are independent of
the scouting procedure. To reproduce from the repository root use

```sh
sha256sum --check evidence/centered_prices_20261229/inputs.sha256
python3 -B -m scripts.centered_prices
```

The [result](result.json) gives
$$
 0.455319 < G_\infty < 0.463265.
$$
Only the left inequality transfers to the signing problem. The
draft centered expansion gives, for $\Phi(A)=O(n^{3/2})$,
$$
 \Phi(A)/n^{3/2} \ge
  0.455319+0.191158\,|\operatorname{tr}(A^3)/n^{5/2}|-o(1).
$$
The coefficient bounds have strict slack, so $L>0.455319$.
One may also use $g=0.455319$ in
[the across-order inequality (6)](../NOTE_2026-12-14_CENTERED_FIELDS.md#4-consequences-across-orders).
The [checks](checks/result.json) exercise the arithmetic and compare
against small or floating-point reference computations. They do
not verify the asymptotic expansion.

## How the rule was found

Every row below has its own input manifest and log. The initial
versions changed on the next run and are included as text in the
respective folders under `original.py.txt`. The changing script is
always the first line of the manifest.

| Scout | Outcome |
| --- | --- |
| [Initial prices](rank/run.log) | The optimum hit the imposed $0.24$ cap. |
| [Wider box](rank2/run.log) | The rank subtraction can reverse very close suffixes. Use it for a one-sided price only. |
| [First projections](herm/run.log) | Failed a monotonicity check after cancellation in upper-tail bin masses. |
| [Reflected bins](herm2/run.log) | The three clipped price rules score below $0.453$ on the full discretized hull. |
| [First table](table/run.log) | Missing start point of the second block caused a shape error before optimization. |
| [Corrected table](table2/run.log) | Used the active segments to differentiate the score with respect to all means. Iteration limit reached, no optimality claim. The resulting [decimal table](table.txt) is the input to the integer check. |

The final scouting sources are the [rank fit](../../scripts/centered_rank_scout.py),
[two projections](../../scripts/centered_two_interval_scout.py) and
[table search](../../scripts/centered_table_scout.py). They use
NumPy and SciPy. The interpolated table in the last line of the log
was a sensitivity check. Its value is excluded from the certificate.
The certificate uses the original table without interpolation or
any monotonicity assumption. The search began at the four-slope
profile of [Rob Sneiderman and Astra 6.3](../NOTE_2026-12-14_TERMINAL_REGION.md#1-input-and-claim).
