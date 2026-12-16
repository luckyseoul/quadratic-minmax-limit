# Does moving the noise help at order ten?

16 December 2026. Finite certificate with a continuous parameter.

**It hurts at both tested flip rates, even for a partial move.**
For the order-ten optimum at $q=1/64$ or $1/16$, the gain from a
restored row decreases strictly as we move any fraction of its
variance onto the surviving edges. The margin against the target
decreases too, even if we credit the entire difference between
the survivor and the rescaled order-nine minimum.

This compares the lower bounds in [the cut comparison, §§4–5](../NOTE_2026-12-16_CUT_COMPARISON.md#4-a-deletion-comparison-for-random-signs),
with the asymptotic error allowance set to zero. It holds for
both scalar conventions below and every deletion of the minimizing
class. It does not exclude an asymptotic inequality. In particular
it gives no obstruction at increasing orders with fixed noise.

## The two games

Use score units that preserve the mean sign. Set $b=1/(1-2q)$,
$v=b^2-1$ and multiply ordinary noisy edge signs by $b$.
The modified game adds an independent $N(0,v\binom n2)$ scalar
inside the absolute value at each order $n$. The ordinary game
omits this scalar. In both games $J_n$ denotes the minimum expected
maximum. The [minima](minima.json) use the [old class indices](../deletion_game_20261215/README.md#an-exact-four-edit-barrier),
starting at zero. The unique order-ten optimum is always 25983.
At order nine the ordinary optimizer is 1975. The modified game
has two optimizers, 1582 and 2009.

| Game | $q$ | $J_{10}$ | $J_9$ | $J_{10}-J_9$ | $3J_{10}/20$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ordinary | $1/64$ | 14.848606 | 13.431356 | 1.417250 | 2.227291 |
| Modified | $1/64$ | 16.182964 | 14.490518 | 1.692446 | 2.427445 |
| Ordinary | $1/16$ | 20.158249 | 17.013674 | 3.144575 | 3.023737 |
| Modified | $1/16$ | 22.580281 | 19.104700 | 3.475581 | 3.387042 |

Choose any vertex before the flips. For $0\le t\le1$ increase the
surviving amplitude to $a=\sqrt{1+v(1+t/8)}$ and decrease the row
amplitude to $c=\sqrt{1+(1-t)v}$. Both sets of signs have independent
flips with probability $(1-1/d)/2$ at their respective amplitude
$d$. In the modified game use scalar variance $z=v(45-9t/2)$
at the endpoint. In the ordinary game use zero at the endpoint
and deduct the cost $C$ of adding variance $9vt/2$ on the starting
board as in (10) of the comparison. In the modified game $C=0$.

Let $S$ denote the expected survivor score with this scalar, $E$
the corresponding expected score with the row, and $G=E-S$.
The survivor credit is $D=S-\lambda J_9$ with $\lambda=a/b$.
The target from (13) for a single vertex is
$B=(3-tv/(1+v))J_{10}/20$. Write $M=G+D-B-C$.

| Game | $q$ | $t$ | $G$ | $D$ | $B$ | $C$ | $M$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ordinary | $1/64$ | 0 | 1.371063 | 0.046187 | 2.227291 | 0 | −0.810041 |
| Ordinary | $1/64$ | 1 | 1.071861 | 0.164573 | 2.181614 | 0.415830 | −1.361010 |
| Modified | $1/64$ | 0 | 1.401354 | 0.291092 | 2.427445 | 0 | −0.734999 |
| Modified | $1/64$ | 1 | 1.116369 | 0.324272 | 2.377663 | 0 | −0.937022 |
| Ordinary | $1/16$ | 0 | 2.800619 | 0.343956 | 3.023737 | 0 | 0.120838 |
| Ordinary | $1/16$ | 1 | 1.843487 | 0.564692 | 2.787508 | 0.611602 | −0.990931 |
| Modified | $1/16$ | 0 | 2.868363 | 0.607218 | 3.387042 | 0 | 0.088539 |
| Modified | $1/16$ | 1 | 1.986846 | 0.600347 | 3.122430 | 0 | −0.535236 |

For example, at $1/16$ and full transfer in the modified game,
among spins maximizing the survivor score the largest field averages
$1.843762$. Allowing either orientation with its own best survivor
spin adds $0.119781$. Allowing every spin adds a further $0.023304$.
The [nine-point tables](payoff.json) record all three terms.
Ties among survivors are resolved **after** seeing the row. The
gain includes any improvement due to that choice.

At zero transfer the positive $M$ at $1/16$ uses the whole
order-nine optimum. Without $D$ the margin is negative. This is
consistent with the [four-edit result](../deletion_game_20261215/README.md#an-exact-four-edit-barrier).
Dividing the ordinary gain $2.800619$ by $8/7$ gives the earlier
saving of $2.450542$ in unscaled units.

## Counting marked boards

[Mark a row](../../scripts/marked_row_graph.py) in each of the
33,120 order-ten representatives. Switch its nine signs to $+1$.
The remaining equivalence is permutation of the nine vertices,
since any switch fixing the row must be constant on all vertices.
The negative survivor edges form a simple graph. A survivor flip
toggles an edge and a row flip switches all edges incident to a
single surviving vertex. These operations define two separate
transition matrices with multiplicities on the 274,668 marked
classes. The optimum has two types of marks of five vertices each.

The orbit size of a marked graph is the old class size times
the number of marks of that type divided by ten. Indeed choose
a uniform labelled board modulo switching and a uniform mark,
then put the mark first. Every labelled nine-vertex graph occurs
equally often. Both transition matrices pass detailed balance with
these sizes. Projecting to the unmarked ten vertices and to the
surviving nine recovers the transition multisets and every
coefficient of both stored [polynomial tables](../deletion_game_20261215/exact/).

For each orientation and field magnitude $1,3,5,7,9$, enumerate
the $2^8$ spin pairs on the survivor to get the greatest oriented
score. In each orientation retain four integers
$(p,e,y,f)$. Here $p$ is the greatest survivor score, $e$ the
largest field among its maximizers, and $(y,f)$ are the two
scores on an extension maximizing $y+f$, breaking ties toward
larger $y$. All scores here use unit amplitudes. We verify that
this same choice maximizes $7y+5f$ on every marked graph.
Thus it also maximizes $ay+cf$ for $1\le a/c\le7/5$ by linearity.
Our ratios are at most $\sqrt{1+(9/8)(15/49)}<6/5$.

The [integer count](../../scripts/marked_row_counts.py) groups
these two quadruples into 924 labels. Apply the [distinct-flip
recurrence](../deletion_game_20261215/README.md#an-exact-four-edit-barrier)
in transpose form, first to the nine row edges and then to the 36
survivor edges. The subsets commute on labelled boards, and each
step on classes sums all choices in the relevant edge set.
Multiplicities and loops are retained. At counts $k,j$ the total
is $\binom{36}k\binom9j$. Even the intermediate sums multiplied by
37 fit signed 64-bit arithmetic. Integer divisions check zero
remainder. Complementing row flips leaves the table unchanged.
Reversing all edges swaps the two orientations. The two types
of deletion have tables equal after that swap, verified entrywise.
[The compressed histogram](counts.npz) is indexed by deletion type,
$k,j$ and label. It counts all $2^{45}$ configurations per type.

## Why all intermediate fractions are covered

For oriented optima $P_+,P_-$ let $u$ be half their difference.
The expectation after an independent scalar of variance $z$ is
$(P_++P_-)/2+\mathbb E|u+Z|$. For $z>0$,
$$
 \mathbb E|u+Z|=u\,\operatorname{erf}(u/\sqrt{2z})+
                2z\,\varphi_z(u),\qquad
 \varphi_z(u)=\frac{\exp(-u^2/(2z))}{\sqrt{2\pi z}}.
$$
This follows by splitting the density integral at $-u$.
The derivatives in $u,z$ are respectively
$\operatorname{erf}(u/\sqrt{2z})$ and $\varphi_z(u)$.
Use the ordinary absolute value at zero variance.

[The minima calculation](../../scripts/marked_row_minima.py)
propagates the absolute difference of the two oriented optima
as a histogram by number of flips. It evaluates the original
expectation and the scalar increment from that histogram. Rounding
the amplitude and each increment with error below $10^{-36}$
gives total error below $(1+\binom n2)10^{-36}$. Strict separation
from all other classes survives two such errors. For tied minima
the integer score sums and gap histograms agree at each flip count.
Reported minima have radius $10^{-12}$.

[The payoff calculation](../../scripts/marked_row_payoff.py) multiplies
the integer table by a probability per labelled pattern rounded
with error below $10^{-36}$. It carries the resulting error for
every label with Arb interval arithmetic. In each orientation the
survivor and extension scores are $ap$ and $ay+cf$. To measure
the field at a survivor winner, use the probability of the positive
orientation $(1+\operatorname{erf}(u/\sqrt{2z}))/2$ and the two
values of $ce$. At zero variance use the better orientation, taking
the larger field on a tie. To allow a switch of orientation while
requiring an oriented survivor winner use $ap+ce$ in each.
Reported scores have radius $10^{-10}$.

[The derivative calculation](../../scripts/marked_row_derivative.py)
bounds a continuous parameter using the same integer histogram.
It groups oriented pairs by their two lines, verifies the winning
orientation at both ratios $1$ and $6/5$ for zero scalar, and
uses the normal integral for the modified game. For either group
of edges with amplitude $d$, the flip probability has derivative
$d'/(2d^2)$. Differentiate the pattern probabilities as polynomials
in these probabilities, avoiding division by zero. Subtract the
constant 16 when multiplying by a probability derivative since
the derivatives sum to zero. Finally $a'=v/(16a)$ and
$c'=-v/(2c)$. This bounds the derivatives throughout each of
64 closed subintervals of length $1/64$. For the ordinary game
we may omit $C$ in taking upper bounds on changes, since it is
nondecreasing by Jensen. This avoids differentiating at zero
scalar variance.

[Upper bounds](derivative.json) below are rounded up to three
decimal places. The last two columns bound the derivatives with
$C$ omitted. They still apply as upper bounds on secant slopes
after subtracting $C$.

| Game | $q$ | $G'$ | $(G-B)'$ | $(G+D-B)'$ |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | $1/64$ | −0.288 | −0.243 | −0.126 |
| Modified | $1/64$ | −0.268 | −0.219 | −0.188 |
| Ordinary | $1/16$ | −0.776 | −0.539 | −0.334 |
| Modified | $1/16$ | −0.635 | −0.371 | −0.425 |

The credited margin also decreases strictly if the target is
$J_{10}(1-\lambda(9/10)^{3/2})$, which uses the exact finite
normalization. This check matters because the two targets differ
at order ten. The conclusion concerns the comparison after
dropping the transfer remainder. Recovering that remainder
requires information about the competing spins.

## Replaying the calculation

Use the repository root in a fresh stage with the [recorded
inputs](runs/) and a new destination for each output. The
[manifest](SHA256SUMS) covers the compact records, run logs
and input manifests. Python 3.14, NumPy 2.5.2, pynauty 2.8.8.1,
python-flint 0.9.0 and CuPy 14.2.0 were used on Soulkiller,
with the V100 for integer counts. Set the BLAS and OpenMP thread
limits to one per process. The intermediate `marked.npz` is
reconstructed by the first command. The last two commands can be
run without a GPU using the published `counts.npz` and `minima.json`.
The scripts verify their specific input hashes.

```bash
python -B scripts/marked_row_graph.py --workers 48 --out marked.npz
python -B scripts/marked_row_minima.py marked.npz minima.json
python -B scripts/marked_row_counts.py marked.npz minima.json counts.npz
python -B scripts/marked_row_payoff.py counts.npz minima.json payoff.json
python -B scripts/marked_row_derivative.py counts.npz minima.json derivative.json --workers 40
```

The [independent checks](../../tests/test_marked_row.py) need only
NumPy and pytest. They work on the original labelled signing
without the graph representation, comparing selected complete
flip layers at every vertex, including all triples of survivor
reversals and all sets of four row reversals.
