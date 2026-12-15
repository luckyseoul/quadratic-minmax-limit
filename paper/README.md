# Does the quadratic minimax sequence converge?

[Read the 16-page paper](quadratic-minimax.pdf) · [LaTeX source](quadratic-minimax.tex) · [Illustrated introduction](../README.md) · [Evidence at the research checkpoint](https://github.com/luckyseoul/quadratic-minmax-limit/tree/ae0fe04d33e3eb59f887225113b99c3e5ae7b696)

**15 December 2026 · Research draft for independent review**

A designer assigns signs to all edges of a complete graph. A second
player sees those choices and assigns a spin to each vertex. The player
wins the magnitude of the sum of edge signs multiplied by the two
endpoint spins. The designer tries to keep that maximum small. For
$n$ vertices, write $m_n$ for the best score the designer can guarantee.
[MathOverflow 413935](https://mathoverflow.net/questions/413935) asks
whether $\alpha_n=m_n/n^{3/2}$ tends to a single number.

## Why the comparison is hard

Choose the best five-vertex design and one of its worst spin assignments.
Remove a vertex that contributes four positive terms. The score falls
from four to zero. Now give the player another turn.

![Deleting vertex 4 loses four points, but flipping the surviving spins 2 and 5 recovers all four.](../docs/figures/deletion.svg)

The player recovers all four points. This small example explains why
a comparison based on one maximizing assignment can give the wrong
answer even for an optimal design.

## What the work establishes

| Question | Finding | Where to check |
| --- | --- | --- |
| Where could the endpoints be? | With $L=\liminf\alpha_n$ and $H=\limsup\alpha_n$, the project’s author-reviewed results imply $0.325853\lt L\le H\le1/2$. The December drafts would give $0.4552\lt L\le H\lt0.49978$. | Pages 3–4, [reviewed core](../CORE.md), [lower draft](../evidence/NOTE_2026-12-14_TERMINAL_REGION.md) and [upper draft](../evidence/NOTE_2026-12-15_FIRST_SPLIT.md) |
| Could a few isolated orders escape detection? | A single signing below a fixed threshold by a fixed margin implies exponentially many at that threshold for large $n$. If $L\lt H$, each threshold between them admits exponentially many signings infinitely often and none infinitely often. | Page 5 and the [counting lemma](../evidence/NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md) |
| Can random edges join two halves cheaply? | Even choosing both interiors **after** seeing the $m^2$ random cross signs, success at coefficient $1/2$ has probability at most $\exp(-c m^2)$ for some $c\gt0$ eventually. A draft proof gives the full calculation. | Pages 6–11 and the [19 finite checks](../evidence/iterated_lower_tail_20261215/result.json) |
| What would settle existence? | One deletion and a controlled number of sign changes at each large order would suffice if the new worst case falls by the amount in equation (13). The paper proves the implication. Finding the changes is the missing step. | Pages 12–15 and the [diagonal argument](../evidence/NOTE_2026-12-15_DIAGONAL_PRICES.md) |

The probability estimate and the abundance lemma can hold at the same
time. The total number of designs is $2^{\binom n2}$. Even an
exponentially small fraction can contain exponentially many of them.
The random-block constant $K\gt0.76275$ belongs to the probability
estimate. It is far above the upper bound for the minimum.

## Where we would look next

Hold a maximizing assignment fixed, with the overall sign chosen to
make the score positive. Deleting a random vertex loses $2\Phi(A)/n$
points on average, since each edge touches two vertices. Preserving
the normalized score calls for about $3\Phi(A)/(2n)$ points. So we
need to keep **three quarters of that average loss** after the player
gets another turn. One good choice of deletion would suffice.

For a block of $t$ vertices this target is of order $t\sqrt n$.
The [restriction estimate](../evidence/NOTE_2026-12-14_WALK_RESTRICTIONS.md)
gives a term of order $t^{3/2}$ when $t$ tends to infinity more slowly
than $n$. The ratio of these scales tends to zero.

Our working hypothesis is that **optimality before deletion constrains
which spins can recover the loss afterward**. Equation (14) on page 15
says exactly which assignments an edit must address. Each sign change
can move any one score by at most two points. With a budget of $b$
changes, assignments already more than $2b$ below the desired cap can
be discarded. The remaining assignments must all obey the cap for
one common set of changes. Even if each one can be controlled separately,
it is unclear whether they can be controlled together.

A proof of that comparison at the stated scale would settle existence.
Identifying a value would still require more information, for example
a universal lower bound matched by constructions at orders whose
successive ratios tend to one. There is no proposed numerical answer
in this paper.

## Building the paper

Use GNU Make, pdfLaTeX with the standard AMS packages, Latin Modern,
geometry, fancyhdr and hyperref, plus `rsvg-convert` and Liberation Sans
for the figures. From the repository root run

```sh
make -C paper
```

The build converts the four SVGs from [the README figures](../docs/figures/),
runs LaTeX twice without shell escape, and checks for overfull boxes and
unresolved references. Intermediate files go to `paper/.build/`. The
[PDF](quadratic-minimax.pdf) is included for readers. The links in the
paper refer to research revision `ae0fe04d33e3eb59f887225113b99c3e5ae7b696`.
The PDF build does not rerun research computations. The
[research log](../RESEARCH_LOG.md) links the original inputs and results.
