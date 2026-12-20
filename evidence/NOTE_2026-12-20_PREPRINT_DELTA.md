# What transfers from the December 19 preprints

20 December 2026. Differential scan, proof drafts and
[finite certificates](preprint_delta_20261220/). The most useful
transfer is to separate **which observations a rule reads** from
**how much dependence the rule creates**. It lets some decisions
use the final noise in a deletion test. The price of that
permission and the saving achieved by a rule are separate estimates.

## Source comparison

From the [previous scan](NOTE_2026-12-15_PREPRINT_DELTA.md)
to [PR 10](https://github.com/openai/math/pull/10), merged at
01:19:35 UTC on 20 December, [the catalogue](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/CONTENTS.md)
grew from 752 manuscripts in 380 families to 756 in 381. All
four additions belong to [family 386](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/history.md#december-19-2026).
The [manifest](preprint_delta_20261220/scan.json) records the
commits, Git tree and blob IDs and source hashes. The full
`preprints/` tree comparison has 783 unchanged entries, four
additions, and zero removals or modifications. This count includes
entries outside the catalogue totals. The initial 300-file
comparison omits all four folders. The check used untruncated
tree objects with Git hashes recomputed.

This is a review of methods in selected parts of the source,
with [the formalization guide](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/docs/386.md)
as a scope check. It does not certify the arithmetic results or
use them in the proofs below.

| Source passage | Operation tried here | What it gives |
|---|---|---|
| [Birch and Swinnerton-Dyer](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L40525-L40566) removes a record before testing a data-dependent optimizer and [compares on restoration](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L40859-L40892). | Redraw independent signs in a random order. Pay for changing the chosen vertex separately from changing a repair. | [Informed deletion](NOTE_2026-12-20_INFORMED_DELETION.md) and [conditional noise](NOTE_2026-12-20_POSTERIOR_NOISE.md). |
| [Tate on divisors](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L924-L986) uses disjoint tests of one symbol. | Compare possible changes of spin products using disjoint sets of noisy edges. | [Two cut conditions](NOTE_2026-12-20_NOISE_GRAPH.md) characterize stability uniform over fixed potentials. Equality of two path products need not give independent evidence. |
| [Finiteness of Tate–Shafarevich groups](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/build/main.tex#L5504-L5608) uses two draws given the same data and [prediction at successive scales](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/build/main.tex#L6173-L6246). | Give two independent spin samples the same hidden deletion. | [A variance sum](NOTE_2026-12-20_SHARED_DELETION.md) bounds simultaneous changes across successive restrictions. |
| [Riemann hypothesis for elliptic curves](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L23420-L23464) retains [residual indices](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L23744-L23752) after perturbation. | Keep the removed signs and unused proposals in the joint law before estimating information loss. | [Adaptive overlapping repairs](NOTE_2026-12-20_TERMINAL_EDITS.md) and a [comparison with exact completion costs](NOTE_2026-12-20_COMPLETION_REPAIRS.md). |

## One way to use the information

Start at an optimum of the [protected model](NOTE_2026-12-16_PROTECTED_EDGES.md).
Every edge outside $H$ is reversed independently at fixed rate $q$.
Keeping an edge deterministic in $H$ costs $\lambda/\sqrt n$.
The minimum $R_n$ differs from the original $m_n$ by at most
$4\sqrt q\,n^{3/2}$. Allow the designer to ask $d$ product
questions in expectation, with arbitrary overlap and adaptive choice
of the next question. After that, delete a vertex, permute and
reverse any surviving edges and change $r$ more outputs to
specified products. Let $B$ be the full realization, $F$ the
survivor, and $f_I$ the difference of the fees from restricting
$H$ to the chosen survivor. The [product comparison](NOTE_2026-12-20_PARITY_REPAIRS.md)
gives
$$
 \mathbb E[\Phi(B)-\Phi(F)+f_I]\le
              R_n-R_{n-1}+O_{q,\lambda}((d+r)/\sqrt n).
$$
An auxiliary mark exposes the first fair coordinate in each
query. Every input lost to conditioning is a product of still
independent signs. Testing that product against a winning spin
costs $O_q(1/\sqrt n)$ regardless of its length. No bound on
the number of possible permutations enters this result.

When only choosing a vertex, [the second comparison](NOTE_2026-12-20_PARITY_PRICES.md)
bounds the advantage over choosing before observation by
$O_q(\sqrt{d\log n}+d/\sqrt n)$. It tilts the still independent
signs at a leaf of the decision tree. At $d=O(n/\log^2 n)$
this is $o(\sqrt n)$. Merely selecting a vertex in this manner
cannot repair a deficit proportional to $\sqrt n$. At
$d=O(n/\log^5 n)$ the advantage fits entirely inside the
summable allowance. At order ten there is nevertheless an
[exact change in the information required](preprint_delta_20261220/).
A four-position OR works throughout the previous interval, even
though three adaptive inspections fail at the left endpoint.

Other signals have different costs. One can see the whole board
if the selector and repairs are stable under redrawing single
inputs. With [a smooth fee](NOTE_2026-12-20_POSTERIOR_NOISE.md#3-deciding-after-a-signal)
one can use posterior mean shifts and a coupling of the two
conditional draws at each output sign. A short message does not
automatically bound this dependence.

## What is still needed

* For a sufficiently rich class of affordable decisions at an
  **exact** protected optimum show the mean saving including
  $f_I$ is at least $3R_n/(2n)-O_{q,\lambda}(\sqrt n/\log^2 n)$,
  eventually for arbitrarily small fixed $q$. This would give
  [summable downward error](../GOAL.md). A useful test should
  control the effect of communicating many choices of repair,
  since a short list of deletions has the limitation just proved.
* For the common prediction method the bound on the covariance
  uses a choice weighted by squared deletion ratios. This favors
  small savings. The missing coefficient is
  [(7) for ordinary steps](NOTE_2026-12-20_SHARED_DELETION.md#2-auxiliary-probes-and-the-coefficient-test).
* For the two-temperature method the [resolvent argument](NOTE_2026-12-20_TERMINAL_RESOLVENT.md)
  gives an order-$\sqrt n$ credit from the deleted row when
  $\Phi(A)\le(2/\pi-\epsilon)n^{3/2}$ at the optimizing scales.
  The [exact balance (7)](NOTE_2026-12-20_COMPLETION_REPAIRS.md#3-which-part-of-the-entropy-is-available-for-the-slope)
  already allocates part of the row information to the signing
  entropy in the target. It cannot be counted twice. Try (8)
  using (11) with one additional row hidden. That asks for
  separation of the conditional distributions of the second row
  before and after integrating the first one out.
* A [fourth moment count](NOTE_2026-12-20_STAR_FOURTH.md) follows
  from pricing one row at a time. Under fair independent signs
  the negative log probability of a deficit $d$ below the mean
  of $\mathrm{tr}(A^4)/n^3$ is asymptotic to $n^2 d^2/16$
  when $d\to0$ and $nd\to\infty$. This concerns the spectral
  statistic. It does not give the cost of a low Boolean maximum.
