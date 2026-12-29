# Methods in the December 25 release of openai/math

29 December 2026. Differential review from the [previous scan](NOTE_2026-12-20_PREPRINT_DELTA.md).
[PR 11](https://github.com/openai/math/pull/11) merged on December 27
at 07:10 UTC. The [catalogue](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/README.md) grew from 756 to 764
manuscripts and from 381 to 382 families. All eight new manuscripts
are part of [family 387](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md#december-25-2026).
The methods review used the overview, introductions and selected
passages of the sources. It does not independently verify the claimed
arithmetic results or any formalization.

The [manifest](preprint_delta_20261229/scan.json) pins the old and new
heads, both preprint trees, manuscript blobs and source SHA-256 hashes.
The untruncated preprint trees have 787 and 795 top-level entries,
with 786 identical, eight added, one modified and none removed.
These counts include uncatalogued entries. The ordinary comparison
stops at 300 files, so it cannot certify this delta. Comparing the
actual tree entries avoids that truncation. The new base for a later
comparison is `0364b3e06d1c3b91010358658966a9ae79491f15`.

The [correction](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/build/main.tex#L40447-L40455) in the December 19 finiteness
manuscript bounds the logarithm of the generator count directly and
includes input size in the query count. The source diff leaves the
passages on shared observations and successive prediction used on
December 20 unchanged.

## What transferred

The useful prompt was to pool demands before pricing their differences.
In the [main paper](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L5094-L5120) two groups of edges compete
for the same source budget. A [bound on the cheaper half](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L5168-L5201)
controls unequal costs. Its rank estimate has no known counterpart
in this game. The allocation program instead allows a majority function
to supply several packets at once. Its dual charges small entries
quadratically. Applying those prices to the sum and difference of
two spins gives the [field inequality (5)](NOTE_2026-12-29_AFFINE_FIELD_PRICES.md#3-how-far-can-the-fields-of-two-plays-differ).
All game estimates are proved separately.

| Passage reviewed | Decision for the signing game |
|---|---|
| [Artin holomorphy and positive interpolation](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-holomorphy-and-positive-interpolation-December-25-2026/build/main.tex#L2132-L2159) passes discarded tails to another correction step. | A correction must work in the same norm as its input. We control the entire squared error once with diagonal prices in [compression](NOTE_2026-12-29_AFFINE_COMPRESSION.md). No recursive tail contraction is assumed. |
| [Artin twists and equivariance](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-twists-and-the-equivariant-Birch-and-Swinnerton-Dyer-conjecture-December-25-2026/build/main.tex#L13583-L13605) varies a one-bit threshold. | The old [contact spread (5)](NOTE_2026-12-21_CONTACT_SPREAD.md#4-one-bounded-test-must-distinguish-the-two-sequences) already integrates thresholds. This is a duplicate unless one proves an ordering at different orders. |
| [Synthetic arithmetic cohomology I](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L17239-L17290) averages random translates and [separates a common summand](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L17526-L17556). | Group packets with the same random signs at every vertex so the diagonal terms keep the score in expectation. The arithmetic disjointness hypothesis is unavailable. Conditional second moments pay for collisions instead. |
| [Part II](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-II-Comparison-to-Galois-cohomology-December-25-2026/build/main.tex#L654-L706) charges restrictions before composing tests. | Independently chosen vertex restrictions need a new lower comparison before their costs can add. No such step is inferred here. |
| [Part III](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-III-Periods-heights-and-regulators-December-25-2026/build/main.tex#L7700-L7737) uses a random radius and first admissible center. | An estimate by local growth would require a bound on the growth of near-winner sets. Independent grouping here uses pairwise collision counts and needs no such bound. |
| [Part IV](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-IV-L-functions-of-abelian-varieties-December-25-2026/build/main.tex#L2216-L2258) exhibits an invisible common factor under deletion. | Comparing differences alone can leave a normalization undetermined. Retain the absolute bound on the lost score in the finite-width comparison. |
| [Birch and Swinnerton-Dyer for abelian varieties over number fields](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Birch-and-Swinnerton-Dyer-conjecture-for-abelian-varieties-over-number-fields-December-25-2026/build/main.tex#L3390-L3422) compares aggregate energies through thresholds. | Use common prices on two complementary supports as described above. |
| [Strong Birch and Swinnerton-Dyer over the rationals](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-strong-Birch-and-Swinnerton-Dyer-conjecture-for-elliptic-curves-over-Q-December-25-2026/build/main.tex#L8998-L9025) needs growth control to recover a function from samples. | A long run of exact agreements at finite widths is insufficient. [A counterexample](NOTE_2026-12-29_AFFINE_WIDTH.md) and [a uniform error bound](NOTE_2026-12-29_AFFINE_COMPRESSION.md) separate exact and relative detection here. |

**Remaining question.** A uniform approximation in allocation width
does not compare the original signing minima across sizes. It shifts
the question about a fixed relative allocation gain to fixed widths
on actual minimizing sequences. The unmasked lift also has dependent
coefficients outside the independent-sign program.
