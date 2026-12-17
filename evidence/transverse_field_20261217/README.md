# Testing how the player's state changes

17 December 2026. Numerical checks of the [transverse field
comparison](../NOTE_2026-12-17_TRANSVERSE_FIELD.md).

The [previous exhaustive games](../deletion_game_20261215/exact/)
give every class minimizing the hard score up to order ten.
Equation (1) of the new comparison applies to each signing
individually. The loss is at most $2n^{3/2}/(3K)<2$ for the
orders and $K$ tested below. Since all hard scores at a given
order have the same parity, this excludes every signing outside
the stored hard minima. We use no classification of the smaller
board after deleting a vertex.

The new [table](table.json) is a floating point calculation.
For each candidate class, minimize a convex function of $T$
on $[0,\sqrt n/K]$ numerically. Use the class with the smallest
computed value. The table includes all candidates and flags
values within $10^{-7}$ as possible ties. For every choice of
removed row we compute three savings at the same $T$, testing
both orientations separately before taking maxima.

1. Use (5), with a two-dimensional trial space.
2. In (6) hold the first component along the smaller game's
   maximizing vector, allowing an arbitrary second component.
3. Take the full difference of top eigenvalues. The key
   `exact_change` refers to this uncompressed formula. All
   reported eigenvalues are numerical.

The best row for each comparison at $K=12$ gives these results.
The target is $3F_n/(2n)$.

| Order | Class | Two dimensions | First component fixed up to scale | Full difference | Target |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1 | 0.82793 | 0.85283 | 0.85567 | 1.34656 |
| 5 | 4 | 0.01572 | 0.01728 | 0.13242 | 1.11989 |
| 6 | 13 | 0.62311 | 0.63875 | 0.66919 | 1.10438 |
| 7 | 37 | 1.74165 | 1.75126 | 1.93286 | 1.76325 |
| 8 | 213 | 0.62163 | 0.66079 | 0.66889 | 1.67007 |
| 9 | 1975 | 1.64473 | 1.66514 | 1.70116 | 1.77054 |
| 10 | 30650 | 0.51562 | 0.54056 | 0.59206 | 1.76317 |

At order 7 freeing the first component changes which side of
the target is reached. Six deletions give the same values to
the precision displayed. Removing vertex 6, numbered from zero,
gives only 0.00464 for the full difference. At $K=40,100$ the
first test already reaches the target at order 7. The small games
cannot settle an eventual inequality or the allowed error in (7).

The [script](../../scripts/transverse_field.py) uses global spin
reversal. The full maximizing vector is even by uniqueness and
positivity. Multiplying a smaller maximizing vector by the row
field gives an odd vector. Thus the second test can be done with
only the odd block and scalar root finding. The [checks](../../tests/test_transverse_field.py)
use all spin configurations and direct compression at order
seven, with independent derivative bisection for the temperature.
They also test the Schur complement in (6), the block quantities
(9) and (10), and the exponential bound (13).

On Soulkiller, stage the files in [the manifest](inputs.sha256)
relative to the root and run in the fresh copy.

```sh
sha256sum -c inputs.sha256
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 timeout 180 python3 -B scripts/transverse_field.py --workers 32 --out table.json && sha256sum table.json
```

The [initial run](initial/result.json) on [these inputs](initial/inputs.json)
had 16 dimension mismatches in the block check. The cross matrix
in the test carried an extra transpose. With that corrected and
the tolerances unchanged, the [new run](result.json) on [the
updated inputs](inputs.json) passed all 67 tests.
