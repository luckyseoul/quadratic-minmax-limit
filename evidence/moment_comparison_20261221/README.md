# Finite checks for the moment game

Soulkiller, 21 December 2026. Completed and parked. The [December 15
noisy game](../deletion_game_20261215/) already shows the strategic
advantage of redesign. These are separate checks for [moment prices](../NOTE_2026-12-21_MOMENT_PRICES.md),
with no implication for the asymptotic error or the [contact comparison](../NOTE_2026-12-21_CONTACT_SPREAD.md).

For a minimizing order-$n$ board of value $M$, the tangent test asks
for a survivor of score at most $(1-3/(2n))M$. Exact normalization
uses $((n-1)/n)^{3/2}M$. These are different tests.

* At order seven, $p=16,32,64$ and $\epsilon=1/p^2$, the average
  deletion fails the tangent test while the best succeeds. Of six
  Boolean classes, 28 and 41 remain possible minima at 16 and 32,
  joined by 39 at 64. All other signings outside the six have Boolean
  score at least 11 by parity and the existing exhaustive list.
* At order ten, $7\le p\le8$, $0\le\epsilon\le1/49$, **every** deletion
  fails exact normalization. Class 1975 of order nine succeeds.
  No uniqueness of an optimum or shortest edit distance is asserted.
  At $p=7,8$ and $\epsilon=1/p^2$ the same conclusions hold for the
  tangent test. At $p=9$, $\epsilon=1/81$, every deletion fails that
  test and the chosen redesign bound is inconclusive.

For the interval, the two order-ten Boolean classes 25983 and 30650
have score 13. Every outside class costs at least $15(48/49)>14.65$.
The $p=7$ dual boxes bound each orientation separately for 30650
and the new board, with caps 14.65 and 12.25. The $p=8$ primal laws
satisfy both orientation floors even at $1/49$. By nesting the
constraints, $14.39695<M\le14.65$ and all 20 deletions cost more
than 12.81221. Squaring verifies
$12.25<(9/10)^{3/2}M<12.81221$ throughout.

## Record

Two 36-worker runs proposed 771 laws and price vectors each using
[linear programming](../../scripts/moment_search.py). The groups used
$p=16,32,64$ and $p=7,8,9$. The [integer verifier](../../scripts/moment_contact.py)
bounds each penalized maximum using stationarity in every orthant.
The [sharper verifier](../../scripts/moment_boxes.py) subdivides boxes
and bounds the quadratic remainder by a checked spectral cap.
[Six upper bounds](../../scripts/moment_crossover.py) and the associated
primal comparisons are stored in [crossover.json](crossover.json).

The final run of `python3 -B scripts/check_moment_comparison.py --replay`
from the staged root returned zero. It recomputed all 1,542 enclosures,
the six sharper bounds and the finite implications. An earlier check
incorrectly expected five order-seven classes. The input already
contained all six and the checker now verifies their exact IDs.
This was a replay with the same rational routines, without an
independent implementation. No further run is needed.

[Inputs](inputs.sha256) · [Subdivision sources](boxes.sha256) ·
[Compressed records and report](outputs.sha256) · [Check manifest](check.sha256)
