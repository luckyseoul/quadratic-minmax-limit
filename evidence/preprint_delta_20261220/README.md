# How much must the observer see at order ten?

20 December 2026 · [Research notes](../NOTE_2026-12-20_PREPRINT_DELTA.md) · [Source manifest](scan.json) · [Checksums](SHA256SUMS)

On the [recorded order-ten optimum](../deletion_game_20261215/README.md#an-exact-four-edit-barrier)
the observer can communicate just **one bit**. Inspect the flips at
$(0,1),(0,4),(0,8),(0,9)$. If any flipped, delete vertex 0.
Otherwise delete vertex 3. Keep every surviving sign. In the entire
interval $31/512\le q\le 33/512$ this reaches the slope target with
at least $0.02066$ to spare. Three inspections cannot do this
throughout the interval, even adaptively and with full communication.

If the observer must send the **parity** of a preselected subset of
flips, include $(0,7)$ as well. Delete 0 at odd parity and 3 at even
parity. The margin is at least $0.00403$ on the same interval.
No product on four or fewer positions suffices throughout.

## Game and scope

The fixed template is class 25983, with negative neighbors represented
by the set bits of the ten row masks in vertex order starting at zero.

```text
0  480  864  192  768  646  270  554  86  180
```

Each of the 45 signs flips independently with probability $q$. The
observer reads whether specified signs flipped, then names a vertex
to delete. The responding player optimizes the absolute quadratic
score separately on the full and remaining boards **after** the
noise. The saving is their difference in expectation. Write $M$ for
the expected full maximum. The target is $3M/20$. By the
[earlier interval certificate](../deletion_game_20261215/exact/interval.json),
this $M$ equals $M_q(10)$ throughout the interval.

The [previous game](../deletion_game_20261215/README.md) requires
choosing the vertex and edits **before** the flips. It needs four
edits here. Our rules use zero edits and make a decision after
observations. Conditional survivor laws need not be ordinary noisy
templates. A finite success has no implication by itself for the
large-order recurrence. See [the comparison allowing product
queries](../NOTE_2026-12-20_PARITY_REPAIRS.md) for its hypotheses and
error, and [the bound against preselection](../NOTE_2026-12-20_PARITY_PRICES.md)
for a limitation.

## Exact thresholds

At $q=1/16$ the full mean is $17.6384675682$, the target is
$2.6457701352$, and every fixed deletion saves $2.4505416148$.
The table gives optimal savings rounded to six decimals. All decisions
about success use integers. Adapting an inspection means its identity
can depend on earlier observed signs. One bit means choosing between
two vertices agreed before any observation.

| Inspections | Preselected, all answers | Adaptive, all answers | Preselected, parity |
|---:|---:|---:|---:|
| 1 | 2.525107 | 2.525107 | 2.525107 |
| 2 | 2.599794 | 2.600030 | 2.585450 |
| 3 | 2.662484 | 2.670346 | 2.624866 |

* **Three answers.** Of the 14,190 triples, exactly 990 suffice
  when the observer sends all three answers. An optimal example
  asks about $(0,6),(0,7),(2,7)$ in order. For flip indicators
  $a,b,c$ use index $a+2b+4c$ into the zero-based list
  $[4,6,0,3,2,2,7,3]$ of vertices.
* **A single bit.** Among all preselected triples and all Boolean
  functions of their answers, the best saving is $2.643948324$.
  With adaptive inspection the best one-bit policy saves
  $2.647204754$ and decides between 0 and 3. Its full decision
  tree is in [the exact record](corrected/values.json) under
  `triple.rates.32` for `deletions` equal to `[0,3]`.
  Both rates in this file are numerators with denominator 512.
* **Four positions.** Of the 148,995 four-element sets, exactly
  1,560 can reach the target using a single Boolean answer, including
  70 by parity. The best Boolean answer is the four-edge rule at the
  top of this page, saving $2.691925174$. Parity on those same four
  positions saves $2.657555380$. Every shorter parity fails.
* **A whole row.** On row zero the best unconstrained single bit
  saves $2.780274403$. Reporting whether any of the nine flipped
  saves $2.757254215$, reporting parity saves $2.652350433$
  and reporting the entire pattern saves $2.948032$ to six
  decimals. The best parity within this row uses seven positions
  and saves $2.685037970$. [Row details](interval/values.json).

At $q=31/512$ the target is $2.6306120264$. Even the best adaptive
three-inspection policy with unrestricted messages saves only
$2.6285894936$. Of the four-element sets, 250 admit a successful
one-bit rule and none admit a successful parity. To exclude shorter
parities too, use that *all* policies with at most three individual
inspections fail here. At the center and at this endpoint the
four-position rule above maximizes the one-bit saving among sets
of size four. The interval assertion requires only feasibility
between the endpoints.

The [linear projection](../NOTE_2026-12-20_PARITY_PRICES.md#3-one-question)
explains $0.229760645$ of the four-sign rule's $0.241383559$
advantage over preselection at $1/16$. For the five-sign parity
it explains $0.190301635$ of $0.222422629$. In particular the
linear part alone misses the target for this parity.

## Verification

The three scripts use the stored order-nine and order-ten Hamming
shell sums. They do not regenerate signing classes. For a template
let $H_s$ sum the maximum over all outcomes at Hamming distance $s$.
A switched or relabeled template has the same sums.

1. [At the center](../../scripts/deletion_game_queries.py) evaluate
   the order-nine polynomials with integer weights $15^{36-s}$.
   For each deletion and set of observations, look up all reversals
   of subsets that survive. To undo the noise on one observed
   coordinate, replace a pair $x,y$ of means by
   $(15x-y,15y-x)/14$. The code checks divisibility and restores
   both original means. Repeat on each observed surviving coordinate.
   Weight by the probability of **all** answers, including those on
   deleted edges, putting every cost over $16^{45}$. For each set and
   answer pattern minimize over the allowed deletions. For adaptive
   inspection choose the next edge minimizing the sum of the two
   child costs, which already include the history probability.
   A shorter policy can inspect extra signs and ignore the answers.
   The [center record](queries/values.json) includes the decision trees.
2. [For an interval](../../scripts/deletion_query_interval.py)
   use odds $z=q/(1-q)$. Pad the survivor polynomial by $(1+z)^9$.
   With $u$ indexing a subset of template reversals, each observation
   solves $H_u=L_u+zL_{u'}$, where $u'$ toggles that position.
   Recursively subtract the preceding coefficient at $u'$ and verify
   the last coefficient. Multiply each final row by $z^s$ for the
   observed flip count $s$. Summing rows must restore the padded
   polynomial. If $C$ is the sum of rows under a rule and $H$ the full
   polynomial, the margin is $(17H-20C)/(20(1+z)^{45})$.
   Substitute $q=(a+bv)/(D(1+v))$ with $v\ge0$. Divide coefficient
   $j$ of the resulting numerator by $20D^{45}\binom{45}{j}$.
   The margin is a convex combination of these ratios, including
   both endpoints by continuity. This proves the uniform lower
   bounds. To bound all depth-two trees, minimize **each coefficient**
   of the survivor cost at each decision node. This relaxes the
   decision problem, proving a shortfall of at least $0.02059$
   throughout the interval. [Interval record](interval/values.json).
3. [For arbitrary bits](../../scripts/deletion_query_robust.py)
   generate and check 20 permutations taking the full signing to
   itself up to switches and a common sign. These preserve all
   scores, including the deletions, after relabeling. The code
   verifies coverage of 14,190 triples by 770 representatives
   and 148,995 quadruples by 7,667 representatives. For a triple
   restore each labeling, permuting both answer bits and output
   vertices, before the adaptive recursion. For a single bit, fix
   the two possible vertices in advance and optimize at each leaf.
   Five pair representatives suffice for adaptive triples. The
   unrestricted triple optima agree with step 1 at the center.
   For quadruples enumerate every pair on every representative.
   Re-evaluate the reported depth-three trees by conditioning on each path
   in the order visited. For a separate row check sum over subsets
   of flips for the no-flip event and apply the Walsh transform for
   even parity. The row and unrestricted computations agree on
   every margin coefficient for the four-edge witness.

## Run record

[Checksums](SHA256SUMS) cover the input manifests, run records, scan
and integer outputs. The scripts use NumPy and pynauty. Each
`result.json` gives the command in its own hashed staging tree on
Soulkiller. To regenerate the complete final table from the center
and interval records use the command in [robust](robust/result.json)
with the current script. The [corrected
table](corrected/values.json) is the one to read.

* [Initial census](robust/values.json) computed the triples, quadruples
  and parity correctly. Its secondary row search for a no-flip
  witness used the reverse direction for subset summation and
  returned no such witness. The [first correction](rows/result.json)
  stopped on comparing tuples to JSON lists. The [final
  correction](corrected/result.json) checks the same parity record
  after JSON conversion, reuses the unmodified census and verifies
  the missing row result against the unrestricted census.
* [Informed deletion](informed/result.json) passed 59 cases and
  [posterior dependence](posterior/result.json) passed 64.
  [Terminal comparison](terminal/result.json) initially passed 44
  and failed once because an eight-board array split into 16 chunks
  produced an empty maximum. Limiting chunks to the board count
  gave [12 passes](moment/result.json) for the affected group,
  plus 33 unaffected cases.
* [Prices](prices/result.json) passed the 12 moment tests. The
  18 decision tests initially passed a NumPy Boolean into a Python
  range. Converting the row to a Python list gave
  [18 passes](linear/result.json). Across the four files this is
  **198 distinct passing checks**. No test threshold changed.
  These are targeted finite checks of the derivations. The
  all-orders claims require proof review.

In the prices note, (3) and (4) were separated into two displays
after the runs for KaTeX compatibility. The input records retain
the hash of the combined display. No formula or test changed in
this typesetting correction.
