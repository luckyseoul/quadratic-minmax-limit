# How much does it cost to preserve the normalized score?

21 December 2026. Finite Boolean comparison. The [order-15 board](../K15_exact_minimizer_20260911.json)
has score 27. The [order-16 witness](../m16_phi30_witness_20260911.json)
has score 30. No optimality at 16 is assumed. Statements about the minima
at 13 through 15 retain the [external completeness assumptions](../NOTE_2026-09-02_EXTERNAL_N12_N15_CERTIFICATE_AUDIT.md).
The distances to the specified score caps stand independently of those assumptions.

## The distinction at order 14

For a host of size $N$ and score $F$, a survivor score $P$ at order $k$
preserves the normalized score if $N^3P^2\le F^2 k^3$. Every spin score
has the parity of $\binom{k}{2}$. At $k=14$ the effective cap is 23 for
both hosts, versus 21 in the [table](../exact_m_table.json). This is the
only layer in this comparison where parity permits a larger score than
the table. At $15\to11$ the effective cap is 15, below the minimum 17.

Each row gives the number of survivor sets with the indicated pair of
minimum edit counts. Edits reverse distinct unordered edges. The target
allows every signing under the cap, so relabeling and switching the target
are already included.

| Host | To 23 | To 21 | Count |
|---|---:|---:|---:|
| 15 | 0 | 0 | 2 |
| 15 | 5 | 6 | 13 |
| 16 | 5 | 6 | 1 |
| 16 | 6 | >6 | 4 |
| 16 | >6 | >6 | 115 |

**Structure of the thirteen cases.** Vertices 0 and 14 on the stored
15-board each have all incident signs positive. Deleting either leaves
the score-21 board. On deleting any other vertex $v$, use either of
these two vertices to replace $v$. Reverse its six edges to the negative
neighbors of $v$. This reproduces a score-21 deletion up to relabeling.
Omitting any one reversal changes each spin score by at most two,
so gives score at most 23. The two sets of six edges are disjoint.

The [last enumeration](paths14.csv) proves exhaustiveness on these
labeled boards. For each of the 13 deletions there are precisely two
six-edge solutions at 21 and twelve five-edge solutions at 23. Thus
every shortest five-edge solution extends **uniquely** by one edge.
Across the 13 deletions this accounts for 156 five-edge solutions and
26 six-edge solutions. This explains a special role for duplicated
vertices in this example. It gives no estimate on how often such
vertices occur in large minimizing boards.

More generally, when a signing has two vertices with identical signs
to the others, deleting either gives isomorphic boards. After deleting
another vertex, one can copy its incident signs onto either duplicate.
The edit count is the number of disagreements between that duplicate
and the deleted vertex on the surviving labels other than the copy.
Each omitted correction increases the guaranteed score cap by at most
two. This gives upper bounds only. The lower bounds and uniqueness in
the table above use the finite enumeration.

## What was checked

* [First pass](summary.json) and [individual cases](cases.csv.gz).
  Every survivor set of size $8\le k<N$ on the two hosts, 55,585 in all.
  The three caps are the table value, the normalized score test above,
  and the tangent test $2NP\le F(3k-N)$. Histograms count distances
  0, 1, 2, 3 and greater than 3. The last bin censors distance. No
  normalized target cost less within that radius. In 39 cases from
  15 to 11 the table value was reachable in three edits and the normalized
  target impossible. The verifier checks coverage, uniqueness, ordering
  of the two analytic targets and a full spin replay of one successful
  example per occupied distance, target and layer.
* [Second pass](layer14.csv) checks both relevant thresholds through
  radius six for all 135 sets. Columns are host order, retained bit mask,
  cap, distance and edit list. A distance of $-1$ means greater than
  the radius in both CSV files. Edges use zero-based lexicographic
  order on the retained vertices in increasing label order. The
  [NumPy checker](../../scripts/verify_repair14.py) recomputed both host
  scores, replayed all 36 positive witnesses against all spins and checked
  agreement to radius three on all 270 distances. Exclusions beyond the
  replayed radius rely on the search code.
* [Final pass](paths14.csv) counts labeled edit sets, without counting
  different orders of the same edits. Columns give the deleted vertex,
  counts at five and six edits, number of distinct five-edge subsets
  of successful six-edge sets, and counts of stars at five and six.
  Every such subset was checked for membership in the five-edge list.
  The last two searches use the same branching principle.

For the [first search](../../scripts/repair_targets.cpp), one spin from
each antipodal pair suffices. An edit changes its score by two in
absolute difference, so a spin with $|Q|+2d$ below or equal to the
smallest cap can be skipped at distance $d$. For the
[second](../../scripts/repair14.cpp) and [final](../../scripts/repair_paths14.cpp)
searches, orient each spin's edge contributions so the initial sum is
positive. A violated spin with current sum $q$ and cap $g$ needs at least
$(|q|-g)/2$ unused edges whose current contributions have the sign of
$q$. Split the remaining possibilities by the first such edge included.
Exclude earlier helpful edges in this branch and keep all other choices.
This covers every feasible completion once. The last search stops at
the first feasible node on a path and asserts it has used the full
budget, justified by the prior exclusion of shorter solutions.

## Reproduction

Soulkiller had 88 available logical CPUs and low load. The two main
searches used 44 threads and the final search used 13, one per deletion.
The first build of the second search lacked the cstdint header, which
was added before obtaining results. Use a fresh directory from the
repository root with GNU C++17, OpenMP, Python 3.10 or later and NumPy.
The input digests cover the source boards, table and original pass.
The follow-up manifest covers the extra sources and their results.

```sh
set -eu
repo=$PWD
ref=$repo/evidence/repair_targets_20261221
work=$(mktemp -d)
cp scripts/repair_targets.cpp scripts/repair_targets.py scripts/repair14.cpp \
   scripts/verify_repair14.py scripts/repair_paths14.cpp \
   evidence/K15_exact_minimizer_20260911.json evidence/m16_phi30_witness_20260911.json \
   evidence/exact_m_table.json "$work/"
cd "$work"
sha256sum -c "$ref/inputs.sha256"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=44 LC_ALL=C
for name in repair_targets repair14 repair_paths14
do
    g++ -std=c++17 -O3 -Wall -Wextra -march=native -fopenmp "$name.cpp" -o "$name"
done
python3 -B repair_targets.py prepare > board.txt
./repair_targets < board.txt > cases.csv
python3 -B repair_targets.py verify < cases.csv > summary.json
gzip -n -c cases.csv > cases.csv.gz
sha256sum -c "$ref/outputs.sha256"
./repair14 < board.txt > branches
sort branches > layer14.csv
python3 -B verify_repair14.py
OMP_NUM_THREADS=13 ./repair_paths14 < board.txt > pathdata
sort -n pathdata > paths14.csv
sha256sum -c "$ref/followup.sha256"
```

Different gzip implementations may encode the same CSV differently.
Compare decompressed bytes in that case.
