# Four new preprints and what their linear measurements see

15 December 2026. Differential literature scan and supporting proof
draft. The finite matrix arguments in §§2–5 are self-contained.
Only the interpretation as a measurement in the new paper relies on
its results. No change to the bounds on the original limit.

## 1. What changed

Compare the [previous catalogue](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/CONTENTS.md)
with [PR 9](https://github.com/openai/math/pull/9), merged at 07:46:08 UTC
on 15 December. The manuscripts are dated 14 December. The catalogue
goes from 748 manuscripts in 379 families to 752 in 380. In the Git
directory itself all 779 previous subtrees of `preprints/` have the
same name and tree hash. Four are new. These are different counts
because a directory count is not a catalogue count. The
[manifest](preprint_delta_20261215/scan.json) records both commit IDs,
both tree hashes and the source blobs. The comparison used the full
untruncated directory objects, with their Git hashes recomputed.
The first 300 filenames in the default comparison omit the new papers.

All four are in [family 385](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/history.md#december-14-2026).
This scan assesses applicability to our objective. It does not audit
the proofs of their number-theoretic claims. The
[Lean scope](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/385.md)
covers Beal and Fermat using a different Beal proof. It does not
cover the main results of the other three papers.

| Source and passage | Consequence for this project |
| --- | --- |
| [Simultaneous adelic comparison and arithmetic tensor geometry, §§1–2](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L215-L255) | One choice of local functional can price several tensors and scales before averaging. This permits differences on the same realization. It does not choose a common minimizing signing. For the [weighted cut code](NOTE_2026-12-15_WEIGHTED_CUT_CODE.md) the arithmetic loss is identically zero, as explained below. The joint linear measurement in §11 gives a different test. |
| [The Erdős–Mollin–Walsh conjecture and gaps in powerful progressions, §6](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L3665-L3735) | The marker cost uses a second moment over uniform assignments. For $Q_A$ this input is always $\binom n2$, by orthogonality of different spin pairs. For each row on $k$ spins it is $k$. The other mode requires a bound on every assignment. The second moment alone misses the optimizing spins. The product formula also has local terms, so this is a limitation of the marker cost alone. |
| [Absolute spectral height inequalities on the projective line, §§2 and 5](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L3298-L3339) | The joint correction permits dependent signals. Its variance input on a fixed collection of unweighted rows is still independent of their alignment. The height theorem requires arithmetic marks, flags and stability. Its quadratic form is on frequency data, with no identification with $Q_A$ supplied. The selection step in §7 is useful separately. |
| [Beal’s conjecture and primes of order three, §§1–2](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L113-L168) | Uses the height estimates on primitive sums of powers. The prime divisibility hypotheses and reduction to bounded search have no identified counterpart in the optimization over complete signings. |

**Existing tensors.** At every fixed placement, the geometric and
local values of a shared unit label of size $q$ on a set $S$ both equal
$W(S)\log q$ by the [direct sum rule](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L279-L296).
Products add and direct sums apply the same function to these values.
Induction gives equality for every tensor built in this way, including
both tensors in (1) of the weighted code note and the paired wires.
Varying scale or subtracting the two losses cannot help here. The
ordinary geometric values still distinguish cuts.

**Quadratic queries.** The [polynomial window theorem](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L9823-L9844)
uses fresh independent variables ranging over the full ring, at a
common floor. On those inputs all the nonzero coefficients of
$\sum_{i<j}A_{ij}X_iX_j$ have valuation zero. The formula returns full
capacity regardless of the signing. Its hypotheses do not allow one
to transfer the equality to a Gibbs measure on spins.

## 2. Specializing the joint linear test to binary labels

Write $n=k+t$ and partition a complete signing as
$$
 A=\begin{pmatrix}B&U^T\\ U&C\end{pmatrix},
 \qquad
 Q_A(x,y)=Q_B(x)+y^TUx+Q_C(y).
$$
Here $U$ is the $t$ by $k$ matrix of restored rows. We ask whether
one can use the new test on $U$, retaining even the exact matrices
$B,C$ separately, to recover the cost of this extension. The
[vertex comparison](NOTE_2026-12-14_VERTEX_PRICES.md) needs the
interaction with the same $x$ that pays the base energy.

Use the [determinant maximum and joint linear proposition](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L8279-L8317).
Take $p=q=2$ and [residue labels](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L7302-L7322) $z_j\in\{0,1\}$
with fresh independent uniform inputs. The spins are $x_j=1-2z_j$.
The two signs themselves would coincide modulo two. Use $Uz$ as
the readings. Passing to $Ux=U\mathbf1-2Uz$ adds constants and
multiplies each row by $-2$, a known shift of the determinant penalty.
Only the fresh binary experiment is considered here.

On a common radial band $[l,u)$ with $u/l\le2$, append the $k$
coordinate rows with tap heights $h_j$. Let $f_i$ be the heights of
the restored rows, above a common floor. With $r$ the radius, write
$\nu$ for the rescaled valuation, $\nu(0)=+\infty$ and $\nu(2)=\eta$.
The pointwise excess over the coordinate basis is exactly
$$
 D_U=\max_{\substack{I\subseteq[t],\,J\subseteq[k]\\|I|=|J|}}
 \left(\sum_{i\in I} f_i-\sum_{j\in J}h_j-
                   \frac{\nu(\det U_{I,J})}{r}\right).             \tag{1}
$$
Indeed, a choice of restored rows $I$ omits coordinate rows $J$.
Expanding along the remaining coordinate rows gives the indicated
minor up to sign. The empty minor gives zero score. The paper
integrates (1) over the band for the joint increment under the stated
label hypotheses. Our finite conclusions use only (1).

For two sign rows $a,b$, the determinant on columns $j,l$ has
absolute value $|a_j b_l-a_l b_j|$, either zero or two. It is two
exactly when $a_j b_j\ne a_l b_l$. Thus (1) sees precisely the
unordered split into agreement and disagreement, when all profiles
are allowed. In fact
$$
 D_U=\max\left\{0,\ \max(f_1,f_2)-\min_j h_j,\
 f_1+f_2-\min_{j\in S,\ l\notin S}(h_j+h_l)-\eta/r\right\},
 \qquad S=\{j:a_j=b_j\}.                                         \tag{2}
$$
Omit the last term for a trivial split. To test a pair, set those two
coordinate heights to zero, all others to $3H$ and the two row
heights to $H>\eta/l$, with floor zero. The score exceeds $H$
throughout the band exactly for a crossing pair. Repeating with one
fixed column recovers the split up to exchange. The
[exact two-row formula](NOTE_2026-12-15_WEIGHTED_CUT_CODE.md) also
needs the signs on those supports and their relation to the base.

## 3. How much can the missing alignment cost?

Write $\Phi(A)=\max_{x,y}|Q_A(x,y)|$ and let $A_z$ keep $B,C$
unchanged while replacing $U$ by $U\operatorname{diag}(z)$ for
$z\in\{\pm1\}^k$. Every absolute minor of $U$ stays unchanged, so
**all** the determinant tests (1) on this block agree, even if we
use all subblocks, column heights and valuations. Negating the
corresponding rows and columns of $B$ as well would merely relabel
spins. Here $B$ is fixed.

For example take the three-vertex all-positive base, a positive
joining edge and
$$
 U=\begin{pmatrix}-1&1&1\\-1&-1&1\end{pmatrix}.
$$
The full maximum is four. Switching the first base column of $U$
gives eight. To check directly, the agreement set is $\{1,3\}$.
For all equal base spins $Q_B=3$. The agreeing branch has absolute
maximum $4$ before and $8$ after the switch, and the other branch
gives $4$ in both. For nonconstant spins $Q_B=-1$ so both branches
are bounded by $4$.

**General bound.** For $t\ge1$ let $\mu_t$ be the mean absolute
sum of $t$ independent fair signs. Then
$$
 \max_z\Phi(A_z)
 =\max_{x,y}\big(|Q_B(x)+Q_C(y)|+\|U^Ty\|_1\big)
 \ \ge\ \Phi(B)+k\mu_t.                                          \tag{3}
$$
For fixed $x,y$ choose each column sign to align its contribution
with the sum of the internal energies, choosing either direction at
zero. These are finite maxima, so their order may be exchanged.
Fix $x$ maximizing $|Q_B|$ and average over uniform $y$. The first
term has mean at least $\Phi(B)$ by Jensen and $\mathbb E Q_C=0$.
Each column contributes $\mu_t$, with no independence between
columns needed.

* For every minimizing signing at a price $p$ satisfying
  [the supporting inequality (1)](NOTE_2026-12-14_VERTEX_PRICES.md),
  $\Phi(B)\ge m_{n-t}\ge m_n-pt$. For **every pair** of restored
  vertices the range with the same separate data is at least
  $n-2-2p$ since $\mu_2=1$. At $p=O(\sqrt n)$ this is linear,
  exceeding the desired $\sqrt n/\log^2 n$ accuracy. This applies
  at the supported orders in the unmodified norm problem.
* For **any** sequence with $\Phi(A)\le(1/2+o(1))n^{3/2}$ choose
  any $t=\lfloor n/5\rfloor$ vertices. For all sufficiently large
  $n$ the range exceeds $0.017 n^{3/2}$. Indeed, [CORE §6](../CORE.md)
  gives $\Phi(B)\ge (13/40)k^{3/2}$ eventually and supplies that
  upper hypothesis for minimizing signings. As
  $\mu_t/\sqrt t\to\sqrt{2/\pi}$, (3) divided by $n^{3/2}$ has
  lower limit at least
  $$
       \frac{13}{40}(4/5)^{3/2}+\frac45\sqrt{\frac{2}{5\pi}}
           >0.517 .
  $$
  For the last comparison use $\pi<22/7$ and square the two positive
  terms separately to bound them below by $0.232$ and $0.285$.
  The walk limit follows from
  $\mu_{2j}=2j\binom{2j}j/4^j$ and
  $\mu_{2j+1}=(2j+1)\binom{2j}j/4^j$ by Stirling's formula.
  The identities follow by induction since one more step increases
  the mean absolute value by the probability of being at zero.

These are separations between a signing and a competing extension
with identical block measurements. The competitor need not minimize
anything. They do **not** exclude one-sided bounds or a minimization
over orientations within each class.

## 4. The obstruction at the temperature of the deletion test

There is a pressure version even if some column signs are fixed.
Let $J$ consist of $m$ free columns. Hold the others at arbitrary
specified signs. Use the raw inverse temperature $\beta>0$ throughout,
$Z_A=\mathbb E\cosh(\beta Q_A)$ and $F_A=\log Z_A$. For a sum
$S_t$ of $t$ independent fair signs we have
$$
 \max_{z_J}(F_{A_z}-F_B)
       \ \ge\ m\,\mathbb E\log\cosh(\beta S_t).                    \tag{4}
$$
To prove this, sample $s=\pm1$ and $x$ from the base law proportional
to $\exp(s\beta Q_B(x))$ and take uniform $y$ independently. Average
$Z_{A_z}/Z_B$ over uniform free signs. The result is
$$
 \mathbb E_{s,x,y}
 \exp\left(s\beta\left[Q_C(y)+
           \sum_{j\notin J}z_j x_j (U^Ty)_j\right]\right)
 \prod_{j\in J}\cosh(\beta (U^Ty)_j).
$$
Each exponential's exponent has mean zero over $y$ for fixed $s,x$.
Taking the log of this average and applying Jensen gives the right
side of (4) as a lower bound. The largest ratio dominates its
average. In particular this does not lower-bound the smallest ratio.

Now take the selected signing from
[the two-spin comparison (11)](NOTE_2026-12-15_FLIP_SCORES.md),
conditional on oscillation, and $t=2$. Write $c=(\log n)^4$,
$\beta=c/\sqrt n$. Its actual $F_A-F_B$ is at most
$(3\alpha_n-2D/(\log n)^2)c\le(3/2+o(1))c$. Leave $m$ signs
free and fix the rest to their actual values. By (4) a signing
with the same measured data attains at least
$$
       \tfrac m2\log\cosh(2\beta)
                =\frac mn c^2(1+O(c^2/n)).
$$
For a fixed positive free fraction, this lower bound is of order
$c\sqrt n$ in the energy units $F/\beta$ of (11), compared with
the permitted $O(\sqrt n)$. A uniform upper bound of the size in (11) for every
completion consistent with these data would require
$m\le(3/2+o(1))n/c$. This restriction concerns revealing individual
column signs in addition to the separate blocks. It is not a lower
bound on arbitrary information or an argument against (11) itself.

There is no need to drop the operator bound by a large factor to see
this ambiguity. The block diagonal part has norm at most
$\|A\|_{\rm op}$, and the cross part has norm
$\|U\|_{\rm op}\le\|A\|_{\rm op}$ for every column orientation.
Thus $\|A_z\|_{\rm op}\le2\|A\|_{\rm op}$. Exact optimality of the
modified pressure need not survive.

## 5. What mixed readings restore

One fixed all-ones reference row appended to $U$ suffices to read
each row up to its own sign. The absolute minor with the reference
row on columns $1,j$ is $|U_{ij}-U_{i1}|$. This gives the relative
signs, while leaving the row sign free. With internal edges present,
this last ambiguity can matter if $C$ is held fixed.

There is a sharp distinction if one measures the full signing with
its rows on a common input. For four distinct vertices $i,j,k,l$,
$$
 |A_{ik}A_{jl}-A_{il}A_{jk}|=1-
          (A_{ij}A_{jk}A_{ki})(A_{ij}A_{jl}A_{li}).                \tag{5}
$$
Thus these absolute minors determine the relative signs of triangles
sharing an edge. Each can be extracted from (1) on the full matrix by
using just rows $i,j$ and suppressing all but columns $k,l$ as in
(2). The two selected columns have no zero entries in those rows.
The graph on triples joined when they share a pair is connected,
by replacing one vertex at a time. Hence all triangle products are
determined up to simultaneous negation. This last ambiguity is global
negation of $A$. After switching so every edge at the first vertex
is positive, the remaining edges are precisely the triangle products
through that vertex. This recovers $\Phi$ and the symmetric partition
function. For $n=3$ there is only one triangle and for $n=2$ only
one edge, so the same conclusion holds trivially.

Recovery alone amounts to having the original input. To extract an
order comparison one would need a bound on the effect of the mixed
readings. A concrete candidate is the
[choice before the next test](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L11716-L11788)
in the progression paper, extended to
[several candidate scales](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L10849-L10906) in the height paper.
They bound an accumulated discrepancy sublinearly over a product
of levels and control the drop on a reference extension. Greedily
choosing any increment above the average budget then forces a
stage at which every possible next increment is small. For us
the analogue must hold on one signing *before* the deleted set is
chosen. An estimate uniform over successive full-row changes, and
a reference change of order whose cost is known to the required
accuracy, have not been obtained. A bound for a single fixed
sequence of cuts would not supply this quantifier.
