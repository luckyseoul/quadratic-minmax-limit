# What survives in the pressure series at large orders

16 December 2026. Research draft for independent review.

The [two temperatures](NOTE_2026-12-15_COMPLETION_COSTS.md)
let the signs of the edges and the spins both vary. We keep
that feature, and give the player a separate temperature just
for choosing which orientation to maximize. With this change
**every fixed Taylor coefficient converges** as the order grows.
All of the limiting coefficients are independent of the
orientation temperature in the stated range. Using the ordinary
symmetric spin sum instead gives divergent coefficients starting
at degree 18.

The proof counts vertices in products of closed walks. In
particular, the stored classes through order ten give exact
polynomials in the board size for all coefficients through
degree 20. The result concerns derivatives at zero. A passage
to real positive arguments would require more.

## 1. An approximation of the original minimum

Let $A$ be a complete signing on $n$ vertices,
$Q_A(x)=\sum_{i<j}A_{ij}x_ix_j$, $\Phi(A)=\max_x |Q_A(x)|$ and
$\alpha_n=\min_A\Phi(A)/n^{3/2}$. The spins $x_i$ and signs
above the diagonal of $A$ are all independent and fair in the
averages below. Define the following functions of the **raw**
coupling $t$.
$$
 \begin{aligned}
 Z_\pm&=\mathbb E_x\exp(\pm tQ_A(x)),\\
 a&=(\log Z_+ + \log Z_-)/2,\qquad
 b=(\log Z_+ - \log Z_-)/2,\\
 F(t,y)&=a+y^{-1}\log\cosh(y b),\qquad F(t,0)=a,\\
 H_n(t,y,z)&=\log\mathbb E_A\exp\!\big(z F(t,y)\big).
 \end{aligned}                                                       \tag{1}
$$
The logs near zero use the branches equal to zero at $t=0$.
For $d,\lambda>0$ put
$$
 V_n(c;d,\lambda)=-\frac{H_n(c/\sqrt n,d/n,-\lambda n)}{\lambda n^2}.
$$
This weights each signing by the inverse power of a spin sum.
The usual $\log\mathbb E_x\cosh(tQ_A(x))$ is $F(t,1)$, i.e.
$d=n$. At $y=0$ we instead get half the log product of the
two phase sums, as in [the split endpoint (21)](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#7-endpoint-scope-and-provenance).

For real $c\ge0$,
$$
 c\alpha_n-(1+1/d)\log2
 \ \le\ V_n(c;d,\lambda)
 \le\ c\alpha_n+\frac{\log 2}{2\lambda}.                            \tag{2}
$$
Indeed the larger spin log is between $c\Phi(A)/\sqrt n-n\log 2$
and $c\Phi(A)/\sqrt n$. Replacing $|b|$ by $y^{-1}\log\cosh(y b)$
costs at most $(\log2)/y$. Finally the minimum of $F/n$ differs
from the negative log average by at most
$\binom n2\log 2/(\lambda n^2)$ by retaining one signing.
Thus even for **one fixed** pair $d,\lambda>0$, convergence of
$V_n(c;d,\lambda)$ at an unbounded set of positive $c$ would
imply convergence in the original question. In fact
$(\limsup\alpha_n-\liminf\alpha_n)c$ could not exceed
$(1+1/d+1/(2\lambda))\log 2$ there.

## 2. A polynomial in the number of vertices

Let $P_{jpk}(n)$ denote $j!$ times the coefficient of $t^j y^p z^k$
in $H_n$. The quadratic term of $H_n$ is $z\binom n2 t^2/2$.
Only even $j$ occur, by (1).

**Theorem.** For $j=2m\ge4$ and $k\ge1$, $P_{jpk}(n)$ is an
integer linear combination of $\binom nv$. For a nonzero term
the largest $v$ satisfies
$$
 \begin{array}{ll}
 v\le m,\qquad v+k\le m+2 & (p=0),\\
 v\le m,\qquad v+k\le m+p & (p>0).
 \end{array}                                                         \tag{3}
$$
There are no powers $k>j/4$ at these orders. Consequently each
fixed coefficient in $c$ of $V_n$ has a limit polynomial in $\lambda$,
with error $O_{j,d,\lambda}(1/n)$. In that coefficient, all the
terms involving $d$ add to $O_{j,d,\lambda}(1/n^2)$.
The same limits hold if $d$ grows as $n^{o(1)}$, including
$d=\log n$.

To see the consequence, the contribution of $P_{2m,p,k}$ is
$$
 \frac{(-\lambda)^{k-1}d^p}{(2m)!}\,
               n^{k-m-2-p}P_{2m,p,k}(n).                           \tag{4}
$$
In particular only $p=0$ and $v+k=m+2$ can contribute to the
limit for $m\ge2$. At degree two the answer is $(n-1)/(4n)$.

### Proof of the count

For a finite list of random variables the joint cumulant is the
coefficient of $u_1\cdots u_l$ in the log of the moment generating
function with one variable $u_i$ per entry. It is multilinear by
expanding the log, and vanishes if the list can be split into two
nonempty independent sublists by factorization. Equivalently sum
over partitions of the list, multiplying the moments on their
parts by $(-1)^{r-1}(r-1)!$ for $r$ parts. This follows by grouping
the ordered parts in the expansion of the log.

The log of the positive spin sum expands in spin cumulants of
edge products $x_i x_j$ times the corresponding products of
$A_{ij}$. Use the following observations.

* In a nonzero spin cumulant the multigraph of edge occurrences
  is connected on its incident vertices and all degrees are even.
  Disjoint vertex sets give independent products. Odd degree
  forces zero by the spin symmetry at that vertex. Thus one can
  record these edges by a single closed walk, traversing each
  occurrence once. One can build the walk by following unused
  edges up to a return, then splicing in cycles until exhausted.
* A spin cumulant supported on a forest uses only one distinct
  edge. Indeed the products on the distinct edges of a forest
  are independent by assigning spins from a root in each tree.
  The occurrences of that one edge must have even count.

In $F$ the part $a$ uses one even walk per term. Its length-two
contribution is deterministic. Remove this contribution since it
passes through the outer log as just the stated quadratic term.
Each remaining even walk has length at least four. The other
part of $F$ uses a group of $r\ge2$ odd walks, $r$ even, from
the term in $b^r$ of $y^{-1}\log\cosh(y b)$. It contributes
a factor $y^{r-1}$. Each odd walk has length at least three.

For $z^k$ take a joint cumulant over the independent edge signs
of $k$ such factors, divided by $k!$. If $q$ factors use groups
of odd walks, then $q\le p$, there are $p+q$ odd walks, and the
total number of walks is $k+p$. The total number of edge
occurrences is $2m$. Each factor has at least four occurrences,
giving $k\le j/4$. A nonzero outer cumulant requires that

1. every original edge occurs an even number of times in total,
   by symmetry of the independent edge sign in every term of the
   partition formula,
2. the $k$ factors are connected by sharing original edges, since
   factors on disjoint edge sets are independent.

All contributions with the same identifications of vertices
can be grouped by their $v$ incident labels. There are $\binom nv$
choices of these labels with a canonical increasing order. The
contribution for each choice depends only on the abstract pattern
of incidences. The exponential Taylor coefficients in $t$ are
integers even with $y,z$ kept formal. Indeed the derivatives of
$\log Z_+$ at zero are integer polynomials in the signs, with
$a,b$ simply selecting their even and odd degrees. The derivatives
of $\log\cosh$ at zero are the cumulants of a fair sign.
Expanding an exponential of a series with zero constant term
groups derivatives into set partitions, so its exponential
coefficients also remain integral. Averaging the signs sets
each monomial to zero or one, and the final log uses the same
integer partition formula. Restricting to a specified set of
incident labels preserves integrality, also by inclusion and
exclusion on subsets. This proves the asserted polynomial form.

Every connected component of the union on original vertices
containing a cycle has at least as many distinct edges as vertices.
If there is a tree component, its walks are single-edge repetitions
by the forest observation. They are deterministic in the signs
and cannot belong to an odd group. Thus the only possible case is
one factor with one edge, giving $v=2\le m$. In every other case
$v$ is at most the number of distinct edges, hence at most $m$.

### The sharper count using shared edges

Now group the individual walks into components by **edge** sharing,
before grouping them into the $k$ factors. Consider one component
with $f$ walks and $2l$ occurrences, using $w$ vertices.
Every original edge has even multiplicity within this component.
We claim
$$
                         w+f\le l+2.                                \tag{5}
$$

Pair the occurrences of each original edge. The graph on the
walks joining the two walks of every pair, allowing loops, can
be made connected. In any pairing it has no bridges. Otherwise
sum the walks on one side of a bridge modulo two. All pairs but
the bridge cancel, leaving just one nonloop original edge. This
contradicts even degrees. If the pairing graph is disconnected,
two different components have pairs using the same original edge
by connectivity under edge sharing. Take one such pair in each
and pair across instead. Neither component disconnects on removing
its pair, so this reduces the number of components. Repeat.

On the original $w$ vertices take one edge per pair with its
original endpoints, allowing parallel edges. This connected
multigraph has a space of even subgraphs over the field of two
elements of dimension $l-w+1$. Indeed any choice off a spanning
tree has a unique completion on the tree by successively resolving
leaves. The $f$ walks give vectors in this space by taking parity
of use of each pair. A sum of these vectors is zero exactly when
the corresponding set of walks has no crossing pair. Connectivity
of the pairing graph makes the dimension they span $f-1$.
This proves (5).

With $h$ components of walks, summing (5), possibly counting some
vertices several times, gives
$$
                       v+k+p\le m+2h.                                \tag{6}
$$
When $p=0$ each factor is one walk, so $h=1$. When $p>0$ each
component contains at least one odd walk. Otherwise it would
consist of entire single-walk factors, separated from the other
factors contrary to outer connectivity. Each component has even
total length and thus at least **two** odd walks. Consequently
$2h\le p+q$ and
$$
                     v+k\le m+q\le m+p.                              \tag{7}
$$
This proves (3).

## 3. Why the scale of the orientation matters

Suppose $0\le d=d_n\le n$ and fix $\lambda>0$. At every fixed
integer $r\ge3$,
$$
 [c^{6r}]V_n(c;d,\lambda)
 =\frac{(-\lambda)^{r-1}}{2r\,6^r}\frac{d^r}{n^2}
   +O_{r,\lambda}\left(1+\frac{d^{r-1}}{n^2}+\frac{d^r}{n^3}\right).
                                                                    \tag{8}
$$
In particular for the ordinary symmetric pressure $d=n$ the
first divergence is $\lambda^2 n/1296+O_\lambda(1)$ at degree 18.
In the whole interval $[0,n]$, all fixed coefficients are bounded
if and only if $\log(1+d_n)=o(\log n)$. In that case they all
converge.

Indeed $q$ in (7) counts factors with at least six occurrences
each. By (4) and (7), for $p>0$ each fixed pattern contributes
$O_{r,\lambda}(d^q(d/n)^{p-q}/n^2)$. Thus $q\le r-1$ fits
the error. If $q=r$, there are exactly $r$ factors, each equal
in its leading degree to $y t^6 T^2/2$, where
$$
                     T=\sum_{i<j<k} A_{ij}A_{jk}A_{ki}.
$$
In fact $T$ is the cubic coefficient of the spin log by the
spin expectation on triples.

For each fixed $l$, the moment of $T^{2l}$ is
$(2l-1)!!(n^3/6)^l+O_l(n^{3l-1})$. For a nonzero contribution
each edge occurs at least twice, so at most $3l$ vertices
are possible since all vertices have degree at least two in
the simple union. Equality requires a disjoint union of cycles,
necessarily triangles, each used twice. Pair the positions and
assign distinct disjoint triangles, giving the displayed count.
Consequently the cumulant of order $r$ of $T^2/2$ has leading
term $(r-1)!(n^3/6)^r/2$, with error $O_r(n^{3r-1})$.
For example the leading moments are those of a squared normal
divided by two with the corresponding variance, whose generating
function is $(1-un^3/6)^{-1/2}$ by the binomial series.
Insert this cumulant divided by $r!$ in (1) to obtain (8).

Below degree 18 we have $q\le2$, giving boundedness at $d=n$.
If $d_n\ge n^\epsilon$ along a subsequence for any $\epsilon>0$,
choose $r>2/\epsilon$. Then the leading term in (8) dominates
all errors along that subsequence. This proves the necessity.
Sufficiency follows from (3)–(4). For both $d=\log n$ and $d=n$,
$F(t,d/n)/n$ differs from the larger normalized spin log by at
most $(\log2)/d=o(1)$ at real arguments, uniformly over the
signings. This real comparison does not carry over to derivatives.

## 4. Exact coefficients through degree twenty

At fixed $d,\lambda$ the nonzero coefficient limits are as
follows through degree 20. Each row gives the coefficient in
ordinary powers of $c$.

| Degree | Limit |
| --- | --- |
| 2 | $1/4$ |
| 8 | $-\lambda/16$ |
| 12 | $-\lambda/24+\lambda^2/12$ |
| 14 | $\lambda^2/4$ |
| 16 | $-\lambda/32+\lambda^2/4-3\lambda^3/16$ |
| 18 | $7\lambda^2/12-7\lambda^3/6$ |
| 20 | $-\lambda/40+\lambda^2/2-25\lambda^3/8+11\lambda^4/20$ |

The [calculation](../scripts/pressure_series.py) uses the
[stored orbits](deletion_game_20261215/exact/) under switching
and permutation. Both preserve the spin law. Each orbit at
$n\ge3$ has weight given by its stored size divided by
$2^{\binom n2-n+1}$, since the common switching factor is
$2^{n-1}$. For $n=3$ use the two triangle signs directly.
Orders zero and one give zero, and order two gives
$z\log\cosh t$. Larger orders through ten use the stored
representatives and sizes, checking each maximum and the total
weight. The code uses ordinary integer arithmetic on exponential
coefficients in $t$. For a series $M$ with value one at zero,
compute the log by $M'=M(\log M)'$. For divided powers use
$(f^r/r!)'=f' f^{r-1}/(r-1)!$. These recurrences keep both $y$
and $z$ as variables. Take the forward differences at zero of
$P_{jpk}(0),\ldots,P_{jpk}(10)$. By (3) these are its exact
coefficients in the binomial basis, since taking a forward
difference replaces $\binom nv$ by $\binom n{v-1}$.

The [polynomial table](pressure_series_20261216/coefficients.json)
records these differences as `newton`, starting at $v=0$,
omitting trailing zeros and the known quadratic term. The
fields `degree`, `phase_power` and `factors` are $j,p,k$,
respectively. The limit uses $1/v!$ for the leading ordinary
coefficient of $\binom nv$ in (4). The [independent checks](../tests/test_pressure_series.py)
use direct power series and labelled spin sums at small orders.

**Scope.** Every degree in this argument is fixed before
$n\to\infty$. In contrast to [the extensive coefficients](NOTE_2026-09-05_EXTENSIVE_COEFFICIENT_MOMENTS.md),
the log and the average over signings are inside the quantity
being expanded. Formula (3) provides neither an estimate of
the tail at positive $c$ nor an analytic disk independent of $n$.
The original question needs a comparison of actual values.
