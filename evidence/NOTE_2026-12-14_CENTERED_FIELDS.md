# Centered Gaussian fields with the orientation fixed

14 December 2026. Draft for independent review. The original limit remains open.

The [Gaussian test of Rob Sneiderman with Astra 6.3, §§1–3](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/strict_bounds.tex)
uses a common orientation chosen by a fair coin. We retain that test and
compute the two expectations **separately**. The only additional term is
an explicit multiple of the signed triangle sum. This matters when the
spin on a complementary block has already determined the orientation.
Section 3 also eliminates the choice of the orthonormal functions from
the test. The input for this part is a scalar function and its successive
conditional distributions.

Write $Q_A(x)=x^TAx/2$, $P_s(A)=\max_x s Q_A(x)$ for $s=\pm1$,
$\Phi(A)=\max_s P_s(A)$, $m_n=\min_A\Phi(A)$, $\alpha_n=m_n/n^{3/2}$,
and $L,H$ for the lower and upper limits. The signings are symmetric,
complete and zero on the diagonal. Put $B=A/\sqrt n$ and
$\tau(A)=\operatorname{tr}(B^3)/n$. We use the [moment bounds](NOTE_2026-12-13_COST_OF_LOCAL_COMPARISON.md#2-two-spectral-estimates)
for $\Phi(A)\le C n^{3/2}$. In this regime
$$
 \|A\|_{\infty\to1}\le4\Phi(A),\qquad
 \operatorname{tr}|A|^3=O_C(n^{5/2}),\qquad
 \operatorname{tr}A^4=O_C(n^{13/4}).
$$
In particular $|\tau|=O_C(1)$.

## 1. The fixed orientation formula

Take independent $U$ uniform on $[-1,1]$ and $Z_1,\ldots,Z_k$ standard
normal. Take orthonormal functions $e_j(U,Z_{<j})$ in the joint
$L^2$, odd under simultaneous reversal, with zero mean over $U$ at
almost every history. For an odd $R(U,Z)$ with $|R|\le1$ set
$$
 m=\mathbb E_U R,\qquad f=R-m,\qquad
 a_j=\mathbb E[f e_j],\qquad b_j=\mathbb E[mZ_j],\qquad
 g=a\cdot b,\quad h=\|b\|_2^2/2.
$$

**Theorem.** For each fixed test, uniformly over signings at the above cap,
$$
                  P_s(A)/n^{3/2}\ \ge\ g+s h\tau(A)-o_C(1).         \tag{1}
$$
In particular $\Phi(A)/n^{3/2}\ge g+h|\tau(A)|-o_C(1)$.
The two signs use the same $a,b$. The assertion concerns the optimized
one-sided scores and gives a lower bound on each of them.

**Input from the centered field argument.** For polynomial tests, put
independent seeds $U_i$ at the vertices and form fields in order by
$$
           Y_j(i)=s\sum_w B_{iw} e_j(U_w,Y_{<j}(w)).
$$
At one vertex the seed and fields tend in moments to $U,Z$, uniformly
over the vertex. One can append $Y_f=s B f$ using the terminal
centered polynomial $f$ evaluated at each site. Its Gaussian limit
has covariance $a_j$ with $Z_j$. Here and below polynomial terminal
values need not yet be bounded. We recall the justification to make
clear which parts of the argument require no averaging over $s$.

Expand a fixed product of fields at a root. Each field factor supplies
a directed edge from its vertex to a summed child label. At this child
a monomial of degree $d$ in earlier fields has a coefficient centered
in its seed and of parity $(-1)^{d+1}$ in that seed. This holds also
for the appended polynomial. The expansion has bounded size in shapes
since depth and degrees are fixed. For $l$ edges, every nonroot label
must occur at least twice among the children. The bound on the number
of assignments and the factor $n^{-l/2}$ leave only the case of exactly
$l/2$ nonroot labels, each used twice, with no root used as a child.
Terms discarded here are $O(n^{-1/2})$. The seed at the root factors out.

Each nonroot label has even total outgoing degree by parity.
Consequently the simple graph of edges of odd multiplicity has even
degrees, including at the root. If nonempty it has an edge between
two nonroot labels. Fixing all other labels, the sum over these two
is bounded by $\|A\|_{\infty\to1}$, since all other signs involving
either are factors in one label only. Forbidden labels are handled by
zeros. This saves a factor $O_C(n^{-1/2})$. If all multiplicities are
even, connectivity and the edge count give a tree with every edge
doubled. Both copies point outwards, by counting incoming edges in
each descendant subtree. The leaf-to-root pairing is Gaussian moment
recursion. In detail, the factors at the root are paired by common
child label. Distinct pairs have disjoint sets of descendants. A pair
of field types $j,l$ contributes the product expectation of the
corresponding $e_j,e_l$ at one common seed and earlier Gaussian
history, by induction on the largest type. Injective labeling after
normalization contributes $1+O(1/n)$ for each shape. Thus these
pairings have the stated covariance, including for $f$.

Expanding the normalized score at the polynomial terminal vector gives
$$
 \frac1{2n}\mathbb E[sR^T B R]
 =\frac1n\mathbb E[m^T Y_f]+\frac1{2n}\mathbb E[f^T Y_f]
                 +\frac{s}{2n}\mathbb E[m^T Bm].
$$
The first two terms converge to $g$ and zero respectively by the
one-vertex calculation and Gaussian regression. The last term is
the issue for fixed $s$.

## 2. Keeping the signed triangles

Join distinct roots $i,j$ of two copies of the odd polynomial $m$
by the edge $A_{ij}$. With $l$ other edges the normalization of
$\mathbb E[m^T Bm]/n$ is $n^{-(l+3)/2}$. The roots have no external
seed factor. Every label used as a child therefore occurs at least
twice among the children, even if it coincides with a root.

* For odd $l$ at most $(l-1)/2$ new labels are available. At equality
  no root can be a child. The joining edge is then the only edge
  between the roots, so summing over the roots saves $O_C(n^{-1/2})$
  as above. With fewer labels the counting bound alone is $O(1/n)$.
* For even $l$ the counting bound is $O(n^{-1/2})$ unless there
  are exactly $l/2$ new labels. In this last case each occurs
  twice and no root is a child. The counting bound now costs
  $\sqrt n$, so the previous saving alone would be insufficient.

Consider that last case. Form the simple graph $D$ of unordered edges
with odd multiplicity including the joining edge. The roots have odd
outgoing degree before joining, and all other labels have even outgoing
degree. Thus $D$ has even degrees and contains the joining edge.
Let $v=2+l/2$, and let $w,e,c$ count nonisolated vertices, edges and
nontrivial connected components of $D$. The original connected graph
has $2v-3$ edges counting multiplicity. Connecting the $c+v-w$
components after retaining the odd edges needs at least $c+v-w-1$
more distinct links, each of multiplicity at least two. Hence
$$
                  e\le 2w-2c-1 .                                   \tag{2}
$$
Summing $4-\deg$ over nonisolated vertices shows that at least
$2c+1$ have degree two. Unless $D$ is just a triangle and isolated
vertices, two degree-two vertices are nonadjacent. Indeed a mutually
adjacent set of at least three such vertices is a whole triangle
component, has size three, and forces $c=1$.

For two nonadjacent degree-two vertices, replace the injective label
average of the product of the odd-edge signs by independent uniform
labels. Under independent sampling the collision error is $O_l(1/n)$.
All factors of even multiplicity were first removed for injective
labels. Sum over these two labels conditionally on all others.
Each sum gives $(A^2)_{ab}/n$ for its two neighbors. The neighbors
are distinct abstract vertices, and the two vertices being summed
may even have the same neighbor pair. Cauchy–Schwarz bounds the
absolute average of the product by
$$
               \operatorname{tr} A^4/n^4=O_C(n^{-3/4}).
$$
This pays for $\sqrt n$ with room to spare.

For a triangle equality holds in (2). All remaining links form doubled
trees attached to the triangle. They point outwards by the incoming
count. The third triangle vertex receives one edge from each root.
The unrestricted triangle sum is $\operatorname{tr}A^3$ and the
$d=l/2-1$ remaining labels give $(n-3)_d$ injections in falling
factorial notation. After normalization the weight is
$\tau(A)(1+O_l(1/n))$. All $l$ field signs multiply to one.
To compute the coefficient, mark the one factor at each root using
the common child. All other field factors at each root are paired,
and all descendants use the same pairing rule as above. A marked
factor of type $r$ contributes $\mathbb E[\partial_r m(Z)]$ after
summing its possible positions and pairing the others. The shared
child contributes $\mathbb E[e_r e_j]=\mathbf1_{\{r=j\}}$ for marks
of types $r,j$. By Gaussian integration by parts the sum is
$\sum_r b_r^2$. This proves
$$
               \mathbb E[m^T Bm]/n=\tau(A)\|b\|^2+o_C(1).           \tag{3}
$$

**Removing the polynomial hypothesis.** Approximate each $e_j$ in
its own variables by odd polynomials, subtract its seed mean and
orthonormalize in time order. This preserves centering and dependence
only on earlier fields. The resulting lists converge in $L^2$ since
the original list is orthonormal. Approximate $R$ by odd polynomials
$r$ and center the part $r-\mathbb E_U r$ exactly. Polynomial density
follows from the Legendre and Hermite bases. For fixed polynomials,
clip the resulting terminal vector to $[-1,1]$. If
$\epsilon=\|r-R\|_2$ on the limiting history, the coordinatewise
$L^2$ cost of clipping is at most $\epsilon+o(1)$ uniformly by moment
convergence, Gaussian moment determinacy and the fourth moment bound.
The change in normalized expected score is $O_C(\epsilon(2+\epsilon))+o(1)$
by the [vector estimate in §2](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/strict_bounds.tex)
applied to the difference and sum of the vectors in the Hilbert space
of the seeds. That estimate bounds a bilinear vector sum by twice
the scalar bilinear norm times the two maximum vector lengths.
The oriented score of each clipped vector is at most $P_s(A)$ by
independent sign rounding. First take the order to infinity at fixed
polynomials and then let the approximation error tend to zero.
Both coefficients converge, and $\tau$ stays bounded. This proves (1).

## 3. Optimizing the tests exactly at fixed mean

Fix **only** the odd measurable function $m(Z)\in[-1,1]$.
For $j=1,\ldots,k$ let $D=m(Z)$ and let $D'$ be the value using
an independent suffix starting at $j$, with the same prefix $Z_{<j}$.
Define
$$
 t_j=1-\mathbb E|D-D'|-\mathbb E[DD'],\qquad b_j=\mathbb E[DZ_j].
$$
These quantities require no choice of seed function.

**Proposition.** The best $g$ in (1) at this mean, over the seed
dependence of $R$ and over the entire orthonormal list, is exactly
$$
     \max\left\{\sum_j |b_j|v_j:\ v_j\ge0,\quad
                    \sum_{i\le j}v_i^2\le t_j\ (1\le j\le k)\right\}. \tag{4}
$$
It is attained with $R=\operatorname{sgn}(m(Z)-U)$. All of these
choices have the same $h$. Thus a second coordinate in the decision
can be used with a fresh optimization of the earlier tests.

**Proof.** Let $\mathcal H_j$ be the space of odd functions of
$(U,Z_{<j})$ centered over the seed. These are nested closed subspaces
of $L^2$, each infinite dimensional. The projection of $f$ onto
$\mathcal H_j$ is its conditional expectation given these variables.
The squared norm of that projection is
$\mathbb E[R(U,Z)R(U,Z')]-\mathbb E[DD']$. This follows by expansion
and conditioning on the prefix. For any $p,q$ in
$[-1,1]$, $pq\le1-|p-q|$. After averaging over the seed, the bound
on the projection is therefore $t_j$. The threshold gives equality
for all $j$ at once, since its two signs disagree on a seed interval
of length $|D-D'|$. The threshold is odd up to null sets. Bessel's
inequality in $\mathcal H_j$ proves the upper bound.

Conversely use the threshold and choose the functions in order.
After $e_1,\ldots,e_{j-1}$ have been chosen with the requested
correlations, the projection on their orthogonal complement within
$\mathcal H_j$ has squared norm $t_j-\sum_{i<j}v_i^2$. A unit vector
there can have any inner product with $f$ between the two signed
square roots. Use the normalized projection and one perpendicular
unit vector, or any such unit vector if the projection vanishes.
Choose the sign to agree with $b_j$. This proves attainability.

**Computing the value.** When all $b_j\ne0$, put $t_0=B_0=0$ and
$B_j=\sum_{i\le j}b_i^2$. Take the lower convex hull of the points
$(B_j,t_j)$, from the first to the last. On a segment with endpoints
$i<l$ set $v_j=|b_j|\sqrt{(t_l-t_i)/(B_l-B_i)}$ for $i<j\le l$.
Then (4) equals the sum of
$\sqrt{(t_l-t_i)(B_l-B_i)}$ over the segments. Indeed the cumulative
squares follow the hull and are feasible, as $t_j$ is nondecreasing.
On every positive-slope segment the tangent inequality for the square
root bounds the improvement of any competitor by its change in the sum
of squares on this segment divided by twice the square root of the
slope. The coefficients are nonincreasing. All prefix changes through
segment endpoints are nonpositive, so summation by parts proves
optimality. An initial zero slope forces every entry there to vanish.
If $b_j=0$, set $v_j=0$ and omit that constraint since the earlier
one suffices. The entirely zero case has value zero.

A useful equivalent ordering of the optimization takes a nonnegative
vector $v$ first and calculates the support of the allowed means. By
reflection of individual Gaussian coordinates the $b_j$ may be made
nonnegative. For each fixed $v$ the objective is then the linear
functional $\mathbb E[m\sum_j v_jZ_j]$ and the constraints are
$$
 \mathbb E|D-D'|+\|\mathbb E[D\mid Z_{<j}]\|_2^2
                    \le 1-\sum_{i\le j} v_i^2.                    \tag{5}
$$
Each left side is convex in the single function $m$. We do not
interchange the two optimizations with any minimization over signings.

## 4. Consequences across orders

For $t\le N$ tending to infinity and $A$ an order-$N$ minimizer,
take $S$ a uniform $t$-set and $u=t/N$. The
[principal sampling and triangle estimates (16), (18)](NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md#6-a-uniform-comparison-across-orders)
give
$$
  \mathbb E\Phi(A[S])=O(t^{3/2}),\qquad
  \mathbb E|\tau(A[S])-u^{3/2}\tau(A)|=o(1).
$$
Apply (1) on the event $\Phi(A[S])\le Dt^{3/2}$ for a fixed large
constant $D$, using nonnegativity on the complement of probability
$O(1/D)$. First take $t$ large, then $D$ large. This gives
$$
  \mathbb E\min_s P_s(A[S])/t^{3/2}
       \ge g-hu^{3/2}|\tau(A)|-o(1).
$$
The complement attains at least $m_{N-t}$ in some orientation.
Optimize the $S$-spin in the same orientation and reverse its global
sign if necessary to make the cross term favorable. Use (1) again on
$A$ to obtain
$$
 \frac{m_N-m_{N-t}}{t^{3/2}}
 \ \ge\ g-u^{3/2}(\alpha_N-g)-o(1).                                \tag{6}
$$
This also applies to any constant approached by a succession of
fixed tests. Indeed $1+u^{3/2}\le2$ so we can fix one test at the
desired tolerance before taking the size limit.

**Numerical input.** Our [two-coordinate calculation](NOTE_2026-12-14_TERMINAL_REGION.md)
gives a limiting test value strictly above $0.4552$, so this
constant may be used in (6), pending review of both arguments.
For context the [four-slope test](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/paired_rows.tex)
and [terminal change](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/terminal_flip.tex) of Rob Sneiderman
with Astra 6.3 report $g\ge0.4551509127458$ in the limit of their
tests. This is a manuscript claim, with independent review pending.
The displayed $g$ there is a limit lower bound for $a\cdot b$ in
our notation, which is what (6) requires. Substitution gives a
conditional numerical comparison with that constant in (6). We do
not infer (6) for that number merely from the abstract bound on $L$.
The latter would give no control of the sign needed on $S$.

Source revision for the three linked manuscripts is
`bc7206c82f0eae586bc1b2a97275d2ecba597001`. The one-root argument and averaged Gaussian
test are theirs. The fixed-sign evaluation in (3), optimization (4)
and its use with the December 13 deletion argument are the present
extension. A stronger fixed lower endpoint alone does not settle
the original question. At $t=o(N)$ the guaranteed gain in (6) is
of order $t^{3/2}$, whereas the [local test for convergence](NOTE_2026-12-14_VERTEX_PRICES.md#5-the-deletion-threshold-as-a-fraction-of-the-hidden-saving)
needs a gain on the scale $t\sqrt N$.
