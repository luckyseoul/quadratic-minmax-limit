# Tensor prices for the quadratic maximum

15 December 2026. Proof draft. The fixed-order identities below use
the definitions in [CORE](../CORE.md). They give neither an inequality
between different minima nor a new numerical bound for the limit.

Write $P(A)=\max_x Q_A(x)$, so $\Phi(A)=\max(P(A),P(-A))$.
We use products of tensors with sites grouped, and direct sums with
separate blocks at **every** site. All tensors are over an arbitrary
fixed field. Write $X\preceq Y$ when local linear maps send $Y$ to $X$.
The wire $E_{ij}(q)$ shares an index of size $q$ at sites $i,j$, with
one-dimensional factors elsewhere. The diagonal $\Delta(q)$ shares one
such index at all sites. Thus $\Delta(q)Y$ is $q$ direct copies of $Y$.
Omit a wire argument when it is 2. Logs are base two.

The starting point is [Euclidean geometry in the asymptotic spectrum
of tensors](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex), in particular its
Euclidean prices theorem. A spectral point $F$ is normalized,
restriction-monotone, multiplicative on products and additive on direct
sums. Write $h=\log F$ and $d(i,j)=h(E_{ij})$. We have
$h(\Delta(q))=\log q$. Wire distances define a pseudometric bounded by
one, by contracting two wires at an intermediate site and by projecting
a global bit to a wire. For a nontrivial bipartition of the sites,
the matrix rank across it is a spectral point. Its wire distances
are the cut indicators. Every nonzero tensor restricts to a scalar unit.

## 1. Euclidean prices recover exactly the Boolean test

Use two sites $i^+,i^-$ for each vertex. For each $i<j$ use either
the crossed pair $E_{i^+j^-}E_{i^-j^+}$ or the parallel pair
$E_{i^+j^+}E_{i^-j^-}$. Let $T_A$ be their product, crossed on positive
edges and parallel on negative edges. Put

$$
D_{ij}=d(i^+,j^-)+d(i^-,j^+)-d(i^+,j^+)-d(i^-,j^-).
$$

Then $h(T_A)-h(T_{-A})=\sum_{i<j} A_{ij}D_{ij}$. For a binary cut
$b$, $D_{ij}=2z_iz_j$ where $z_i=b(i^+)-b(i^-)$. Replacing each
zero by an independent fair sign preserves all off-diagonal products
in expectation. Conversely every spin is attained with opposite bits
on each pair.

For any Euclidean placement of positive diameter, take lengths divided
by the mean width $W$ of the full placement, as in the preprint. These
distances are a probability mixture of cut indicators. Indeed, project
onto a standard Gaussian $g$ and integrate threshold cuts over the
interval from the smallest projection to the largest. For an edge the
integral is its projected absolute length. The expected integral is
$\sqrt{2/\pi}$ times its length, while the expected interval length
is $\sqrt{2/\pi}\,W$ by symmetry and the formula for $W$.
Normalize the **joint** measure on directions and thresholds by this
last expectation. A shared label on any subset of sites has the same
representation, since the corresponding integral is the range over
that subset. Taking the placement on just two points realizes any cut.

It follows that the convex hull of the arrays $(D_{ij}/2)_{i<j}$ for
Euclidean prices equals the convex hull of $(x_ix_j)_{i<j}$ for Boolean
$x$. In particular the maximum price difference is $2P(A)$, and the
maximum absolute difference is $2\Phi(A)$. Giving the sites arbitrarily
many Euclidean dimensions does not strengthen a linear test on products
of shared labels. This assertion concerns the evaluation of these
products. A mixture of cuts need not be a spectral point.

## 2. A product of wires that works for all spectral points

This section uses the four-point inequality in the preprint's
[curvature argument](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/curvature.tex).
Section 3 gives a separate proof with direct sums, independent of that
result.

Add sites $u,v$. For vertex $i$ let $r=d(u,v)$, $t=d(i^+,i^-)$ and
write $a,b,c,f$ for distances from $i^+$ to $u,v$ and from $i^-$ to
$u,v$, respectively. Define $e_i=a+b+c+f-r-t$. By the triangle
inequalities the row sums $a+b,c+f$ are at least $r$ and the column
sums $a+c,b+f$ are at least $t$. In particular $e_i\ge |r-t|$.
Subtracting the complementary sum from the total shows that the row
sums are at most $t+e_i$ and the column sums at most $r+e_i$.
Thus any row sum differs from any column sum by at most $e_i$,
giving both $|a-f|,|b-c|\le e_i$.

Set $p=a+f$, $q=b+c$, $e=e_i$. The four-point bound on the quadrilateral
with diagonals $uv$ and $i^+i^-$ gives

$$
\frac{(p+q-e)^2}{2}
\le r^2+t^2\le a^2+b^2+c^2+f^2
\le \frac{(p+q)^2}{2}-pq+e^2 .
$$

Thus $pq\le (p+q)e+e^2/2$ and $\min(p,q)\le 3e$ since $0\le e\le p+q$.
The zero-sum case is immediate. Match $i^+,i^-$ to $u,v$ in the cheaper
order, recording the order by $x_i=\pm1$. Moving to these matched sites
changes $D_{ij}$ by at most $6(e_i+e_j)$, by two appearances of each
endpoint. At the matched sites $D_{ij}=2r x_ix_j$. Hence

$$
h(T_A)-h(T_{-A})-6(n-1)\sum_i e_i\le 2rP(A).
\tag{1}
$$

Equality with $r=1$ is attained by a cut representing a maximizing spin.
The left side is a single log ratio $h(X)-h(Y)$ of products of binary
wires. For $k=6(n-1)$ take

$$
X=T_A\left(E_{uv}^n\prod_i E_{i^+i^-}\right)^k,\qquad
Y=T_{-A}\left(\prod_{i,\,w\in\{u,v\},\,\sigma\in\{+,-\}}
 E_{w i^\sigma}\right)^k .
$$

In particular a payment of $2P(A)$ bits per copy can all be made
at the wire $uv$, with subexponential global overhead. For any
integer $b>0$, apply [strict spectral comparison](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/prices.tex)
to $X^b$ and $\Delta(2)(E_{uv}^{2P(A)}Y)^b$.
This gives $O_b(1)$ direct copies of the latter power for every number
of blocks. A remainder of length below $b$ costs a constant by a
finite rank decomposition. Letting $b$ grow gives zero upper rate
for the extra global bits. Fewer wire bits at that rate are impossible
by the maximizing cut. Apply the construction separately to $-A$,
keeping the penalty in the same direction.

## 3. An elementary comparison at every power

Here is an independent construction on just $n+2$ sites $1,\ldots,n,u,v$.
It uses one direct sum per vertex. Put $q=2^{2n}$ and let

$$
X_A=\prod_{A_{ij}=1,\ i<j}\Delta(2)
     \prod_{A_{ij}=-1,\ i<j}E_{ij}^2
     \prod_i \Delta(q)(E_{ui}(q)\oplus E_{vi}(q))^2 ,
$$

$$
Y_A=\prod_{A_{ij}=-1,\ i<j}\Delta(2)
     \prod_{A_{ij}=1,\ i<j}E_{ij}^2
     \prod_i \Delta((q+1)^2)E_{ui}(q)E_{vi}(q).
$$

Let $R_m$ be the least integer $R$ such that
$X_A^m\preceq\Delta(R)Y_A^m$. For every $m\ge1$,

$$
2^{mP(A)}\le R_m\le 3^n\,2^{mP(A)} .
\tag{2}
$$

For the lower bound, separate $u,v$ by a cut realizing a maximizing
spin on the other sites. Each vertex factor has rank ratio one, and
each edge has log rank ratio $A_{ij}(1-2\mathbf 1_{x_i\ne x_j})$.

For the upper bound expand the vertex sums in $X_A^m$. A term uses
$\ell_i$ wires of size $q$ to $u$ and $2m-\ell_i$ to $v$, with
multiplicity $\prod_i\binom{2m}{\ell_i}$. Cancel identical wires
against $Y_A^m$. Put $b_i=2n|\ell_i-m|$. Vertex $i$ now supplies
$b_i$ binary wires to one anchor and demands $b_i$ to the other.
Call the supplying anchor its color, choosing arbitrarily at a tie.

Start with one global bit for every unsatisfied anchor demand.
A global bit makes any one binary wire. The remaining edge demands
are $2m$ wires per negative edge, and the supplies are $2m$ per
positive edge. The following choices use each wire at most once.

* For a negative edge between different colors pay $2m$ bits.
  Within one color route its wires through the common anchor using
  one spare supply at each end per wire.
* For a positive edge between different colors route an anchor demand
  at the first endpoint through the edge and a spare supply at the
  second endpoint. This saves a global bit per wire. Within one
  color discard the edge supply.

To implement the choices, reserve $2m$ slots per incident edge at
each vertex for the two operations that need endpoint resources.
Each slot can stand for one supply or one demand according to the
operation. At most $(2(n-1)m-b_i)_+$ needed slots at $i$ lack a wire.
Drop an operation if either endpoint lacks its slot. For a negative
edge pay one bit instead, and for a positive edge give up one saving.
This costs at most one bit per missing slot. The log cost including
the edge diagonals in $X_A^m$ and subtracting those in $Y_A^m$ is at
most

$$
m Q_A(x)+\sum_i\max(b_i,2(n-1)m)
\le mP(A)+\sum_i\max(b_i,2(n-1)m).
$$

Indeed the edge diagonal difference is $m\sum A_{ij}$ and the
different-color adjustment is $-2m\sum_{x_i\ne x_j} A_{ij}$.
All routing uses projections and contractions of shared indices,
valid over any field. The vertex diagonals in the numerator cost
$q^{nm}$ further copies. Thus the total count of global labels needed,
after allowing the edge diagonals from the denominator, is at most

$$
2^{mP(A)} q^{nm}
\left(\sum_{\ell=0}^{2m}\binom{2m}{\ell}
 2^{\max(2n|\ell-m|,\,2(n-1)m)}\right)^n .
$$

The sum in parentheses is bounded by
$2q^{-m}(1+q)^{2m}+2^{2m+2(n-1)m}\le 3q^{-m}(1+q)^{2m}$.
This proves (2) because the vertex diagonals in $Y_A^m$ supply
$(q+1)^{2nm}$ labels. To see that the accounting allows different
maps on different terms, include the denominator edge diagonals in
the available global label first. Partition this label into disjoint
sets, one per expanded term with its required **integer** number of
copies. In each set use the indicated maps and embed the outputs in
the designated direct-sum blocks. Project away unused labels. No
division with rounding is needed.

Consequently $\lim_m m^{-1}\log R_m=P(A)$ and
$\max_F \log(F(X_A)/F(Y_A))=P(A)$. The second equality follows
directly from (2) and the same cut. The overhead in the first power
is already at most $n\log 3=o(n^{3/2})$. No spectral comparison
theorem is required here.

## 4. Which implication is missing?

Both constructions let a fixed signing face all spins, with a common
tensor denominator for the two orientations obtainable by multiplying
through. For example use the direct sum of $X_A Y_{-A}$ and
$X_{-A}Y_A$ against $Y_A Y_{-A}$ in (2). The lower bound uses
the larger summand at its best cut. For the upper bound expand the
power and use (2) on the two groups, at total overhead at most
$3^{2n}2^m$ times $2^{m\Phi(A)}$. One can remove the one bit of
rate loss by powering the two summands before adding and dividing the
rate by that power. It is also enough to keep two comparisons.

A transfer would still have to produce **one complete signing** at the
larger size controlling both orientations at every cut. Increasing the
tensor power repeats the same sites. It does not create the new
independent choices made by the spins at a larger order. Replacing
a choice of signing by a direct sum allows the rank test to see every
summand. Minimizing separately at each cut also exchanges the
quantifiers. Neither of these operations transfers the minimum.
