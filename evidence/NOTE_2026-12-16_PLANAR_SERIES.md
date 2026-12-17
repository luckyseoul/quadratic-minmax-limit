# A planar map formula and the wrong growth after analytic continuation

16 December 2026. Research draft for independent review.

The limiting coefficients in the [pressure series](NOTE_2026-12-16_PRESSURE_SERIES.md)
count rooted simple bipartite maps on the sphere with no cut vertex.
This determines the **entire limiting formal series**. It has a
positive radius at the origin and a real analytic continuation along
the whole positive axis. At large $c$ the continuation grows like
$c^{4/5}$. The actual pressures have a uniform lower bound linear in
$c$, up to an additive constant. Thus even continuing the limiting
series itself cannot give the real pressures at all positive $c$.
There is a second incompatibility at **each** fixed $c>0$. For
large $\lambda$, the continued values approach their endpoint too
slowly to fit the number of signings.

## 1. The formula

Let $A$ be a complete signing on $n$ vertices with independent fair
signs above the diagonal, and let $x$ consist of independent uniform
spins. Use
$$
 \begin{aligned}
 Q_A(x)&=\sum_{i<j} A_{ij}x_ix_j,&
 Z_\pm&=\mathbb E_x\exp(\pm c Q_A(x)/\sqrt n),\\
 a&=(\log Z_++\log Z_-)/2,& b&=(\log Z_+-\log Z_-)/2,\\
 F&=a+(n/d)\log\cosh(db/n),&
 V_n(c)&=-\frac1{\lambda n^2}\log\mathbb E_A e^{-\lambda n F}
 \end{aligned}
$$
with fixed $d,\lambda>0$. Write $V(c)$ for the series of the limits
of the Taylor coefficients of $V_n$ at zero. Its existence and
independence of $d$ follow from
[the vertex count (3)–(4)](NOTE_2026-12-16_PRESSURE_SERIES.md#2-a-polynomial-in-the-number-of-vertices).

Use $w=c^2$ and define
$$
 \begin{aligned}
 s(r,u)&=\frac{r(1-u r^2)}{1+r},\\
 W(r,u)&=\frac{r(1+2r-u r^3)^2(1+r-u r^2)}
                    {(1+2r)^2(1+r)^2}.
 \end{aligned}                                                       \tag{1}
$$
Let $r=r(w,u)$ denote the inverse of $w=W(r,u)$ at $r=0$.
It exists formally since $W(r,u)=r+O(r^2)$. Put
$S(w,u)=s(r(w,u),u)$.

**Theorem.** We have
$$
             \boxed{\quad V(c)=\frac14\int_0^{c^2}
                               \frac{S(w,-\lambda)}{w}\,dw .\quad}   \tag{2}
$$
The integral is first an identity of formal series, with integration
term by term. Its real analytic continuation to $c>0$ satisfies
$$
      V(c)\sim \frac58\,4^{2/5}\lambda^{-1/5}c^{4/5}
                      \qquad(c\to\infty).                          \tag{3}
$$
Here and throughout $V$ is defined from the coefficients alone.
No convergence of the functions $V_n$ near zero is assumed.

## 2. Which cumulants can survive?

We use the proof of the vertex count cited above. The coefficient
of $c^2$ in $V$ is $1/4$. For a higher even degree $2m$, that
proof allows us to discard all terms from the orientation correction
and retain only products of $k$ even spin cumulants, one per factor
of the outer cumulant over the signs. Each spin cumulant is on a
list of edge products $x_i x_j$. It is multiplied by the product
of the corresponding $A_{ij}$. Its list of occurrences can be
ordered as a closed walk of length at least four. The combined
length of the $k$ walks is $2m$. Write $v$ for the number of original
vertex labels used. Only
$$
                         v+k=m+2                                  \tag{4}
$$
can contribute to the limit. Since $v\le m$ at these degrees we
have $k\ge2$. The argument below concerns a nonzero term satisfying
(4).

Pair the occurrences of each original edge so that the graph on
the walks with one link per pair is connected, as in
[the proof of (5)](NOTE_2026-12-16_PRESSURE_SERIES.md#the-sharper-count-using-shared-edges).
Call this graph the dual. Call the graph on original vertices with
one edge per pair the primal. Both allow multiple edges at first.
The primal has no loops and the dual has no bridges, since the sum
of the walks on one side of a dual bridge would have just one
original edge of odd multiplicity, impossible by vertex parity.
For any connected component of a pairing on $f$ walks with
$l$ pairs and $v'$ vertex labels, we have
$$
                         v'+f\le l+2.                              \tag{5}
$$
Indeed the parity vectors of the walks on those pairs span a space
of dimension $f-1$ since only the empty set and the entire component
give zero sums. They belong to the cycle space of the connected
primal, of dimension $l-v'+1$ over the field of two elements.
In (4) these vectors therefore span the full cycle space.

**No vertex repeats on one walk.** If it did, split the cyclic tour
at two visits to that vertex into two nonempty closed walks,
keeping the pairing. The dual now has at most two components
since the operation only splits one vertex. A single component
would violate (5) as the walk count increased by one. For two
components let $I$ be the set of shared original vertices.
Summing (5) gives
$$
                  v+|I|+k+1\le m+4 .
$$
Thus $|I|\le1$. Each component contains one of the two new
walks, and both walks contain the split vertex. The two lists
of spin products in the original walk are now independent.
Indeed they use disjoint spins apart from the split vertex.
Conditional on that one spin they are independent and each
list has a distribution independent of its value, by reversing
all spins on that list. This makes the original spin cumulant
zero. Consequently every surviving walk is a simple even cycle.

**No parallel primal edges.** Suppose $p,q$ are two paired edges
with the same endpoints $i,j$. The two-element set $\{p,q\}$
is in the primal cycle space. By equality in (5) it must be a
sum of walk parity vectors. Hence there is a nonempty proper
set of walks with exactly those two pairs crossing to its
complement in the dual. Each side induces a connected subgraph
of the dual. Otherwise each of its components would require
at least two crossing pairs since there are no bridges.

Re-pair the four occurrences in $p,q$ within the respective
sides. We have two connected components of the new pairing.
Writing $I$ for their common vertex labels, summing (5) now gives
$$
                      v+|I|+k\le m+4 .
$$
Thus $I=\{i,j\}$, since those two vertices occur on both sides.
The two lists of products of the **signs** $A_{ab}$ use disjoint
signs except for $A_{ij}$. Conditional on $A_{ij}$ the two
lists are independent. Each list has the same joint distribution
for either conditioning value. Switching every edge incident to
$i$ preserves each cycle product and exchanges the two values.
Thus the lists are independent unconditionally, forcing the outer
cumulant to vanish. This excludes parallel primal edges.

**All remaining weights.** Each original edge now occurs exactly
twice. The spin cumulant on each simple cycle is one since the
whole product equals one and every nonempty proper subset has a
vertex of odd degree. In the outer cumulant the whole product
also equals one, and every nonempty proper subset of walks has
a crossing pair by dual connectivity. Its moment vanishes because
the corresponding sign occurs only once there. The outer cumulant
is therefore one as well.

For fixed $m,k$ and $v=m+2-k$ let $C_{mk}$ count ordered lists
of $k$ simple even cycles on $[v]$ using all vertices, of total
length $2m$, with every edge used exactly twice and with connected
dual. A cycle is an edge set, with no starting point or direction
chosen. The coefficient of that set in the spin log, before
averaging the signs, is precisely its sign product. Indeed the
factorial in the Taylor series cancels the permutations of those
distinct edges. We use only even cycles, so the averaging of the
two spin logs gives no further factor. The outer cumulant expansion
uses ordered lists divided by $k!$. Choosing vertex labels gives
$\binom nv$ placements, whose leading coefficient is $1/v!$.
Hence for $m\ge2$,
$$
         [c^{2m}]V(c)=\sum_{k\ge2}
                 \frac{C_{mk}}{v!\,k!}(-\lambda)^{k-1},
                 \qquad v=m+2-k ,                                  \tag{6}
$$
where only feasible $k$ are used.

## 3. Passing to rooted maps

A map here is a connected graph drawn on the oriented sphere with
disk faces, up to orientation-preserving homeomorphism. A root
is a directed edge, also called a dart. The face to its left is
the outer face. There is no distinguished vertex color. A map is
nonseparable if it has at least one edge and no cut vertex.
Throughout the enumeration there are no loops. We include the
single link with two vertices and one edge as nonseparable.

To see the sphere in (6), glue one polygon for each numbered cycle,
pairing sides of the same edge and matching like endpoints. No
orientation of the polygons is prescribed. This gives a connected
closed surface. In detail, after pairing the sides, a neighborhood
of an interior point of a side is a disk. At a vertex take one short
arc across each corner. The arcs join in pairs at their ends.
Each equivalence class of corners under side-end identifications
gives one connected cycle of arcs, hence a disk neighborhood.
Connectivity of the surface follows from the dual. The number
$v'$ of vertices obtained is at least $v$, as different labels
are never identified. Apply (5) on these actual vertices, where
the closed polygon boundaries still have the given connected
pairing. Thus $v'+k\le m+2$, giving $v'=v$.

For completeness the equality implies the surface is a sphere.
Choose a spanning tree of the primal. Its complementary edges
connect the dual since a proper cut of the dual would otherwise
give a nonempty even subgraph of that tree by summing the
corresponding face boundaries. There are $m-(v-1)=k-1$ such
edges, so they give a dual spanning tree. Glue the polygons
along the dual tree first. This gives a disk, adjoining one
polygon along a single boundary edge at a time. Its remaining
boundary, with the prescribed labels, traverses each edge of
the primal tree twice. In a closed walk on a tree each such
edge is traversed once each way, by cutting the tree at that
edge. At any leaf, the two copies are consecutive. Identifying
this consecutive opposite pair leaves a disk with that leaf
edge removed from the boundary walk, as long as another edge
remains. This follows by folding the two sides of a boundary
corner together. Continue until the last two-sided disk, whose
oppositely traversed sides give a sphere on identification.

All cycles in the primal are even, since even-length face
boundaries span its cycle space. Thus the graph is bipartite
by coloring vertices according to path length parity from a
fixed vertex. The primal is simple by §2 and nonseparable
because all face boundaries are simple cycles. Indeed at a cut
vertex two consecutive incident edges lead to different components
after removing that vertex. The face at their corner must then
visit the vertex twice.

Conversely in a nonseparable simple bipartite map with at least
two edges each face boundary is a simple even cycle. If a vertex
appeared at two distinct corners of a face, a simple arc in that
face joining the two corners would form a separating curve through
the vertex, with incident edges on both sides. This would be a cut
vertex. A bridge is also impossible in this case. Bipartiteness
and simplicity now give face lengths at least four. The dual
is connected by drawing paths between face interiors avoiding
vertices, and Euler's formula gives (4). Thus labeling the vertices
and numbering the faces gives a list counted by $C_{mk}$.

Let $S_{mk}$ be the number of rooted nonseparable simple bipartite
maps on the sphere with $m$ edges and $k$ faces. Then
$$
                    4m C_{mk}=v!\,k!\,S_{mk}\quad(m\ge2).           \tag{7}
$$
Indeed a list determines the gluing uniquely with vertex and
face labels, up to homeomorphism ignoring orientation. There
are two orientations and $2m$ darts. No symmetry preserving
all labels identifies any of these choices. The vertices fix
every dart by simplicity, and an orientation reversal preserving
a labeled face would reverse the cyclic order of its distinct
vertices while fixing them all. In the reverse count a rooted
oriented map has no nonidentity permutation of its darts preserving
the root and the embedding, since one fixed dart and cyclic order
force all darts at its tail, and one can traverse the connected
graph. Thus the two labelings give exactly $v!k!$ choices. Face
numbers matter when $k=2$, where the same cycle occurs twice.
For example a cycle of even length $m\ge4$ has one rooted map,
and $C_{m,2}=(m-1)!/2$. Its coefficient in (6) is
$-\lambda/(4m)$.

Define the generating series of these maps by
$$
                 S(w,u)=\sum_{m,k\ge1} S_{mk} w^m u^{k-1}.          \tag{8}
$$
The root link contributes $w$ with one face, giving precisely the
quadratic coefficient in (2). Equations (6)–(7) give (2) at all
higher orders. It remains to verify (1) for (8).

## 4. Enumerating the maps

All maps in the following decompositions are bipartite and rooted
on the oriented sphere. The weight is a variable per edge and $u$
per face other than the outer face. We first allow both cut vertices
and multiple edges. In $M(z,x)$ let $z$ count edges and $x$ mark
half the degree of the outer face, counting both sides of a bridge.
Include one map of a single vertex with no edges, of weight one.
Set $A=M(z,1)$ in this section only.

**Deletion of the root edge.** We have
$$
       M(z,x)=1+zx M(z,x)^2+
                     zu x\,\frac{A-M(z,x)}{1-x}.                    \tag{9}
$$
Deleting a root bridge leaves an ordered pair of rooted maps with
a marked corner at each endpoint, possibly single vertices.
Marking a corner is equivalent to a dart with a specified side by
cyclic order. The outer degrees add and the bridge contributes
two, giving the second term. Otherwise the deletion merges the
two faces of the root and leaves a marked corner at its tail.
From this corner of a face of degree $2h$, the other end of
the restored edge can be placed at distances $1,3,\ldots,2h-1$
along the boundary. These are exactly the opposite colors. Use
the traversal giving the new outer face on the left of the
restored dart. The half-degrees of the new outer face are then
$1,\ldots,h$, giving $x(1-x^h)/(1-x)$, and one new face is
counted by $u$. Distinct corner occurrences are used even if a
vertex appears several times. The inverse inserts a chord in
the disk face, so these are bijective decompositions.

**Solving (9).** Work over the field of rational functions in $u$
and use $M$ as an indeterminate in
$$
        P=(1-x)(M-1-zxM^2)-zux(A-M).
$$
There is a unique series $X=1+O(z)$ making
$P_M(z,X,M(z,X))=0$ since that equation at $z=0$ is $1-X=0$
with nonzero derivative. This is formal coefficient recursion,
and the coefficients of $M(z,x)$ are polynomials in $x$.
At $x=X$, $M=h=M(z,X)$ we have $P=P_M=P_x=0$, the last by
differentiating the relation in $x$. Put $p=h-1$ and
$b=h(X-1)$. The three equations yield
$$
             p=zX^2h^2,\qquad up=b(1-p+b),\qquad A=h-b^2/u .
$$
For the first identity use $X P_x-P=0$ at these values.
For the second multiply $P_M=0$ by $Xh^2$ and use the first.
The third follows by substituting $p=zX^2h^2$ in $P=0$.
Setting $r=b/u$ gives $p=r(1+ur)/(1+r)$ and hence
$$
         z=\frac{r(1+r)}{(1+2r)^2(1+ur)},\qquad
         A=1+\frac{r(1-u r^2)}{1+r}=1+s(r,u).                       \tag{10}
$$

**Removing cut vertices.** Let $N(t,u)$ count the nonseparable
maps with multiple edges allowed, including the link. The unique
maximal nonseparable subgraph containing the root edge is its
root block. For uniqueness, the union of two such subgraphs
sharing an edge stays connected after removing any vertex.
Everything else attaches at a single vertex per connected piece.
Indeed a path between two different block vertices with its
interior outside the block could be added without creating a
cut vertex. Around an attachment vertex each piece lies in a
single corner, since it cannot cross the boundary of the
corresponding block face. The block faces have simple boundaries
by the same arc argument as in §3, allowing digons and the
separate link case. All pieces in one corner together form an
arbitrary rooted connected map attached there by its root corner.
Conversely one can attach such a map at each corner independently,
with the one-vertex map for an empty corner. Each face of the
block is retained and each decoration contributes its nonouter
faces. With two corners per edge this gives
$$
                   A=1+N(zA^2,u).                                \tag{11}
$$

**Removing parallel edges.** Write $L(t,u)$ for the maps counted
by $N$ with no other edge parallel to the root. Two identities
will give the simple series,
$$
         N=\frac{L}{1-uL},\qquad
         L=\frac{S(t(1+uN),u)}{1+uN}.                              \tag{12}
$$
For the first, the edges parallel to the root, including that
edge, have a cyclic order starting at the root. The sectors
between consecutive edges give a nonempty ordered list of maps
counted by $L$ upon identifying the two bounding edges of each
sector into one directed root. Direct these edges from the
original root tail to its head and use the sphere orientation
for the order. An empty sector gives a link. For root multiplicity
one this operation just returns that map. No closed sector has
a cut vertex. If an internal vertex is removed, the endpoints
stay connected by the root edge and no other component can
escape the sector. If one endpoint is removed the other is the
only exit. Either type of disconnection would already have
disconnected the whole graph. Conversely, slit each map along
its root edge and glue the sectors in the specified order.
This preserves nonseparability by the same connectivity test.
The edge counts add and the **total** face counts add, by
Euler's formula since only the two endpoints are shared.
For $j$ sectors the extra factor is $u^{j-1}$ as only one
outer face is exempt. This proves the first identity.

To prove the second, consider a map counted by $L$. Set a point
inside the root edge as the exterior reference. For every family
of parallel edges of multiplicity at least two, use the disk
between its two extreme edges containing the family and excluding
the reference point. Its complementary sector contains the root.
These disks have disjoint interiors or are nested. Indeed the
boundary curves for two different families meet in at most one
vertex, and their interiors are defined by excluding the same
reference point. Collapse each maximal disk to one edge between
its endpoints. This yields a simple nonseparable map. It retains
the root and cannot lose connectivity after a vertex deletion,
since paths across each disk can use its replacement edge.
The removed disk with the two boundary edges identified gives
a map counted by $N$, by the sector connectivity test. It can
contain further edges parallel to its own root.

Conversely start with a simple nonseparable map. Leave its root
unchanged. Every other edge can be left alone or replaced by
a map counted by $N$ slit along its root, with its two boundary
edges replacing the one old edge. For an unambiguous direction
on each edge, color the simple map by the bipartition with its
root tail black and direct edges from black to white. This
convention also supplies the root direction when closing the
removed disk. The slit of a link gives an empty digon. A decoration
with $l$ edges and $f$ faces adds $l$ edges and $f$ faces, by
Euler's formula or direct gluing. Its generating factor is
therefore $uN$. This construction recovers exactly the maximal
disks since the underlying map is simple. The independent factor
$1+uN$ on each edge except the root gives the second identity.

Combining (12) gives $S(t(1+uN),u)=N$. Use $t=zA^2$ in (11).
Then $S(w,u)=A-1$ with $w=zA^2(1+u(A-1))$. Substitution of (10)
gives exactly (1), since
$$
         1+u(A-1)=\frac{(1+ur)(1+r-u r^2)}{1+r}.
$$
This derivation works formally. The series from the map counts
have polynomial coefficients in $u$, and the final substitution
at $u=-\lambda$ only uses denominators with constant term one.
For instance, expanding (1) by successive substitution for $r$ gives
$$
 \begin{aligned}
 S(w,u)={}&w+uw^4+(u+2u^2)w^6+7u^2w^7\\
 &+(u+8u^2+6u^3)w^8+(21u^2+42u^3)w^9\\
 &+(u+20u^2+125u^3+22u^4)w^{10}+O(w^{11}).
 \end{aligned}
$$
Division of each coefficient by $4m$ at degree $m$ and setting
$u=-\lambda$ recovers the [independently computed values](NOTE_2026-12-16_PRESSURE_SERIES.md#4-exact-coefficients-through-degree-twenty).

## 5. Why continuing the series does not reach low temperature

By (1) the analytic inverse at zero exists since the derivative
of $W$ there is one. For $r\ge0$,
$$
       W(r,-\lambda)=
            \frac r{1+r}
            \left(1+\frac{\lambda r^3}{1+2r}\right)^2
            \left(1+\frac{\lambda r^2}{1+r}\right).
$$
The derivative is positive throughout and the function tends to
infinity. Thus its inverse is real analytic along $w\ge0$. The
apparent pole in the integrand in (2) at zero is removable.
For $r\to\infty$ we have $W(r,-\lambda)\sim\lambda^3 r^5/4$
and $s(r,-\lambda)\sim\lambda r^2$. Hence
$$
           S(w,-\lambda)\sim
                     4^{2/5}\lambda^{-1/5}w^{2/5}.
$$
Integrating gives (3).

For comparison the [Gaussian lower bound](../CORE.md#4-a-uniform-gaussian-lower-bound)
uses two rounded vectors whose expected quadratic values differ by
at least $2n\sqrt{n-1}/\pi$. Thus the half difference between the
maximum and minimum of $Q_A$ is at least $n\sqrt{n-1}/\pi$. Retain
one maximizing spin in $Z_+$ and one minimizing spin in $Z_-$.
Since $F\ge a$, every signing satisfies
$$
     F/n\ge \frac c\pi\sqrt{1-1/n}-\log 2 .
$$
Consequently $\liminf_n V_n(c)\ge c/\pi-\log 2$ for each fixed
$c\ge0$. For **every** fixed $d,\lambda>0$ this strictly exceeds
the analytic continuation of (2) for every sufficiently large $c$.

## 6. A separate incompatibility even at arbitrarily small positive $c$

Fix any $c>0$ and $d>0$, and now display the dependence on $\lambda$.
For the real model let $P_n(c)=\min_A F/n$. The number of signings
gives a uniform bound
$$
           0\le V_n(c;\lambda)-P_n(c)
              \le \frac{\log 2}{2\lambda}.                        \tag{13}
$$
Indeed, in the average defining $V_n$ one can bound all terms by
the largest or retain just that term. Let $T>0$ be the unique root
of $T(1+T)^2=c^2$. The continuation in (2) obeys
$$
 V(c;\lambda)=\frac{3T-2\log(1+T)}4
          +\frac9{16}\,T^{4/3}\lambda^{-1/3}
          +o_c(\lambda^{-1/3}).                                   \tag{14}
$$
In particular the set of $\lambda$ for which
$V_n(c;\lambda)\to V(c;\lambda)$ is bounded. Otherwise (13)
at an unbounded sequence of such $\lambda$ forces $P_n(c)$ to
converge to the first term of (14). Then the error above this
term would be at most $(\log 2)/(2\lambda)$ all along the sequence,
contradicting (14). This also rules out agreement along any one
common subsequence of orders for unbounded $\lambda$.

To prove (14), let $\epsilon=\lambda^{-1/3}$ and put $r=\epsilon\rho$.
The two rational functions in (1) become
$$
 \begin{aligned}
  g(\rho,\epsilon)&=\frac{\rho(\rho^2+\epsilon)}{1+\epsilon\rho},\\
  H(\rho,\epsilon)&=
  \frac{\rho(1+2\epsilon\rho+\rho^3)^2(\rho^2+\epsilon+\epsilon^2\rho)}
       {(1+2\epsilon\rho)^2(1+\epsilon\rho)^2}.
 \end{aligned}
$$
Write $R(\epsilon)$ for the positive root of $H(R,\epsilon)=c^2$.
It is analytic near zero with $R(0)=T^{1/3}$ since
$H(\rho,0)=\rho^3(1+\rho^3)^2$ has positive derivative there.
By changing variables in (2),
$$
   4V(c;\epsilon^{-3})=
        \int_0^{R(\epsilon)}g(\rho,\epsilon)
                   \partial_\rho\log H(\rho,\epsilon)\,d\rho.
$$
This extends continuously to $\epsilon=0$. On a fixed bounded
interval containing the upper endpoints,
$\partial_\rho\log H=O(1/\rho)$ uniformly for small nonnegative
$\epsilon$ and $g=O(\rho)$. At zero the integral becomes
$\int_0^T(1+3t)/(1+t)\,dt=3T-2\log(1+T)$ by $t=\rho^3$.

For $\epsilon>0$ differentiate and integrate by parts the term
with the mixed derivative of $\log H$. The upper endpoint cancels
by $H(R,\epsilon)=c^2$, and $g\,\partial_\epsilon\log H$ tends
to zero at the lower endpoint for each such $\epsilon$. All
operations are regular there for fixed $\epsilon>0$, since
$H/\rho$ is smooth and positive. Thus $4\partial_\epsilon V$
is the integral over the same interval of
$$
 \begin{aligned}
  g_\epsilon\partial_\rho\log H-g_\rho\partial_\epsilon\log H
     &=\frac{3\rho^3g_\rho}
       {(1+2\epsilon\rho)(\rho^2+\epsilon+\epsilon^2\rho)},\\
  g_\rho&=\frac{3\rho^2+\epsilon+2\epsilon\rho^3}{(1+\epsilon\rho)^2}.
 \end{aligned}
$$
The identity follows by differentiating the displayed factors of
$H$ and using $g_\epsilon=\rho(1-\rho^3)/(1+\epsilon\rho)^2$.
The integrand is uniformly $O(\rho^3)$ and tends to $9\rho^3$.
Its integral therefore tends to $9T^{4/3}/4$, giving (14).

The two discrepancies leave several possibilities at real
temperatures, including a change of behavior beyond a positive
threshold or contributions invisible to the Taylor expansion
even near zero. The calculation does not distinguish them or
decide convergence of the original minima.
