# Centered tests on every graph of growing regular degree

29 December 2026. Analytic draft for independent review.

Let $M$ be any real symmetric hollow matrix of order $n$ with
$$
        \sum_j M_{ij}^2=1\quad\text{for every }i,\qquad
                         \delta=\max_{ij}|M_{ij}| .
$$
Write $P_s(M)=\max_{x_i=\pm1} s x^T M x/2$ for $s=\pm1$ and
$\Phi(M)=\max_s P_s(M)$. In the following asymptotic statements
only $\delta\to0$ is required unless indicated.

**Theorem.** With $G_\infty$ the supremum of the
[centered Boolean tests](NOTE_2026-12-29_CENTERED_PATH.md#1-which-value-is-being-computed),
$$
       \liminf \frac{P_+(M)+P_-(M)}{2n}\ \ge G_\infty .              \tag{1}
$$
In particular on **any** simple $d$-regular graph on $n$ vertices,
with any assignment $A$ of signs to its edges, including zero on
nonedges,
$$
        \liminf_{d\to\infty}\frac{\Phi(A)}{n\sqrt d}
                    \ge G_\infty>0.455319 .                        \tag{2}
$$
Take $M=A/\sqrt d$ and use the [finite witness](centered_prices_20261229/README.md).
No relation between $n$ and $d$ is assumed except feasibility.
The [signed regular arcsine inequality](NOTE_2026-09-02_SIGNED_REGULAR_ARCSINE_RIGIDITY.md)
includes a separate signed codegree correction. We do not use it.

The previous [centered proof](NOTE_2026-12-14_CENTERED_FIELDS.md),
which develops [Sneiderman and Astra's Gaussian test](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/strict_bounds.tex),
uses equal magnitudes and counts label assignments by powers of
$n$. Such counts may be arbitrarily large compared with powers of
the reciprocal entry cap here. Instead we prove a bound on sums
of products of matrix entries. We need only an **average** over
the root. This allows a different root for each error term.

## 1. A graph sum

First impose $\|M\|_{\rm op}\le K$ for fixed $K\ge1$. For a finite
connected loopless multigraph $G$ with $v$ vertices and $l$ edges,
all degrees even and positive, put
$$
 t(G)=n^{-1}\sum_{\varphi:V(G)\to[n]}
            \prod_{ab\in E(G)} M_{\varphi(a)\varphi(b)} .
$$
Let $t_{\rm inj}$ require distinct labels. We claim that whenever
$l\ge2v-3$ the following list suffices for either sum, with
errors $O_{G,K}(\delta)$.

* A tree with every edge doubled has value one.
* A triangle with doubled trees attached has value
  $\tau=\operatorname{tr}(M^3)/n$.
* All other graphs have value zero to this accuracy.

The first two unrestricted values are exact by summing the
doubled leaves and using the squared row norms.

### Summing a block with a fixed label

Split at cut vertices until no cut vertex remains. Each split
uses connected pieces intersecting at one vertex, so $v-1$ and
$l$ are sums of the corresponding quantities for the pieces.
Every piece has even degrees, since at a split only the degree
at the shared vertex needs checking and its parity follows by
summing the other degrees. Every edge belongs to a cycle, where
a pair of parallel edges can be a cycle.

In a piece of $k\ge3$ vertices keep a simple cycle and add paths
between distinct vertices already present, with all their internal
vertices new, until every vertex is present. This is possible
because any connected component outside the current subgraph has
at least two distinct neighbors in it, by absence of cut vertices.
If $k\ge4$ start with a cycle of length at least four. Such a cycle
exists since a triangle with an added path produces one by using
the longer arc of the triangle. One can begin with a simple cycle
in the underlying simple graph since that graph is connected with
no cut vertex and has at least three vertices. Each path adds
at least one vertex and one more edge than vertices. Thus we have
a spanning subgraph with no cut vertex using at most $2k-4$ edges
when $k\ge4$, and three edges when $k=3$. For $k=2$ use a doubled
edge.

For any specified vertex $u$ in a piece, fix its label. Even with
arbitrary vertex weights bounded in absolute value by one, summing
over the other labels costs at most $K^{l'}$ in absolute value
for a piece of $l'$ edges. To see this for $k\ge3$, select any
edge $uw$ of the spanning subgraph. Begin with a cycle through
that edge, order its vertices along the other arc from $u$ to
$w$, then add paths as above, inserting their internal vertices
between their two endpoints in the order. Every vertex except
first and last has an earlier and a later neighbor. The same is
true after all unused edges are included.

Direct edges forward in this order, reserving the edge $uw$
as the last step from $w$ back to the fixed label at $u$.
Start with a unit basis vector for that label. At a vertex with
$r\ge1$ incoming and $s\ge1$ outgoing coordinates use the linear
map
$$
    e_i^{\otimes r}\longmapsto c_i e_i^{\otimes s},
$$
zero on other basis vectors, where $c_i$ is its vertex weight.
This map has norm at most one. Apply $M$ on every edge as the
corresponding coordinate is passed forward. The reserved edge
provides the single output, tested against the original basis
vector. The ordered composition sums exactly the required labels
and the norm bound follows. For two vertices start with one
edge in each direction, and the same argument applies.

If there is **any** edge outside the chosen spanning subgraph,
choose $u$ to be one of its endpoints. Omit that edge and absorb
its coefficient into the vertex weight at its other endpoint,
since the label at $u$ is fixed. This supplies a factor $\delta$.
This reasoning needs the freedom to choose the fixed endpoint.
It would not justify deleting an arbitrary edge between two
summed vertices and multiplying the norm bound by $\delta$.

Root the decomposition at any selected piece, summing all the
others first from their outermost pieces. Equivalently at each
cut sum all branches off the chosen piece into functions of
their attachment labels. The previous estimates bound those
functions by the corresponding products of powers of $K$. Thus
a single redundant edge in one piece gives
$|t(G)|\le \delta K^{l-1}$, by choosing that piece first as root
and finally averaging its selected label.

### Counting the exceptions

With no redundant edge, the upper bounds on edges in each
piece are $2(k-1)$ for a doubled edge, $2(k-1)-1$ for a triangle
and $2(k-1)-2$ for every larger piece. Since $l\ge2(v-1)-1$,
we have exactly the two exceptions claimed. To impose injective
labeling subtract coincidences by inclusion-exclusion. Any
identification of vertices either makes a loop and gives zero,
or preserves connectivity, degree parity and $l$ while reducing
$v$. The resulting graph has more than $2(v'-1)$ edges for
its new vertex count $v'$, and therefore has a redundant edge.
There are only boundedly many terms for a fixed graph. This
proves the claim.

## 2. Averaging one root and two roots

We give the transfer to the
[centered tests](NOTE_2026-12-14_CENTERED_FIELDS.md#1-the-fixed-orientation-formula)
under the operator bound. This uses the same scalar construction.
For a uniform seed $U$ on $[-1,1]$ and independent standard normals
$Z_1,\ldots,Z_k$, let $e_j=e_j(U,Z_{<j})$ be odd orthonormal
predictors centered in $U$ at each history. For odd $|R(U,Z)|\le1$
put $m=\mathbb E_U R$, $f=R-m$, $a_j=\mathbb E[f e_j]$,
$b_j=\mathbb E[mZ_j]$. Then
$$
       P_s(M)/n\ge a\cdot b+s\|b\|_2^2\tau/2-o_{K}(1).             \tag{3}
$$
The error here is for a fixed test.

Start with polynomial predictors and a polynomial terminal, for
now without a bound on the terminal. Use independent seeds $U_i$,
and set
$$
          Y_j(i)=s\sum_w M_{iw}e_j(U_w,Y_{<j}(w)).
$$
Append $Y_f=s M f$ with the polynomial centered part evaluated
on this history. At a uniformly sampled vertex the fields and
seed converge jointly in moments to the independent seed and the
scalar normal fields, with the additional Gaussian coordinate
for $f$ of variance $\mathbb E f^2$ and covariances $a_j$.

Indeed expand a product of the fields at that vertex with any
seed power there. Each factor creates a directed edge to its
child and at the child a factor centered in the local seed of
parity $(-1)^{d+1}$ for a term with $d$ further fields.
Identify labels that coincide. For each nonroot vertex at least
two incoming edges are required by centering. The parity condition
there is that its total degree is even. The root then has even
degree too by the degree sum. Loops vanish by hollowness.
For a connected shape on $v$ vertices with $l$ edges this gives
$l\ge2(v-1)$. The case of no fields is trivial. In all other
cases each surviving sum is a constant times $t_{\rm inj}(G)$
for one of finitely many patterns. The constant comes from
the seed moments, independent of the choices of distinct labels.
By §1 only doubled trees contribute in the limit, with no root
used as child and exactly two incoming edges at each other vertex.
Both copies of every edge point away from the root, by counting
incoming edges of a descendant subtree. Hence the fields at the
root pair at common children, with different pairs using disjoint
subtrees. By induction on the largest field index each pair
contributes the expectation of the product of its scalar
predictors. This is the Gaussian pairing formula, also with
the final $f$ coordinate. The root seed factors separately.

Consequently in the expansion of the expected energy per vertex
$$
 \frac1n\mathbb E m^T Y_f+\frac1{2n}\mathbb E f^T Y_f
                      +\frac{s}{2n}\mathbb E m^T M m ,
$$
the first two terms are $a\cdot b+o(1)$ and $o(1)$, by normal
regression and seed centering. For the last term join two
distinct roots of $m$ by one edge. Neither has a local seed
factor at the start. The initial field counts at both are odd,
so now parity forces all degrees even including the joining
edge. Every vertex used as a child is used at least twice,
including either root if used. Thus with the joining edge
included $l\ge 2(v-2)+1$. A doubled tree would require an
additional edge between the roots and hence at least two
arrivals at a root, which would give $l\ge 2v-1$.
Only a triangle with doubled trees remains. Its two roots are
joined in the triangle since no root can be used as child at
$l=2v-3$. Both send one edge to the third vertex. The rest
are paired trees directed outwards.

Their normalized label sum is $\tau+O_{G,K}(\delta)$ by §1.
The two distinguished edges to the third vertex have scalar
types $j,l'$ and contribute the covariance
$\mathbb E[e_j e_{l'}]$. At either root the choice of one
distinguished field factor and the pairings of all others
give $\mathbb E[\partial_j m(Z)]=b_j$ for that type, by Gaussian
integration by parts. Thus the last term gives
$s\|b\|_2^2\tau/2+o(1)$. No averaging of the two signs was
used in this computation.

Finally approximate the original predictors by polynomials in
their allowed arguments, taking odd parts, subtracting the seed
mean and using Gram–Schmidt. Approximate $R$ by an odd polynomial
$r$ in $L^2$ to error $\epsilon$. These approximations may be
taken arbitrarily accurate by polynomial density in the uniform
and Gaussian variables. The coefficients tend to the desired
ones, with $|\tau|\le K$. On the vertex histories clip the
polynomial terminal to $[-1,1]$. The cost in root mean square
averaged over vertices is at most $\epsilon+o(1)$ by the preceding
moment convergence, moment determinacy of the limiting histories
and bounded fourth moments at a uniformly sampled vertex. By the
operator bound the expected normalized score changes by at most
$K(\epsilon+o(1))(2+\epsilon+o(1))/2$. Each clipped score is at
most the maximum by independent rounding using those means.
Take the order limit at fixed polynomials and then remove the
approximation errors. This proves (3).

## 3. Removing the operator hypothesis

There is no need to bound the operator norm of the supplied
weighted board. For each fixed $b>0$, minimize the mean
$$
       a_b(J)=\frac12\sum_{s=\pm1}
                \log\mathbb E_x\exp(s b x^T J x/2)
$$
over sign changes on the given absolute entries $|M_{ij}|$.
Call a minimizer $J$. By [(1), (2), (5) of the two-spin
calculation](NOTE_2026-12-15_FLIP_SCORES.md#2-how-exact-edge-flips-supply-the-hypotheses)
we have $\|J\|_{\rm op}\le K_b$ independent of dimension and
profile. The hypothesis on row squared norms holds exactly.
Zero edges require no flip. Therefore, by the log-sum inequalities
and (3) averaged over the two orientations on $J$,
$$
 \frac{P_+(M)+P_-(M)}{2n}
 \ge \frac{a_b(M)}{bn}\ge\frac{a_b(J)}{bn}
 \ge \frac{P_+(J)+P_-(J)}{2n}-\frac{\log2}b
 \ge a\cdot b_{\rm test}-\frac{\log2}b-o_{K_b}(1).
$$
Here $b_{\rm test}$ denotes the vector in (3), distinct from
the inverse temperature. Take the lower limit before increasing
the temperature parameter, then take the supremum over tests.
This proves (1) and (2). $\square$

**Scope.** The signed triangle term (3) for the **given** board
uses a uniform operator bound. We claim the half-sum (1) without
such a bound. This lower estimate supplies no construction of a
complete signing from a weighted board.
