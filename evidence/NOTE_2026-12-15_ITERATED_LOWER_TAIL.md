# A quadratic lower tail even when only the cross block is random

15 December 2026. Analytic draft for independent review.

**Main result.** Let $B$ be an $m$ by $m$ matrix of independent
fair signs. Write $\beta(B)=\max_{x,y\in\{\pm1\}^m} x^TBy$. For
every fixed $z<2K$ there is $c_z>0$ such that, eventually,
$$
 \Pr\{\beta(B)\le z m^{3/2}\}\le\exp(-c_z m^2),\qquad
 K=\frac2\pi\int_0^1(1-u^2)^{-1/4}\,du>0.76275 .                  \tag{1}
$$
For **any** two signings $A,D$ chosen even after seeing $B$,
$$
 \Phi\begin{pmatrix}A&B\\B^T&D\end{pmatrix}
 \ge\beta(B).
$$
Indeed the two spins $(x,y)$ and $(x,-y)$ give the same internal
score and opposite cross scores. The larger absolute score is at
least $|x^TBy|$. Thus the probability of reaching normalized score
$1/2$ at order $2m$, even with the best possible interiors, is at
most $\exp(-c m^2)$ for some absolute $c>0$. This uses
$\sqrt2<2K$. The coefficient in (1) is a threshold, with no
optimality claim.

The [previous cross-block bound](NOTE_2026-09-05_IID_QUENCHED_CROSS_OBSTRUCTION.md)
excluded relative entropy $o(m)$ from the fair law. Here the
required relative entropy is of order $m^2$ for laws supported on
the good event. For the [earlier simple-path test](NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md)
the threshold for $\beta(B)/m^{3/2}$ would be $4/\pi<\sqrt2$.
That test keeps its explicit exponents for the cases stated there.
The present argument uses nonlinear updates and gives no numerical
$c_z$. No theorem on an infinite random spin system is used.

## 1. The general statement and the spin test

Let $G=([n],E)$ be a simple graph of free edges with
$d_i\ge\delta n$ at every vertex for fixed $\delta>0$. Put
$\mu_G=n^{-1}\sum_i\sqrt{d_i/n}$. For independent fair signs $J_e$
on $E$, write $U$ for their law. On the complement use either
zeros or arbitrary **fixed** signs. Let $M$ denote the largest
positive score $\max_{x_i=\pm1}\sum_{i<j} A_{ij}x_i x_j$ on this
completed matrix. For every $\epsilon>0$ there is $C_{\epsilon,\delta}$
such that, for all sufficiently large $n$ and **every** law $P$
on the free edges,
$$
 \frac{\mathbb E_P M}{n^{3/2}}\ge
         K\mu_G-\epsilon-C_{\epsilon,\delta}
                       \sqrt{D(P\Vert U)/n^2}.                      \tag{2}
$$
All logarithms are natural. In particular the lower tail has a
quadratic exponent at every fixed threshold below $K\liminf\mu_G$,
by conditioning $U$ on the event as in
[the simple-path proof, §5](NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md#5-lower-tails-including-completions).
An empty event needs no estimate. For the complete graph this gives
$K$ in place of $2/\pi$ and even bounds the one-sided maximum.
For the complete bipartite graph on $2m$ vertices, with zeros inside
the parts, $\mu_G=1/\sqrt2$ and $M=\beta(B)$. This proves (1) from
(2).

Fix a positive integer $k$. Write $g=(g_0,\ldots,g_k)$ for independent
standard normal coordinates. Let $f_0,\ldots,f_{k-1}$ be polynomials
such that $f_j$ uses only $g_0,\ldots,g_j$, is odd under simultaneous
negation, and
$$
             \mathbb E f_r(g) f_j(g)=\mathbf1_{\{r=j\}}.
$$
Take a smooth odd function $F$ of all $k+1$ coordinates with $|F|\le1$
and bounded first and second derivatives. Here $H$ denotes the
coefficient of this finite test, distinct from the upper limit of
the minimax sequence. Define
$$
        H=\sum_{r=1}^k
             \mathbb E[g_r F(g)]\,\mathbb E[F(g) f_{r-1}(g)].        \tag{3}
$$

Use independent standard normal seeds $\xi_i$ independent of $J$.
For each directed free edge $i\to j$ start $Z^0_{i\to j}=\xi_i$.
For $1\le r\le k$ put
$$
 Z^r_{i\to j}=\frac1{\sqrt{d_i}}
    \sum_{\substack{a\sim i\\a\ne j}}J_{ia}
                f_{r-1}(Z^0_{a\to i},\ldots,Z^{r-1}_{a\to i}).     \tag{4}
$$
The vertex history $Z_i$ starts at $\xi_i$ and uses (4) with the
sum over **all** neighbors. Only the messages inside the sum have
the exclusion. Use independent spins with conditional means $F(Z_i)$
given $J,\xi$. Let $C_{ij}(J)=\mathbb E_\xi F(Z_i)F(Z_j)$.
We will prove uniformly at fixed rules that
$$
 \begin{aligned}
 \mathbb E_U J_{ij} C_{ij}
   &=H(d_i^{-1/2}+d_j^{-1/2})+o(n^{-1/2}) &&(ij\in E),\\
 \mathbb E_U C_{ij}&=0 &&(i\ne j),\\
 \mathbb E_U\sum_{i,j} C_{ij}^2&=O(n).
 \end{aligned}                                                     \tag{5}
$$
The second identity follows immediately by multiplying the seed
at $i$ and all free signs incident to $i$ by $-1$. By oddness this
negates all histories rooted at $i$ and leaves the others unchanged.

Assuming (5), couple $J$ to $Y\sim P$ by
[the sequential construction, (3)](NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md#1-free-edges-and-a-change-of-measure)
independently of the seeds. The spins tested on $Y$ give
$$
 \mathbb E_P M\ge\sum_{ij\in E}\mathbb E Y_{ij} C_{ij}(J)
     \ge H\sum_i\sqrt{d_i}-O(\sqrt{nD(P\Vert U)})-o(n^{3/2}).
$$
Here each free edge is counted once, and the fixed edges contribute
zero in expectation. Section 4 shows how to get $H>K-\epsilon/2$.
This proves (2) since $\mu_G\le1$.

## 2. Finite histories and the effect of one edge

We give the moment argument for (4). All orders of moments and
the rules are fixed before $n$ grows. Constants may depend on them
and $\delta$. No independence between messages on the actual graph
is assumed.

**Moment calculation.** At any fixed number of distinct vertices
the vertex histories converge jointly in moments and in distribution
to independent copies of $g$. At each root one may instead exclude
one neighbor as in (4). The conclusion also holds if a fixed bounded
number of edges have been set to zero in (4), keeping the denominators.

Expand any product of coordinates into monomials. Each occurrence
of (4) appends a step from parent to child, carrying $J_{ia}/\sqrt{d_i}$.
The next step cannot immediately reverse it. A polynomial at a child
can give several further branches, or none. Factors of the seeds
occur at the vertices reached. In this expansion a fixed product
has only boundedly many abstract patterns of steps, powers and
identifications of the vertex labels. A term with $m$ steps has
weight $O(n^{-m/2})$ apart from the signs and seed powers, whose
absolute moments are bounded. A nonzero average requires each
distinct undirected edge to occur at least twice, with even count.

If there are $p$ fixed distinct roots, every component of the union
of the steps contains a root, counting an isolated root as a component.
With $v$ vertices, $e$ distinct edges and $c$ components, the
contribution per pattern is at most
$$
           O(n^{v-p-m/2}),\qquad v\le e+c,\quad e\le m/2,\quad c\le p.
$$
Thus all moments of fixed even order are bounded. Only disjoint
rooted trees with each edge occurring exactly twice can contribute
at order one. Every other pattern costs $O(n^{-1})$ or less.

On such a tree every occurrence of a walk from its root goes strictly
away from the root, by the exclusion in (4). At the root, the first
steps therefore pair up. The two steps in each pair visit the same
child and account for the entire multiplicity of that edge. Distinct
pairs visit distinct children. Matchings here are of **occurrences**
in the product, so no ordering or factorial is lost. A pair from
rounds $r,s$ contributes the leading child expectation of
$f_{r-1} f_{s-1}$, after the two incident factors $1/\sqrt{d_i}$
are combined and the child label is summed. Each such sum of
$1/d_i$ is $1+O(1/n)$ even excluding the bounded list of already
used vertices, the prescribed excluded neighbor and any disabled
edges. Equivalently label an abstract tree from its root outward,
each time avoiding all previously used vertices. This justifies
the weights uniformly on irregular graphs.

Induct on the largest round at a root. The zeroth coordinate is
the independent seed and the child expectation at positive rounds
uses only smaller rounds. By the induction hypothesis the pairing
weight is $\mathbb E f_{r-1}(g) f_{s-1}(g)=\mathbf1_{\{r=s\}}$.
The seed powers at the root have their own normal moments. Summing
over pairings gives exactly the independent Gaussian moments at
the root and separately at the other roots. This proves moment
convergence. Bounded second moments give tightness, higher moments
give uniform integrability, and Gaussian moments determine the law
by their convergent exponential series. Thus distributional convergence
also follows. All error statements are uniform since the same argument
applies along every choice of graphs and roots.

**Excluding one edge.** For a fixed free edge $ij$ set $J_{ij}=0$
and denote the resulting vertex history at $i$ by $U_i$, and at
$j$ by $U_j$. Then
$$
 \|Z_{i\to j}-U_i\|_{L^2}=O(1/n),\qquad
 \|f_r(Z_{i\to j})-f_r(U_i)\|_{L^2}=O(1/n).                         \tag{6}
$$
In the disabled system the excluded and full updates at $i$ agree.
In either difference every surviving monomial visits the edge $ij$
after first leaving $i$ along a different edge. Such a walk must
contain a cycle in its undirected graph. Indeed a walk without
immediate reversals in a tree can never return to the root or
reach its neighbor by another route. In the second moment the union
is connected and contains a cycle and both fixed labels $i,j$.
Hence $v\le e\le m/2$ and the count is $O(n^{v-2-m/2})=O(n^{-2})$.
This proves (6), including for the polynomial because its branches
have the same first-step exclusion.

Write $V(z)=(0,f_0(z),\ldots,f_{k-1}(z))$. The exact difference
between full and excluded histories is $J_{ij}V(Z_{j\to i})/\sqrt{d_i}$.
Thus
$$
       Z_i=U_i+J_{ij} V(U_j)/\sqrt{d_i}+O_{L^2}(1/n)
$$
and conversely with $i,j$ interchanged. Apply Taylor's formula
to $F(Z_i)F(Z_j)$, with bounded Hessian and bounded second moments
of $V(U_i),V(U_j)$. The constant term has zero expectation when
multiplied by $J_{ij}$, since the disabled histories are independent
of that edge sign. The linear term from the first factor is
$$
 \frac1{\sqrt{d_i}}\sum_{r=1}^k
    \mathbb E[\partial_r F(U_i)\, F(U_j) f_{r-1}(U_j)]
       =\frac{H+o(1)}{\sqrt{d_i}} .
$$
Use the joint limit just proved, uniform integrability and the
one-dimensional normal integration by parts
$\mathbb E\partial_rF(g)=\mathbb E g_rF(g)$. The other factor
contributes the same numerator over $\sqrt{d_j}$. The remainder
is $O(1/n)$. This proves the first line of (5).

## 3. The squared correlations

Let $W$ be the array of derivatives $W_{(i,r),a}=\partial Z_i^r/\partial\xi_a$, for $0\le r\le k$. Then
$$
                   \mathbb E\operatorname{tr}((W^TW)^2)=O(n).        \tag{7}
$$
Indeed, expand
$\sum_{i,j,r,s,a,b} W_{(i,r),a}W_{(i,r),b}W_{(j,s),b}W_{(j,s),a}$.
Differentiation marks one seed occurrence at the indicated vertex,
decreasing its power by one. The vertex is still included in the
pattern. Each of the four factors connects its root to its marked
vertex, with a path of length zero allowed. The union is connected
because of the ordered connections $i,a,j,b,i$. Even if some labels
coincide it remains connected. No labels need be fixed here. With
$m$ steps a nonzero term therefore has $v\le e+1\le m/2+1$.
Its total over labels costs at most $O(n)$, proving (7).

For fixed $J$, put $X_i=F(Z_i)$ and let $T$ be the matrix of
derivatives of $X$ in the seeds. Then $T=BW$ where the rows of $B$
act on disjoint blocks and have length at most $\sup\|\nabla F\|$.
Since simultaneous seed reversal negates $X$, its conditional mean
vanishes. The Gaussian variance bound applied to each linear
combination of $X$ gives
$$
 0\preceq C(J)\preceq\mathbb E_\xi TT^T,\qquad
 \operatorname{tr} C(J)^2\le
 \mathbb E_\xi\operatorname{tr}((T^TT)^2)
 \le \sup\|\nabla F\|^4\,\mathbb E_\xi\operatorname{tr}((W^TW)^2).
$$
Here we use monotonicity of the sum of squared eigenvalues on positive
matrices, convexity of the squared Frobenius norm and
$T^TT\preceq\sup\|\nabla F\|^2 W^TW$.
For completeness, for $f$ a linear
combination of $X$, differentiate
$\mathbb E f(\xi) f(t\xi+\sqrt{1-t^2}\xi')$ for $0<t<1$ with
$\xi'$ an independent copy. Normal integration by parts in both
vectors gives
$$
\mathbb E\langle\nabla f(\xi),\nabla f(t\xi+
\sqrt{1-t^2}\xi')\rangle\le\mathbb E\|\nabla f(\xi)\|^2 .
$$
Integrate from zero to one. The derivatives have polynomial growth
for fixed graph and fixed rules. This proves the last line of (5).

## 4. Choosing the updates

Take $0<u_0<\cdots<u_k<1$, put $u_{-1}=0$ and
$\Delta_r=u_r-u_{r-1}$. On the one-history normal space use
$$
 S=\operatorname{sgn}\left(\sum_{r=0}^k\sqrt{\Delta_r}g_r+
                       \sqrt{1-u_k}\,g'\right),\quad
 M_r=\mathbb E[S\mid g_0,\ldots,g_r],\quad F=M_k ,
$$
where $g'$ is an extra independent standard normal and $M_{-1}=0$.
The conditional expectation defining $F$ integrates out $g'$.
It is smooth, odd, bounded by one and has bounded derivatives for
fixed $u_k<1$. With $q(u)=2\arcsin(u)/\pi$,
$$
 \mathbb E M_r^2=q(u_r),\quad
 \mathbb E[g_r F(g)]=\sqrt{2/\pi}\sqrt{\Delta_r}.
$$
For the first equality take two independent copies of the remaining
normals given the prefix. The two final normal sums have correlation
$u_r$, so use the planar sign identity. The second equality follows
by conditioning on the full normal sum.

The normalized increments
$h_r=(M_r-M_{r-1})/\sqrt{q(u_r)-q(u_{r-1})}$, $0\le r<k$, are odd,
use only the allowed coordinates and are orthonormal. They satisfy
$\mathbb E[F h_r]=\sqrt{q(u_r)-q(u_{r-1})}$. They can be approximated
arbitrarily well in $L^2$ by polynomials with exactly the required
properties. Indeed polynomials are dense for a finite standard
Gaussian law. A function orthogonal to them would give a finite
signed measure with zero Fourier transform by expanding the
exponential and using Cauchy–Schwarz and Gaussian exponential
integrability. Uniqueness follows, for example, by convolution with
arbitrarily narrow Gaussian densities and Fourier inversion. Take
odd parts of the approximants and orthonormalize in order. Each
step subtracts only polynomials in the earlier coordinates and the
orthonormalization is continuous at an orthonormal list.

Thus (3) can approach
$$
   \sqrt{2/\pi}\sum_{r=1}^k
       \sqrt{\Delta_r}\sqrt{q(u_{r-1})-q(u_{r-2})}.
$$
Take $u_r=(r+1)v/(k+1)$ at fixed $0<v<1$. The equal lengths give
a Riemann sum tending to $\sqrt{2/\pi}\int_0^v\sqrt{q'(u)}\,du$,
since the last omitted interval shrinks to zero. Then let $v$
increase to one to obtain $K$. For any desired tolerance fix $v$,
then $k$, then the approximating polynomials, all **before** taking
$n$ large. This proves (2).

**Constant.** Substitute $t=u^2$ in the integral, then split
at $t=1/2$, using $1-t$ on the second half. If
$p_0(a)=1$ and $p_{j+1}(a)=p_j(a)(j+a)/(j+1)$, the positive
binomial series on each half gives
$$
 K>\frac1\pi\sum_{j=0}^{15}2^{-j}
 \left[\frac{2^{-1/2}p_j(1/4)}{j+1/2}
      +\frac{2^{-3/4}p_j(1/2)}{j+3/4}\right]>0.76275 .             \tag{8}
$$
For the last inequality use $2^{-1/2}>0.70710678$,
$2^{-3/4}>0.59460355$ by powering and $\pi<355/113$.
For example the latter follows from
$\pi=16\arctan(1/5)-4\arctan(1/239)$ using five terms of the
alternating series in the first arctangent and two in the second.
The identity follows by the tangent addition formula with angles
in the first quadrant. The [checks](../tests/test_iterated_lower_tail.py)
include the exact rational inequalities.

## 5. Scope for comparing two orders

For a law on the entire order-$2m$ signing supported on
$\Phi\le(2m)^{3/2}/2$, **every** balanced partition has a cross
matrix whose marginal law has entropy at most
$m^2(\log 2-c)$ for some absolute $c>0$ and all sufficiently large
$m$. Indeed the support of each marginal is contained in
$\{\beta(B)\le\sqrt2\,m^{3/2}\}$ and (1) bounds its cardinality.
There is no independence assumption on the two interiors or on their
relation to that matrix. The same obstruction applies if a uniform
cross block is drawn first and the interiors are optimized afterward.
A list of $\exp(o(m^2))$ proposals with uniform cross marginals
succeeds with probability tending to zero, by the union bound.

The [September comparison](NOTE_2026-09-05_IID_QUENCHED_CROSS_OBSTRUCTION.md)
uses a positive gap over the two-block pressure benchmark. In its
notation $\gamma=c\sqrt{t/(2m)}$, the signed cross energy alone
gives $F_{A,B}(t)\ge\gamma\beta(B)-2m\log2$ by keeping a maximizing
antipodal pair in the log-cosh average. Hence for all laws on $B$
with $D(P\Vert U)=o(m^2)$, (2) gives
$$
 \liminf_m\frac1m\mathbb E_P\min_A F_{A,B}(t)
              \ge c\sqrt{2t}\,K-2\log2 ,
$$
for fixed $c>0$ and $0<t\le1$. This uses arbitrary small fixed
$\epsilon$ in (2) before taking its limit. The upper benchmark
$c+o(1)$ in those units is beaten when
$c(\sqrt{2t}\,K-1)>2\log2$.

These comparisons describe a required entropy loss. They do not
produce a signing drawn from a sufficiently concentrated law, nor a
lower bound on the number of good completions of a given base. In
particular they give no comparison of the minimum with its value
at double the order.
