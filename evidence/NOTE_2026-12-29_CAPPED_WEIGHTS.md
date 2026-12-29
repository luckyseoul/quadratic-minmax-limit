# A reference limit with small entries and prescribed row norms

29 December 2026. Analytic draft for review.

The original game prescribes the same magnitude on every edge.
This note studies what one can prove when the squared norm of every
row is kept at one, with a common upper bound on the entries.
The reference limit is at most the original lower limit. Equality
to the original upper limit would suffice for convergence. No
necessity of equality is assumed.

## 1. A limit by disjoint copies

For $\delta>0$ let $\mathcal M_n(\delta)$ consist of real symmetric
hollow matrices with row squared norms one and all entries at most
$\delta$ in absolute value. This is compact, nonempty for
$n\ge1+\delta^{-2}$. Put
$$
 r_n(\delta)=\frac1n\min_{\mathcal M_n(\delta)}\Phi(M),\qquad
 R(\delta)=\inf_n r_n(\delta),\qquad R=\lim_{\delta\downarrow0}R(\delta).
$$
Use $+\infty$ for empty feasible sets. Write $P_s(M)$ for the
two one-sided maxima of $s x^T M x/2$, and let
$$
 a_b(M)=\tfrac12\sum_{s=\pm1}\log\mathbb E_x\exp(bs x^T M x/2),
       \qquad F_b(M)=\log\mathbb E_x\cosh(b x^T M x/2),
$$
with fair independent spins and fixed $b>0$. Define $R_b(\delta)$
and $R_b$ by using $F_b$ in place of $\Phi$.

**Proposition 1.** At every fixed cap, all the infima over orders
equal limits over **all sufficiently large orders**. Replacing
$\Phi$ by $(P_++P_-)/2$ or $F_b$ by $a_b$ gives exactly the same
infimum over orders and the same limit. Moreover
$$
 \begin{aligned}
   G_\infty\le R &\le L=\liminf\alpha_n\le H=\limsup\alpha_n,\\
   0\le R-R_b/b&\le(\log2)/b,\\
   R_b&=(d-1)/2-\tfrac14\log d,\qquad
    d=(1+\sqrt{1+4b^2})/2 \quad(0<b\le b_0) .                    \tag{1}
 \end{aligned}
$$
Here $b_0>0$ can be taken as in the [weak-coupling result](NOTE_2026-12-29_HARD_PRESSURE.md),
decreased if necessary. The same inequalities between maximum and
pressure hold at fixed cap.

Indeed $M\oplus(-M)$ has identical oriented log partitions, each
equal to $2a_b(M)$. Its one-sided maxima both equal
$P_+(M)+P_-(M)$. These observations prove the equalities of
infima as in the [two-block formula (21)](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#7-endpoint-scope-and-provenance).
Repeat any such pair of blocks, leaving a remainder in a bounded
interval starting at the smallest feasible order. Put any feasible
matrix on the remainder. Its cost divided by total order vanishes
for either objective. The lower bound by the infimum proves the
limit assertion. The final limits as $\delta\downarrow0$ exist
by monotonicity. Use the [weighted centered test](NOTE_2026-12-29_WEIGHTED_CENTERED_FIELDS.md)
for $R\ge G_\infty$. Complete signings divided by $\sqrt{n-1}$
are admissible at each fixed cap for all large orders, proving
$R\le L$. The log-sum bounds give the second line of (1).

For the last line minimize $a_b$ at each order in the class.
Every sign flip is admissible, so the argument in the
[reduction to a spectral cap](NOTE_2026-12-29_HARD_PRESSURE.md#reduction-for-the-lower-bound)
gives $\|bM\|_{\rm op}\le11/10$ at sufficiently small $b$. The
[lower estimate (13)](NOTE_2026-12-29_HARD_PRESSURE.md) requires
only this and row squared norm one. Its cubic error is at most
$C b^3\delta n$. Thus the lower bound holds on sending $\delta$
to zero. Complete signings give the reverse bound.

## 2. Replacing the cap by a penalty on individual entries

Take $\mathcal M_n=\mathcal M_n(1)$. In Hamiltonian units define
$$
 J_n(b,c)=\frac1n\min_{M\in\mathcal M_n}
      \left\{a_b(M)+\frac{b^2 c}4\sum_{i<j}M_{ij}^4\right\},\quad
          J(b,c)=\inf_n J_n(b,c),\qquad c>0 .
$$
This penalty depends on the entries, unlike the
[quartic spectral penalty](NOTE_2026-09-05_QUARTIC_PENALIZED_PROFILE_IDENTITY.md).
It adds over direct sums, so $J_n(b,c)\to J(b,c)$ at fixed $b,c$.
As above the same limit is obtained with $F_b$.

**Proposition 2.** For every $b>0$,
$$
               \lim_{c\to\infty} J(b,c)=R_b .                      \tag{2}
$$
Additionally one can take any $c=c_n\to\infty$ with $c_n=o(n)$,
obtaining $\liminf J_n(b,c_n)\ge R_b$. The upper estimate for a
single sequence may require a rate of approximation in the
fixed-penalty problem. We derive (2) from finite stationarity.

### The prices of squared mass

Let $M$ attain $J_n(b,c)$ at $n\ge2$ and put $S_{ij}=M_{ij}^2$.
Write $U,V$ for the Gibbs expectations of $xx^T$ at $b M,-b M$
respectively and $\Gamma=(U-V)/2$. Then
$\partial_{M_{ij}} a_b=b\Gamma_{ij}$ in unordered coordinates.
There are numbers $d_i$ for which
$$
 \begin{cases}
 \Gamma_{ij}=b M_{ij}(d_i+d_j-c S_{ij}) & (i\ne j),\\
 d_i+d_j\le1+c S_{ij} & (i\ne j).
 \end{cases}                                                       \tag{3}
$$
In particular an absent edge has **zero** signed correlation,
whether or not the endpoints are in different components.

To verify the assertion first replace $S$ by
$(1-t)S+t S_0$ with $S_0$ the uniform hollow array $1/(n-1)$
off the diagonal. Keep old signs on positive entries and take
arbitrary signs on zero entries. The term of order $\sqrt t$ in
$a_b$ is the gradient on the zero edges paired with those freely
chosen signs, times $1/\sqrt{n-1}$. All other terms are $O(t)$
at fixed dimension. Optimality forces zero gradient there.

Now let $S_0$ be any symmetric nonnegative hollow array with row
sums one. Take independent fair signs on newly opened edges. For
a positive edge the first order change in the objective before
division by $n$, in units $b^2/2$, is
$$
  (S_{0,ij}-S_{ij})\left(\Gamma_{ij}/(bM_{ij})+c S_{ij}\right).
$$
For a missing edge the expected second-order cost of opening it
in the original amplitudes is at most $S_{0,ij}$ in the same
units, by the coordinate variance bound and independent signs.
The quartic cost there is $O(t^2)$. Thus $S$ minimizes a linear
cost on the polytope of squared entries, with the displayed
coefficient on its support and one elsewhere. Duality for this
finite linear program gives vertex prices $d_i$ with their sum
at each edge bounded by its cost, equality on the support.
Finally, at a positive edge flipping just its sign gives
$\Gamma_{ij}/(bM_{ij})\le1$ by
[the two-spin flip estimate](NOTE_2026-12-15_FLIP_SCORES.md#2-how-exact-edge-flips-supply-the-hypotheses).
This proves (3).

For $n>2$, set $D_*=(n-1+c)/(n-2)$. Then
$$
   |d_i|\le D_*,\qquad c\sum_j M_{ij}^4\le2D_*,\qquad
   c|M_{ij}|^3\le2D_*|M_{ij}|+1/b .                               \tag{4}
$$
In fact the row quantity
$$
  e_i=\sum_j M_{ij}\Gamma_{ij}/b
   =d_i+(S d)_i-c\sum_j S_{ij}^2
$$
is nonnegative by conditioning on the other spins. In either
orientation the field contribution before the division by $b^2$
is $\mathbb E h_i\tanh h_i$, with $h_i=b(Mx)_i$. Hence
$\sum_i d_i\ge0$. Summing the second inequality in (3) over
$j\ne i$ yields $(n-2)d_i+\sum_j d_j\le n-1+c$.
This bounds the prices above. The lower bound and the row
fourth moment follow from $e_i\ge0$, and the last assertion
follows from (3) and $|\Gamma_{ij}|\le1$.

For fixed $b,c$, (3) also gives an order-independent **operator**
bound on $\Gamma$. Indeed writing $D=\operatorname{diag}(d_i)$,
$$
          \Gamma=b(DM+MD-c M^{\circ3}) ,                           \tag{5}
$$
where the cube is entrywise. The operator norm of $M$ is bounded
by $K_b$ by the two-spin estimate and the absolute row sums of
$M^{\circ3}$ are at most $\sqrt{2D_*/c}$ by Cauchy–Schwarz.
Thus $\|\Gamma\|_{\rm op}\le b(2D_*K_b+\sqrt{2D_*c})$.
This last bound is not uniform as $c$ increases.

### Limit of the penalized problems

For $n\to\infty$, $c\to\infty$, $c=o(n)$ the last estimate of
(4) gives $\max|M_{ij}|=O_b(c^{-1/3})$. Therefore the pressure
part alone divided by order has lower limit at least $R_b$,
by the infimum characterization for $a_b$ at each fixed cap.
This proves the claimed diagonal lower bound. For fixed $c$,
testing any matrix with entry cap $\delta$ gives
$$
                  J(b,c)\le R_b(\delta)+b^2 c\delta^2/8 .
$$
Let $\delta\downarrow0$, giving $J(b,c)\le R_b$. To see (2)
choose for each increasing $c$ an order sufficiently large
that $c=o(n)$ along the sequence and
$J_n(b,c)\le J(b,c)+o(1)$. Apply the diagonal lower bound.
On any sequence with $J_n(b,c)\to R_b$ in this regime,
$$
                   \frac c n\sum_{ij}M_{ij}^4\longrightarrow0,     \tag{6}
$$
since the pressure part alone has lower limit at least $R_b$.
In particular the mean over rows of the absolute error in
$e_i=d_i+(S d)_i$ tends to zero. This is an estimate on the
row energies. The entrywise sum bound on the difference in (5)
gives only $c\sum |M_{ij}|^3/n\le\sqrt{c}\,o(1)$ under (6).
A separate argument would be needed to drop the cubic term
in normalized nuclear norm.

## 3. A second variation using copies

Here is a stronger, conditional test for attainment at a finite
order. It does not follow just from optimality at that order.

**Proposition 3.** Suppose $M$ attains $J(b,c)$, the infimum
over **all orders** in §2. Then there is a single choice of the
prices in (3) such that both
$$
 \begin{aligned}
    (U\otimes U+V\otimes V)/2 &\succeq D\otimes I+I\otimes D,\\
    (U\otimes V+V\otimes U)/2 &\succeq D\otimes I+I\otimes D .        \tag{7}
 \end{aligned}
$$
In particular $d_i\le1/2$ for each $i$. The second matrix on
the left is the cross covariance from
[September](NOTE_2026-09-05_INTEGRAL_CROSS_BLOCK_COVARIANCE_ROUNDING.md).
The available perturbations here are real matrices, with arbitrary
marginals of their squared entries. They need not be sign matrices.
At a fixed cap the analogue below applies to shrinking the present
entries only.

Let $k$ denote the order of $M$. For a real $k\times k$ array
$B$ put $w_i(B)=\sum_j(B_{ij}^2+B_{ji}^2)$ and
$$
 \begin{aligned}
 q_{=}(B)&=(\operatorname{tr}(B^T U B U)+
                       \operatorname{tr}(B^T V B V))/2,\\
 q_{\ne}(B)&=(\operatorname{tr}(B^T U B V)+
                       \operatorname{tr}(B^T V B U))/2 .
 \end{aligned}
$$
Allow an arbitrary finite list of matrices, specifying for each
which quadratic cost to use. Give each positive squared entry
$S_e$ a real rate $h_e$. Require
$$
                  \sum_{j:S_{ij}>0} h_{ij}+\sum_B w_i(B)=0 .        \tag{8}
$$
Then
$$
       \sum_{e:S_e>0}\left(\frac{\Gamma_e}{bM_e}+c S_e\right) h_e
                                  +\sum_B q(B)\ \ge0 .             \tag{9}
$$

Indeed use many copies of $M$ and of $-M$ in equal numbers.
For each matrix with cost $q_{=}$ give every copy one outgoing and
one incoming link to other copies of its type. For $q_{\ne}$ do
the same between types. No unordered pair of copies should be used
twice. For instance number each type cyclically modulo an integer
greater than twice the length of the list plus two. For the $l$th
matrix link every copy to the one $l$ places ahead of the indicated
type, starting at $l=1$. Keep both kinds of links disjoint. On
each directed link put $\sqrt t B$ in the indicated off-diagonal
block and its transpose in the reverse position. In every copy
change positive squared entries to $S_e+t h_e$, retaining the
signs. This is feasible for small $t>0$ by (8).

At each fixed orientation the blocks were independent at $t=0$
and the spin means zero. The first-order cross term in $\sqrt t$
has mean zero, and different links have zero covariance since a
copy appears on only one of two distinct links. The variance
of $x^T B y$ for one link, averaged over the two global
orientations, is exactly $q(B)$. Changes to
the old nonzero entries are of order $t$. The cross contribution
to the penalty is of order $t^2$. Thus the derivative at zero,
per copy in units $b^2/2$, is precisely the left side of (9).
The unperturbed direct sum was optimal by the all-orders hypothesis.
This proves (9).

For completeness, take the cone of pairs (row change, cost)
generated by $(w(B),q(B))$ for both types, together with arbitrary
changes of positive squared entries at their linear cost in (9).
Add also the upward cost ray. This is the sum of a linear space
and the cone generated by a compact set of nonnegative row changes
of sum one and bounded costs. Normalize the matrices by
$2\|B\|_F^2=1$. To justify separation at zero cost, observe that
the row changes from links alone include every positive coordinate
ray by choosing $B$ with a single diagonal entry. The old linear
space contains row change $-\mathbf1$, by taking $h=-S$.
Thus one can realize **every** row change $z$ at cost at most
$C_M\|z\|$ by these fixed moves. A limit with row change zero
and strictly negative cost could therefore be corrected to
exactly zero row change at arbitrarily small additional cost,
contradicting (9). Separate the closure of the cone from
$(0,-1)$. After normalization there are prices $d$ with
cost at least $d$ dotted with row change on every generator.
Equality on the linear space gives (3) on positive edges. The
two link inequalities are exactly (7), with diagonal choices
giving $2d_i\le1$, so (3) holds on the remaining pairs as well.
This proves Proposition 3.

**Cap version.** For a finite attainer of $R_b(\delta)$ with
objective $a_b/k$, take $c=0$ above and keep only $h_e\le0$ on
edges of magnitude $\delta$. The correction using $-S$ still
works, as do separation and (7). On saturated edges the price
conclusion becomes $\Gamma_e/(bM_e)\le d_i+d_j$. On other
positive edges it remains equality. Missing edges have zero
gradient by the uniform interpolation argument when the cap is
strictly above the minimum feasible one. At the minimum feasible
cap there are no missing edges.

### A direct test that does not need these prices

For **any** board $M$ of order $k$, use $h=-S$ in (8). One link
$B/\sqrt2$ works whenever $B$ has unit squared row and column
norms. Thus finite attainment would imply, for both link types,
$$
       q(B)\ge \sum_i e_i+c\sum_{ij} M_{ij}^4 .                    \tag{10}
$$
Failure gives a strict improvement at some larger finite order,
including for the cap version with $c=0$. This is a test on
actual Gibbs covariances of the given board. Neither (7) nor
(10) is claimed for unperturbed minimizers at individual orders
or at a limit merely approached by larger and larger blocks.
