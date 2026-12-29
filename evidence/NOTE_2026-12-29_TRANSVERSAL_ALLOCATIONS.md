# Allocation when every line has its own signing

29 December 2026. Analytic draft for independent review.

The [December 14 placement](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths)
used one signing on all lines and carefully chosen field directions.
Can the designer defeat the fractional packing by changing the
directions, changing the signing from line to line, or alternating the
favored orientation? In a range of growing source orders the designer
still has to pay essentially the **minimum allocation value at that
order**. The proof below treats the full score, including arbitrary
edges inside fibers. It gives a lower bound specific to these lifts.

## 1. The design and the bound

Fix $n$ fibers of $q$ sites each. Every site contains $q$ spins.
A line visits one site in each fiber, with every pair of sites in
distinct fibers belonging to exactly one common line. Thus there are
$q^2$ lines, each site is on $q$ of them, and two distinct lines
intersect in at most one site. Here $n\ge2$ and $n=o(\log q)$ as
$q\to\infty$. We include fixed $n$.

On each line $\ell$ choose **any** complete signing $A^\ell$ of order
$n$, independently of the spins. At each site $v$ choose a $q$ by $q$
sign array $w^v$ whose rows are indexed by lines through it. For sites
$v,v'$ in distinct fibers $i,j$ on line $\ell$, the edge between
columns $u,u'$ has sign
$$
 A^\ell_{ij}w^v_{\ell,u}w^{v'}_{\ell,u'} .
$$
Inside fibers use arbitrary signs. Write $B$ for the resulting complete
signing. Put $P_s(B)=\max_x sQ_B(x)$, with $Q_B(x)=x^TBx/2$ and
Boolean $x$. Write $\Phi(B)=\max_s P_s(B)$, $a(B)=\Phi(B)/(nq^2)^{3/2}$.

Use the width-$k$ [allocation LP](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#3-the-finite-linear-program)
in orientation $s$, with value $W_{k,s}$. At each vertex spend one
unit on a mixture of odd Boolean functions of $k$ independent fair
signs. Each function supplies one slot for each nonzero absolute
first coefficient, of size equal to that coefficient. A packet
takes at most one slot per vertex, can omit vertices, and scores
the best $sQ$ on a vector of the taken magnitudes with arbitrary
signs. The LP matches supply and demand in **total mass at each
vertex and magnitude**. Unused slots may always go to singletons.
Consequently the values are monotone under extension by vertices.
Define
$$
 W_k=\max_s W_{k,s},\qquad W_*=\sup_k W_k,\qquad
 M_k(n)=\min_A W_k(A),\quad M_*(n)=\min_A W_*(A).
$$

**Theorem 1 (load constraint).** Fix $k$, $s$ and $0<\epsilon<1$.
For each line choose a subset $S_\ell$ of the fibers and a weight
$0\le\lambda_\ell\le 2$ such that at each site $v$ of fiber $i$
$$
 \sum_{\ell\ni v:\ i\in S_\ell}\lambda_\ell\le q.                     \tag{1}
$$
If $\|w^v\|_{\rm op}\le C\sqrt q$ uniformly, then
$$
 \frac{P_s(B)}{q^3}\ge
 (1-\epsilon)\frac1{q^2}\sum_\ell\lambda_\ell
            W_{k,s}(A^\ell[S_\ell])-o(1).                            \tag{2}
$$
The error is uniform over the displayed choices for the given growth
of $n$. Sets of size zero or one have value zero. Without any norm
bound on the arrays one may subtract a further $n/2$ on the right.
That loss after normalization is at most $1/(2\sqrt n)$.

Taking $S_\ell=[n]$ and $\lambda_\ell=1$ gives the average for
**one fixed orientation**. It would be wrong to choose the sign
inside this average. We will use nonconstant weights instead.

**Theorem 2 (orientation).** For $n\to\infty$ with $n=o(\log q)$,
even without the norm hypothesis,
$$
                  a(B)\ \ge\ \frac{M_*(n)}{n^{3/2}}-o(1).             \tag{3}
$$
In particular, success of any such lifts at heights tending to
$L=\liminf m_n/n^{3/2}$ requires source orders admitting signings
$A$ with **both** $\Phi(A)/n^{3/2}\to L$ and
$(W_*(A)-\Phi(A))/n^{3/2}\to0$. These signings may be chosen to
minimize $W_*$. They need not be the sources used on the lines.

## 2. Choosing one global orientation

First assume (2). Fix $0<h<1/2$ and let $b=\lfloor\sqrt n\rfloor$,
using $n$ large. On every line there is a preferred sign $s_\ell$
such that **every** deletion of at most $b$ vertices leaves oriented
width-$k$ value at least $M_k(n-2b)$. Otherwise take the union of
two defeating deletion sets, one for each sign. Restriction to any
$n-2b$ of the remaining vertices defeats both signs, a contradiction.

Take a most frequent sign $s$ and write $p\ge1/2$ for its frequency.
For a uniform line let $Z=\mathbf1_{\{s_\ell=s\}}$ and let $V_i$
be the site in fiber $i$ on the line. Each $V_i$ is uniform, and
the $V_i$ are pairwise independent by design. Define
$p_i(v)=\mathbb E[Z\mid V_i=v]$. The centered conditional means
are pairwise orthogonal, so
$$
 \sum_i\mathbb E(p_i(V_i)-p)^2\le p(1-p).                             \tag{4}
$$
Indeed their sum has both inner product with $Z-p$ and squared
norm equal to the left side. Mark the sites with $p_i(v)>p+h$.
A random line meets at most $1/(4h^2)$ marked sites in expectation.
Discard all lines with the wrong sign or more than $b$ marked sites.
On the others take $\lambda_\ell=1/(p+h)$ and retain only unmarked
sites. This obeys (1), and the average weight is at least
$(p-1/(4bh^2))/(p+h)$. Every retained board has the required
oriented value, even though the deletion depended on the signs.

The small order change costs $o(n^{3/2})$ uniformly in $k$.
Indeed append $2b$ vertices to a width-$k$ minimizer at $n-2b$
with independent fair signs on all new edges. The new part $E$
has $\Phi(E)\le O(n\sqrt b)$ for some choice by the union bound over
$2^n$ spins. For any allocation, the sum of outer products of the
packets weighted by their masses is positive semidefinite with
diagonal at most one by Parseval. Its signed score against $E$ is
at most $4\Phi(E)$ by the [diagonal bound (1)](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost).
The old part costs at most $M_k(n-2b)$ by restriction. This proves
$M_k(n)\le M_k(n-2b)+O(n\sqrt b)$. Also $M_k(n)=O(n^{3/2})$
by the same argument on a full random board.

By [uniform width approximation (1)](NOTE_2026-12-29_AFFINE_COMPRESSION.md)
we have $M_*(n)\le(1+C' k^{-1/8})M_k(n)$ by testing a width-$k$
minimizer. Apply (2) with the extra $n/2$ cost allowed, divide by
$n^{3/2}$, and let $n\to\infty$ first. Then let $h,\epsilon\downarrow0$
and $k\to\infty$. This proves (3). The last assertion follows
from $m_n\le M_*(n)$ and the definition of the liminf. $\square$

## 3. Rounding weighted requests

Here is the matching estimate with its dependence on the edge size.
Consider a finite hypergraph with at most $q^3$ vertices, edge
sizes between $1$ and $r=o(\log q)$, and nonnegative edge weights
$z_e$. Parallel labeled edges are allowed. Suppose for some fixed
$0<\gamma<1$,
$$
 \sum_{e\ni v}z_e\le1-\gamma,\qquad
 \max_e z_e,\quad\max_{u\ne v}\sum_{e\ni u,v}z_e\le q^{-1+o(1)}.      \tag{5}
$$
For any fixed $0<\xi<1$ there is a random matching $\mathcal M$ with
$$
 \Pr(e\in\mathcal M)\ge (1-\xi)z_e,\qquad
 \Pr(e_1,\ldots,e_t\in\mathcal M)\le q^{-t+o(1)}                    \tag{6}
$$
for any fixed $t$ and distinct edges. All estimates are uniform
under uniform bounds in (5). We give the details to allow growing
$r$ and to keep the second estimate.

Set $h=\xi/(8r)$, $\theta=e^{-h}$, and take
$T=\lceil \log(8/\xi)/h\rceil$ rounds. A surviving edge in round
$j=0,\ldots,T-1$ has weight $z_e(j)=z_e\theta^{-j(|e|-1)}$.
If any surviving vertex has load (incident surviving weight)
greater than one, stop. Otherwise propose each surviving edge
independently with probability $1-e^{-h z_e(j)}$. Also propose
an independent dummy singleton at each surviving vertex of load
$D_v$ with probability $1-e^{-h(1-D_v)}$. Keep a proposed real
edge only if it meets no other proposal, including dummies.
Delete **every** vertex touched by any proposal, including those
in conflicts. An edge survives exactly when all its vertices do.
The retained real edges across rounds form a matching.

Every live vertex has conditional survival probability $\theta$.
For any set $S$ of at most $r$ live vertices the total proposal
weight touching it, including dummies, lies between
$|S|-\binom{|S|}{2}\Delta_q$ and $|S|$, where
$\Delta_q=q^{-1+o(1)}$ bounds all pair codegrees at all rounds.
Indeed the weight multiplier is at most $\exp(O_\xi(r))=q^{o(1)}$.
Thus the survival probability for $S$ is at least $\theta^{|S|}$
and at most $\theta^{|S|}\exp(h r^2\Delta_q)$.

**Keeping the loads feasible.** Fix the past in any round that
has not stopped. For a live vertex $v$ consider
$$
 Y_v=\sum_{e\ni v}z_e(j)\theta^{1-|e|}
        \mathbf1_{\{\text{all vertices in }e\setminus\{v\}
                    \text{ survive this round}\}},
$$
summing over live edges. This equals the next load if $v$ survives.
We have $\mathbb E Y_v\le D_v\exp(h r^2\Delta_q)$.
Changing one proposal on a set $F$ changes $Y_v$ by at most
$$
 c_F=\sum_{e\ni v:\ (e\setminus\{v\})\cap F\ne\varnothing}
                      z_e(j)\theta^{1-|e|}
 \le r\theta^{-r}\Delta_q .
$$
With $p_F$ its proposal probability, summing first over the
vertices of $e\setminus\{v\}$ gives
$\sum_F p_F c_F\le hr\theta^{-r}$, since each vertex has total
proposal weight one. Hence $\sum_F p_F c_F^2\le q^{-1+o(1)}$.

For completeness, reveal proposals one at a time. Each difference
of the conditional mean of $Y_v$ is a centered Bernoulli variable
times a past-dependent coefficient bounded by $c_F$. Its conditional
exponential moment at $\lambda=q^{1/3}$ is at most
$\exp(\lambda^2p_Fc_F^2)$ by $e^u\le1+u+u^2$ for $|u|\le1$,
applicable for large $q$. Multiply the bounds by iteration.
The conditional probability of an upward deviation exceeding
$q^{-1/8}$ is at most $\exp(-q^{1/6})$ eventually. The drift of
the mean above $D_v$ is at most $q^{-1+o(1)}$, so over $T$ rounds
all increases together are less than $\gamma$ except with
probability at most $T q^3\exp(-q^{1/6})=:\zeta_q$. A union bound
over the rounds before a stop justifies this estimate.

**Inclusion probabilities.** An edge of size $m$ reaches round $j$
live without a stop with probability at least
$\theta^{jm}-T\zeta_q$, by the survival lower bound. Given that
event it is kept with probability at least $h z_e(j)e^{-hm}$,
by $1-e^{-u}\ge u e^{-u}$ and the upper bound on total proposal
weight touching the edge. The events of being kept in different
rounds are disjoint. Summing gives
$$
 \Pr(e\in\mathcal M)\ge z_e\left[
     e^{-hr}h\frac{1-\theta^T}{1-\theta}-o(1)\right]\ge(1-\xi)z_e .
$$
The error here is uniform because $T^2\zeta_q\theta^{-Tr}=o(1)$.
For the other direction, potential proposals for each real edge
in each round can be drawn in advance using independent random
bits, ignoring draws when the edge is absent. Each edge has
probability at most $Th\max_j z_e(j)\le q^{-1+o(1)}$ of any
potential proposal. These events are independent for distinct
edges. This proves (6). $\square$

## 4. Turning the marginal LP into the matching

We now prove (2). Fix $0<\rho=\epsilon/8$. For each $\ell$ choose an
optimal width-$k$ LP on $S_\ell$. For each packet $a$ write $p_{\ell a}$
for its mass, $y^{\ell a}$ for its maximizing signed vector, padded by
zeros, and $R_{\ell a}=sQ_{A^\ell}(y^{\ell a})\ge0$. Nonnegativity follows
by averaging signs. We can discard packets of zero reward and permit
unused slots. The total packet mass on any line is at most $kn$ since
every packet uses some slot. At a requested site $v$ let $d_{\ell v b}$
be the mass demanding magnitude $b>0$ on line $\ell$, taking zero
for absent requests. The corresponding LP distribution of functions
supplies at least that much in expectation.

Independently at each site $v$ of fiber $i$ draw one list of slots.

* With total mixture weights $(1-\rho)\lambda_\ell/q$ for each
  $\ell\ni v$ with $i\in S_\ell$, use the function law at $i$ on that
  line. These are mixture components only. A slot drawn from one
  component can serve **any** incident line.
* With probability $\rho$ use a uniform odd Boolean function of
  width $k$. Spend the remaining probability on an empty list.
  This is possible by (1).

Let $N_{vb}$ be the number of slots of magnitude $b$ drawn at $v$
and $a_{vb}=\mathbb E N_{vb}$. For every possible positive magnitude,
$$
        k\ge a_{vb}\ge c_{k,\rho}>0,\qquad
 a_{vb}\ge (1-\rho)q^{-1}\sum_{\ell\ni v}\lambda_\ell d_{\ell v b}.
                                                                        \tag{7}
$$
Uniform sampling in the second component guarantees the positive
lower bound since there are finitely many functions at fixed $k$.

Build a hypergraph on all slots together with one extra vertex per
line. For every line and packet, choose one slot of the requested
size at each requested site, in every possible way. Form the edge
of those slots and the extra vertex of the line. Give each such
edge weight
$$
 z_e=(1-2\rho)\frac{\lambda_\ell p_{\ell a}}q
              \prod_{v\ {\rm requested}} a_{v,b(v)}^{-1},           \tag{8}
$$
where $b(v)$ is its requested magnitude. The private vertex prevents
two different packets from using the same line. The expected total
weight for the line and packet is exactly
$(1-2\rho)\lambda_\ell p_{\ell a}/q$ by independence across sites.

There are at most $q^3$ vertices for large $q$ and $r\le n+1$.
Even **before averaging**, the total edge weight on one line is at most
$2kn(k/c_{k,\rho})^n/q=q^{-1+o(1)}$. This also bounds every weighted
codegree, since distinct sites are together on at most one line,
and an edge uses at most one slot per site. Fix the list at one site
$v$. Each of its slots of magnitude $b$ has conditional expected load
$$
 \frac{1-2\rho}{q a_{vb}}\sum_{\ell\ni v}\lambda_\ell d_{\ell v b}
 \le (1-2\rho)/(1-\rho)\le1-\rho .
$$
The load contributions from its $q$ lines are independent given this
list, because the other sites on these lines are disjoint. Each is
in $[0,q^{-1+o(1)}]$. By the independent bounded-sum inequality and
a union bound, with failure probability at most $\exp(-q^{1/2})$
eventually, every load is at most $1-\rho/2$.

On success apply §3 with $\gamma=\rho/2,\ \xi=\rho$. On failure
take the empty matching. The deterministic bound on total weight
and $R_{\ell a}\le n^2$ make the discarded expected reward $o(1)$.
If $R(\mathcal M)$ denotes the sum of rewards of chosen packets, then
$$
 \mathbb E R(\mathcal M)
 \ge(1-\rho)(1-2\rho)\sum_\ell
       \frac{\lambda_\ell}q W_{k,s}(A^\ell[S_\ell])-o(1).            \tag{9}
$$
Also any fixed $t$ distinct lines are simultaneously used with
probability at most $q^{-t+o(1)}$. Indeed condition on all lists.
The pre-drawn proposal argument of §3 applies to whole lines, by
summing the proposal upper bounds on their edges. These groups of
potential proposals are independent between lines, even when the
corresponding real edges would collide.

## 5. The unmasked score and arbitrary fillings

For a fixed matching draw independent fair signs $\xi_\ell$ on the
lines. For column $u$ of site $v$ evaluate its chosen Boolean function.
In a matched slot for line $\ell$ put $\pm w^v_{\ell,u}\xi_\ell$,
taking the fixed sign giving the required signed first coefficient.
In all other arguments use independent fresh signs per column,
site and argument. An empty list can use fresh independent spins.
All arguments at a spin are independent fair signs. The spin has
mean zero. Conditional on $\xi_\ell$, its mean at fiber $i$ is
$y_i^{\ell a}w^v_{\ell,u}\xi_\ell$ if the line is used for packet
$a$, and zero if unused. Two sites in distinct fibers have only
their common line sign in common. Thus, exactly as in the
[original realization](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths),
the oriented expected cross score is $q^2 R(\mathcal M)$.
Different sites of the same fiber have independent spins across sites.
The remaining within-site score has magnitude at most $n q^3/2$,
which proves the version with the extra cost by (9).

Assume now the norm bound. At a fixed site write $w=w^v$ and let $E$
be the symmetric signing inside this site. For a nonempty set $J$
of distinct incident lines let $w_J$ be the columnwise product of
the rows in $J$ and set $c_J=q^{-2}w_J^TE w_J$. Expanding the Boolean
function on its independent sign arguments, the expected within-site
score divided by $q^2$ is a sum of $c_J/2$ with coefficients in $[0,1]$
(the squares of Fourier coefficients) over nonempty subsets of
matched lines. The constant coefficient is zero. Any term using
an unmatched argument vanishes between distinct columns, and the
diagonal is zero. Fixed sign flips disappear under squaring.

For any fixed $t-1$ distinct rows let $D$ be diagonal with their
product on the diagonal, taking $I$ when $t=1$. For the last row,
$$
 \sum_a |w_a^T D E D w_a|^2
 \le\|wD E D w^T\|_F^2
 \le C^4 q^2\|E\|_F^2\le C^4 q^4 .
$$
Summing over the first $t-1$ rows and applying Cauchy–Schwarz gives
$\sum_{|J|=t}|c_J|\le C^2 q^{t-1/2}$.
By the simultaneous line probability bound after (9), the absolute
value of the expected normalized contribution of a site is at most
$\sum_{t=1}^k C^2 q^{-1/2+o(1)}=q^{-1/2+o(1)}$. Summing over $nq$
sites and restoring $q^2$ costs $o(q^3)$, even for the allowed growing
$n$. Some Boolean play attains at least the resulting expected
oriented score. By $(1-\rho)(1-2\rho)\ge1-\epsilon$, this proves (2).
$\square$

## 6. The game keeping any vanishing fraction of coefficients

For a spin configuration write
$$
 z_{i\ell}=q^{-1}\sum_u w^{V_i(\ell)}_{\ell,u}\,x_{V_i(\ell),u}.
$$
Here $V_i(\ell)$ is the site of line $\ell$ in fiber $i$. Retain
at most $k$ of the $q$ coefficients at **each** site and zero the
rest, giving $\widetilde z$. For fixed design of the sites and
lines, let
$$
 T_k(n,q)=
 \min_{\{w^v\},\{A^\ell\}}\;
 \max_{x,\ {\rm masks}}
 \frac{\left|\sum_\ell Q_{A^\ell}(\widetilde z_\ell)\right|}
 {q n^{3/2}} .                                                       \tag{10}
$$
Masks may depend on all the spins and signs. This is the cross term
only. At $k=q$ the option of dropping arbitrary entries is still
available. A player maximizing the full Boolean score cannot in
general throw away contributions of individual coefficients.

**Theorem 3.** Uniformly over existent designs with $n\to\infty$,
$n=o(\log q)$ and $1\le k=o(q)$,
$$
                 T_k(n,q)=\frac{M_k(n)}{n^{3/2}}+o(1).               \tag{11}
$$
If also $k\to\infty$, the right side can use $M_*(n)$.
This determines the best restricted score to vanishing error even
when the designer can change the source on each line. For the upper
bound a single source and a single site array suffice.

**Lower bound.** At every fixed width the matching construction can
retain exactly its assigned slots. The expected masked cross payoff
is the same as in §5, since at any assigned entry the mean of the
coefficient given the line sign is its prescribed value times that
sign, and different sites on the line are independent given it.
There is no filling cost. Use §2 at that width without passing to
$M_*$. For bounded $k$ this gives the asserted lower bound. If
$k\to\infty$ compare first to any fixed width $j$ by monotonicity,
then use the uniform approximation $M_*(n)\le(1+C'j^{-1/8})M_j(n)$
and send $j\to\infty$. These cases suffice by subsequences.

**A single array for all small supports.** Write
$u=(k/q)\log(eq/k)$. For $k=o(q)$ choose a $q$ by $q$ sign array
$w$ such that for every unit vector $v$ supported on at most $k$ rows,
$$
 \left|q^{-1}\sum_l\left|\sum_a v_a w_{a,l}\right|
                   -\mathbb E\left|\sum_a v_a\varepsilon_a\right|\right|
                       \le 10\sqrt u=:\beta .                     \tag{12}
$$
Here $\varepsilon$ consists of independent fair signs.
Indeed choose independent fair entries for $w$. At fixed $v$,
changing entry $(a,l)$ changes the empirical average by at most
$2|v_a|/q$. The sum of squared changes is $4/q$. Hence the
two-sided deviation tail at $t$ is at most $2e^{-qt^2/2}$
by bounded differences (expose entries and apply the bounded-range
exponential moment bound to each martingale difference).

Take a $\sqrt u$-net on each unit sphere on $k$ rows, of size at most
$(1+2/\sqrt u)^k$ by disjoint balls around a maximal separated set.
Allow all $\binom qk\le(eq/k)^k$ supports. The logarithm of the total
size is at most $4qu$ for large $q$, since $u\ge k/q$.
Thus the error is at most $4\sqrt u$ on all nets simultaneously
for some array. The empirical average is a seminorm, with maximum on
each unit sphere at most $(1+4\sqrt u)/(1-\sqrt u)\le 3$ for large
$q$, by approximation from the net. The fair average has norm at
most one by Cauchy–Schwarz. Approximating a second time gives (12).

For every mask at every site the retained vector of correlations
therefore lies at distance at most $\beta$ from the correlations of
some odd $[-1,1]$-valued function of the retained independent signs.
Indeed the respective support functions are the two expressions
inside the difference in (12), by maximizing pointwise, as in
[December 14, (4b)](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths).
The fair correlation set is compact and convex. Projecting to its
nearest point proves the distance bound. In particular no operator
norm assumption on $w$ is required in this step.

**Dimension-independent accounting.** Take all lines to have the same
signing $A$. Replace the retained array $X=(\widetilde z_{i\ell})$
by the fair correlations $Y$, still zero outside the mask.
For each fiber $i$, Parseval and the distance bound give
$$
 \|Y_{i,\cdot}\|_2\le\sqrt q,\qquad
 \|X_{i,\cdot}-Y_{i,\cdot}\|_2\le\sqrt q\,\beta .
$$
Use a diagonal $D\succeq\pm A$ with $\operatorname{tr}D\le8\Phi(A)$
from the same [diagonal bound](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost).
Applying Cauchy–Schwarz after conjugating by $D^{-1/2}$ to the sum
over lines gives
$$
 q^{-1}\left|\sum_\ell [Q_A(X_\ell)-Q_A(Y_\ell)]\right|
 \le \operatorname{tr}(D)\,\beta(1+\beta/2).
$$
For $Y$ the [original upper argument](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths)
gives $|\sum_\ell Q_A(Y_\ell)|\le q W_k(A)$.
Specifically, round the odd functions to Boolean ones independently
at the sites, preserving every cross product in expectation. A site
with no retained entry may spend its unit on a singleton. Pad other
functions by ignored arguments and count the realizations with
mass $1/q$ per line and per site. They are feasible in the LP.

Using a width-$k$ minimizer as $A$ gives the upper estimate
$$
 T_k(n,q)\le [1+8\beta(1+\beta/2)]M_k(n)/n^{3/2}.                     \tag{13}
$$
This upper estimate works whenever $q$ is sufficiently large and
$k=o(q)$, without the growth restriction on $n$. Since
$M_k(n)=O(n^{3/2})$ uniformly and $\beta\to0$, (11) follows. $\square$

## 7. Implications for the unrestricted question

The [activation lower bound (1)](NOTE_2026-12-29_TERNARY_ACTIVATION.md)
gives $M_*(n)/n^{3/2}\ge0.47274-o(1)$ by testing the width-one
minimum, since $m_n\le\Phi(A)\le W_1(A)$ and $M_1(n)=O(n^{3/2})$.
Thus every full construction covered by (3) has at least that limiting
lower bound. This conclusion places no restriction on other signings.

A matching upper bound on the unrestricted score does **not** follow
from (11). For example, the independent entries used in (12) are
chosen solely to approximate sparse supports. That argument gives
no control on the contribution spread over a positive fraction of
the rows. Even an unrestricted upper comparison to $M_*(n)$ would
still require $\liminf M_*(n)/n^{3/2}=L$ for this route to yield the
original limit. The growth range in (3) is essential to the proof.
For $n$ comparable to or larger than $\log q$, neither the matching
weights nor their growth during rounding have the estimates used here.
