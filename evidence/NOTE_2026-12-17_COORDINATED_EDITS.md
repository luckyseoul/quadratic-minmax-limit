# One law for a whole collection of possible edits

17 December 2026. Analytic draft. The
[common law after deletion](NOTE_2026-12-15_DELETION_REPAIR.md)
can charge for **every pair** of surviving edges and every
individual edge at once, including all overlaps. For ordinary
signings these are sign reversals. At unequal magnitudes a
reversal combined with an exchange of magnitudes works at no
rounding loss, at any positive temperature. In both cases the
pair test sees the unsigned correlation of the outer endpoints
of adjacent edges, under the very same law on the two orientations.
Section 3 permits arbitrary groups and measures the cost of
rounding by those conflicts that have opposite effects on the
chosen spin. For [complete signings near the minimum](NOTE_2026-12-17_NEAR_MINIMUM_PAIRS.md)
the pair test can save order $\sqrt n$ on edges where the
single-edge test gives zero. The bound at exact minimizing
boards remains open.

## 1. The comparison

On a survivor $C$, write $C_e=A_e a_e$ with $a_e\ge0$,
$A_e=\pm1$ and
$$
 Y_e=sA_e x_j x_k,\qquad
 U_C(T)=T\log\mathbb E_{\mathrm{fair}}
              \exp\left(\sum_{e=jk}a_eY_e/T\right),
$$
where $s,x_j=\pm1$ and $T>0$. Use its Gibbs law $\mu$ on $(s,x)$.
Choose a collection $\mathcal P$ of groups of one or two edges.
A single edge is reversed. On $\{e,f\}$ use the move
$$
             (A_e a_e,A_f a_f)\ \longmapsto\
                    (-A_e a_f,-A_f a_e).
$$
Thus either move preserves every sum of a common penalty on the
magnitudes, such as in the
[unique correlation model](NOTE_2026-12-16_UNIQUE_CORRELATIONS.md).
Write $d_P$ for the change of signed score divided by $T$ and put
$$
 d_{\{e\}}=-2a_eY_e/T,\quad
 d_{\{e,f\}}=-(a_e+a_f)(Y_e+Y_f)/T,\quad
 q_P=\exp(d_P)-1,\quad w_P(\nu)=-\mathbb E_\nu q_P .
$$
For the compact set
$$
 \mathcal X=\left\{t\ge0\ \middle|\,
        \sum_{P\ni e}t_P\le1/4\quad\text{for each edge }e\right\},
$$
some disjoint collection of these moves gives $B$ satisfying
$$
 \boxed{\displaystyle U_C(T)-U_B(T)\ge
 T\min_\nu\left\{D(\nu\Vert\mu)+
                \max_{t\in\mathcal X}\sum_P t_P w_P(\nu)\right\}.}     \tag{1}
$$
The minimum uses all joint laws of the spins and orientation.
More generally for fixed $t^0\in\mathcal X$ replace $t_Pw_P(\nu)$
by the negative expectation under $\nu$ of
$$
 l_P(t_P)=\log(1+t_P^0 q_P)+\frac{(t_P-t_P^0)q_P}{1+t_P^0 q_P}.       \tag{2}
$$
Taking $t^0=0$ gives (1).

## 2. Rounding by a generating polynomial

On any set $V$ of edges put
$$
 Z_V(a)=\sum_{I}\prod_{P\in I}a_P,
$$
summing over collections of pairwise disjoint groups contained in
$V$ and including the empty collection. Write $E$ for all the
edges. First, for $0\le b_P\le t_P$, $Z_V(-b)>0$ for every $V$
and
$$
       \tfrac12\le Z_V(-b)/Z_{V\setminus\{e\}}(-b)\le1
              \qquad(e\in V).
$$
Indeed grouping terms by the group containing $e$, if any, gives
$$
 Z_V(-b)=Z_{V\setminus\{e\}}(-b)-
    \sum_{P\ni e,\ P\subseteq V} b_P Z_{V\setminus P}(-b).
$$
Induct from $Z_\varnothing=1$. The ratio of each smaller term
$Z_{V\setminus P}(-b)$ to $Z_{V\setminus\{e\}}(-b)$ is at most
two since at most one further edge is removed. The load bound
proves the claim. It also follows that $Z_V(-b)$ increases when
$V$ shrinks.

Use the generating polynomial
$$
 \mathbb E\prod_{P\in I}z_P=Z_E((t_P(z_P-1))_P) .
$$
This prescribes a probability law on disjoint collections since
the coefficient of $\prod_{P\in I}z_P$ for disjoint $I$ equals
$\prod_{P\in I}t_P$ times $Z_{E\setminus\bigcup I}(-t)>0$
whenever the chosen weights are positive. Other collections have
coefficient zero. At $z_P=1$ the value is one. In particular
a group is selected with probability $t_P$.

For fixed spins and orientation a pair with opposite $Y$ signs
has $q_P=0$. Thus groups whose $q_P$ have strictly opposite signs
are disjoint. At $z_P=\exp(d_P)$ the polynomial factors over positive
and negative $q_P$. For the positive part allow all collections,
giving at most the product of $1+t_P q_P$ over this part.

For the negative part put $b_P=-t_Pq_P$ there and zero otherwise.
Add groups in any order starting from all activities zero. Adding
a negative activity $-b_P$ changes the current polynomial $Z_E$
by $-b_P Z_{E\setminus P}$. Since the current smaller-set
polynomial is at least $Z_E$, each step uses a factor at most
$1-b_P$. This proves
$$
  \boxed{\displaystyle
  \mathbb E_I\exp\left(\sum_{P\in I}d_P\right)
       \le \prod_{P\in\mathcal P}(1+t_P q_P).}                       \tag{3}
$$
The right side is the moment for completely independent selection,
which would permit multiple use of a common edge.

Average (3) under $\mu$. Its left side is the average ratio of
partition functions after and before the moves. Some realization
works at least as well as this average for the designer.
Bound $\log(1+t_P q_P)$ above by (2). Maximize
$-\log\mathbb E_\mu \exp(\sum_P l_P(t_P))$ over $\mathcal X$.
At a maximizing $t$ take the tilted law
$\nu\propto\mu\exp(\sum_P l_P(t_P))$. The gradient there equals
the gradient of $-\sum_P\mathbb E_\nu l_P(t_P)$ treating the law
as fixed. The latter function is affine and therefore the same
$t$ maximizes it. The Gibbs formula for the logarithmic moment
now gives (1) and (2).

## 3. General edits and their cost

For any groups of sizes at most $L$ use any move on each $P$
whose signed score change divided by temperature is $d_P$.
As before disjoint moves must compose by adding these changes.
They may include ordinary reversals without a magnitude exchange.
Use any nonempty compact convex set $\mathcal X$ of nonnegative
lists with
$$
 \ell_e(t)=\sum_{P\ni e}t_P\le
 \left(1-\frac1{2L}\right)^{L-1}\frac1{2L}\quad\text{for all }e .
$$
For $L=2$ one can keep the better load bound $1/4$ from §1.
Equation (1) remains true if we subtract from its right side
$T$ times the maximum over $t\in\mathcal X$ and signed spins of
$$
 8\sum_{P,Q\ \mathrm{meeting},\ q_P>0>q_Q}
                 t_P t_Q |q_P q_Q| .                               \tag{4}
$$
Only conflicts between opposite effects are charged.

**Proof.** Induction as above gives ratio at least
$r=1-1/(2L)$ since removing the other $|P|-1$ edges costs at
most $r^{-(L-1)}$. Keep $r=1/2$ for $L=2$ with the better load.
For the negative groups alone and a fixed $P$, one has
$$
 \frac{Z_{E\setminus P}(-b)}{Z_E(-b)}
   \le1+ 8\sum_{Q\ \mathrm{meeting}\ P} b_Q .
$$
To see this, remove the edges of $P$ in succession. The recurrence
counts each lost $Q$ at its first removed edge. Each remaining
polynomial in that recurrence is on a set obtained by removing
at most $2L-1$ edges. Its ratio to $Z_E(-b)$ is at most
$r^{-(2L-1)}\le8$ in both choices of $r$.
The same argument applies on every smaller set of edges.

Expand first over disjoint positive groups $I$, leaving the
negative polynomial on $E\setminus\bigcup I$. Apply the ratio
bound for successive $P\in I$, then allow all positive collections.
We obtain
$$
 Z_E((t_Pq_P)_P)
 \le Z_E(-b)\prod_{P:q_P>0}
     \left(1+t_Pq_P\left[1+8\sum_{Q\ \mathrm{meeting}\ P} b_Q\right]\right).
$$
Bound the negative part as in §2. Taking logarithms shows that
the excess over the logarithm of the product in (3) is at most
(4). This proves the claim.

For $|d_P|\le d\le1$, (4) is at most
$8\exp(2)d^2\sum_e\ell_e(t)^2$.
If all magnitudes are at most two and each move reverses a group of
size at most $L\le T/4$, take $d=4L/T$. The choice
$\ell_e(t)\le T/(nL\log n)$ with $T\asymp\sqrt n$ gives error
$O(T/\log^2 n)$ in (1) and permits total incidence of order
$n^{3/2}/(L\log n)$ on regularly covering groups.

## 4. The unsigned term and the comparison after deletion

For an adjacent pair, $Y_{jk}Y_{jl}=A_{jk} A_{jl} x_k x_l$.
For ordinary signings $a_e=1$ put $u=\tanh(1/T)$.
$$
 w_{\{e,f\}}=\tfrac12\sinh(4/T)
 \left[\mathbb E_\nu(Y_e+Y_f)-\tanh(2/T)(1+\mathbb E_\nu Y_eY_f)\right],
 \qquad
 w_{\{e\}}=\sinh(2/T)(\mathbb E_\nu Y_e-u).                        \tag{5}
$$
Indeed the pair acts only on the event $Y_e=Y_f$. Thus when both
individual expectations equal $u$, the pair has positive price
whenever $\mathbb E_\nu Y_eY_f<u^2$. This gain uses the same law
at every pair simultaneously, even at distant pairs with four
distinct endpoints.

For $C=A^{-i}$ on an ordinary signing $A$ with full Gibbs law
$\mu_A$, adding the direct loss $U_A(T)-U_C(T)$ in (1) is equivalent
to replacing $D(\nu\Vert\mu)$ with $D(\bar\nu\Vert\mu_A)$, where
$\bar\nu$ extends with a fresh fair deleted spin. This is
[the fair extension identity](NOTE_2026-12-15_DELETION_REPAIR.md#1-a-deletion-as-a-constraint-on-the-spin-law).
Consequently at every selected negative-bias order in
[the pressure test](NOTE_2026-12-15_DELETION_REPAIR.md#3-consequences-at-the-selected-orders)
and for every nonempty deletion set $S$, there is a single law
$\nu$ satisfying
$$
 D(\bar\nu\Vert\mu_A)+\tfrac14
 \max_{I\text{ disjoint}}\sum_{P\in I}w_P(\nu)\le P_S .              \tag{6}
$$
Here $P_S$ is (6) of the linked pressure test. Indeed (1) also permits any number of deleted vertices and
$t_P=\tfrac14\mathbf 1_{P\in I}$ is feasible. The fractional
maximum in (1) can of course be kept. In particular when $|S|=1$
and $T\asymp\sqrt n$ the total excess above the pair threshold
in (5) is $O(\sqrt n)$ over **every** disjoint list, since
$P_S=O(1)$. The desired lower bound on the left of (6)
at a suitable deletion has not been established.

## 5. A deletion-scale gain using only unit edges

Here is a survivor $C$ with coefficients in $\{0,1,-1\}$.
The pair bound (1) certifies a gain of order $\sqrt n$ on
overlapping pairs, while its single-edge version on all the
edges used by the pairs gives zero. The construction uses zeros
elsewhere. It makes no optimality claim for a complete signing.

Fix $0<\alpha\le1$, $T=\alpha\sqrt n$, $\epsilon=1/T$ and take
$k=\lfloor3\sqrt\alpha\,n^{3/4}\rfloor$. Use two disjoint
$k$-vertex cliques with all coefficients $+1$. On the remaining
vertices make $m=\lfloor(n-1-2k)/5\rfloor$ disjoint sets of
five vertices each, labelled $j,p_1,p_2,q_1,q_2$ within each set.
The edges from $j$ to $p_1,p_2$ have sign $+1$ and those to
$q_1,q_2$ have sign $-1$. Call these the four tested edges.
Take $u,v>0$ with
$$
        \tanh(u+v)=3/4,\qquad \tanh(u-v)=1/4 .
$$
Each $p$ or $q$ vertex has $\lfloor uT\rfloor$ positive edges
to the first clique and $\lfloor vT\rfloor$ edges to the second
clique, positive for $p$ and negative for $q$. Use consecutive
clique indices cyclically, continuing from one outside vertex
to the next within each clique. All other edges have coefficient
zero. Since $u+v<1$, the sum of absolute coefficients is at most
$(10\alpha+o(1))n^{3/2}$.

Under $\mu$ the probability that $s\ne+1$ or either clique fails
to be constant is $\exp(-\Omega_\alpha(n^{1/4}))$ or smaller.
To see this, fix all outside spins. At $s=+1$ a minority of $r$
spins in one clique loses $2r(k-r)\ge kr$ internally. Each clique
vertex meets at most $\lceil4mT/k\rceil<k/4$ outside edges for
large $n$. Making the clique constant therefore saves at least
$kr/2$. Sum $\binom kr\exp(-kr/(2T))$ over $1\le r\le k/2$ and
apply the same estimate to both cliques. At $s=-1$ the internal
signed score of both cliques is at most $k$, compared to $k(k-1)$
for two constant cliques at $s=+1$. The remaining edges contribute
at most $4m(T+1)$ in absolute value, so even $2^{2k}$ possible
clique assignments cannot offset the loss of order $n$ in the
exponent. Both comparisons remain valid after adding a term to
the exponent depending only on the outside spins and $s$ with
absolute bound $O(m/T)$. At fixed positive orientation that term
cancels, and at negative orientation its size is $o(n)$.

Condition now on the typical event of positive orientation and
two constant cliques, with their signs denoted by $X,Z$. In each
set of five use $J,P_1,P_2,Q_1,Q_2$ for the corresponding spins
multiplied by $X$. Write $H=P_1+P_2-Q_1-Q_2$. The conditional
law given the clique signs factors across the sets of five.
Within each set start from an independent law with $J$ fair and
means for the $P$ and $Q$ spins
$$
 \tanh\left(\frac{\lfloor uT\rfloor\pm XZ\lfloor vT\rfloor}{T}\right)
$$
respectively. Then tilt by $\exp(\epsilon JH)$. The two values
of $XZ$ have equal mass, since interchanging $P$ with $Q$ and
negating $J$ preserves the tilt and interchanges the two base
laws. At $XZ=1$ the means $a,b$ are $3/4+O(\epsilon)$ and
$1/4+O(\epsilon)$ respectively. At $XZ=-1$ they switch.

For a single tested edge put $W=P_l$ or $-Q_l$ as appropriate.
For a pair consisting of one of each type put $W=P_l-Q_h$.
Its price under the tilted law is
$$
  1-\frac{\mathbb E_0\cosh(\epsilon(H-2W))}
           {\mathbb E_0\cosh(\epsilon H)}
     =2\epsilon^2\mathbb E_0 W(H-W)+O(\epsilon^4),
$$
where $\mathbb E_0$ refers to the independent law at given clique
signs. For a single edge the average over $XZ$ of the middle
moment is $(a^2+b^2-4ab)/2=-1/16+O(\epsilon)$.
The exceptional event has negligible effect since each ratio
integrand is bounded. Hence all tested single edges have strictly
negative price under $\mu$ for large $n$. The single-edge version
of (1) gives zero by taking $\nu=\mu$. For each pair the moment
is $(a-b)^2=1/4+O(\epsilon)$ under either choice of $XZ$.

Use all four such pairs per set, with $t_P=\theta=1/32$.
The load at each tested edge is $2\theta\le1/4$.
The minimum in (1) is at least
$$
      -\log\mathbb E_\mu \exp\left(\theta\sum_P q_P\right).
$$
The tilt in this expression is $O(m/T)$ in the exponent and
uses only the outside spins and the orientation. Thus we may
restrict to the typical event with exponentially small relative
error, as already proved. In one set of five let $R$ denote
the sum of its four $q_P$. Under the tilted spin law just
constructed, conditional on the clique signs,
$$
 \mathbb E R=-2\epsilon^2+O(\epsilon^3),\quad
 R=-4\epsilon JH+O(\epsilon^2),\quad
 \mathbb E R^2=60\epsilon^2+O(\epsilon^3).
$$
Indeed $\sum_{l,h}(P_l-Q_h)=2H$, and
$\mathbb E_0 H^2=2(1-a^2)+2(1-b^2)+4(a-b)^2=15/4+O(\epsilon)$.
It follows that
$$
 \log\mathbb E\exp(\theta R)
    =(-2\theta+30\theta^2)\epsilon^2+O(\epsilon^3).
$$
Summing over the $m$ independent sets given either pair of
clique signs and using (1) gives a certified gain of at least
$$
      \left(\frac{17}{2560\alpha}+o(1)\right)\sqrt n.
$$
This is a test of the size of the new term. At a minimizing
complete signing the required lower bound after a deletion
remains unproved.
