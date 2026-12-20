# Which edges need independent noise?

20 December 2026. Analytic draft. The following characterizes the
graphs on which **every specified spin product** has the same
order of stability as on the complete graph, uniformly over all
additive scores specified before the noise. This uniformity includes
hard constraints on the players. It is useful in the
[full-information comparison](NOTE_2026-12-20_INFORMED_DELETION.md).
The result does not estimate the optimum deletion saving.

A step in the [Tate paper on divisors](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L924-L986)
tests a single symbol using disjoint sets of cells. In our setting
the product of edge observations $y_{uv}=s x_u x_v$ along a path
from $i$ to $j$ gives $s^{\rm length} x_i x_j$. On an odd cycle it
gives $s$. Different paths may return **identical** answers. We
use disjointness to count changes in independently perturbed
coordinates. We make no independence assumption on spin products
and use no rank theorem.

## 1. The two cut conditions

Let $G=([n],E)$ be a simple graph. On its edges let $B_e$ be
independent signs with both probabilities at least $q$, where
$0<q\le1/2$. Maximize
$$
       f(s,x)=V(s,x)+\sum_{e\in E} B_e y_e,
       \quad s=\pm1,\quad x\in\{\pm1\}^n,\quad y_{uv}=s x_u x_v.
$$
The potential $V$ is arbitrary and fixed independently of these
signs. It may include the other edges with any weights. Constraints
can exclude any states provided at least one remains. A contender
scores within $D\ge0$ of the maximum. All constants with a subscript
$\alpha$ depend only on $\alpha$.

**Theorem.** Suppose for some $\alpha>0$
$$
 \begin{aligned}
 |E\cap\partial S|&\ge\alpha n &&(\varnothing\ne S\ne[n]),\\
 |E\setminus\partial S|&\ge\alpha n &&(S\subseteq[n]).
 \end{aligned}                                                     \tag{1}
$$
Here $\partial S$ is the cut in the complete graph. Then uniformly
for any specified $i\ne j$, including nonedges,
$$
 \Pr\{\text{two contenders differ in }s\text{ or }x_i x_j\}
        \le C_\alpha (D+1)/\sqrt{nq}.                              \tag{2}
$$
In particular this applies to $y_{ij}$. For one fixed orientation
only the first condition is needed. For sequences of graphs the
two conditions are necessary for the stated uniform rate, already
at $q=1/2$, $D=0$. The first alone is necessary for the fixed
orientation statement.

This allows, for example, two cliques of equal size joined by a
perfect matching. It also allows a complete balanced bipartite graph
with a matching filling one side internally. Without that matching
the second example admits a simultaneous reversal of $s$ and one
side which preserves all observed products.

The [earlier estimate](NOTE_2026-12-16_RARE_EDGES.md) used the entire
complete graph with a bounded perturbation in the intermediate row
estimate. The [protected version](NOTE_2026-12-16_PROTECTED_EDGES.md)
allowed a small exceptional degree. Two difficulties with (1) are
that the potential can undo any deterministic comparison of scores,
and that a specified pair need not have any common neighbors.

## 2. A uniform bound on a set with dense cuts

In this section work on $m$ vertices with a graph $H$ satisfying
$$
       |E(H)\cap\partial S|\ge\gamma |S|(m-|S|)\quad
                     \text{for all }S,\qquad \gamma>0 .
$$
Fix the orientation. We can first sample a template on $H$ and
then use common flip probability $q$ on its edges. Indeed any
probability in $[q,1-q]$ is a mixture of the two endpoints.
Condition on the template. Equivalently mark each edge independently
with probability $2q$, put independent **fair** signs on marked
edges and keep the template elsewhere. Write $M$ for the marked set.
For any $u>0$ let $I_u$ be all pairs whose product varies among
states with deficit strictly below $u$. We claim
$$
                \mathbb E |I_8|\le C_\gamma m^{3/2}/\sqrt q.        \tag{3}
$$
It suffices to consider $mq\ge1$. Fix a tie rule and a winner $x_*$
and let $I_u^+$ be those pairs of $I_u\cap M$ with positive winning
edge contribution. Conditional on $M$ the
[one-edge covariance argument](NOTE_2026-12-15_SPIN_AGREEMENT.md#1-count-edge-products-changed-by-any-contender)
gives
$$
 \mathbb E[|I_4^+|\mid M]\le
       \mathbb E\left[\max_x\left|\sum_{ij\in M} B_{ij}x_i x_j\right|
                       \ \middle|\ M\right]\le C\sqrt{m |M|}.
$$
In fact, holding the other entries fixed, the maximizing product
is nondecreasing in its own coefficient. On $I_4^+$ it must change
when the coefficient reverses, by the strict deficit bound. The
conditional mean contribution of a fair sign equals the indicator
of this switch between possible winning products. The final estimate
uses the exponential moment bound for at most $2^{m+1}$ sign sums.

Here is the replacement for a score comparison involving $V$.
The set $I_u$ consists of all crossing pairs of a partition, by
grouping indices having the same $x_i x_{*,i}$ on every contender
of strict deficit below $u$. For any partition the crossing indicator
is twice the probability of separation by a random union of classes,
each chosen independently with probability $1/2$. Moreover a cut
sum is half the difference of two spin scores. Consequently
$$
 |I_u\cap M|\le2|I_u^+|+
                2\max_x\left|\sum_{ij\in M} B_{ij}x_i x_j\right|.
$$
This applies pointwise to the random partition, by taking the
cut bound after fixing the board. Hence
$\mathbb E|I_4\cap M|\le C\sqrt q\,m^{3/2}$.
On $I_8^+\setminus I_4^+$, reversing that fair edge reduces the
gap between its two classes by four, leaving a gap below four,
possibly a tie. The change preserves the conditional sign law,
so $\mathbb E|I_8^+|\le\mathbb E(|I_4^+|+|I_4\cap M|)$.
The same pointwise bound yields
$\mathbb E|I_8\cap M|\le C\sqrt q\,m^{3/2}$.

Finally on **all partitions simultaneously** the discrepancy
between the marked crossing count and $2q$ times the crossing
count in $H$ is at most twice the maximum absolute spin score
of the centered mark indicators. Its expectation is at most
$C\sqrt q\,m^{3/2}$ by
[symmetrization](NOTE_2026-12-15_EDGE_ROW_COMPARISON.md#2-cost-of-the-edge-tests-after-independent-noise)
or by conditioning on the disagreements with an independent
marked set. Summing the dense cut inequalities over all classes
shows that at least a fraction $\gamma$ of the crossing pairs
belong to $H$. This proves (3). No size bound on $V$ entered.

## 3. A centered row needs only minimum degree

In §§3–4 condition on a template as in §2, with independent
flips of rate $q$ throughout $G$. Center each sign at its mean
**conditional on that template**. All bounds are uniform in the
template so we may average at the end. Take $n$ large enough in
terms of $\alpha$, enlarging the constant for the remaining
orders in (2).

First work at one fixed orientation. Suppose $G$ has minimum
degree at least $\alpha n$.
Let $U$ be any subset with independent signed entries $a_i$,
each equal to $1,-1,0$ with probabilities $p/2,p/2,1-p$,
and zeros off $U$. They are independent of the objective. For a
fixed orientation write $f(x)$ for the score. Then
$$
 \mathbb E\left[\max_x(f(x)+(5/2)a\cdot x)-\max_x f(x)\right]
   \le C_\alpha\left(\sqrt{np}+p\sqrt{n/q}\right).                   \tag{4}
$$
This also holds when the potential breaks reversal symmetry or
when some states are excluded.

To see this, partition the vertices to maximize
$$
    \sum_J \left(|E(G[J])|-\tfrac{\alpha}{2}\binom{|J|}2\right)
$$
over partitions into nonempty classes $J$. Splitting a class
shows that each class satisfies the dense cut hypothesis of §2
with $\gamma=\alpha/2$. Merging two shows that at most an
$\alpha/2$ fraction of pairs between them are edges. Thus
$\alpha n |J|\le |J|(|J|-1)+(\alpha/2)|J|(n-|J|)$ by summing
degrees. Every class has size at least $\alpha n/2$.

It suffices to prove (4) in a single class, successively adding
the rows on the classes. Condition on all exterior edges and
previous additions. Maximize over the exterior spins first, leaving
an arbitrary potential on the class independent of its interior
edge signs. Fill unused row positions with independent entries
by Jensen. Replace the potential $v(x)$ by
$\max(v(x),v(-x))$, keeping the same baseline and only increasing
the perturbed maximum. Excluded states can equivalently use
sufficiently negative finite scores, or a limit of them.

Here are details of the appeal to the
[sparse row comparison (3)](NOTE_2026-12-16_SPARSE_COORDINATES.md#1-an-independent-sparse-row-at-small-amplitude).
For a class of size $m$, condition on its number $k$ of nonzeros.
For $1\le k\le m/2$, apply the deterministic comparison to half
the score, then multiply by two. The gain is at most $O(\sqrt k)$
plus the mean gain of $2^{22}k$ independent tests $4\eta x_i x_j$
with $\eta$ fair and $(i,j)$ uniform on all ordered pairs of
the class. Only the evenness of the current score is used up to
this step. For each successive test, conditional on all previous
tests, its mean gain over its sign is at most four times the
indicator that $ij\in I_8$, by comparing the best score at each
product. Loops cost zero in expectation. Equation (3) thus gives
total mean cost $O_\alpha(k/\sqrt{mq})$. For larger $k$ fill to
a full row by Jensen. A full fair row with coefficient one costs
$O_\alpha(\sqrt{m/q})$ by the
[full-row comparison (2)](NOTE_2026-12-15_EDGE_ROW_COMPARISON.md#1-a-comparison-for-arbitrary-even-scores)
using $65536m$ tests of amplitude two, also covered by (3).
For coefficient $5/2$ use, for example, 16 independent such
rows. A sum of 16 fair signs has mean absolute value
$16\binom{16}8/2^{16}>5/2$. Condition independently on the signs
of the sums with ties broken fairly, then use Jensen and convexity
along a centered ray. Restore evenness before each addition as
above. This still costs $O_\alpha(k/\sqrt{mq})$ for $k>m/2$.
Average over $k$, using $\mathbb E k=mp$. The bounded number of
classes proves (4).

For vertices $i,j$ with at least
$\beta n$ common neighbors, compare two contender states with different
$x_i x_j$, even if their orientations differ. We claim
$$
    \Pr\{\text{such contenders exist}\}
           \le C_{\alpha,\beta}(D+1)/\sqrt{nq}.                    \tag{5}
$$
Consider the two constrained maxima $F_\pm$ prescribing
$x_i x_j=\pm1$. An empty class makes the event impossible.
Condition on the edge $ij$ if present. After taking the even
envelope separately for each $s$, pin $x_i=1$, $x_j=\pm1$ in
the respective classes. This is valid even with constraints.
The envelope uses the better of the two potentials at $x,-x$
with exclusions included. It preserves the maximum at every
prescribed vector of products.
The remaining random linear term uses the centered parts $Z$ of
the two rows added or subtracted according to $x_i x_j$.
The interior graph is $G-\{i,j\}$. Its
minimum degree is at least $\alpha n-2$. In the notation
$M(t)=\max_{s,x}(f_0(s,x)+t sZ\cdot x)$ the means of the rows belong to
$f_0$. As in the [rare-edge estimate, §3](NOTE_2026-12-16_RARE_EDGES.md#3-apply-the-comparison-to-the-two-rows),
$$
       \mathbb E[M(9/8)-M(0)]\le C_\alpha\sqrt{nq}.
$$
Indeed each centered entry multiplied by $9/8$ is dominated for
convex tests by an entry of $(5/2)a$ with $p=2q$. Conditioning
this entry on whether it equals $5/2$ times the sign of the rare
outcome gives the centered entry multiplied by $5/[4(1-q)]$.
Use Jensen, then convexity. Apply (4) twice in each nonempty
orientation. To combine them,
the gain of the maximum is at most the sum of the positive parts
of their gains. Each negative part is bounded in mean by the mean
absolute perturbation at a maximizer at zero, $O(\sqrt{nq})$.
At a maximizing $(s_1,x_1)$ at $t=1$, the signed mean of
$s_1 Z\cdot x_1$ is bounded
above by $8\mathbb E[M(9/8)-M(1)]$ and $\mathbb EM(1)\ge\mathbb EM(0)$.
The negative part of $s_1 Z\cdot x_1$ is bounded in mean by the mean absolute value
at an optimizer at zero, at most $\sqrt{8nq}$ by independence.
Thus $\mathbb E|Z\cdot x_1|\le C_\alpha\sqrt{nq}$.

For precision we recall the
[gap estimate](NOTE_2026-12-15_SPIN_AGREEMENT.md#3-a-gap-between-two-constrained-maxima)
in the form used twice here. Take any two nonempty constrained
classes and a fixed test set $L\subseteq E$. Write $d_L$ for the
number of differing signed products of the two chosen optimizers
on $L$, and set $Z_e=B_e-\mathbb EB_e$ conditional on the template.
Then
$$
 q\,\mathbb E[d_L\mathbf1_{\{|F_1-F_2|\le D\}}]
  \le C(D+1)\sum_{b=1,2}
           \mathbb E\left|\sum_{e\in L} Z_e y_e^{(b)}\right|.       \tag{6}
$$
Indeed let $\mathcal L$ refresh each edge of $L$ at rate one.
The flip difference is $-2B_e y_e^{(b)}+r_e^{(b)}$ with
$0\le r_e^{(b)}\le4$. The mean of the sum of remainders times
flip probabilities is the signed mean of the centered score
on $L$ by stationarity. Thus $\mathbb E|\mathcal L F_b|$ is
at most twice its absolute first moment on the right.
For the gap $g=F_1-F_2$ use reversibility with $g$ clipped to
$[-D-4,D+4]$. The expected sum of squared gap differences times
flip probabilities on $|g|\le D$ is at most
$2(D+4)\mathbb E|\mathcal Lg|$, by monotonicity of clipping.
Now $16\mathbf1_{\{y_e^{(1)}\ne y_e^{(2)}\}}\le
2(\Delta_e g)^2+8(r_e^{(1)}+r_e^{(2)})$ and flip probabilities
are at least $q$. This proves (6).
Use the two rows excluding $ij$ for $L$. Each common neighbor
forces one differing product since $y_{ik}y_{jk}=x_i x_j$ in
both orientations. Thus (6) proves (5).

## 4. Comparing different components

Form a graph on the vertices by joining two when they have
at least $\beta n$ common neighbors in $G$, with
$\beta=\alpha^2/4$. By (1) the minimum degree in $G$ is at
least $\alpha n$. For each $i$ the sum over $j\ne i$ of codegrees
is $\sum_{v\sim_G i}(\deg_G v-1)\ge\alpha n(\alpha n-1)$.
Thus the new graph has minimum degree at least $\beta n$ for
large enough $n$. It has $O_\alpha(1)$ components, each of diameter
$O_\alpha(1)$ since the neighborhoods of every third vertex of
a shortest path are disjoint. Fix one representative in each
component. Write $a(v)$ for the representative of $v$. Chaining
(5) along a path shows that even across orientations every specified
$x_v x_{a(v)}$ varies among contenders with probability at most
$C_\alpha(D+1)/\sqrt{nq}$. This remains true if we constrain
**all** representative spins in advance.

A pattern prescribes $s$ and the representative spins. We can
require the first representative to have spin one after taking
the reversal envelope of the potential. There are $O_\alpha(1)$
patterns. For any one feasible pattern, let $y^*$ be its maximizing
products. For any fixed set $L$ of $\ell$ observed edges, we have
$$
 \mathbb E\left|\sum_{e\in L}Z_e y_e^*\right|
          \le C_\alpha\left(\sqrt{\ell q}+\ell q/\sqrt{nq}\right).   \tag{7}
$$
To bound the signed mean of each summand, condition on the other
edges. It is $2q(1-q)$ times the difference between the maximizing
products at the two settings of the edge. When this difference
is nonzero, on **either** setting there are states within four
of that pattern's best score disagreeing on the edge. Since
the representatives are prescribed, the relative spin to the
representative must vary at one of its endpoints. Apply the
previous paragraph with $D=4$. For the negative part of the
sum, use the optimizer with all the signs on $L$ replaced by their
means. Its centered score on $L$ is at most that of the actual
optimizer, by adding the two optimality inequalities. It has
second moment at most $4\ell q$ by independence. This proves (7).

Compare two distinct feasible patterns. Write $b_v$ for the ratio
of their two prescribed signs at $a(v)$ and $\sigma$ for the ratio
of their orientations. Use
$$
            L=\{uv\in E:\ \sigma b_u b_v=-1\}.
$$
For equal orientations this is a nontrivial cut in $G$. For
opposite orientations it is the complement of a cut in $G$.
Thus $\ell\ge\alpha n$. Let $\mathcal E$ be the event that
both pattern maxima are within $D$ of the best score over all
patterns. On this event every edge of $L$ gives differing products
unless some endpoint changes relative to its representative.
Use (5) along the fixed paths with both orientations allowed,
**without** imposing the representative constraints. By linearity
of expectation,
$$
  \ell\Pr(\mathcal E)
   \le\mathbb E[d_L\mathbf1_{\{|F_1-F_2|\le D\}}]
                    +C_\alpha\ell(D+1)/\sqrt{nq}.
$$
Substitute (6) and (7). Since $\ell\ge\alpha n$ this bounds
$\Pr(\mathcal E)$ by $C_\alpha(D+1)/\sqrt{nq}$. Sum over the
bounded number of patterns. Within a single pattern a change of
$x_i x_j$ requires one endpoint to change relative to its
representative, already bounded by (5) along a path. This proves (2).

## 5. Sharpness of the graph condition

For any set $S$ take a game allowing just two responses, the all
positive spin in positive orientation and its reversal on $S$.
In the second response take positive orientation to test a
nontrivial cut and negative orientation to test its complement.
The signed products differ exactly on the corresponding set $L$
of observed edges. In the first case specify a pair crossing the
cut. In the second case the orientations differ, and a pair on
the same side changes its signed product for $n\ge3$.

Give the edges independent fair signs. The score gap before
adding the potential is twice a sum of $\ell=|L|$ fair signs.
Choose a fixed potential difference canceling the gap at its
most likely value. The tie probability is at least
$c/\sqrt{1+\ell}$ by the central binomial estimate, including
$\ell=0$. Thus (2) implies $\ell=\Omega(n)$ for both choices.
The same example with the potential cancelling a mode for
biased signs shows the $q$ dependence is necessary as well.
Indeed take the signs on $L$ with a common bias. Chebyshev
places at least half the mass on $O(1+\sqrt{\ell q})$
possible values when the rarer probability is $q$.

In particular the bounds control a fixed product in a comparison
between optimizers under *any* two fixed potentials with small
uniform difference. They cannot simply be applied with a
potential chosen after seeing the noisy signs. The resampling
argument in the [companion note](NOTE_2026-12-20_INFORMED_DELETION.md)
addresses that dependence.
