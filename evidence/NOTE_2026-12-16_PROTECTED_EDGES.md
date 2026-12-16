# Paying to leave some edges deterministic

16 December 2026. Analytic draft for independent review.

**Result.** We can impose a uniform $O_q(1/\sqrt n)$ bound on the
single reversal prices of **all noisy edges** in a modified
minimization. The normalized values still approximate the original
ones uniformly as $q$ decreases. The new minimizer can opt out of
noise at a cost per edge. There are few such exceptions in every
row. In the resulting [two-round game](NOTE_2026-12-16_EARLY_FLIPS.md)
we can reveal all actual first reversals, then choose a vertex and
up to $K\sqrt n$ further edits **without restricting the edited
edges**. The loss in replacing this policy by a fixed choice fits the
convergence allowance for a first rate up to $1/(\sqrt n\log^5(en))$.
If the fixed comparator can also change the protections, §5 raises
that rate to $1/\log^6(en)$ and gives the player more choices.

## 1. The objective and the fee

Fix $0\lt q\lt1/2$. A template comprises a complete signing $A$ on
$n$ vertices and a graph $H$ of protected edges. Flip independently
at rate $q$ off $H$, leaving the edges of $H$ intact, to get $B$.
Put
$$
 \begin{aligned}
 \Phi(B)&=\max_{s,x_i=\pm1}\sum_{i\lt j}B_{ij}s x_i x_j,\qquad
 P(A,H)=\mathbb E\Phi(B),\\
 R_n&=\min_{A,H}\left(P(A,H)+\frac{\lambda}{\sqrt n}|H|\right).
                                                                    \tag{1}
 \end{aligned}
$$
Take $\lambda\gt0$ fixed sufficiently large depending only on $q$.
All such graphs are legal. No degree cap is imposed. For
$m_n=\min_A\Phi(A)$ the [original noise estimate](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders)
gives
$$
        m_n\le R_n\le M_q(n)\le m_n+4\sqrt q\,n^{3/2}.               \tag{2}
$$
The lower bound holds for every outcome, the upper one by allowing
$H=\varnothing$. In particular $R_n\le C n^{3/2}$ with $C$ absolute,
also by averaging over a fair template. Nothing requires the optimizer
in (1) to minimize $P_q$.

Write $d_i$ for the degree of $i$ in $H$, $h=|H|$ and $L_n=\log(en)$.
When deleting $i$ keep the protection graph on the survivor. The
fee saving is
$$
 f_i=\lambda\left(\frac h{\sqrt n}
                         -\frac{h-d_i}{\sqrt{n-1}}\right),\qquad
 \frac1n\sum_i f_i=\frac{\lambda h}{\sqrt n}
           \left(1-\frac{1-2/n}{\sqrt{1-1/n}}\right)
        \ge \frac{3}{2n}\frac{\lambda h}{\sqrt n}.                  \tag{3}
$$
For the last inequality square the two nonnegative sides of
$1-2z\le(1-3z/2)\sqrt{1-z}$ at $z=1/n\le1/2$. The difference of
the squares is $z^2(5-9z)/4$. This accounts for charging the higher
fee at the smaller order. A choice of **one** vertex must use its
actual $f_i$.

## 2. Estimates when some edges have no randomness

Let $m$ denote the current order, and assume $\max_i d_i\le m/16$.
In this section allow independent signs with both probabilities
at least $q/2$ on every unprotected edge and arbitrary deterministic
signs on protected edges. Then
$$
 \begin{aligned}
 \mathbb E[\Phi(B^{+1})-\Phi(B)]&\le C_q\sqrt m,\\
 \Pr\{\text{two signed responses within }D\text{ of the maximum}\\
 \text{ differ in product at a specified edge}\}
              &\le C_q(D+1)/\sqrt m .                              \tag{4}
 \end{aligned}
$$
Here $B^{+1}$ adds an independent fair row and column. A signed
product includes the overall sign. The specified edge can itself
be protected. The inequalities concern large $m$, and bounded
orders can be absorbed in the constants.

**Fair row.** We justify the needed modifications of the
[edge comparison](NOTE_2026-12-15_EDGE_ROW_COMPARISON.md#2-cost-of-the-edge-tests-after-independent-noise)
and [bounded row argument](NOTE_2026-12-16_COMMON_COORDINATES.md#1-a-row-in-the-presence-of-a-potential).
For this part even $\max_i d_i\le m/8$ suffices. Fix an orientation,
allow the independent even potential of absolute value at most $Km$
and condition on the first $j$ pair tests. The changing products at
deficit strictly below four form the crossing edges $I$ of a
partition. If $b$ vertices are outside a largest class, then
$mb\le2|I|$, by bounding the sum of squared class sizes. Thus
$$
       |I\cap H|\le b\max_i d_i\le |I|/4.
$$
The subgroup argument gives $|I|\le2|I^+|+2j+2Km$, with $I^+$
the edges in $I$ having positive winning contribution from the
original signing. On $I^+\setminus H$ the conditional covariance
bound still counts each edge with coefficient at least
$4(q/2)(1-q/2)$. The centered entries on $H$ vanish. Hence
$\mathbb E|I^+\setminus H|\le C_q m^{3/2}$ by the same
symmetrization. Absorb $2|I\cap H|\le |I|/2$. This bounds
$\mathbb E|I|$ by $O_{q,K}(m^{3/2})$ for $j\le 65536m$.
The next uniform pair test costs at most $4\mathbb E|I|/m^2$.
Sum and use the deterministic fair row comparison for even scores.
Adding the two orientations gives the first line of (4). We also
have the corresponding bound at fixed orientation with that potential
for any independent centered row with bounded independent entries,
by the bounded row argument cited above.

**Specified product.** For the [two-row proof](NOTE_2026-12-16_COMMON_COORDINATES.md#3-refresh-only-the-two-rows),
after removing the two specified vertices the remaining board
satisfies the $1/8$ degree bound. Thus for either constrained
maximum $F_\pm$ the centered part $Z$ of the two exposed rows
satisfies $\mathbb E|Z\cdot x_\pm|\le C_q\sqrt m$ by that proof's
§2. Only unprotected entries contribute to $Z$. In the reversible
generator refresh just these random entries of the two rows. The
drift bound is unchanged because the omitted entries have centered
part zero. At least $m-2-2m/16$ remaining vertices have both
incident entries random. At each such vertex exactly one of their
products differs between the two responses at a fixed orientation.
Thus the weighted count of differing products is at least
$(q/2)(m-2-2m/16)$, sufficient in place of the former $(m-2)q$.

For the [orientation comparison](NOTE_2026-12-15_SPIN_AGREEMENT.md#3-a-gap-between-two-constrained-maxima)
use the generator on all random entries. At least
$m(m-2)/4-|H|$ differing products remain random, and
$|H|\le m^2/32$. The estimates for the absolute drift use
$\mathbb E\Phi(B-\mathbb E B)\le C m^{3/2}$, which still holds.
The same clipped difference proof gives the second line of (4)
by a union over the two common orientations and the event that
both orientations occur.

In particular both sides of the [pricing bound (6)](NOTE_2026-12-16_RARE_EDGES.md#5-one-list-of-prices-for-all-edits-fixed-before-the-noise)
hold with $1/\sqrt{mq}$ replaced by $C_q/\sqrt m$.
The choice of a fixed list may include protected edges. The argument
only couples two maxima by reversing that list and uses (4).

## 3. Every optimizer has few exceptions per row

There exist constants $C_q,\lambda_0(q)$ such that for
$\lambda\ge\lambda_0(q)$ and every optimizer in (1),
$$
       \max_i d_i\le C_q n/\lambda\le n/64.                         \tag{5}
$$
By (2), $h\le C n^2/\lambda$. Put $U=\{i:d_i\gt n/64\}$ and
$k=|U|$. Then $k\le128 C n/\lambda\le n/2$ for large enough
$\lambda$. Remove **all** of $U$. The remaining graph has maximum
degree at most $n/64$ on at least $n/2$ vertices. Add back $k$
independent fair rows without protections. By (4) the total expected
increase is at most $C_q k\sqrt n$. There are fixed choices of those
template signs doing at least as well, by averaging. Restriction
cannot increase $\Phi$, and at least $kn/128$ protections have been
saved if $k\gt0$. For $\lambda\gt128 C_q$ this contradicts minimality.
Thus $k=0$. Repeating the comparison on a single vertex now gives
$\lambda d_i/\sqrt n\le C_q\sqrt n$. Enlarge $\lambda_0$ once for
(5). The constants in (4) do not depend on $\lambda$.

For a fixed optimizer, let $p_e=P(A,H)-P(A^e,H)$. With $A^e$
denoting the sign reversal at $e$, the tests of changing a sign,
protecting or unprotecting one edge give
$$
 \begin{array}{ll}
  -\lambda(1-2q)/(q\sqrt n)\le p_e\le0 & (e\notin H),\\
                  p_e\le-\lambda/(q\sqrt n) & (e\in H).
 \end{array}                                                        \tag{6}
$$
Indeed write $c,c'$ for the conditional expected scores when
that edge keeps or reverses its template sign, with all other
randomness averaged. The unprotected price is $(1-2q)(c-c')$
and the protected price is $c-c'$. Protecting saves $q(c'-c)$
and costs $\lambda/\sqrt n$. This also proves that the price cap
is for the noisy edges only.

For comparison, without optimizing a protection graph an edge-local
minimum of the original $P_q$ already satisfies
$$
              \sum_{e\ni i}|p_e|\le C_q\sqrt n\quad\text{for every }i.
                                                                    \tag{7}
$$
This holds also under (5) for the full list of prices in (6).
The single-price inequality from (4) gives
$0\le2\mathbb E[B_e y_e^*]-p_e\le C_q/\sqrt n$ with $y^*$ any
winner. Its signed contributions sum to a nonnegative number on
each row by optimality under a single spin flip. Use $p_e\le0$
and sum. Thus at the original optimum at most $O_q(\sqrt n/u)$
edges incident to any vertex can have price below $-u$.

## 4. All first reversals may be used

Start with an optimizer from (1). On all unprotected edges make
independent first reversals at rate $a$, then fresh independent
reversals at $b=(q-a)/(1-2a)$. Keep $H$ fixed except for restriction.
After seeing the first board the player may delete any vertex $i$
and reverse any list $T$ of at most $r$ surviving edges. In particular
$T$ can undo observed reversals or change protected signs. Count
the expected drop in the actual maximum plus the fee saving $f_i$.
Write $W(a)$ for the optimum. At $a=0$ both choices are fixed.

Fix $K$ and put $r\le K\sqrt n$, $0\le a\le1/(\sqrt n L_n^5)$.
For all sufficiently large $n$,
$$
 0\le W(a)-W(0)\le C_{q,\lambda,K}\frac{\sqrt n}{L_n^2},
 \qquad W(0)\le R_n-R_{n-1}.                                      \tag{8}
$$
Ignoring information proves the first lower bound. The second
comparison uses only that a fixed restricted and edited template
with its retained protections is admissible in (1) at order $n-1$.

**Proof of the upper bound.** Here are the changes needed in
[the two-round calculation, §§7–8](NOTE_2026-12-16_EARLY_FLIPS.md#7-choose-both-the-vertex-and-the-edits).
All implicit constants in this section may depend on the three fixed
parameters. Write $l=L_n$ and take $a\le q/2$.

1. The Poisson processes act only off $H$. The orthogonal projection
   and entropy bounds (3)–(4) of that calculation sum only over these
   random bits. The mean of every single deletion at any remaining
   rate in $[q/2,q]$ is at least $c_q\sqrt n$. Indeed at least
   $n-1-n/64$ incident entries are independent noisy signs, and the
   difference from a fresh row copy cancels the deterministic part
   in the proof of (5) there. The initial mean is at most $C_q\sqrt n$
   by replacing that one row by a fair unprotected row, using (4)
   and minimality. The fees $f_i$ are constants for fixed labels.

2. Take a best preselected list $S_i$ for each $i$. The expected
   maximum positive deviation in the conditional mean of its
   deletion, over all $i$, is $O(\sqrt{na}\,l+l)$ by (17) there.
   The analogous bound on the absolute deviation for the edit gain
   alone is $O(r\sqrt{al}+l)$. For the price of each surviving
   edge on the reference signing use (18) there. For a protected
   edge the price already omits its own noise bit. Its change
   under a flip of another bit is the same two-edit error, bounded
   by $C_q/\sqrt n$ by (4) here. Its multiplier stays at one.
   Thus the expected maximum error in the conditional prices is
   $O(\sqrt{al}+l/\sqrt n)$ after using the correct multipliers.

3. Write $p_{ie}$ for the initial price at the edited survivor,
   and $J$ for the first reversals. On unprotected edges the
   multiplier on $p_{ie}$ is
   $(1-2\mathbf1_{\{e\in J\}})/(1-2a)$. Replacing the denominator
   by one costs $O(ar)$ over $S_i\triangle T$ because $|p_{ie}|\le2$.
   The unmodified sum of prices is at most $O(r/\sqrt n)$ by (16)
   there and the local exchange argument, using (4) here.
   The second-round upper pricing error costs another $O(r/\sqrt n)$.
   The sign switches on $S_i\cap J$ cost $O(ar+l)$ in expected
   maximum by the fixed-list count. On $T\cap J$ outside $S_i$,
   use the full-board price plus the difference $v_{ie}=p_{ie}-p_e$.
   Only noisy edges occur here. The full prices now cost at most
   $O(r/\sqrt n)$ **even if all the selected edges are reversed**,
   by (6). As in the proof of (19) there,
   $\sum_e v_{ie}^2\le C(nl+r^2)$, counting only surviving noisy
   edges outside $S_i$. Thus
   $$
     \mathbb E\max_i\max_{|T|\le r}
       \sum_{e\in(T\cap J)\setminus S_i}|v_{ie}|
      \le C\sqrt{r(l+a(nl+r^2))}.                                  \tag{9}
   $$
   Here $T$ ranges over surviving edges. Use the same exponential
   moment bound at $1/16$ for their squares and Cauchy–Schwarz.

The resulting error is at most a constant times
$$
 \sqrt{na}\,l+l+
 r\left(\sqrt{al}+\frac{l}{\sqrt n}+a\right)
 +\sqrt{r(l+a(nl+r^2))}.
$$
Substitution gives (8). In particular the last square root is
$O(n^{1/4}\sqrt l+\sqrt n/l^2)$. No list of all possible edit
sets occurs in this estimate.

**At the original optimum.** One can instead stay with $M_q(n)$
and reveal only the first reversals on edges with
$|p_e|\le1/L_n^2$. In this case (7) hides at most
$O_q(\sqrt n L_n^2)$ edges per row. With the same $r,a$ and
no fees, the upper bound in (8) still holds. To verify this version
generate the first reversals on **all** edges as before and average
the conditional means in step 2 over the unrevealed bits. Conditional
Jensen preserves their expected maximum bounds. On a hidden edge
the multiplier on the initial price averages to one. In step 3
let $J$ contain only the revealed reversals. The full prices on
them cost at most $O(r/L_n^2)$, which fits. The hidden edges are
still noisy and can still be edited.

## 5. Use the smaller board's freedom to protect edges

There is a stronger bound if the fixed comparison board can add
protections. Start again at any optimizer of (1). After seeing
**all** first reversals on the noisy edges at rate $a$, delete a
vertex and override up to $r$ surviving edges. An override can
assign either deterministic sign, suppressing all remaining noise
on that edge. Choose the support and signs **before** seeing the
fresh continuation. Any additional randomness independent of the
remaining untouched signs given the first board is permitted.
The player pays no fees for the overrides. Retain $f_i$ for the
original protections. Write $V(a,r)$ for this expected saving,
maximized over the rules. For fixed $K$ and large $n$,
$$
 \begin{gathered}
       r\le K\sqrt n,\quad 0\le a\le L_n^{-6}
       \quad\Longrightarrow\\
 V(a,r)\le R_n-R_{n-1}
                  +O_{q,\lambda,K}(\sqrt n/L_n^2).                 \tag{10}
 \end{gathered}
$$
Conditional on the first board and the selected support, any
joint law of new signs independent of the untouched signs is
a mixture of deterministic choices. It suffices to handle these.
This includes undoing observed reversals and allowing fresh
continuation noise on the edited signs. Choosing signs in response
to the remaining **untouched** signs is outside this comparison.

**Fixed comparison boards.** Write $l=L_n$, $\delta=1/l^2$.
For each vertex $i$, choose a reference survivor $C_i$ as follows.
One may replace any number of survivor edges by deterministic signs,
retaining all other entries and their original laws. Keep existing
protections. Each replacement costs an auxiliary $\delta$, in
addition to the fee $\lambda/\sqrt{n-1}$ for each newly protected
edge. Minimize the expected survivor maximum plus its fees and
auxiliary charges. Call the set of replacements $S_i$, of size $s_i$.
An old protected entry left unchanged need never be counted.

Comparing to no replacements at all and then to $R_{n-1}$ gives
$$
       \delta s_i\le R_n-R_{n-1}+O_\lambda(\sqrt n)
                       =O_{q,\lambda}(\sqrt n).                    \tag{11}
$$
Indeed the unedited survivor costs at most $R_n-f_i$, and
$|f_i|=O_\lambda(\sqrt n)$ by (3). To bound the increment from
above extend an optimizer of order $n-1$ by a fair unprotected
row as in §3, noting that its old fees decrease. Hence
$s_i=O(\sqrt n\,l^2)$. Even if all the new protections touch a
single vertex the degree hypothesis in (4) holds for large $n$.

**Conditioned value of the reference.** Couple each unchanged
edge by the original noise, and let $Y_i$ be the full score
minus the score at $C_i$, plus $f_i$. Write $J$ for the
observed first reversals. Since the fixed reference is legal,
$$
 \mathbb E Y_i\le R_n-R_{n-1}+\lambda s_i/\sqrt{n-1}.
$$
For a useful bound on the deviations, let $Y_i^0$ denote the
same variable before any replacements. The difference
$Y_i-Y_i^0$ has absolute value at most $2s_i$ and changes by
at most four on a flip. The exponential argument for (17) of
the two-round calculation and the deletion estimate of §4 give,
with $s=\max s_i$,
$$
 \mathbb E\max_i(\mathbb E[Y_i\mid J]-\mathbb E Y_i)_+
         \le C(\sqrt{na}\,l+s\sqrt{al}+l).                          \tag{12}
$$
We will absorb the second term using the charge in the
optimality argument below.

**One comparison per edge.** On a fixed reference survivor
let $K_e$ denote the difference of maxima with $e$ set to $+1$
and $-1$, averaging the other entries. For any choice of the
reference sign law of mean $u_e$ and alternative of mean $v_e$,
the expected saving is $(u_e-v_e)K_e/2$. Conditional versions
use the actual conditional means and $K_e(J)$. By the proof of
(18) in the two-round calculation, uniformly over the reference
boards and all their surviving edges,
$$
 \mathbb E\max_{i,e}|K_e(J)-K_e|
        \le C(\sqrt{al}+l/\sqrt n).                                \tag{13}
$$
For a deterministic reference sign the price directly gives
this difference up to a sign. For a noisy reference the proof
divides by $1-2p$ at remaining rate $p$ exactly as in §4. The
Poisson argument again omits edges not used by the reference.

For any alternative product of sign laws, couple each edge
separately to the reference using common uniform variables.
Conditioned on $J$, the gain from changing a set of edge laws
is bounded above by the sum of the singleton gains plus
$C_q/\sqrt n$ per changed edge. To check this, test the old
winner on the new board. At one edge the excess of this test
bound over the actual singleton gain is at most four times
the probability of varying signed product at deficit four.
Use (4) on the conditional reference. This argument requires
the prescribed new sign at each edge to be independent of the
other entries of the reference conditional on $J$.

**Compare with the player's list $T$.** For an edge outside
$S_i$ the saving from assigning either deterministic sign
before noise is at most $\delta+\lambda/\sqrt{n-1}$ by reference
optimality. On a noisy such edge this implies
$|K_e|\le(\delta+\lambda/\sqrt{n-1})/q$, since either original
probability is at least $q$. Thus even after a first reversal,
the conditional saving from any new law costs at most this
bound plus the error of (13). On an already protected edge
the same upper bound on gains follows directly without dividing.

On $S_i$ comparing to the original law saves at most $-\delta$,
since it removes the auxiliary charge and may remove a fee.
Conditioning changes this upper bound by at most
$C(a+\mathbf1_{\{e\in J\}})+|K_e(J)-K_e|$ since only the
original mean can change. On $S_i\cap T$ either constant sign
costs no further charge compared to the reference, so the
unconditional singleton gain is nonpositive. Bound the
conditional gain by the error of (13). The total cost of
forgoing the negative charge on this intersection is at most
$r\delta$.

**Keep the negative charge.** We detail the simultaneous bounds
since using the largest $s$ in (12) and discarding the charge
could lose the desired rate. With failure probability $O(n^{-6})$
the following estimates hold together for all $i,e$.

* The conditional mean of $Y_i-Y_i^0$ differs from its mean
  by at most $C(s_i\sqrt{al}+l)$.
* Every difference in (13) is at most $C(\sqrt{al}+l/\sqrt n)$.
* $|S_i\cap J|\le C(as_i+l)$.

For the first two claims the exponential arguments give log
moment generating functions bounded by $C_0a s_i^2\theta^2$
up to $|\theta|=1$ and $C_0 a\theta^2$ up to $|\theta|=\sqrt n$
respectively. For a bound $v\theta^2$ up to $|\theta|=B$ take
$\theta=\min(B,\sqrt{12l/v})$ and its negative. The two-sided
tail at $2\sqrt{12lv}+24l/B$ is at most $2e^{-12l}$. If $v=0$
the centered variable vanishes. For the third use the exponential
moment at one as in §7 of the two-round argument. Sum over at
most $O(n^3)$ labels.

On this event the conditional saving of any player, less
$R_n-R_{n-1}$ and the positive centered unedited deletion
deviation, is at most
$$
   -s_i\delta+C\left[
       r\delta+l+(s_i+r)(\sqrt{al}+l/\sqrt n+a)\right].
$$
This includes the reference fee difference. Since
$\sqrt{al}+l/\sqrt n+a=o(\delta)$, the $s_i$ terms are
nonpositive in total at large orders. All actual scores and
fees are bounded by $O(n^2)$, so the exceptional event is
negligible. Add the expected maximum unedited deviation from
step 1 of §4, bounded by $O(\sqrt{na}\,l+l)$, to obtain (10).

## 6. The comparison still needed

For arbitrarily small fixed $q$ choose one fixed $\lambda$ satisfying
§3. It suffices to obtain, at one optimizer at every sufficiently
large order, a rule as in §5 with
$$
           V(a,r)\ge\frac{3R_n}{2n}-O_{q,\lambda,K}(\sqrt n/L_n^2).
                                                                    \tag{14}
$$
Use (10), the [summable error argument](../GOAL.md) and (2).
The same conclusion holds for the partially revealed version at
the original $M_q(n)$ with the restrictions and smaller first
rate from §4, using sign reversals alone and (8).
The fee cancellation in (3) helps only when averaging over vertices.
For a chosen vertex both the fee and the changed maximum matter.
The information bound gives no lower estimate of the size in (14).
