# Choosing a deletion and edits after all signs have been seen

20 December 2026. Analytic draft for independent review.

The [random and deterministic optimizer argument](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L40525-L40566)
in the new rank paper
[deletes a record](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L40647-L40670)
to decouple a choice from its own test. It then
[restores the optimizer](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L40859-L40892)
before adding the comparisons. Here an independent resampling in
a random order plays that role. Only the method motivated this note.
No arithmetic theorem or optimality property of a flag is assumed.

Consider the noisy minimax game in the [proof map](../GOAL.md).
An editor who sees **all** final signs can gain from that information
on the [stored boards](deletion_game_20261215/README.md#how-much-hindsight-buys). We bound the
advantage by how much the rule changes when a single input is
redrawn. One may use a different set of observations for each
edit, with no bound on the number of signs consulted.
A stronger general form charges only the influence of shared
inputs beyond their most sensitive output. We also give a
complete signing showing the scale of that charge is necessary.

## 1. Stability after a random fraction of the signs are redrawn

Write $\Phi(C)=\max_y C\cdot y$ with $y_{uv}=s x_u x_v$,
$s,x_u=\pm1$, on the edges of the complete graph of order $m$.
Fix a deterministic choice $Y(C)$ of maximizer.
Assume $C_e=c_e(X_e)$ for **independent** inputs $X_e$, one
per edge. The inputs can themselves be vectors. Let the graph of edges on
which both sign probabilities are at least $p$, $0<p\le1/2$,
satisfy [both cut conditions (1)](NOTE_2026-12-20_NOISE_GRAPH.md#1-the-two-cut-conditions)
with a fixed $\alpha>0$. This includes a complete graph with
any graph of maximum degree at most $m/32$ removed, for example
with $\alpha=1/8$ for $m\ge4$. Indeed the second cut bound then
uses at least $m(m-2)/4-m^2/64$ edges. The remaining entries
may be deterministic. The same argument permits an arbitrary
fixed extra potential in the objective, including constraints,
in §§1–2.

For any integrable function $W$ of the inputs, write $X^{[j]}$
for the vector after replacing just $X_j$ by an independent copy.
For each specified edge $e$ we have
$$
 \boxed{\displaystyle
 |\operatorname{Cov}(W,Y_e(C))|
 \le \frac{K}{\sqrt{mp}}\sum_j \mathbb E|W(X)-W(X^{[j]})|} .        \tag{1}
$$
Here $K$ depends only on $\alpha$. Additional independent
inputs can be averaged out of $W$ before applying (1).

**Proof.** For any bounded $g$, telescope $\mathbb E[W(X)g(X)]-\mathbb EW\,\mathbb Eg$
by redrawing the inputs in independent uniform random order.
If the time assigned to $j$ leaves a fraction $t$ of times
after it, each other input has independently stayed unchanged
with probability $t$. Precisely, give all inputs independent
uniform timestamps in $[0,1]$ and condition on timestamp $1-t$
at $j$. Let $Z$ be the mixed vector just before redrawing $j$
and $Z'$ just after. Swapping the old and new $j$ in the
expectation gives
$$
 \operatorname{Cov}(W,g)=\frac12\sum_j\int_0^1
 \mathbb E[(W(X)-W(X^{[j]}))(g(Z)-g(Z'))]\,dt .                      \tag{2}
$$
For $g(X)=Y_e(C)$ condition on $X$ and the fresh $X_j$.
The signs in $C(Z)$ are independent, with both probabilities
at least $(1-t)p$ on the stated graph minus $j$.
For $m\ge2/\alpha$, losing one edge leaves both cut conditions
valid with $\alpha/2$. Condition also on the other signs off
that graph. They can be added to the fixed potential. The new
winner at $Z'$ has deficit at most four at $Z$, since a single
sign was changed. The [conditional gap bound (2)](NOTE_2026-12-20_NOISE_GRAPH.md#1-the-two-cut-conditions)
therefore bounds the conditional mean of $|g(Z)-g(Z')|$ by
$K/\sqrt{m(1-t)p}$. Integrate in $t$ to prove (1). For bounded
$m$ the trivial bound two in (2) suffices.

## 2. A comparison with independent signs having the same marginals

Let $F_e$ be signs made from any finite list of independent inputs
$X_j$, now with no requirement that different edges use different
inputs. Suppose their marginal probabilities obey the bounds of §1
with that same graph requirement. Let $C$ have independent signs with
the marginals of $F$. Define
$$
 I_{je}=\Pr\{F_e(X)\ne F_e(X^{[j]})\},\qquad
 R=\sum_j\left(\sum_e I_{je}-\max_e I_{je}\right).
$$
Then
$$
 \boxed{\displaystyle\mathbb E\Phi(F)
        \ge \mathbb E\Phi(C)-\frac{K R}{\sqrt{mp}}.}                 \tag{3}
$$
The bound is one-sided because we use a winner on the independent
board. In the original game without extra potentials, when all edges
have both probabilities at least $p$, $\mathbb E\Phi(C)\ge M_p(m)$,
by conditioning on a template before independent flips of probability $p$.
Each edge law is a mixture of the two endpoint probabilities
$p$ and $1-p$ and the mixtures can be taken independently.

**Proof.** Partition the inputs into groups $J_e$ by assigning
each $j$ to a maximizing edge for $I_{je}$, breaking ties
arbitrarily. To make $C_e$, keep $X_{J_e}$ in $F_e$ and use a
private independent copy of all inputs outside this group.
The blocks consisting of $X_{J_e}$ and the private inputs for
$C_e$ are independent. Put $a_e=\sum_{j\notin J_e} I_{je}$, so
$\sum_e a_e=R$. A telescoping redraw gives
$\Pr\{F_e\ne C_e\}\le a_e$.

For $W_e=F_e-C_e$ the mean is zero. Redrawing block $e$ costs
at most $2\mathbb E|W_e|\le4a_e$ in the sum in (1).
Redrawing another block $f$ leaves $C_e$ fixed and costs
at most $2\sum_{j\in J_f}I_{je}$, again by telescoping.
Thus (1) bounds $|\mathbb E W_eY_e(C)|$ by
$6K a_e/\sqrt{mp}$. Test $Y(C)$ on $F$ and sum.

**The scale can be attained.** Fix $0<p<1/2$. On $l=m-1$
core vertices take independent signs with plus probability $1-p$.
In the remaining row put $r$ disjoint pairs of opposite fair signs
and fill the other entries by independent fair signs. Use one
independent coin for each pair, with separate coins for all
other edges. For this representation $R=r/2$. Here $C$ replaces
the row by independent fair signs, preserving every marginal.

With probability $1-e^{-\Omega_p(l)}$ the optimal orientation
is positive and the core spins are all equal for **every** row.
Indeed for any cut with smaller side $k$, its sum exceeds
$(1-2p)k(l-k)/2$ except with probability
$e^{-\Omega_p(k(l-k))}$. Sum over cuts. For large $l$ the
score drop on the core is then greater than $2k$, the maximum
row gain. Also all core scores differ from their means by at
most $(1-2p)l^2/10$ except with probability $e^{-\Omega_p(l^2)}$,
by the bounded sum inequality and the union bound over all spins.
The least expected core score is at least $-(1-2p)l/2$ and the
all-equal score has mean $(1-2p)\binom l2$. This excludes the
other orientation even with the row.

Let $S_k$ be a sum of $k$ independent fair signs. Thus
$$
 \mathbb E\Phi(C)-\mathbb E\Phi(F)
   =\mathbb E|S_l|-\mathbb E|S_{l-2r}|+O(l e^{-\Omega_p(l)})
   \asymp_p r/\sqrt m\qquad (1\le r\le l/4).                        \tag{4}
$$
The error uses the deterministic bound $2l$ on changing the row.
For the last estimate each step starting at $k$ gains
$\Pr\{S_k=0\}$, of order $1/\sqrt{k+1}$ for even $k$ by the
central binomial estimate and zero otherwise. This example is
far from a minimizing template.

## 3. A vertex and edited survivor chosen with full information

First take the [protected model](NOTE_2026-12-16_PROTECTED_EDGES.md)
with fixed $0<q<1/2$ and sufficiently large fixed fee coefficient
$\lambda$ as in (5) there. Start with any exact minimizer of
$$
 R_n=\min_{A,H}\big(\mathbb E\Phi(B)+\lambda |H|/\sqrt n\big),
$$
where each sign of $A$ outside $H$ is independently reversed at
rate $q$, and $B_e=A_e$ on $H$. Use its two properties
$\max_i d_H(i)\le n/64$ and
$m_n\le R_n\le m_n+4\sqrt q\,n^{3/2}$.
Let $h=|H|$ and $m=n-1$. The old fee saving for deletion of $i$ is
$$
 f_i=\lambda\left(h/\sqrt n-(h-d_H(i))/\sqrt m\right).
$$

See all of $B$. Choose a vertex $I=I(B)$ and output any signing
$F$ of the remaining vertices that differs from $B$ on at most
$r=o(n)$ surviving edges. No fees are due for the edits. Set
$D_e=F_e-B_e$ on surviving edges and $D_e=0$ on others.
Let $B^{[j]}$ independently redraw the noise at edge $j$, and
use a superscript $[j]$ for reapplying the rule. Define
$$
 \begin{aligned}
 d &=\sum_j\Pr\{I\ne I^{[j]}\},\\
 a &=\frac12\sum_j \mathbb E\left[
       \mathbf1_{\{I=I^{[j]}\}}\sum_e |D_e-D_e^{[j]}|\right].
 \end{aligned}
$$
An independent seed is permitted, kept the same under redraws.
Then for all sufficiently large $n$,
$$
 \boxed{\displaystyle
 \mathbb E[\Phi(B)-\Phi(F)+f_I]
 \le R_n-R_{n-1}
    +O_{q,\lambda}\left(d+\frac{a+r(1+d)}{\sqrt n}\right).}         \tag{5}
$$
In particular the editor may use the final sign of the edited
edge itself. A version for the original $M_q$ is given below.

**Proof.** Condition on the seed. Use only indices with
$w_i=\Pr(I=i)>0$. For each edge $e$ surviving deletion $i$,
put $b_e=\mathbb E B_e$ and
$$
 c_{ie}=\operatorname{proj}_{[-1,1]}(b_e+\mathbb E[D_e\mid I=i]).
$$
Since $\mathbb E[F_e\mid I=i]\in[-1,1]$, we have
$$
 |c_{ie}-\mathbb E[F_e\mid I=i]|
       \le |b_e-\mathbb E[B_e\mid I=i]|,\qquad
 \sum_{e\not\ni i}|c_{ie}-b_e|\le 2r.                               \tag{6}
$$
Construct $C^i$ by overriding $B_e$ with a deterministic sign
toward $c_{ie}$, independently for each surviving edge using
a private coin. Choose the probability $u_{ie}$ to obtain
$\mathbb E C^i_e=c_{ie}$, taking zero when no change is needed.
Every nonzero denominator is at least $2q$ so
$\sum_{e\not\ni i}u_{ie}\le r/q$.
Conditioning on these coins yields a legal protected survivor,
adding at most one protection per override. Thus
$$
 \mathbb E\Phi(C^i)
 \ge R_m-\lambda(h-d_H(i))/\sqrt m-\lambda r/(q\sqrt m).             \tag{7}
$$
Unconditionally $C^i$ has independent entries. Outside the old
exceptional graph and at most $2r/q$ edges with $u_{ie}>1/2$,
both sign probabilities are at least $q/2$. The enlarged
exception graph has maximum degree at most $m/32$ for large $n$.

Denote $L_i=\mathbf1_{\{I=i\}}$. No independence between $I$ and
the reference $C^i$ is required. Resample in blocks indexed by
the input edges $j$, including all private coins for that edge
in its block. By (2), since a single block changes $\Phi(C^i)$
by at most two,
$$
 \sum_i|\operatorname{Cov}(L_i,\Phi(C^i))|\le2d.                    \tag{8}
$$
Also $\sum_{i,e\not\ni i}|\operatorname{Cov}(L_i,B_e)|\le2d$
and likewise for $C^i_e$, because each sign depends only on
its own block. Hence for $W_{ie}=L_i(F_e-C^i_e)$, zero if
$I\ne i$, (6) gives
$$
 \sum_{i,e\not\ni i}|\mathbb E W_{ie}|\le4d.                         \tag{9}
$$

On a change of selector, the total absolute change of $W$
is at most the sum of its absolute values on the two boards.
Conditional on both input boards that sum has expectation
at most $4r+4r/q$ over the private coins. On an unchanged
selector the contribution from the edits $D$ summed in mean
over $j$ is $2a$. The remaining term is the change of
$B_e-C^i_e$ for $i=I$, which can occur only at $j=e$, with
expected absolute size at most $4u_{ie}$ conditional on both
input boards. Summing this latter bound with $L_i$ and dropping
the condition that the selector stay the same costs at most
$4\sum_i w_i\sum_e u_{ie}\le4r/q$. We obtain
$$
 \sum_{j,i,e\not\ni i}\mathbb E|W_{ie}-W_{ie}^{[j]}|
       \le 2a+(4r+4r/q)d+4r/q .                                    \tag{10}
$$
Test $Y(C^i)$ on $F$ whenever $I=i$. Thus
$$
 \mathbb E\Phi(F)\ge \sum_i\mathbb E[L_i\Phi(C^i)]
        +\sum_{i,e\not\ni i}\mathbb E[W_{ie}Y_e(C^i)] .
$$
Use (7)–(8) in the first term and (9)–(10) with (1) in the
second. Adding the old survivor fee gives (5).

**Ordinary noisy minima.** With $H=\varnothing$ and no fee,
(5) holds with $M_q$ in place of $R$ if $F_e=(1-2T_e)B_e$
on surviving edges, where each $T_e$ is a bit independent of its
own input in the following functional sense. It may be an
arbitrary function of all the other inputs and the seed, defined
also when $e$ will be deleted. Use
$c_{ie}=b_e(1-2\mathbb E[T_e\mid I=i])$ and reverse $B_e$
independently with probability $\mathbb E[T_e\mid I=i]$.
Their sum is at most $r$. The reference is now a mixture over
legal noisy templates, so $\mathbb E\Phi(C^i)\ge M_q(m)$.
For (9), replacing $B_e$ by a fresh copy just in
$(1-2T_e)B_e$ changes the conditional mean to $c_{ie}$.
The weighted error is bounded by
$\mathbb E|L_i-L_i^{[e]}|$ by swapping the two copies, so the
sum of these errors is at most $2d$. The rest of the proof
is unchanged. More generally, for **fixed** $I$ it suffices
that both marginal sign probabilities on every output edge
be at least $q$, as follows. Map a coin with mean $b_e$ into
one of mean
$c_e=\mathbb E F_e$ by the minimum necessary independent
probability of overriding it by the desired constant sign.
Its expected number of overrides is at most $r/q$ by (6),
and the resulting reference law is a mixture of legal templates
by its marginal bounds. This gives (7) without fees and the
same proof of (10). For this fixed-vertex version the marginals
may average over the independent seed. Use it as an extra input
block in (1), with at most $4r$ additional total absolute change
under resampling. The reference ignores this block.

## 4. How much information is permitted?

For one deletion the error in (5) fits the
[convergence allowance](../GOAL.md) if
$$
 d=O(\sqrt n/\log^2 n),\qquad a+r(1+d)=O(n/\log^2 n).                \tag{11}
$$
For fixed $I$ one may take $r$ and $a$ of order $n/\log^2 n$.
For $r=O(\sqrt n)$ the selector may still have
$d=O(\sqrt n/\log^2 n)$ while $a=O(n/\log^2 n)$.

Here is an example of a global decision covered by (11). Partition
up to $\binom n2$ random unprotected edges into $b$ disjoint
nonempty groups. In each group take the indicator that the number
of reversals reaches a prescribed threshold. Choose the vertex by
any function of the $b$ bits. A group of size $k$ contributes
$O_q(\sqrt k)$ to $d$, since for a change on resampling a bit the
other $k-1$ reversals must have exactly one prescribed count, whose
binomial probability is $O_q(1/\sqrt k)$. Thus one threshold may
use $O_q(n/\log^4 n)$ full observations even for an arbitrary
threshold rule for the deletion.

With a fixed deletion, each edge reversal in the ordinary noisy
model can use a different threshold on $k$ flips **elsewhere**.
Restrict the candidate edges to any predetermined $r$ and allow
each such rule to fire independently of the other decisions or
to read overlapping inputs. Then $a=O_q(r\sqrt k)$ including the
input of the edited sign itself. More generally if each decision
is made by an adaptive tree of depth at most $k$ avoiding its
own bit and the rule always fires on at most $r$ edges, then
$a\le 2rk+2r$. Indeed count changes from firing to not firing,
then use symmetry to count the reverse direction. A change from
firing requires resampling an input on the actual path to that
firing leaf. A reversal that keeps firing may change $D_e$
when its own sign was redrawn. This proof places no restriction
on how many decisions are tested.

For a convergence proof it suffices to show at an exact optimum
for each sufficiently large $n$ and arbitrarily small fixed $q$
that a rule satisfying (11) achieves
$$
 \mathbb E[\Phi(B)-\Phi(F)+f_I]\ge
            \frac{3R_n}{2n}-O_{q,\lambda}(\sqrt n/\log^2 n).          \tag{12}
$$
Indeed (5) gives the summable downward error after division
by $n^{3/2}$, at each fixed pair $q,\lambda$. Then use the
uniform approximation by $R_n$ and decrease $q$ last. The
same implication holds for the ordinary version with its
stated restriction, $f_I=0$ and $M_q$ in place of $R$.
The comparison does not show that an editor can reach (12).
It separates two questions for a rule that succeeds with
full hindsight. How often does it change its chosen vertex?
How many of its other decisions change when that vertex stays
fixed? Unrestricted hindsight need not satisfy (11).
