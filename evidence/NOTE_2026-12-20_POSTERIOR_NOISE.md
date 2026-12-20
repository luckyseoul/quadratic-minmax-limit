# Adaptive deletion with a fee for changing the amount of noise

20 December 2026. Analytic draft. The designer can receive a signal,
delete a vertex and then **permute and reverse every surviving sign**
according to the signal. An observation that leaves a product law
costs at most its information in nats times $O(1/\sqrt n)$, plus
$O(\sqrt{\log n})$ for the choice of the row. We quantify the extra
cost for dependent laws. A small number of transmitted bits alone
does not ensure a small bound.

The starting points are the [protected game](NOTE_2026-12-16_PROTECTED_EDGES.md)
and the [random-order comparison](NOTE_2026-12-20_INFORMED_DELETION.md).
We make protection continuous and use two conditional draws that
fix a specified sign differently. This separates the dependence
cost from the cost of updating the individual probabilities.
The new objective is an approximation to the original minima.
Section 4 gives the precise missing inequality.

## 1. A comparison for an arbitrary law of signings

Let $X$ have any law $P$ on complete signings of order $m$, with
$p_e=\Pr(X_e=1)$, $b_e=\mathbb E X_e$, and let $C$ have independent
signs with the same marginals. Write
$\Phi(B)=\max_{s,x}\sum_{e=ij}B_e s x_i x_j$.
For $0<p_e<1$ couple two draws of $X_{-e}$ conditional on
$X_e=1,-1$ respectively. The coupling can be different for every
$e$. Define
$$
 A(P)=\sum_e 2p_e(1-p_e)
    \min_{\text{couplings}}\mathbb E\,d_H(X^+_{-e},X^-_{-e}),       \tag{1}
$$
where $d_H$ counts differing signs. Omit deterministic edges.
This is zero for product laws. Restricting to a fixed set of edges
only decreases $A$, by projecting couplings. It is invariant under
permutations and fixed reversals of the coordinates.

Suppose the graph where $p_e\in[p,1-p]$ satisfies
[the two cut conditions](NOTE_2026-12-20_NOISE_GRAPH.md#1-the-two-cut-conditions)
with parameter $\alpha>0$, $0<p\le1/2$. Then
$$
 \boxed{\displaystyle
   |\mathbb E\Phi(X)-\mathbb E\Phi(C)|
       \le K_\alpha A(P)/\sqrt{mp}.}                               \tag{2}
$$
The same holds for the maximum with a fixed additional potential
or constraints. In particular the comparison works in both directions.

**Proof.** At parameter $t\in[0,1]$ take each entry from $X$
with probability $t$ and from an independent $C$ otherwise,
with independent choices. Let $f(t)$ be the expected maximum.
Define $g_e(t,x_{-e})$ to be half the expected difference of
the maxima with sign $e$ fixed to $+1$ and $-1$, using the same
mixture on all other edges but with $X_{-e}=x_{-e}$. Differentiating
the finite mixture one coordinate at a time gives
$$
 \begin{aligned}
 f'(t)&=\sum_e\mathbb E[(X_e-b_e)g_e(t,X_{-e})]\\
 &=\sum_e 2p_e(1-p_e)\mathbb E[
        g_e(t,X^+_{-e})-g_e(t,X^-_{-e})].
 \end{aligned}                                                       \tag{3}
$$
For fixed $x_{-e}$, changing just $x_j$, $j\ne e$, affects
$g_e$ only with probability $t$. Conditional on using $x_j$,
all remaining mixed signs are independent with both probabilities
at least $(1-t)p$ on the specified graph minus $e,j$. For
$m\ge4/\alpha$ this graph still satisfies the conditions with
$\alpha/2$. For a fixed choice of the remaining signs consider
the four boards assigning both possibilities to $e,j$. If the
four chosen winners have the same product $s x_u x_v$ at $e=uv$,
then $g_e$'s integrand does not change. Indeed the difference
in the two maxima at each setting of $j$ is twice that common
product. Otherwise at one reference corner two responses of
deficit at most eight disagree at $e$. The gap estimate (2)
of the graph note bounds this probability. As $|g_e|\le1$,
the Lipschitz constant per Hamming change is at most
$K_\alpha t/\sqrt{mp(1-t)}$. This also covers bounded $m$
by the elementary bound $2t$. Telescope over the different
coordinates in each coupled draw. Integrating (3) proves (2)
since $\int_0^1 t/\sqrt{1-t}\,dt=4/3$.

For independent blocks of at most $b$ entries, $A(P)$ is at most
$(b-1)/2$ per entry belonging to a nonsingleton block. Only the
other entries of the same block have to be coupled. For the pairs
of opposite signs in [the biased-core example (4)](NOTE_2026-12-20_INFORMED_DELETION.md#2-a-comparison-with-independent-signs-having-the-same-marginals),
each pair contributes exactly one, so the dependence on $A$ in
(2) is sharp up to constants.

## 2. Charging for the loss of noise

Fix $0<q<1/2$ and a sufficiently large constant $\lambda=\lambda(q)$.
For $v\in[-1,1]$ put
$$
 c(v)=(|v|-(1-2q))_+^2,\qquad
 B_n(b)=\frac{\lambda}{\sqrt n}\sum_e c(b_e),\qquad
 N_n=\min_{b\in[-1,1]^{\binom n2}}
         \{\mathbb E_{\rm prod(b)}\Phi+B_n(b)\}.                    \tag{4}
$$
Here $\mathrm{prod}(b)$ denotes independent signs of means $b_e$.
The minimum exists by compactness and continuity. Taking the
endpoint means $\pm(1-2q)$ at an original optimizer and using
[the noisy approximation](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders)
gives
$$
             m_n\le N_n\le m_n+4\sqrt q\,n^{3/2}.                   \tag{5}
$$

For **every** signing law $P$ of order $m$, with vector of means $b$,
$$
 \boxed{\displaystyle
 \mathbb E_P\Phi+B_m(b)\ \ge\ N_m-K_q A(P)/\sqrt m.}                 \tag{6}
$$
There is no graph hypothesis here. To prove this, call an edge
exceptional if $|b_e|>1-q$. It pays at least $\lambda q^2/\sqrt m$.
Let $U$ consist of the vertices with at least $m/64$ exceptional
neighbors, and put $k=|U|$. At least $km/128$ exceptional edges
are incident to $U$. We can take $m$ sufficiently large, since for
the finitely many smaller orders the elementary comparison in (3)
using $|g_e|\le1$ and the bound $2t$ gives (6) directly.

If $k>m/2$, the fee alone exceeds $N_m$ for large $\lambda$
by the uniform bound $N_m\le C m^{3/2}$ from independent fair signs.
Otherwise drop $U$ and keep the original fee scale $1/\sqrt m$.
Restriction never increases $\Phi$, by averaging over the lost
spins. On the remaining vertices (2) applies with $p=q/2$ and
fixed $\alpha$, since the exceptional degree is at most a
$1/32$ fraction. Pass to independent signs there. Restore the
$k$ missing rows successively by independent fair signs, with
zero additional fee. Each costs at most $C_q\sqrt m$ in expected
maximum by [the fair row estimate (4)](NOTE_2026-12-16_PROTECTED_EDGES.md#2-estimates-when-some-edges-have-no-randomness).
Condition on the exceptional entries for this estimate. The old
fee on the removed edges covers all restorations when
$\lambda q^2/128>C_q$. The resulting product law is admissible
at order $m$. This proves (6). The same argument shows that at
any exact minimum in (4) no vertex has $m/64$ exceptional
neighbors for large $m$.

For a one-sided estimate in (6) another valid cost in place of
$A(P)$ is the shared influence $R$ of any representation of the
output by independent inputs in
[(3) of the informed comparison](NOTE_2026-12-20_INFORMED_DELETION.md#2-a-comparison-with-independent-signs-having-the-same-marginals).
Indeed dropping outputs only decreases $\sum I_{je}-\max I_{je}$
for each input. Apply that comparison on the restricted board
and restore the same rows. We can use the smaller cost separately
for each law. Denote this choice by $a(P)$, allowing $a=A$ alone.

## 3. Deciding after a signal

Take a product optimizer $b$ in (4) of order $n$, draw $X$ from
it, and let $Z$ be any signal about $X$, including any independent
randomness the editor wishes to use. For simplicity take finite
signals. Write $m=n-1$. The editor may do the following.

* Choose a vertex $I=I(Z)$. Its fee saving is
  $f_I=B_n(b)-B_m(b^{-I})$, where $b^{-I}$ restricts the means
  to the survivor.
* Apply any permutation of the surviving **edges**, followed by
  any fixed reversals, all determined by $Z$. The permutations
  need not come from relabeling vertices.
* Output a further modification $F$, allowing arbitrary dependence
  on $X$ and extra randomness. Write $P_z$ for its conditional law.
  Let $r$ be the expected number of additional changes, compared
  with the permuted and reversed survivor. Use zero if none.

Put $v_e(Z)=\mathbb E[X_e\mid Z]$, and
$$
       J=\sum_e\mathbb E(v_e-b_e)^2,\qquad
       a=\mathbb E_Z a(P_Z).
$$
Then
$$
 \boxed{\displaystyle
 \mathbb E[\Phi(X)-\Phi(F)+f_I]
     \le N_n-N_m+C_{q,\lambda}
        \left(\sqrt{\log(en)}+\frac{J+a+r}{\sqrt n}\right).}         \tag{7}
$$
One can omit the square root of the log for a preselected $I$.
Furthermore $J\le 2\,\mathcal I(X;Z)$ in nats.

**Proof.** Apply (6) to each $P_z$. It remains to upper bound the
expected fee for the conditional means compared with the fee for
$b^{-I}$. Reversals and permutations preserve the sum of the
fees. The extra changes cost $O_q(r)$ before multiplication by
$\lambda/\sqrt m$, by $|c'|\le4q$ and the conditional mean
difference bound $2\Pr\{\text{change}\mid Z\}$ at each coordinate.
Since $c'$ is 2-Lipschitz,
$$
 \sum_{e\not\ni I}(c(v_e)-c(b_e))
   \le \sum_{e\not\ni I}c'(b_e)(v_e-b_e)+\sum_e(v_e-b_e)^2.          \tag{8}
$$
In expectation the linear terms over **all** edges vanish.
The expected linear term over the lost row equals
$\mathbb E\sum_{e\ni I}c'(b_e)(X_e-b_e)$ by conditioning on $Z$.
Its absolute value is bounded by the expected maximum absolute
value of the $n$ fixed row sums, at most $C_q\sqrt{n\log(en)}$
by independence within each row and the exponential moment bound
for bounded centered variables. A fixed row has mean zero.
This proves (7) after using
$\mathbb E\Phi(X)+B_n(b)=N_n$.
Finally the divergence of the conditional signing law from the
product prior dominates the sum of the individual marginal
divergences by the entropy chain rule. For signs each is at
least $(v_e-b_e)^2/2$ by the binary inequality. Average over $Z$.

There is no requirement that $J$ count every observed bit. If
$X$ stays independent across edges given the signal and there
are no additional changes, $a=0$. Even for arbitrary additional
changes it is enough that the **output** signs be independent
given $Z$ for this conclusion about $a$. A signal carrying a few
bits may also introduce dependence. In particular one should
not drop the $a$ term simply because $I$ has only $n$ possible
values.

## 4. Examples and the remaining problem

One may read any adaptive list of individual signs. Conditional
on the transcript the rest are independent with their original
law. Each new observation costs at most $\log 2$ nats. More
generally one can query signs through independent channels with
parameters chosen using the answers so far. The likelihood of a
transcript factors over the coordinates, even if a coordinate
is queried several times. The posterior is therefore a product.
For example, observe an answer $y_e=\pm1$ at every edge with
probability $(1+\epsilon y_e X_e)/2$ of that answer, independently
conditional on $X$. The information is at most
$\binom n2\epsilon^2$ for $|\epsilon|\le1/2$. Indeed the expected
divergence of the channel from a fair answer dominates mutual
information, and $\log u\le u-1$ bounds this divergence by
$\epsilon^2$. Thus $\epsilon=O(1/(\sqrt n\log n))$ is allowed
even if the final rewiring is a discontinuous function of all
the answers.

There is a second useful example involving dependence. Suppose
the transcript consists of the counts of positive signs in
predetermined disjoint blocks, with arbitrary probabilities
within each block. If $h$ is the total size of blocks of size
at least two, $A$ of the conditional input is at most $h/2$.
In each such block, changing a specified sign between its two
possible values requires changing just one other sign in a
coupling. Here is an elementary verification. Remove deterministic
signs and weight each positive subset by the product of its
positive odds. The total weights $w_k$ at size $k$ are
log-concave with interval support. Induct on the number of
positions, since replacing $w_k$ by $w_k+r w_{k-1}$ for $r>0$
preserves log-concavity. On expanding the new inequality the
mixed term uses $w_k w_{k-1}\ge w_{k+1}w_{k-2}$. With $w$ from
the first positions the probability of including a last position
of odds $r$ at total size $k$ is
$r w_{k-1}/(w_k+r w_{k-1})$, increasing in $k$. Couple its
inclusion monotonically at two consecutive sizes. On the first
positions the required sizes are now equal or consecutive, so
induction gives nested subsets. Apply this to the other signs
conditional on one specified sign. Block independence and
$2p_e(1-p_e)\le1/2$ finish the proof. Projection and rewiring
preserve the bound.

For the information example with a nonlinear decision after
seeing the **full** board, apply (7) with only the decision
itself as $Z$ if it determines the operations. The residual
cost needs proof. For instance conditioning $h\ge2$ independent
fair signs on their product gives $A=h/2$, since again one other
sign must change and one suffices. The [separate parity argument](NOTE_2026-12-20_PARITY_REPAIRS.md)
gets a constant cost for this case by keeping the cancellation
of a product of signs.

In general if $J+a+r=O_q(n/\log^2 n)$, the error in (7) is
$O_{q,\lambda}(\sqrt n/\log^2 n)$. It would suffice for
arbitrarily small fixed $q$ and all large $n$ to exhibit a rule
in this range with
$$
 \mathbb E[\Phi(X)-\Phi(F)+f_I]\ge
         \frac{3N_n}{2n}-O_{q,\lambda}(\sqrt n/\log^2 n).            \tag{9}
$$
Use (7), sum the downward errors after normalizing by $n^{3/2}$,
then decrease $q$ last in (5). The [proof map](../GOAL.md)
explains this implication. We have no such selection theorem.
The uniform vertex average of the old fee saving is already
at least $3B_n(b)/(2n)$ by [the fee identity (3)](NOTE_2026-12-16_PROTECTED_EDGES.md#1-the-objective-and-the-fee).
A nonuniform choice needs its actual fee. The unresolved part
is how much can be saved in the optimized score itself.
