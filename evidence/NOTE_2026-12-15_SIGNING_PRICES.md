# One price per edge for deleting vertices from a weighted random signing

15 December 2026. Analytic draft for independent review.

Let $A$ be a complete symmetric signing with zero diagonal on $[n]$,
$d_n=\binom n2$, $Q_A(x)=\sum_{i\lt j}A_{ij}x_ix_j$,
$\Phi(A)=\max_{x\in\{\pm1\}^n}|Q_A(x)|$ and $a(A)=\Phi(A)/n^{3/2}$.
Write $\alpha_n=\min_A a(A)$, $L=\liminf\alpha_n$ and $H=\limsup\alpha_n$.
Use natural logarithms. The reference law $U_n$ makes the edges
independent fair signs.

**Question addressed.** How much freedom do we have to choose the
restriction and then change its signs, when we pay for the number
of inputs producing the same result? In (6) below, a single bounded
list of edge prices works for all those choices at once. The list
is computed from the law on signings. Its centered charge averages
to exactly zero over the choices of a deleted set of given size.
An implication of $L\lt H$ is the simultaneous obstruction (9) on
an exponentially large population at orders approaching a low point.
Section 5 explains why abundance and the ordinary entropy comparison
alone do not suffice.

## 1. A soft minimum over signings

Fix $c,\lambda\gt0$. With $s,x_1,\ldots,x_n$ independent fair signs,
set
$$
 \beta_n=c/\sqrt n,\quad F_A(\beta)=\log\mathbb E_{s,x}e^{\beta s Q_A(x)},
 \quad f_n(A)=F_A(\beta_n)/(cn),\quad
 G_n=-\frac1{\lambda d_n}\log\mathbb E_{U_n} e^{-\lambda d_n f_n}.
$$
Throughout $n\ge2$. The law $P_n$ has density
$\exp(\lambda d_n(G_n-f_n(A)))$ relative to $U_n$. This second
weighting acts on the **edges**. It is invariant under vertex
permutations, switches $A_{ij}\mapsto z_i z_j A_{ij}$, and global
negation. In particular every forest has independent fair signs,
since any assignment there can be switched to any other.

Using an antipodal maximizing pair in the spin average and one
minimizer in the average over signings gives
$$
       a(A)-\log(2)/c\le f_n(A)\le a(A),\qquad
       \alpha_n-\log(2)/c\le G_n\le\alpha_n+\log(2)/\lambda.        \tag{1}
$$
The probability under $P_n$ that $f_n\gt G_n+v$ is at most
$\exp(-\lambda d_n v)$ for $v\gt0$.

For a law $P$ on signings of order $n$ write
$\delta(P)=D(P\Vert U_n)/d_n=\log2-\mathcal H(P)/d_n$, with
$\mathcal H$ the entropy. For $k\in[2,n]$ let $\rho$ be the law
of the first $k$ vertices under $P_n$. By substitution,
$$
 G_n-G_k=\mathbb E_{P_n}(f_n(A)-f_k(A[[k]]))
 +\frac{\delta(P_n)-\delta(\rho)}{\lambda}
 +\frac{D(\rho\Vert P_k)}{\lambda d_k}.                             \tag{2}
$$
Both entropy terms are nonnegative. In any fixed enumeration of
the edges, conditioning a retained edge only on its retained past
gives at least as much entropy as conditioning on the entire past.
Sum and average over all $k$-sets, using exchangeability. For
$k=n-1$ the first numerator is exactly
$$
 \frac2n\left(\frac{\mathcal H(\rho)}{d_k}
       -\frac{\mathcal H(A_{\rm lost}\mid A_{\rm kept})}{n-1}\right).
$$
These identities work also with $a$ in place of $f_n$, with $G,P$
redefined accordingly. Equation (2) concerns a **fixed** restriction.

## 2. Every set of deleted edges has many completions

Here take a nonempty set of vertices and let $J$ be all edges meeting
it. For any fixed assignment of signs outside $J$ and every assignment
$w$ on $J$, eventually for fixed $c,\lambda$,
$$
       P_n(A_J=w\mid A_{J^c})\le \exp(-\eta |J|),\qquad
       \eta=\log(1+\exp(-2\lambda c))\gt0.                           \tag{3}
$$
The assertion includes $J$ equal to the whole edge set. It also
holds for a cut $J$ between two parts.

To see this, fix the full signing $A$ and flip each edge of $J$
independently with probability $q\in(0,1/2)$. Call the result $B$.
Writing $\tanh\beta'=(1-2q)\tanh\beta_n$, averaging the partition
function replaces $\beta_n$ by $\beta'$ on $J$ and supplies a factor
$\cosh\beta_n/\cosh\beta'$ per changed coordinate. The log partition
function with a common variable coupling on $J$ is convex and has
derivative zero at coupling zero. Each affected spin product has mean
zero there, by the independent removed spins, or by reversing one
part for a cut. Thus by Jensen,
$$
 \begin{aligned}
 \mathbb E F_B(\beta_n)-F_A(\beta_n)
 &\le \tfrac12 |J|\log(1+4q(1-q)\sinh^2\beta_n)\\
 &\le 2q |J|\sinh^2\beta_n .
 \end{aligned}
$$
For each $B$, the conditional weight relative to $A$ is
$\exp(-\lambda d_n(f_n(B)-f_n(A)))$. Lower bound the log sum of
these ratios by the expected log ratio under the flips plus their
entropy $|J|h(q)$, where $h(q)=-q\log q-(1-q)\log(1-q)$. The result
is at least $|J|(h(q)-2\lambda c q)$ eventually since
$2d_n\sinh^2\beta_n/(cn)\to c$. Optimize at $q=1/(1+e^{2\lambda c})$.
The sum of ratios is the reciprocal atom in (3). This argument
uses the spin pressure. The hard score noise bound of
[the September counting lemma](NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md)
has a square root loss.

For large fixed $c,\lambda$, the same laws have a strictly positive
entropy **deficit** per edge, even on any balanced cut. Indeed (1)
and [CORE](../CORE.md) give
$\mathbb E_{P_n} a\le1/2+(\log2)(1/c+1/\lambda)+o(1)$,
using $\mathbb E f_n\le G_n$.
Take this upper bound below $K/\sqrt2$ in
[the cross-block test (2)](NOTE_2026-12-15_ITERATED_LOWER_TAIL.md).
The bilinear score on that cut is at most $\Phi(A)$ by reversing
one part and taking the larger absolute value. Apply the test to
the marginal law, with zeros in the interiors. This last conclusion
uses the cross-block draft and is unnecessary for the price argument.

## 3. A simultaneous comparison for adaptive choices

Fix any enumeration of the $d_n$ edges before drawing $A$. Write
$$
 \ell_e=-\log P_n(A_e\mid A_{\lt e}),\quad
 h_e=\mathbb E[\ell_e\mid A_{\lt e}]\in[0,\log 2],\quad
 \bar h=d_n^{-1}\sum_e h_e .
$$
These are functions of the realized signing. In particular $\bar h$
need not equal its expectation. For an arbitrary deletion of $t$
vertices let $k=n-t\ge2$, $R$ the retained edges, $J=R^c$ and
$r=|J|=d_n-d_k$. Keep the remaining vertices in label order. Allow
as outputs all $C$ in a prescribed relation to the retained signing
$B=A_R$ such that for each $C$ there are at most $M_t$ possible
$B$. The relation may depend on the deleted set but is specified
before drawing $A$. For example, for changes on at most $m$ edges,
$M_t=\sum_{j=0}^{\min(m,d_k)}\binom{d_k}j$. A bijection of the
retained signings costs nothing regardless of the number of signs
it changes. The choice among allowed outputs can use all of $A$.

Put $u_t=\log\binom nt+5\log n$. With failure probability at most
$3n^{-4}$ the following estimates hold at once for every
$1\le t\le n-2$, every deletion and every allowed output.
$$
 -\log P_k(C)\ \ge\ \sum_{e\in R}\ell_e-\log M_t-u_t,               \tag{4}
$$
$$
 \sum_{e\in J}\ell_e\le\sum_{e\in J}h_e+B(r,u_t),\qquad
 \sum_e\ell_e\ge d_n\bar h-B(d_n,5\log n),
 \quad B(m,u)=8\sqrt{mu}+4u .                                      \tag{5}
$$
Consequently
$$
 \begin{aligned}
 f_n(A)-f_k(C)
 &\le G_n-G_k+\frac{\sum_{e\in J}(h_e-\bar h)+E_t}{\lambda d_k},\\
 E_t&=\log M_t+u_t+B(r,u_t)+\frac r{d_n}B(d_n,5\log n).
 \end{aligned}                                                      \tag{6}
$$

**Proof.** For one fixed deletion and one fixed retained signing
$B$, the product $\prod_{e\in J}\exp(-\ell_e)$ sums to one over
completions. Generate the missing entries in order using their
conditional probabilities, reading a retained entry when its turn
comes. Thus
$$
 \mathbb E_{P_n}\left[\exp\left(\sum_{e\in R}\ell_e\right)
             \sum_{C\ {\rm allowed\ from}\ B}P_k(C)\right]
   =\sum_B\sum_{C\ {\rm allowed\ from}\ B}P_k(C)\le M_t .
$$
Markov's inequality gives (4) at cost $e^{-u_t}$ for this set. This
step uses the number of **preimages**, even for a rule which can
inspect the lost edges.

For (5), let $p_1,p_2$ be the two positive conditional probabilities.
For $|\theta|\le1/2$ the conditional log moment generating function
of $\ell_e-h_e$ has second derivative equal to the variance of
$-\log p_i$ under weights proportional to $p_i^{1-\theta}$.
This is bounded by
$$
 \frac{\sum_i\sqrt{p_i}(\log p_i)^2}{\sum_i p_i^{3/2}}
      \le 2\sqrt2\cdot16/e^2\lt 16 .
$$
The log moment generating function and first derivative vanish at
zero. Iterate the bound $8\theta^2$ over any deterministic selection
of $m$ edges, with the entire past available. Either specified tail
at $B(m,u)$ costs at most $e^{-u}$, by using
$|\theta|=\min(1/2,\sqrt{u/(8m)})$. Sum the failure probabilities
in (4) and (5) over all sets and sizes. This costs at most
$2(n-2)n^{-5}+n^{-5}\le3n^{-4}$.

Finally $-\log P_n(A)=\sum_e\ell_e=d_n\log2+\lambda d_n(f_n-G_n)$.
In (4) use
$\sum_R\ell_e=(d_k/d_n)\sum_e\ell_e+(r/d_n)\sum_e\ell_e-\sum_J\ell_e$,
then (5), to get (6). In particular, uniformly for $1\le t\le n/2$,
if $\log M_t=O(t\sqrt n\log n)$ then
$$
                   E_t=O(t\sqrt n\log n)=o(tn/\log^2 n).            \tag{7}
$$
This allows any fixed multiple of $t\sqrt n$ edge changes. It also
allows $o(tn/\log^2 n)$ nats of ambiguity in place of the displayed
big-O hypothesis if only the last little-o conclusion is needed.

## 4. What a gap would force

Assume $L\lt H$ and fix $c,\lambda$ with
$(\log2)(1/c+1/\lambda)\lt H-L$. For every fixed $b\gt0$ there are
orders $n$ tending to infinity with $G_n\to\liminf G_n$ and a
constant $0\lt\theta\lt1/2$ such that
$$
        G_k-G_n\ge b(1/\log k-1/\log n)
                    \ge bt/(n\log^2 n)\qquad(1\le t=n-k\le\theta n).   \tag{8}
$$
Choose windows $[u,w]$ with $\alpha_u,\alpha_w\to H$ and a middle
value of $G$ approaching $\liminf G$. Minimize $G_j-b/\log j$ over
the window. The selected $n$ approaches the lower limit in value,
and the first inequality holds inside. By (1),
$\alpha_n\le L+(\log2)(1/c+1/\lambda)+o(1)\lt H$ with a fixed gap.
Monotonicity of the raw minimum gives
$u/n\le(\alpha_n/\alpha_u)^{2/3}$, bounded below one. This covers
a fixed positive fraction of deletions. Integrate $1/(x\log^2 x)$
for the second inequality. If $c,\lambda$ are sufficiently large
relative to the gap, $\theta$ can be fixed independently of them.

Combining (6)–(8), for any fixed edge enumeration and relations
as in (7), with probability at least $1-3n^{-4}$ under $P_n$,
simultaneously throughout this range,
$$
     f_k(C)-f_n(A)+\frac{\sum_{e\in J}(h_e-\bar h)}{\lambda d_k}
                \ge\frac{bt}{2n\log^2 n}.                            \tag{9}
$$
Intersect with $a(A)\le L+(\log2)(1/c+1/\lambda)+o(1)$ using the
tail after (1), for example with $v=n^{-1/2}$. By (3) at least
$(1-o(1))e^{\eta d_n}$ labeled signings then obey all the tests.

Here is one way to remove the unknown prices. After seeing $A$ take
a distribution of deletions of a **common** size $t$ and allowed
outputs such that each edge is lost with probability $r/d_n$.
The distribution need not be uniform or independent of $A$.
The charge in (9) averages to zero. For $t=1$ this requires the
uniform vertex average for $n\ge3$, but does not require a common
edit across different deletions. At larger $t$ one can use any
weighted design in which each pair survives equally often.
Alternatively take sets with
$\sum_{e\in J}(h_e-\bar h)\le0$ and seek one good choice.
A bound on the left side by $C_{c,\lambda}t/(n\log^2 n)$ for
some $t=o(n)$, on an event of probability bounded away from zero
at all large orders for arbitrarily large fixed $c,\lambda$,
would suffice by taking $b\gt2C_{c,\lambda}$. We have no such
estimate. The loss in a direct comparison of $a$ to $f$ in (1)
is too large on this scale.

## 5. The entropy difference alone can miss the drift

This section tests a weaker proposal. Replace the optimizer in (2)
by **any** exchangeable law at low score. Would the first entropy
correction offset an adverse mean change of the score on deletion?
Even extensive entropy and a uniform bound on all large atoms
do not imply this.

Fix $0\lt\epsilon\lt0.004$. At arbitrarily large orders $n$ there
are laws $P$ invariant under switches, permutations and negation,
supported on $a\le L+\epsilon$, such that for $k=n-1$, $\rho=P|_{[k]}$,
$$
 \begin{aligned}
 \mathbb E_\rho f_k-\mathbb E_P f_n&\ge \epsilon/(100000 n),\\
 0\le \delta(P)-\delta(\rho)&=O(\log n/n^2),\\
 \mathcal H(P)/d_n&=h(q)+O(\log n/n),\qquad
 \max_A P(A)\le 2(1-q)^{d_n},\quad q=\epsilon^2/65536 .
 \end{aligned}                                                      \tag{10}
$$
This works for the hard score $f_n=a$ or for the pressure above
with fixed $c\ge64/\epsilon$. The laws may differ. Thus the
entropy difference times any fixed coefficient is smaller than
the adverse drift. The same conclusion need not hold for the
relative entropy to $P_k$ in (2), and $P$ here is not assumed
to be $P_n$.

**Construction.** Independently flip the signs of a deterministic
template $T$ of order $j$ with probability $q$, obtaining $Y_T$.
Let $g(T)=\mathbb E f_j(Y_T)$. Uniformly in $T$ for large $j$,
$$
 (1-2q)a(T)-\epsilon/64\le g(T)
        \le (1-2q)a(T)+\epsilon/32 .                                \tag{11}
$$
For the lower bound use convexity of $\Phi$ and (1). Apply the
[Bernstein estimate (3)](NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md)
with exponential parameter $2j$ in place of $(j+1)\log2+\log j$.
With failure probability at most $2^{j+1}e^{-2j}$,
$$
 a(Y_T)\le(1-2q)a(T)+\sqrt{8q}+8/(3\sqrt j)
                 \le (1-2q)a(T)+\epsilon/64
$$
eventually. On failure $a(Y_T)\le\sqrt j$, proving (11).

Start at exact minima of orders $N\to\infty$ with $\alpha_N\to L$.
Use the [uniform vertex walk (7)](NOTE_2026-12-14_WALK_RESTRICTIONS.md)
on the **templates**. Delete until $g(T)\ge L+\epsilon/2$ or until
$j=\lfloor N/10000\rfloor$. An unconditional terminal subset at that
last size has $a(T)\gt0.505$ with probability $1-o(1)$, so by (11)
and $L\le1/2$ the expected stopped value is at least
$L+\epsilon/2-o(1)$. This uses a random ordering chosen in advance
and requires no uniformity conditional on survival. The initial value
is at most $L+\epsilon/32+o(1)$. Summing conditional mean increments
shows some pre-stop template $T$ of order $n\gt N/10000$ satisfies
$$
         g(T)\lt L+\epsilon/2,\qquad
     n^{-1}\sum_i g(T^{-i})-g(T)\ge\epsilon/(3N).                     \tag{12}
$$

Relabel $T$ uniformly, switch and negate it independently with fair
signs. Call the latent template $W$, and take $Y=Y_W$. The flips
commute in law with restriction. Thus (12) is the required expected
increase before conditioning, with lower bound $\epsilon/(30000n)$.
By (11) and the high probability bound above,
$a(Y)\le L+\epsilon$ except with exponentially small probability.
Condition on this event of high probability to obtain $P$. This
changes the expected increase by exponentially little.

Before conditioning, each atom has probability at most $(1-q)^{d_n}$.
Given $W$, the entropy per edge is $h(q)$ and the full and retained
entropies exceed their conditional values by at most
$\mathcal H(W)\le\log(n!)+(n+1)\log2$. Moreover the conditional
entropy of the lost star given the retained edges is at least
$(n-1)h(q)$, by conditioning further on $W$. Use the star formula
following (2) to obtain the second line of (10) before conditioning.
For an event of failure probability $p$, the entropy of any function
of the signing changes by at most $h(p)+p d_n\log2$ on conditioning
on success, by the entropy chain rule with the event indicator.
This proves (10), with nonnegativity from exchangeability. One can
omit the final conditioning for full support and conditional atom
bounds $(1-q)^{|J|}$ on every set $J$ given its complement. In
that version the score cap holds except with exponentially small
probability.

The use of the edge law in (6) and the choice of a deletion or
an edit in (9) are substantive restrictions. A law like (10) need
not be stationary for any of the allowed changes. The finite
[checks](signing_prices_20261215/result.json) on
[these inputs](signing_prices_20261215/inputs.json) test the
identities and inequalities at small orders. They do not establish
the missing comparison.
