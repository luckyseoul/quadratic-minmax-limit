# The lower tail up to the random pressure and ground state

29 December 2026. Analytic draft for independent review. This uses
the [stopped-spin construction](NOTE_2026-12-29_STOPPED_SPINS.md)
and the cited scalar Parisi results. It concerns the distribution
over complete signings, including deviations on the $n^2$ scale.
It gives **no existence claim** at a threshold below the ordinary
random value.

## 1. Statements

Let $P(b)$ denote the limiting ordinary Gaussian pressure per spin
with the uniform prior, as in the stopped-spin note. Put
$P_*=\lim_{b\to\infty}P(b)/b$. For real edge coefficients $J$ write
$$
 Q_J(x)=\sum_{i<j}J_{ij} x_i x_j,\quad
 L_b(J)=\log\mathbb E_x e^{bQ_J(x)},\qquad M(J)=\max_x Q_J(x).
$$
Use independent fair spins. The derivatives, change of measure and
moment estimates below are for a fixed $b>0$. The limit defining
$P_*$ exists by monotonicity and the usual bound from the expectation
of the partition sum. More explicitly, $L_b/b$ is nondecreasing
by convexity and differs from $M$ by at most $n\log(2)/b$, and
$\mathbb E M(G/\sqrt n)=O(n)$ by this bound at $b=1$.

Take deterministic symmetric weights $w_{ij}\ge0$, with zero
diagonal, satisfying
$$
 d=\max_{ij} w_{ij}\longrightarrow0,\qquad
 e=\max_i\left|\sum_j w_{ij}^2-1\right|\longrightarrow0.            \tag{1}
$$
Under the product law $\mathcal U$, edges $J_{ij}=w_{ij}\xi_{ij}$
use independent standard Gaussian or fair sign variables, in any
fixed arrangement. They may also use independent sums of these
variables on each edge in a finite list with multipliers whose squares
sum to one. All entropy charges are for the variables before
combining. For a change of law on the resulting $J$ alone, use
its density relative to the original $J$ as the density on the
underlying variables. This has exactly the same relative entropy.

**Theorem 1.** For every fixed $b,\epsilon>0$ there is
$C=C(b,\epsilon)<\infty$ such that, for (1) sufficiently small,
every deterministic array $D$ of real edge offsets and every
joint law $\mathcal V$ replacing $\mathcal U$ satisfy
$$
 \frac1n\mathbb E_{\mathcal V} L_b(D+J)
 \ge P(b)-\epsilon
         - C d\sqrt{\frac{D_{\rm KL}(\mathcal V\Vert\mathcal U)}n}.  \tag{2}
$$
The same holds for $M,P_*$ in place of $L_b,P(b)$, with
$C=C(\epsilon)$. The sufficient smallness of $d,e$ is independent
of $D$ and $\mathcal V$. All assertions hold for either fixed
orientation. In particular they give lower bounds also for the
absolute maximum and the log of the mean of the two partition
sums. For the latter one can average the two separate log bounds
using the arithmetic-geometric mean inequality.

Condition on any event where the observed normalized value is
at least $2\epsilon$ **below** the corresponding benchmark (that
is, at most benchmark minus $2\epsilon$). Thus
$$
 \mathcal U\{L_b(D+J)/n\le P(b)-2\epsilon\}
                    \le \exp(-c_{b,\epsilon} n/d^2),               \tag{3}
$$
and likewise for the other tests. The offset must be chosen
before sampling the free variables. An exception for the absolute
maximum with a random cross block is explained in §6.

**Theorem 2.** In the absence of offsets, suppose further that
for $W_{ij}=w_{ij}^2$ we have
$$
             W\succeq \mathbf1\mathbf1^T/n-o(1)I .                \tag{4}
$$
Then $P(b),P_*$ are the actual asymptotic normalized **means**
for these tests and also the limits in probability. For a test
$F=L_b,M$, or its symmetric version, the same limit holds for
$$
 -\frac1{pn}\log\mathbb E_{\mathcal U} e^{-p F(J)}
                        \quad\text{whenever }p>0,\quad p d^2\to0. \tag{5}
$$
Indeed even an arbitrary $\mathcal V$ of relative entropy
$o(n/d^2)$ cannot lower the mean by a fixed amount. Such a law
could increase the mean.

These assertions apply uniformly to complete signings scaled by
$1/\sqrt n$ or $1/\sqrt{n-1}$, and to the entire
[balanced profile](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#5-uniform-control-on-the-balanced-two-block-path).
In that profile $w$ is $1/\sqrt n$ times $\sqrt{2-u}$ within two
equal parts and $\sqrt u$ across, $0\le u\le1$. Indeed for the
vector $z$ of the two group signs,
$W=(\mathbf1\mathbf1^T+(1-u)zz^T-(2-u)I)/n$.
The probability bound is then $\exp(-c n^2)$. The same uniform
conclusions for (2)–(5) hold over any sequence satisfying the
respective hypotheses with common error bounds. The
[15 December test](NOTE_2026-12-15_ITERATED_LOWER_TAIL.md)
had a specified constant $K$ in the maximum comparison and
required a dense free graph. The new claims include every fixed
gap from the random value, positive temperature, mixed input
laws and (1) without a minimum degree proportional to $n$.

## 2. A conditional spin law

We detail how the scalar [test (1)–(2)](NOTE_2026-12-29_STOPPED_SPINS.md#1-what-the-test-must-do)
transfers. Its $V$ takes finitely many values and selects a stage
$j(V)$. At each vertex take independent copies of the initial
seeds $V,D_0,Z_0,W_0$, where $D_0$ is the extra Gaussian vector
called $D$ in that test, and $W_0$ produces the withheld uniform
$U=2\Psi(W_0)-1$. These seeds are independent of $\xi$. The
offset array $D$ here is unrelated to the seeds. Each polynomial
$f_l$ is allowed to use $W_0$ only on $j(V)\le l$.

Replace the scalar terminal sign by
$F=\tanh((M_0-U)/\eta)$, $\eta>0$, with $M_0$ the prescribed
scalar mean, a smooth function of that vertex's information through
stage $j(V)$ excluding $W_0$. In (1) of the scalar note replace
$X$ by $F$, giving the coefficient $H_F$. Put
$\bar F=\mathbb E_{W_0} F$ at fixed other arguments. By dominated
convergence and Cauchy–Schwarz we can first choose the scalar test,
then $\eta$, to get
$$
              b H_F+\mathbb E h(\bar F)-\log2>P(b)-\epsilon/2.       \tag{6}
$$
The smooth $F$ has bounded first and second derivatives on each
value of $V$ and is odd in the normal arguments for that value.

Given $J$, form directed messages in stages. The vertex and all its
outgoing messages start at the same local $Z_0$. Use the local
seeds at the vertex at which a function is evaluated. For $1\le r\le k$,
$$
 Z^r_{i\to j}=\sum_{a\ne i,j} J_{ia}
          f_{r-1}(V_a,D_{0,a},W_{0,a},Z^{0:r-1}_{a\to i}).
                                                                    \tag{7}
$$
For vertex $Z_i^r$ include all $a\ne i$. For an unavailable
argument $W_0$ the polynomial is constant in that argument.
Write $F_i$ for the terminal $F$ on the full vertex history.
Generate independent spins of means $F_i$ conditional on all
these variables, using fresh independent coins. Let $\nu_J$
be the resulting law at fixed $J$ after averaging the seeds and
coins, and $C_{ij}(J)=\mathbb E_{\nu_J} x_i x_j$. We will show
$$
 \begin{aligned}
   \mathbb E_{\mathcal U} C_{ij}&=0\quad(i\ne j),\\
   \mathbb E_{\mathcal U} Q_J(x)\ \text{averaged over }\nu_J
                          &=n H_F+o(n),\\
   \mathbb E_{\mathcal U}\mathcal H(\nu_J)&\ge n\mathbb E h(\bar F)-o(n),\\
   \mathbb E_{\mathcal U}\sum_{i,j} C_{ij}^2 &\le C_F n .            \tag{8}
 \end{aligned}
$$
The constant depends on the full fixed test. Small errors are
uniform in the profiles as $d,e\to0$. The first line follows
by negating all local normal seeds at one endpoint and all
incident edge variables there. By oddness in (7) this negates
that vertex's histories and terminal mean alone. The input law
is invariant. The other lines need the graph calculation, including
the delay imposed on the seeds.

## 3. Weighted moment calculation

Here are details of the changes to the
[tree and derivative calculation](NOTE_2026-12-15_ITERATED_LOWER_TAIL.md#2-finite-histories-and-the-effect-of-one-edge).
All stages and polynomial degrees stay fixed. Moments of every
fixed order of each $\xi$ are uniformly bounded by
$\mathbb E\exp(t\xi)\le\exp(t^2/2)$, and odd moments vanish.

In a product of histories, expand (7) into monomials with vertices
identified whenever labels agree. There are boundedly many patterns,
since each polynomial and the depth are fixed. The random initial
seeds contribute bounded moments, also if some or all finite labels
$V_i$ are fixed. In averaging the edges every distinct unordered
edge must occur at least twice, with even multiplicity. For each
such edge retain a factor $w_{ij}^2$ and bound all remaining factors
by $d$. In a connected component with one fixed root, the sum
of the tree weights over other labels is bounded by
$(1+e)^{\#\text{tree edges}}$ by summing leaves first. Any extra
distinct edge costs $d^2$. With a second distinct fixed root in
the component one may drop an edge of the tree on the path between
them at cost $d^2$ and sum the two rooted trees. With no fixed
root the bound has an additional factor $n$.

Consequently all moments are bounded for products built at a
fixed number of fixed roots. An order-one contribution requires
disjoint trees, one per root, with every edge used exactly twice.
An isolated root is allowed. On each such tree the exclusion in
(7) means a step on a branch never returns to its parent, so
each edge points away from the root in both occurrences. Its
weight is $w_{ia}^2$. Requiring labels distinct from earlier labels
and forbidding boundedly many neighbors at a root changes each
child sum from one by $O(e+d^2)$, since at most a fixed number
of terms are lost. The same is true with a fixed edge disabled.
Thus the two occurrences at a common child pair the corresponding
field factors. Each pair from rounds $r,s$ contributes the
one-child expectation of $f_{r-1}f_{s-1}$, equal to
$\mathbf1_{\{r=s\}}$ under the scalar law, by induction on the
maximum round. Different pairs use disjoint descendants. Summing
over all pairings is the Gaussian moment recursion. The root's
local seeds are independent of this limiting history of incoming
fields. This proves joint convergence at any fixed number of
distinct vertices to independent copies of the scalar experiment,
including all seeds, by moment determinacy. For the finite labels
test their indicators along with the moments. For this conclusion
the nonroot labels are averaged with their original probabilities.
The limiting statement concerns variables under the input law,
without conditioning on the entire array.

For clarity, on an edge $ij$ of weight $w=w_{ij}>0$ let
$U_i^*,U_j^*$ be the two vertex histories with this edge disabled,
including local seeds. In a difference between the directed history
at $i\to j$ and $U_i^*$ every surviving monomial visits $ij$ after
leaving $i$ by a different edge. This is also true after applying
a fixed polynomial to the history. In the second moment the
connected graph contains both $ij$ and a cycle. Indeed immediately
before the first visit it has either reached $j$ by a path
avoiding $ij$, or returned to $i$ along a walk with no immediate
reversal. In the latter case the walk contains a cycle, which
need not contain $ij$. In **either** case the graph contains a
cycle, the two fixed endpoints and the edge $ij$. Retain $ij$
in a spanning tree and cut it for the two-root estimate, paying
$w^2$, then pay $d^2$ for the extra edge. It follows that the
$L^2$ errors are $O(w d)$, including for each polynomial.

Let $V^*(z)$ put $f_{r-1}(z)$ in coordinate $r$ for $1\le r\le k$
and zero in the seed coordinates. The exact difference between the
vertex and directed histories at $i$ is $J_{ij} V^*(Z_{j\to i})$.
Replacing the directed histories by the disabled ones gives the
first-order expansion with main term
$U_i^*+J_{ij}V^*(U_j^*)$, and the analogous one with $i,j$
interchanged. For the energy we need this replacement under an
extra multiplier $\xi_{ij}$. The error in the expectation of
the product of the terminal functions times that multiplier is
$O(wd)$ by bounded first derivatives and Cauchy–Schwarz with
$\xi_{ij}$ or $\xi_{ij}^2$. Taylor expansion at the disabled
histories costs $O(w^2)$ using bounded second derivatives, moments
of $V^*$ and independence from $\xi_{ij}$. The constant term
averages to zero. Dividing by $w$, the linear term from vertex $i$
converges uniformly to
$$
   \sum_{r=1}^k\mathbb E[\partial_r F]\,
                   \mathbb E[F f_{r-1}]=H_F
$$
by the joint limit, uniform integrability and Gaussian integration
by parts. The other endpoint contributes the same. Thus
$\mathbb E J_{ij} C_{ij}=w^2(2H_F+o(1))$. Since
$2\sum_{i<j} w_{ij}^2=n(1+O(e))$ this proves the energy line in
(8), including arbitrarily small nonzero weights.

## 4. Entropy and the second-moment cost

Condition on $J$, all stage labels $V_i$, all extra Gaussian
coordinates $D_{0,i}$ and all $Z_{0,i}$. Reveal the output spins
in increasing order of stage, taking an entire stage at once.
For the conditional entropy at stage $l$, condition further on
the withheld $W_0$ and fresh output coins of all **earlier** stages.
Those already determine all earlier outputs given the initial
conditioning, and all vertex histories through round $l$ are
known by (7). No seed $W_0$ of stage $l$ or later is used to
form those histories, even on paths that revisit a vertex.
Given this information the stage-$l$ outputs are independent
with means $\bar F_i$ obtained by averaging their own fresh
$W_{0,i}$. By the chain rule and the direction of conditioning,
$$
       \mathbb E\mathcal H(\nu_J)\ge\sum_i\mathbb E h(\bar F_i).
$$
The vertex limit and bounded continuity on each finite label
give the third line of (8). This calculation permits a
polynomial to use all of the earlier withheld seeds allowed by
its local history, including information beyond the earlier
spins themselves.

For the last line of (8), now condition on $J$ and all the
finite labels alone. Each $F_i$ has mean zero by simultaneous
negation of all normal seeds. Let $T$ be the Jacobian of $(F_i)_i$
in the entire list of local Gaussian seeds and $B$ the Jacobian
of all vertex histories including their continuous initial seeds.
By the Gaussian variance bound on each linear combination,
$$
 0\preceq\mathbb E[FF^T\mid J,V]\preceq\mathbb E[TT^T\mid J,V],
 \qquad T^T T\preceq c_F B^T B .
$$
Here $F$ in matrix notation denotes the vector of terminal means.
The second inequality uses the block structure of the terminal
derivative and its bounded norm. The variance bound follows by
differentiating the correlation of a function evaluated at two
standard normal vectors with correlation $t$, integrating by
parts and applying Cauchy–Schwarz to their gradients, as in
[the earlier argument](NOTE_2026-12-15_ITERATED_LOWER_TAIL.md#3-the-squared-correlations).
These derivatives have polynomial growth for fixed graph.

Expand $\operatorname{tr}((B^T B)^2)$. Each derivative marks a
seed at some vertex in the expansion of a vertex history. The four
factors connect the first vertex to a marked vertex, back to the
second vertex, on to a second mark and back to the first vertex.
Zero-length connections are allowed. Thus the union is connected,
with no fixed labels, and the same weighted count gives expectation
$O(n)$. This includes derivatives in withheld Gaussian coordinates,
since the updates are polynomial on each fixed label. Monotonicity
of the squared Frobenius norm on positive matrices and Jensen's
inequality now bound the expected squared Frobenius norm of the
conditional second moment of the means by $O(n)$. Average in $V$
by Jensen once more, and allow a cost $n$ for setting the spin
diagonal to one. This proves (8).

## 5. Changing the law and identifying the value

Couple a sample of the underlying independent variables to a sample
from $\mathcal V$, exposing them in any fixed order. For a fair
sign use [the sequential coupling](NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md#1-free-edges-and-a-change-of-measure).
For clarity, at conditional target mean $m$ flip the opposite
sign with probability $|m|$, using a fresh coin. Given the
independent input and the target past, the mean change has
absolute value at most $2|m|$, and $m^2\le2D_{\rm KL}$ at this
step. At a Gaussian coordinate use the increasing quantile
coupling to the conditional target law. Its mean squared
displacement is at most twice the conditional relative entropy
from the standard Gaussian.

Here is a short justification of the latter fact. For increasing
transport $T$ from a standard normal $Z$ to a smooth density of
bounded support, strictly positive inside its support interval,
the log density change and integration by parts give
$$
 D_{\rm KL}=\tfrac12\mathbb E(T(Z)-Z)^2+
             \mathbb E[T'(Z)-1-\log T'(Z)] .
$$
The second term is nonnegative. For finite relative entropy
first condition on $[-R,R]$, with entropy tending to the original
one by integrability of the density times its log relative to
the normal. On the compact interval clip the relative density
between $1/K$ and $K$ and renormalize, then smooth with positive
bounds and renormalize again there. This approximates both law
and entropy, by dominated convergence for the clipping step and
$L^1$ approximation with bounded log derivative of $x\log x$ on
a compact positive interval for smoothing. Quantiles converge
at almost every level of the uniform variable, so Fatou proves
the assertion. The conditional quantile construction is measurable
by taking inverses using rational thresholds.

For any square-integrable functions $c_{ij}$ of the full
independent input, the coupling gives, writing $\widetilde J$
for the target,
$$
 \left|\mathbb E\sum_{i<j}(\widetilde J_{ij}-J_{ij})c_{ij}\right|
 \le\sqrt{8D_{\rm KL}(\mathcal V\Vert\mathcal U)}
                \left(\mathbb E\sum_{i<j} w_{ij}^2 c_{ij}^2\right)^{1/2}.
                                                                    \tag{9}
$$
Indeed average the fresh sign coin at its step, keeping the
entire independent input fixed. Use Cauchy–Schwarz over coordinates
and randomness and sum the conditional entropies by the chain rule.
For several independent terms on one edge the multipliers enter
squared, summing to one. It suffices to use at most one normal
term per edge by grouping the Gaussian part. We use finite sums
throughout. The bound does not condition the spins on future
target variables.

Evaluate the variational inequality for $L_b(D+\widetilde J)$
at the law $\nu_J$, **for each coupled pair of boards**. The
offset cost vanishes on averaging by (8). The cost of using the
other edges is bounded by (9) with $c_{ij}=C_{ij}(J)$. Together
(6) and (8) give (2). For the maximum use $M\ge L_b/b$,
taking $b$ sufficiently large for the required accuracy and then
applying (2). No assertion about a rate as $b\to\infty$ is needed.

For Theorem 2 take $D=0$. Under (4) replace the independent
non-Gaussians by Gaussians in the expectation of $L_b$, costing
$O_b(\sum_{i<j} w_{ij}^3)=o(n)$ by Taylor expansion as in
[the independent limit](NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md#3-replace-rows-in-the-actual-partition-function).
Indeed on a raw variable the third derivative is bounded by
eight times the cube of its coefficient including $b$. For
a Gaussian board the variance of $Q_J(x)-Q_J(y)$ is
$$
             \mathbf1^T W\mathbf1-z^T W z,\qquad z_i=x_i y_i .
$$
By (1),(4) this is at most $n-(\sum_i z_i)^2/n+o(n)$, the
complete homogeneous variance plus $o(n)$, uniformly in $x,y$.
Interpolate the independent Gaussian processes by square-root
weights. Differentiating the expected log partition and integrating
by parts gives $b^2/4$ times the mean difference of these
increment variances on two independent spins from the same
interpolated Gibbs law. Thus the upper bound is $nP(b)+o(n)$.
The matching lower bound follows from (2). Let $b$ increase last
for the maximum. To include both orientations, the two individual
pressures have the same mean, and each has variance $O_b(n)$
by replacing independent edge variables one at a time, since
the Lipschitz constants in these variables have squared sum
$O_b(n)$. The same holds for the maxima. Hence taking the larger
costs at most $O_b(\sqrt n)$ in expectation, and the log of
the arithmetic mean lies within $\log2$ of the larger pressure.
These estimates also give convergence in probability.
Finally, Jensen gives the upper bound in (5). For the lower use
$$
 -\frac1p\log\mathbb E e^{-pF}
       =\inf_{\mathcal V}
         \left\{\mathbb E_{\mathcal V}F+
                       p^{-1}D_{\rm KL}(\mathcal V\Vert\mathcal U)\right\}.
$$
This follows by taking relative entropy from the tilted law.
By (2) and completing a square the normalized loss is at most
$\epsilon+C^2p d^2/4$, proving the claim. $\square$

## 6. Implications and boundaries

**Random cross block.** In a board on $2m$ vertices take $w$
equal to $1/\sqrt m$ across the two equal parts and zero inside.
Then (1) holds but (4) fails. Theorem 1 still gives a probability
at most $\exp(-c_\epsilon m^2)$ for
$\max_{x,y} x^T B y\le 2(P_*-\epsilon)m^{3/2}$ on a fair
$m\times m$ sign block $B$. This event is necessary for an
absolute score at most that threshold with **any** choice of
the two interiors, even after seeing $B$, by reversing the spins
of one part. In particular no matching upper for the bipartite
mean was used. The absolute pressure also dominates the log
partition of the cross block alone by the block-reversal identity.
The arbitrary-offset claim (2) by itself does not allow choosing
$D$ from $J$.

**Soft minima.** For a fair complete signing, (5) reaches every
$p=o(n)$ even when $p\to\infty$. Thus the leading pressure cannot
move away from the random value at any of these powers. For the
hard maximum take $F(J)=\Phi(J)$ with $J=A/\sqrt n$. The
normalized minimum is exactly $\alpha_n$ and
$$
 0\le -\frac1{pn}\log\mathbb E e^{-p\Phi(J)}-\alpha_n
                             \le\frac{(n-1)\log2}{2p}.
$$
Consequently the formula $P_*$ fails for $p/n\to\infty$, since
$P_*>1/2$ by the [existing random test](NOTE_2026-12-15_ITERATED_LOWER_TAIL.md)
and $\limsup\alpha_n\le1/2$ by [CORE](../CORE.md). The transition
in this counting argument takes place at order $n$ in the negative
power, exactly where (5) runs out. For the pressure the same
separation holds at sufficiently large fixed $b$ by the log-sum
bound. The [older small-coupling limit](NOTE_2026-12-16_SMALL_C_LIMIT.md)
works with $p=\lambda n$ under a smallness condition. Neither
regime here evaluates the order dependence at $p=\lambda n$ for
arbitrarily large $b,\lambda$.

**Rate versus support.** For thresholds strictly between $1/2$
and $P_*$ the fair-sign probability for the absolute maximum
is bounded above and below by exponentials on the $n^2$ scale
for all large orders, since even one signing has mass
$2^{-\binom n2}$. At lower thresholds (3) permits the empty
event. A positive rate bound alone does not answer the
[question about the support](NOTE_2026-09-02_DIRECT_LIMIT_LITERATURE_AUDIT.md#1-a-sufficient-bernoulli-lower-tail-theorem).
