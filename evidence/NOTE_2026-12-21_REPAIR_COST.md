# The cost of staying optimal through successive deletions

21 December 2026. Analytic draft for independent review.

**Theorem.** For every sufficiently large $n$, start at any order
$2n$ minimizer of the original Boolean game. At each order $m$ delete
a uniform vertex, then repair the survivor to **any** exact minimizer
at order $m-1$. The choice of the new minimizer may depend on everything
seen so far. Relabeling, switching vertices and global negation are
free. With probability at least $1-e^{-cn}$ the total number of other
edge reversals down to order $n$ is at least $\eta n^2$, for some
absolute $c,\eta>0$.

The same theorem holds starting at $N$ and stopping at
$k=\lfloor0.763N\rfloor$. Only the initial score cap
$\Phi(A)\le C N^{3/2}$ and a terminal cap
$\Phi(B)\le 0.50002 k^{3/2}$ are needed, allowing constants to depend
on $C$. There is no condition on intervening scores. Section 4
quantifies how much bias in the deletion choices is needed to avoid
these costs. These results concern distance between signings. They
do **not** require an oscillation in the optimal values.

## 1. The fixed fraction estimate

For a signing $A$ as above let $S$ be a uniform $k$-set,
$k/N\to p\in(0,1)$. Write $d_E$ for Hamming distance on the
unordered edges. Use any coefficient $F$ from
[the masked field test, equations (2) and (3)](NOTE_2026-12-16_MASKED_FIELDS.md#2-splitting-the-randomness-between-the-bit-and-the-seed).
For every $z<F$ there are $c,\eta>0$ such that eventually
$$
 \Pr\{\exists B:\ d_E(B,A[S])\le\eta k^2,\quad
                   \Phi(B)\le z k^{3/2}\}\le e^{-ck}.                \tag{1}
$$
Here $Q_A(x)=x^TAx/2$, $\Phi(A)=\max_{x_i=\pm1}|Q_A(x)|$.
The [stored bounds](NOTE_2026-12-16_MASKED_FIELDS.md#4-constants-and-the-comparison-between-orders)
allow $z=0.57$ at $p=1/2$ and $z=0.50002$ at $p=0.763$.
The bound for small fractions in the
[separate resolvent proof](NOTE_2026-12-21_SPARSE_EDITS.md)
is uniform down to $k/N\to0$ and controls both individual orientations.

The issue is that the edits can be chosen **knowing the subset**.
Unconditional pair correlations of a test spin do not suffice.
We produce spins whose conditional correlation matrix has bounded
operator norm for every realized mask on a host with bounded
normalized operator norm.

## 2. Conditional control at bounded operator norm

Suppose $\|A\|_{\rm op}\le D\sqrt N$ and take an independent
Bernoulli mask $T$ of density $p$. Fix a tolerance $\gamma>0$.
We claim that for large enough $N$ there is a spin law conditional
on $T$, with a fair independent orientation $s$ chosen before the
spin, such that $|X_i|\le\mathbf1_{i\in T}$,
$$
 \mathbb E\,sQ_A(X)\ge(F-\gamma)(pN)^{3/2},\qquad
 \left\|\mathbb E(XX^T\mid T,s)\right\|_{\rm op}
                  \le L_{D,p,\gamma,F}<\infty.                      \tag{2}
$$
The law is constructed on the **original** host.

Here are details justifying smoothness and the conditioning in this
use of the [centered fields](NOTE_2026-12-14_CENTERED_FIELDS.md#1-the-fixed-orientation-formula).
Take a fixed finite test from the masked argument with unconditioned
coefficient $\sum a_j b_j\ge(F-\gamma/4)p^{3/2}$. Averaging over $s$
cancels the signed triangle term. The seed at each vertex is the pair
$(\delta,g)$ of an inclusion indicator and an independent standard
normal. Reversal fixes $\delta$ and negates $g$. Each update $e_j$
uses this pair and previous fields, is odd under simultaneous
reversal, and has mean zero over the seed at each fixed history.
On the limiting space of one seed and independent standard normals
the updates are orthonormal. The terminal rule $R$ is odd and takes
values in $[-\delta,\delta]$.

Use polynomial approximations as in the centered argument. Equivalently
one may work directly in the indicator and normal variables. Products
of the two indicator functions and Hermite polynomials are dense.
Project to odd parity, center updates over the pair, and orthonormalize
in time order. The terminal polynomial can be taken zero for $\delta=0$.
For each fixed approximation the one-vertex moment calculation and
score expansion of [§§1–2 there](NOTE_2026-12-14_CENTERED_FIELDS.md)
are unchanged. Each coefficient at a child is centered in its seed
and has parity determined by the number of outgoing fields. The
only seed facts used in the expansion are those conditions, independence
between vertices and finite fixed moments. In particular all fixed
moments of the one-vertex history converge, uniformly in the vertex,
to those on the limiting space. Clipping the terminal polynomial to
$[-\delta,\delta]$ costs arbitrarily little in normalized expected
score by the approximation argument in
[the masked test, §1](NOTE_2026-12-16_MASKED_FIELDS.md#1-putting-the-random-set-inside-the-spin-test).
Fix the polynomials so that the first bound of (2) holds with
$\gamma/2$ in place of $\gamma$ for large $N$.

We now change the finite algorithm, without requiring its modified
fields to have a Gaussian limit. Recursively the original fields are
$$
 Y_j=(sA/\sqrt N)e_j(\delta,g,Y_{<j})
$$
with coordinatewise evaluation. First replace the clipped terminal
function by a bounded globally Lipschitz odd function of the same
continuous arguments for each bit value, still supported on the
active bit. For instance multiply by a continuous piecewise linear
radial cutoff equal to one on a large ball and zero outside twice
that ball. Then replace the polynomial updates by such cutoffs,
in **reverse** chronological order. At each change the input to
the modified rule is still its original history. At that history
the change in mean square per coordinate tends uniformly to zero
as the cutoff increases, by the higher moment bounds. All later
rules now have fixed finite Lipschitz constants. In the norm
$(\mathbb E\|V\|_2^2/N)^{1/2}$, a change of size $b$ in an update
changes its outgoing field by at most $Db$ and the final output by
at most a fixed multiple of $b$, by recursion. Choose the errors
successively small enough that the final normalized score loss is
below $\gamma p^{3/2}/2$. This follows by factoring the quadratic
difference and using $\|X\|_2\le\sqrt N$ for both terminal outputs.

For every fixed mask and orientation the resulting map from the
independent Gaussian vector $g$ to $X$ is globally Lipschitz in
Euclidean norm with constant independent of $N$, by the same recursion.
It is odd, so its conditional mean is zero. The Gaussian variance
bound on each linear combination of $X$ proves the second part of
(2) with $L$ the squared Lipschitz constant. For example, apply the
[integration by parts proof](NOTE_2026-12-15_ITERATED_LOWER_TAIL.md)
to Gaussian smoothings of the linear combination, which preserve the
Lipschitz bound, and pass to the limit in mean square.

## 3. Passing to the bad event

First work at fixed $D$. If (1) fails, take a sequence with
$k/N\to p$, $N\to\infty$, edit budget $o(k^2)$ and success probability
$\exp(-o(k))$. Indeed one can take successively $\eta=c=1/j$.
Draw $S$ conditionally on success and choose a witnessing $B$ there.
The relative entropy of $S$ from the Bernoulli mask of density $p$
is $o(N)$ because the binomial mass at $k$ is at least
$\exp[-N\operatorname{kl}(k/N\Vert p)]/(N+1)$.
Couple $S$ to an ordinary Bernoulli mask $T$ with
$\mathbb E|S\triangle T|=o(N)$, using the conditional probabilities
as in [the sparse comparison](NOTE_2026-12-21_SPARSE_EDITS.md#4-exponential-probability-and-the-host-assumption).

Generate a fresh $s,X$ from (2) given $T$ only and set $Y=\mathbf1_S X$,
with coordinatewise multiplication. Since $\mathbb E\|X-Y\|_2^2=o(N)$,
the expected change in host score is $o(N^{3/2})$ by the operator bound.
Conditional on $T,S,B,s$ the second moment matrix of $Y$ has operator
norm at most $L$ by compression, and thus Frobenius norm at most
$L\sqrt N$. Cauchy–Schwarz with
$\|B-A[S]\|_F=\sqrt{8d_E(B,A[S])}=o(N)$ gives
$$
 z k^{3/2}\ge\mathbb E\Phi(B)\ge\mathbb E sQ_B(Y|_S)
                \ge(F-\gamma)(pN)^{3/2}-o(N^{3/2}).
$$
The middle inequality uses independent sign rounding at the specified
means. Choose $\gamma<F-z$ for a contradiction.

To remove the operator hypothesis choose $\xi>0$ small with
$z/(1-2\xi)^{3/2}<F$, increasing $z$ above zero if necessary.
Use the diagonal majorizer to keep a deterministic set $G$ of exactly
$\lfloor(1-\xi)N\rfloor$ vertices with
$\|A[G]\|_{\rm op}=O_{C,\xi}(\sqrt N)$ by taking the smallest prices.
In the above coupling, the count of $T\cap G$ is
$p|G|+o(N)$ in probability. Hence $l=|S\cap G|$ is also
$p|G|+o(N)$ in probability under the conditional law. Choose a sequence
of values $l$ with $l/|G|\to p$, $l\ge(1-2\xi)k$ and conditional
probability at least $1/(2(N+1))$, by pigeonholing inside shrinking
relative windows of probability at least $1/2$. Under the **original**
uniform law the event of success and this count has probability
$\exp(-o(N))$. Given just this count the intersection is uniform in
$G$. The edited witness restricts to it at cost $o(l^2)$ and with score
at most $z k^{3/2}$, since fair extension gives restriction monotonicity.
This contradicts the bounded-operator case on $G$ with the larger
threshold. Thus (1) holds.

## 4. Selection or changes to the edges

Let a policy start from the host $A$, delete vertices down to size
$k$, and edit surviving edges in between. Let $S$ consist of the
surviving original labels. For each intermediate order $m$ let $p_m$
be the conditional distribution of the next deletion on those original
labels, given the entire history to that point. Put
$$
 I=\sum_{m=k+1}^N\mathbb E D(p_m\Vert \mathrm{Unif}_m),
 \qquad R=\text{total number of edge reversals paid for}.
$$
A switching, permutation or global negation is free since these commute
with taking corresponding restrictions and preserve edge distance
when applied to both boards. Carry the original labels through all
permutations and undo the accumulated symmetries at the end.
The terminal distance to $A[S]$ is then at most $R$. Hidden randomness
is allowed, using the conditional probabilities before each fresh draw.

The relative entropy of the terminal set from uniform is at most $I$.
Indeed reveal only the original labels deleted in order, apply the
chain rule, and use convexity when forgetting the rest of the history.
The terminal set is a function of that ordered list. If $u$ is the
probability the terminal score is at most $zk^{3/2}$, then
$$
 \boxed{\quad u\le\frac{I+\log 2}{ck}+\Pr\{R>\eta k^2\}
              \le\frac{I+\log 2}{ck}+\frac{\mathbb E R}{\eta k^2}.
 \quad}                                                            \tag{3}
$$
In fact the event of a low score and cheap repairs implies membership
in the event of (1). Coarsening the entropy to that event proves
the claim by the binary entropy bound. Under uniform deletions the
probability of a low score and cheap repairs is directly at most
$e^{-ck}$. This proves the opening theorem by the
[all-orders upper bound](../CORE.md) on the limsup.

For a consequence stated entirely on adjacent orders, let $\mathcal M_m$
be the set of all order-$m$ minimizers, and let $d_*$ allow the free
symmetries above. Define
$$
 b_m=\max_{A\in\mathcal M_m}\frac1m\sum_i
     \min_{B\in\mathcal M_{m-1}}d_*(A^{-i},B).
$$
Use a cheapest repair to some minimizer at each step. Its conditional
expected cost is at most $b_m$. Thus
$$
 \sum_{m=n+1}^{2n} b_m\ge\eta n^2(1-e^{-cn}).                      \tag{4}
$$
In particular a uniform $o(m)$ bound for these costs is impossible.
This conclusion permits the optimizing board to depend on the order
and on the deletion. It leaves open a deliberately biased choice of
one vertex, a policy that makes sufficiently many changes, and the
possibility that a high repair cost coexists with a small difference
in the optimal values. No comparison of the required sign for those
values follows from (4).
