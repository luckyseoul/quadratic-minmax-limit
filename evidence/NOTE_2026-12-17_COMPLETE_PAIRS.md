# Coordinated edits can pay at the deletion scale on complete signings

17 December 2026. Analytic draft for independent review.

For **every fixed** $\alpha>0$ and all sufficiently large odd $n$
there is a complete signing $A$ of order $n$ with
$\Phi(A)=O_\alpha(n^{3/2})$ and a set of edges incident to
a single vertex with the following properties at $T=\alpha\sqrt n$.

* Each **individual** reversal in the set strictly increases
  $U_A(T)=T\log\mathbb E_{\mathrm{fair}}\exp(sQ_A(x)/T)$, with
  $s,x_i$ independent signs. Thus the single-edge bound (1)
  of the [coordinated edit comparison](NOTE_2026-12-17_COORDINATED_EDITS.md)
  using just those edges gives zero.
* The **pair** bound (1) there, using just the same edges, gives
  a saving at least $c_\alpha\sqrt n$ with $c_\alpha>0$. In
  particular a simultaneous reversal on some subset of these
  edges gives at least this saving.

Every edge has magnitude one. The construction makes no claim
of local minimality outside the tested set, or of near-optimality
for the original problem. The pairs of edits used here are
disjoint in edges and share a vertex.

## 1. A complete signing with two kinds of interaction

Take $m=(n-1)/2$ pairs of vertices and a single vertex with
spin $J$. For each pair write
$$
     u_i=(x_{i,1}+x_{i,2})/2,\qquad
     v_i=(x_{i,1}-x_{i,2})/2 .
$$
Exactly one of $u_i,v_i$ is nonzero. Call the pair active if
$u_i\ne0$. Partition the $m$ indices into large blocks of size
$B=\lceil M\sqrt n\rceil$, with a final block possibly smaller,
where $M$ is a sufficiently large constant depending on $\alpha$.
Split each block into groups of size at most
$k=\lfloor T/32\rfloor$, filling each group before starting
another. Use
$$
 \begin{aligned}
 Q_A ={}& 2J\sum_i u_i-\sum_i x_{i,1}x_{i,2}\\
  &+4\sum_{i<j \text{ in same group}}u_i u_j
  +4\sum_{\substack{i<j\text{ in same block}\\
                         \text{different groups}}} v_i v_j
  +4\sum_{i<j \text{ in different blocks}} a_{ij}v_i v_j .          \tag{1}
 \end{aligned}
$$
Indeed $4u_i u_j$ and $4v_i v_j$ each fill all four edges between
two pairs with unit signs. Choose the signs $a_{ij}$ so that the
absolute value of the last sum including the four is at most
$10n^{3/2}$ for every $v$. Independent fair signs work with
positive probability. At one $v$ the sum of squared coefficients
is at most $16\binom m2\le2n^2$, so the exponential moment bound
$\cosh t\le e^{t^2/2}$ and a union bound over $3^m$ vectors suffice.
The remaining terms are bounded by $3m+2Bm$, giving the cap.

For later use define $H_i$ as the field on $v_i$ from all
other $v$ variables, including the factor four. For each fixed
$v$, $\sum_i |H_i|\le C_M n^{3/2}$, by maximizing the bilinear
form over a second sign vector. Indeed polarization bounds this
maximum by four times the maximum absolute quadratic score on
the $v$ cube, by extending to $[-1,1]^m$ using independent signs.

## 2. Dominance of one orientation and many inactive sites

We can require $s=+$ and at most $m/20$ active pairs except on
an event of probability $\exp(-\Omega_\alpha(n))$ under the
Gibbs law $\mu$. Here and below $M$ is fixed after $\alpha$.
The contribution of the terms within blocks in (1) is
$$
      2\sum_b V_b^2+
                2\sum_g (U_g^2-V_g^2) - 2\sum_i u_i^2 ,
$$
where capital letters are sums of corresponding lower-case
coordinates and the indices denote blocks and groups. Thus the
whole score differs from $2\sum_b V_b^2$ by at most
$R=(11+\alpha)n^{3/2}$ for large $n$, using
$\sum_g |U_g^2-V_g^2|\le km$. The score at $v_i=1$ is at least
$2B(m-B)-R$. For $s=-$ the signed score is at most $R$.
For $s=+$ with at least $m/20$ active pairs the signed score is
at most $2B(19m/20)+R$ since $V_b^2\le B\sum_{i\in b}|v_i|$.
Taking, for instance, $M=2000(1+\alpha)$ leaves a deficit above
$3\alpha n^{3/2}$ in both cases for large $n$. The number of
signed spins is $2^{n+1}$, proving the claim.

Let $I=\{i:u_i\ne0\}$ and choose the deterministic index set
$D=\{i:\mu(i\in I)\le1/4\}$. By the last estimate $|D|\ge3m/4$
eventually. There are also many active indices **inside** $D$
with high probability. In fact for every $v$, at most $m/8$
indices have $|H_i|>L\sqrt n$ for some constant $L=L_M$ by §1.
Condition on all spins except the two at $i$, including $s,J$.
The two active choices have total weight proportional to
$$
     2e^{-s/T}\cosh((2J+4\sum_{j\in g(i),j\ne i} u_j)/T)
$$
and the inactive choices to $2e^{s/T}\cosh(H_i/T)$. Thus the
conditional probability of activity is at least some $p_\alpha>0$
whenever $|H_i|\le L\sqrt n$, uniformly in the other spins.

Conditional on the spins outside any one group $g$, every $H_i$
for $i\in g$ is known, since there is no $v$ interaction within
a group. Among indices in $D\cap g$ with $|H_i|\le L\sqrt n$,
the activity indicators therefore dominate independent Bernoulli
variables of parameter $p_\alpha$. Reveal the pairs in sequence
and average the conditional bound given all other pairs to see
this. There are at most $m/k+\lceil m/B\rceil$ groups, at most
$2m/k$ for large $n$. Groups with fewer than $k/8$ such indices
contain fewer than $m/4$ of them in total. Hence at least $m/(4k)$
groups contain at least $k/8$ such indices. By a binomial lower
tail bound and a union bound, except on an event of probability
$\exp(-\Omega_\alpha(\sqrt n))$, each of these groups has at
least $p_\alpha k/16$ active indices in $D$. This conditioning
and union bound use no independence across groups.

## 3. The response in an active group

Condition on $s=+$, on $J$ and the vector $v$, so that $I$ is
known. Within each group $g$ the active spins $\sigma_i=Ju_i$
are independent of the other groups and have all mutual
couplings $4/T$. Their common field is $h=2/T$. For a group of
size $r=|g\cap I|$ the same law with individual fields
$0\le h_i\le h$ has
$$
 \tanh h_i+\frac{1}{2T}\sum_{j\ne i} h_j
      \le \mathbb E\sigma_i\le \frac{8h}7                          \tag{2}
$$
for large $n$.

For the upper bound introduce a ghost spin at index zero and
replace each field by a coupling to the ghost. Global reversal
makes the original mean equal to the new correlation with the
ghost. Expand each exponential into a cosh times
$1+\sigma_i\sigma_j\tanh b_{ij}$ for its coupling $b_{ij}$.
The denominator sums nonnegative products of edge weights
$\tanh b_{ij}$ over graphs with even degrees. The numerator
has odd degrees just at $i$ and the ghost. Removing a
simple path between them leaves an even graph. Thus the ratio
is at most the sum of the products along all simple paths.
This is at most $h\sum_{l\ge0}(4r/T)^l\le8h/7$.

For the lower bound, removing couplings between sites other
than $i$ only decreases the mean. Here is a verification.
For independent copies $\sigma,\sigma'$ the derivative of the
mean in coupling $b_{jk}$ is
$\tfrac12\mathbb E(\sigma_i-\sigma_i')(\sigma_j\sigma_k-\sigma'_j\sigma'_k)$.
Condition on the sites where the copies disagree. On agreement
and disagreement sites separately the first spins have independent
ferromagnetic laws with doubled couplings, with doubled fields
on agreement sites and zero fields on disagreement sites. This
follows by multiplying the original weights. The integrand is
zero or twice a monomial after the factor $1/2$, with nonnegative
conditional expectation by the same expansion as above.

On the remaining star the exact mean at its center is
$$
  \tanh\left(h_i+\sum_{j\ne i}
                 \operatorname{arctanh}(\tanh(4/T)\tanh h_j)\right)
$$
by summing the leaves. For large $T$ the argument tends to
zero uniformly since $r\le T/32$ and $h_j\le2/T$. Thus the
derivative of $\tanh$ on this interval is at least $1/2$.
Using $\tanh(4/T)\ge 2/T$ and $\tanh h_j\ge h_j/2$
proves (2).

The tested edges are the two edges to $J$ at each $i\in D$.
The sign of their contribution is $Y=sJ(u_i\pm v_i)$.
Negating all $v$ leaves (1) unchanged, so the $v_i$ term has
mean zero. By (2) and §2,
$$
       \mathbb E_\mu Y\le \tfrac14\frac{16}{7T}
                    +e^{-\Omega_\alpha(n)}
                        <\tanh(1/T).
$$
Thus every tested single flip strictly increases the pressure by
the [individual criterion](NOTE_2026-12-17_COORDINATED_EDITS.md#4-the-unsigned-term-and-the-comparison-after-deletion).
The single-edge version of (1) in that note gives zero on this
set of edges by taking the minimizing law to be $\mu$.

## 4. The gain from coordinated reversals

For each $i\in D$ take as one move the simultaneous reversal of
its two tested edges. Put $q_i=\exp(-4sJu_i/T)-1$ and give all
these moves the same small fixed weight $\theta\in(0,1/8)$.
As these pairs of edges are disjoint, (1) of the coordinated
edit note gives a saving at least
$$
                  -T\log\mathbb E_\mu e^{\theta\sum_{i\in D}q_i}.    \tag{3}
$$
Indeed evaluate its inner maximum at these weights and then
minimize by the Gibbs formula.

For $s=+$ and given $J,v$, only the active sites contribute.
In a group $g$ let $D'=D\cap I\cap g$, $d=|D'|$. Taking the
logarithm of the moment for the group adds $d\theta(\cosh(2h)-1)$
and reduces the field at $D'$ by $z=\theta\sinh(2h)$ in the
log partition function. For large $T$ we have $z\le h/2$.
Integrate the lower bound in (2) for the means on $D'$ as the
field decreases. The group log moment is at most
$$
  d\left[\theta(\cosh(2h)-1)-z\tanh h+
                       z^2/2-\frac{zh}{4T}(d-1)\right]
       = \frac{dz^2}2-\frac{zh}{4T}d(d-1).
$$
Here $\tanh(h-a)\ge\tanh h-a$, and
$\sinh(2h)\tanh h=\cosh(2h)-1$. Summing yields an upper bound
$C_\alpha\theta^2$ valid for **all** activity patterns when
$s=+$. Furthermore on the high probability event of §2 we have
$$
       \sum_g d(d-1)\ge c'_\alpha nT
$$
by counting just the $m/(4k)$ groups with $d\ge p_\alpha k/16$.
Thus on that event the sum of the group log moments is at most
$C_\alpha\theta^2-c''_\alpha\theta$ with $c''_\alpha>0$, since
$z\ge2h\theta$. Fix $\theta$ small enough that this is strictly
negative. On $s=-$ the exponent of the moment in (3) is bounded
by $O_\alpha(\sqrt n)$, absorbed by the probability estimate in
§2. Averaging over $J,v,s$ makes the moment bounded away from
one on the low side. Equation (3) proves the assertion.

This example distinguishes the two tests on a **specified set**
of edges. It provides no comparison with arbitrary individual
flips outside that set or with an optimal signing at order $n$.
