# A strict asymptotic upper bound for quadratic sign minimax

**Research draft, 12 December 2026. Independent review pending.**
The argument below refutes asymptotic Paley optimality E(1), subject to review.
The original MathOverflow convergence problem remains **OPEN**.

## Statement and plan

For a symmetric zero-diagonal signing $A$ of order $n$, put
$\Phi(A)=\tfrac12\max_{x\in\{\pm1\}^n}|x^TAx|$ and
$\alpha_n=n^{-3/2}\min_A\Phi(A)$.

**Theorem.** There is an absolute $c>0$ such that
$$
                      \limsup_n\alpha_n\le\tfrac12-c.
$$

Here $m_n=\min_A\Phi(A)$. In particular for $n=p^2+1$ with $p$
an odd prime, $\Phi(C_n)-m_n\ge (c-o(1))n^{3/2}$ for the Paley matrix
$C_n$. This contradicts both the $o(n^{3/2})$ gap in Theorem E(1)
and the stronger historical bound $\Phi(C_n)-m_n\le 2$.

The proof is nonquantitative. First we separate two copies of the
ternary cube by an orthogonal transformation. The transformation uses a
fixed number of random signed permutations and normalized sums and
differences, followed by large conference matrices. Its entries can be
rounded to signs at negligible operator cost after scaling. A third,
smaller group of paired vertices converts the separation into a strict
saving for symmetric signings. It prevents escape into two independent
diagonal blocks.

The comparison with Paley needs only its exact Boolean eigenvectors at
square orders. Section 4 recalls the [existing calculation](PROOF_rho_eq_1.md). The argument is
independent of the December proof of E(2).

The [November matching note](https://github.com/luckyseoul/quadratic-minmax-limit/blob/25cc75f7288a410c40b35106ec6426061a0b661b/evidence/NOTE_2026-11-15_RANDOM_MATCHING_CRYSTALS.md)
counts exact matches at finite orders and shows that a two-group
construction can retain its diagonal maximizers. Here the shuffle acts
on a full node before splitting. Two probability bounds for the same
empirical tree control near matches, including partial supports.
Section 3 uses the third group to address the diagonal obstruction.

## 1. Orthogonal separation of ternary vectors

Write $\mathcal T=\{-1,0,1\}$. Fix integers $k\ge1$, $m\ge1$ and
$L=2^k m$. On a vector of length $L$ perform the following operations
on a binary tree of depth $k$.

1. At each internal node of length $2s$, apply a uniform random
   permutation of **all $2s$ coordinates** and independent fair signs.
   Split the result into two length-$s$ vectors $X,Y$. Send
   $U=(X+Y)/\sqrt2$ and $V=(X-Y)/\sqrt2$ to the two children.
2. At each leaf independently apply a fresh uniform signed permutation
   on its $m$ coordinates, followed by a prescribed real orthogonal matrix
   $W$ of order $m$. Different leaves may have different fixed matrices.

All random choices are independent. The resulting $L$ by $L$ map $Q$
is orthogonal. In particular, energy at any node equals the sum of the
energies at its descendant leaves.

**Separation lemma.** There are a fixed $k$, a number $\delta>0$ and
$m_0$ such that for every $m\ge m_0$ and every prescribed collection of
leaf matrices, some choice of the signed permutations has
$$
 \|Qx-y\|_2^2\ge\delta L
 \quad (x,y\in\mathcal T^L,\quad \|x\|_2^2+\|y\|_2^2\ge L/2).       \tag{1}
$$
Replacing $y$ by $-y$ gives the bound for the other sign with the
same $Q$. No numerical size of $k$ or $\delta$ is claimed.

### 1.1 Entropy at a split

Use natural logarithms. Write $D(R\Vert S)=\sum R\log(R/S)$
for relative entropy, with zero terms omitted. For a real random variable $Z$ of finite support
let $\overline P_Z$ be its law after multiplication by an independent
fair sign. Put $h(Z)=H(\overline P_Z)$, with $H$ Shannon entropy.
For a deterministic vector use the law of a uniform coordinate.
Thus the possible outputs of a uniform signed permutation of a
length-$s$ vector of given absolute histogram have equal probability and
number
$$
 \frac{s!}{\prod_a n_a!}\,2^{s-n_0}
       =\exp\{s h+O_D(\log(s+1))\},                               \tag{2}
$$
where $n_a$ counts absolute value $a$, and $D$ in the error term bounds
the alphabet size.

At a split use $X,Y$ also for the empirical joint law of the paired
input coordinates, and $U,V$ for their images. The symmetrized parent
law is $P=(\overline P_X+\overline P_Y)/2$. Write $h=H(P)$,
$h_1=h(U), h_2=h(V)$. Define
$$
 f=2h-H(X,Y),\qquad b=h_1+h_2-H(U,V).
$$
The invertible two-coordinate map preserves joint entropy. These
quantities are relative entropies
$$
 f=D(P_{XY}\Vert P\otimes P),\qquad
 b=D(P_{UV}\Vert\overline P_U\otimes\overline P_V).
$$
Indeed the cross entropy against the common symmetric input law is
$2H(P)$ by averaging both marginals. The output calculation uses each
symmetrized marginal separately. In particular $f,b\ge0$ and
$$
 (h_1+h_2)/2=h+(b-f)/2,\qquad h-f\le h_i\le h+b.                  \tag{3}
$$
For the lower bound, conditioning either output on $X$ or $Y$ shows
$h_i\ge H(X,Y)-\min(H(X),H(Y))$. The minimum is at most $h$ by
concavity and symmetrization. The sum identity gives the upper bound.

We need one fact about small costs, uniform in the finite alphabets.

**Claim.** Along any sequence of splits with bounded parent entropy
and $f+b\to0$, the parent nonzero probability $p=1-P(0)$ tends to zero.
Once $p$ is sufficiently small, $p\le 2(f+b)$.

*Proof.* By Pinsker's inequality the two joint laws approach their
respective product laws in total variation. Write $a,a_1,a_2$ for the
largest atoms of $P,\overline P_U,\overline P_V$. By passing to a
subsequence assume all three converge. Convolving independent variables
cannot increase either largest atom, and the inverse map is the same
sum and difference map. The marginal laws are themselves within $o(1)$
of their symmetrizations. Consequently
$$
 a_i\le a+o(1),\qquad a\le\min(a_1,a_2)+o(1).
$$
The common limit $\lambda$ is positive since $a\ge e^{-h}$.

In fact the sums of squared masses of all three laws tend to
$\lambda$. For the forward convolution, Cauchy–Schwarz bounds the mass
at any one sum by $\sum_z P(z)^2\le a$. The maximal output mass tends
to $\lambda$. For the reverse convolution use the geometric mean of
the two output sums of squares, each at most $a_i$. This proves the
assertion. For any of these laws $R$,
$\sum_z R(z)(\max R-R(z))\to0$. Atoms below $\lambda/2$ thus have
total mass tending to zero, and all remaining atoms have size
$\lambda+o(1)$. After a subsequence, each law has exactly
$\ell=1/\lambda$ such atoms.

The $\ell$ large input atoms have at least $2\ell-1$ distinct pair
sums, by ordering them and adding first the smallest and then the
largest. Each normalized sum has probability at least
$\lambda^2-o(1)$ in the first output law. Hence $2\ell-1\le\ell$.
With $\ell=1$, symmetry forces the large parent atom to be zero.
This holds on every convergent subsequence of the maxima.

For the quantitative assertion let $E$ denote the event that both
coordinates in a pair are nonzero. The actual probabilities of $E$
before and after the split sum to at least $p$, since a pair with just
one nonzero input has two nonzero outputs. The two product reference
probabilities are at most $p^2$ and $4p^2$, since the probability
of at least one nonzero input is at most $2p$. Use
$D(R\Vert S)\ge R(E)-\log(1+(e-1)S(E))$, obtained by tilting $S$ by
$\exp(\mathbf1_E)$ and using nonnegativity of relative entropy. Thus
$f+b\ge p-5(e-1)p^2$, as required. $\square$

### 1.2 Necessary finite-tree conditions

A tree of laws consists of a symmetric root law on $\mathcal T$ and
a joint law at every internal node with symmetrized average marginal
equal to its parent law. Its child laws are the two symmetrized output
marginals. At depth $j$ all values lie in
$2^{-j/2}\mathbf Z\cap[-2^{j/2},2^{j/2}]$. This alphabet has at most
$2^{j+1}+1$ points. Let $h_j$ denote the average entropy over depth
$j$, and put
$$
 F_k=\sum_{j<k}2^{-j-1}\sum_{|v|=j} f_v,\qquad
 B_k=\sum_{j<k}2^{-j-1}\sum_{|v|=j} b_v .
$$
Then $h_k=h_0+B_k-F_k$.

Suppose (1) fails as an existence statement. For every fixed $k$ there
are $m\to\infty$, prescribed leaf matrices, and $\varepsilon_m\to0$
such that **every** choice of permutations and signs admits an eligible
pair with $\|Qx-y\|_2\le\varepsilon_m\sqrt L$. We show there must then
be a tree of laws at this $k$ with
$$
 F_k\le h_0,\quad B_k\le\log3,\quad
 \mathbb E_{\rm root} Z^2\ge1/4,\quad
 \mathbb E_v Z^2\le1\ \text{at every node }v.                     \tag{4}
$$

For fixed $k$ there are only polynomially many empirical trees in $L$,
since each alphabet and the number of nodes are fixed. Fix one tree.
There are at most $\exp(Lh_0)$ possible $x$ of its root histogram.
At a node of length $2s$ the number of paired sequences of a given
joint type is at most $\exp(sH(X,Y))$. Divide by (2) with parent
length $2s$. The conditional probability of that type, given all
previous splits, is at most $\exp(-s f+O_k(\log L))$ when the parent
histogram is correct, and zero otherwise. Consequently the probability
that this tree occurs for any $x$ is at most
$$
                 \exp\{L(h_0-F_k)+O_k(\log L)\}.                  \tag{5}
$$

Conditional on the internal choices and a fixed $x$, the final signed
shuffles are uniform over a product of orbits of size
$\exp(Lh_k+O_k(\log L))$. For a fixed $y$, invert the orthogonal leaf
maps on $y$. At most $\exp(o_k(L))$ possible shuffled vectors lie
within $\varepsilon_m\sqrt L$ of that target. Indeed if one exists,
all are within twice that distance of it. Distinct coordinate values
are separated by at least $2^{-k/2}$, so at most
$4\cdot2^k\varepsilon_m^2 L=o(L)$ coordinates can differ. The alphabet
is fixed here. Counting these Hamming balls and taking a union over the
$3^L$ choices of $y$ gives a second bound for occurrence with a match,
$$
 \exp\{L(h_0-F_k+\log3-h_k)+o_k(L)\}
       =\exp\{L(\log3-B_k)+o_k(L)\}.                              \tag{6}
$$
Both (5) and (6) bound the same match event from above. Some tree
has match probability at least the reciprocal of the polynomial count.
Both exponent inequalities follow in the limit, by compactness of
the finite probability simplices and continuity of entropy.

The matching condition forces the two norms to differ by
$o(\sqrt L)$, so the combined support bound gives the root moment
in (4). At each node of length $s'$ the norm equals the norm of the
corresponding output subvector. This is at most
$\sqrt{s'}+\varepsilon_m\sqrt L$. Since $s'\ge 2^{-k}L$ with $k$
fixed, its mean square is at most $1+o_k(1)$. This proves (4).

### 1.3 There is no infinite tree satisfying these budgets

If (4) holds at every finite depth, diagonal subsequence extraction
produces an infinite tree satisfying (4) at every truncation. All
conditions on a fixed prefix are closed and the costs are nonnegative.

Choose a fair infinite path through this tree. Denote by $H_j,p_j,f_j,b_j$
the entropy, nonzero probability and costs at the visited node of depth
$j$. The expected sum of $f_j+b_j$ is at most $4\log3$ by (4). Hence
almost surely the sum is finite. By (3), $H_j$ converges and is bounded
by the integrable variable $\log3+\sum_j(f_j+b_j)$. The claim in §1.1
now gives $\sum_j p_j<\infty$ on almost every path. Since
$$
 H_j\le H_{\rm bin}(p_j)+p_j(j+1)\log2,
$$
where $H_{\rm bin}$ is binary entropy, the limit must be zero. A
positive limit would require $p_j\ge c'/j$ eventually on that path.
Dominated convergence gives $h_j=\mathbb E H_j\to0$.

But $h_j=h_0-F_j+B_j\ge B_j$. Thus every $b_v=0$. At each split the
two outputs are now exactly independent and symmetric. If $a_v$ is
the largest absolute value in the support of the law at node $v$ and
$v_1,v_2$ are its children, inversion of the split gives
$$
                 a_v=(a_{v_1}+a_{v_2})/\sqrt2.                    \tag{7}
$$
The upper bound is the triangle inequality. For equality the two
positive extreme values occur together with positive probability,
allowing zero for a degenerate child. Both inverse coordinates enter
the symmetrized parent law.

Consequently the average of $a_v$ at depth $j$ equals $2^{-j/2}a_{\rm root}$.
Each node's second moment is at most $\min(1,a_v^2)\le a_v$, using
the nodewise bound in (4). Yet the average second moment is conserved
by each split and starts at least $1/4$. This contradicts (7) as
$j\to\infty$. This proves the separation lemma. $\square$

## 2. Nearly flat entries and a small corner

Fix $k,\delta$ from (1), write $K=2^k$ and take $m=q+1$ for primes
$q\equiv1\bmod4$. Use the same symmetric Paley conference matrix of
order $m$, divided by $\sqrt{m-1}$, at every leaf. Concretely, index
by $\mathbf F_q$ and a border point. Put $C_{ij}=\chi(i-j)$ on the
finite block, with $\chi$ the quadratic character extended by zero.
Use ones on the border and zero diagonal. This is symmetric since
$\chi(-1)=1$. We have $C^2=qI$ by the zero character sum and
$\sum_z\chi(z(z-1))=-1$. Indeed the number of solutions of
$w^2=z(z-1)$ is $q-1$ by factoring $(2z-1)^2-4w^2=1$.
The construction works over all odd prime powers congruent to one
modulo four. Choose the shuffles as in (1).

Each leaf coordinate before its final orthogonal map is a sum of $K$
distinct signed input coordinates divided by $\sqrt K$. Within one
leaf the $m$ supports partition all $L$ input positions. Indeed they
start as singletons, and in **each** child of a split the supports are
unions of disjoint pairs from the parent partition. Permuting and
signing coordinates preserves this property. No disjointness between
different leaves is used.

Therefore each row of $Q$ has $K$ zeros and all other entries equal
to $\pm1/\sqrt{L-K}$. Each column likewise has one zero per leaf.
Set $B$ equal to the signs on the nonzero entries, filling zeros with
$+1$. By the row and column sum bound the matrix of fillers has
operator norm at most $K$. Hence
$$
       \|B/\sqrt L-Q\|_{\rm op}
       \le 1-\sqrt{1-K/L}+K/\sqrt L=o(1).                         \tag{8}
$$
In particular, for $z,w\in\mathcal T^L$, $R=\|z\|^2+\|w\|^2$,
$$
 2|z^TBw|\le\sqrt L\big(R-\delta L\,\mathbf1_{\{R\ge L/2\}}\big)
                  +o(L^{3/2}).                                   \tag{9}
$$
Use $2|z^TQw|=R-\min_\pm\|Qw\pm z\|^2$ and (1). All errors are
uniform in the vectors.

**Bilinear consequence.** In the notation of [Dumitrescu, §5.3,
question 1](https://arxiv.org/pdf/2412.16994#page=12), let $F(n)$ be
the minimum, over all square sign matrices of order $n$, of the maximum
bilinear form on two sign vectors. Taking $R=2L$ in (9) gives
$F(L)/L^{3/2}\le1-\delta/2+o(1)$. The prime number theorem in the fixed
progression $1\bmod4$ gives consecutive $L$ ratios tending to one.
For a restriction to fewer rows and columns, average over independent
signs at the deleted indices. The retained form is the average of the
larger one, so $F$ is nondecreasing. Thus $\limsup F(n)/n^{3/2}\le1-\delta/2$.
This rules out the proposed asymptotic lower bound with coefficient one.
The symmetric argument below needs (9) on partial supports as well.

**Selecting one small corner.** Fix an integer $h\ge 10$, put
$r=\lfloor L/h\rfloor$ and assume $r>0$. Pick any $r$ columns of $Q$.
Their $L$ rows, written as column vectors $u_i$ in dimension $r$,
satisfy $\sum_i u_i u_i^T=I_r$. We show directly that some $r$ of the
rows form a matrix of operator norm at most $2\sqrt{r/(L-r)}$.

Use a rank-one barrier argument. Put $\Delta=2/(L-r)$. After $j$ rows
have been selected let $M$ be the sum of their outer products and
$\beta=(r+j)\Delta$. Maintain
$$
 M\prec\beta I,\qquad
 \operatorname{tr}(\beta I-M)^{-1}\le 1/\Delta.
$$
Initially this holds with equality in the trace bound. For $j<r$ put
$G=((\beta+\Delta)I-M)^{-1}$ and
$D=\operatorname{tr}(\beta I-M)^{-1}-\operatorname{tr}G$.
On each eigenvalue the difference of reciprocals gives
$D\ge\Delta\operatorname{tr}(G^2)>0$. Summing over all $L$ rows gives
$$
 \sum_i \left(u_i^T G u_i+\frac{u_i^T G^2 u_i}{D}\right)
 =\operatorname{tr}G+\frac{\operatorname{tr}(G^2)}{D}
 \le 2/\Delta=L-r .
$$
There are more than $L-r$ unused rows, so some unused $u$ has summand
strictly below one. Thus $G^{-1}-uu^T$ is positive definite, and its
inverse has trace $\operatorname{tr}G+u^TG^2u/(1-u^TGu)$ by the
rank-one inverse formula. This is at most $\operatorname{tr}G+D$,
proving the induction. At $j=r$ we have $\beta=4r/(L-r)$, as needed
since $M$ is the Gram matrix of the selected submatrix.

Independently permute rows and columns to move this corner to the last
$r$ positions in each direction. The bound (9) is unchanged since
both ternary vectors range freely. By (8) the corresponding corner of
$B$ satisfies, for $t=r/L$,
$$
              \|B_{22}\|_{\rm op}\le (2\sqrt{t/(1-t)}+o(1))\sqrt L. \tag{10}
$$

## 3. Passing to a symmetric signing

Put $a=L-r$. Use three groups of $a,a,r$ **pairs** of vertices.
The order is $N=4a+2r$. Encode the signs on each pair by
$$
       (p,v)=((x_1+x_2)/2,(x_1-x_2)/2).
$$
The entries are ternary and exactly one is nonzero. Use vector names
$(p,v)$ on the first group, $(s,w)$ on the second, $(c,d)$ on the
third. In particular $\|c\|^2+\|d\|^2=r$. Partition $B$ at $a$ in
each direction, and define $z=(v,c)$ and $y=(w,d)$ by concatenation.

For each of the first two groups use a symmetric zero-diagonal
signing $S$ of order $a$ with $\|S\|_{\rm op}\le(1+o(1))\sqrt a$.
Take a principal submatrix of the next Paley conference matrix, using
the consecutive prime ratio just used. Likewise take
$T$ of order $2r$ with norm at most $(1+o(1))\sqrt{2r}$.

Here are the actual edges of $A$. Put $e_+=(1,1)^T,e_-=(1,-1)^T$.
For the indicated ordered pairs of groups the $2$ by $2$ block from
pair $i$ to pair $j$ is given in the table. Use the transpose in the
reverse direction.

| Groups | Block |
|---|---|
| Within 1 or within 2, distinct pairs | $S_{ij}e_+e_+^T$ |
| 1 to 2 | $(B_{11})_{ij}e_-e_-^T$ |
| 1 to 3 | $(B_{12})_{ij}e_-e_-^T$ |
| 3 to 2 | $(B_{21})_{ij}e_+e_-^T$ |

Inside every vertex pair in group 1 or group 2 use one positive edge. On all
$2r$ vertices of group 3 use $T$ directly. This assigns every
off-diagonal edge exactly once and the diagonal is zero.

Write $x_3$ for the original signs in group 3. Direct expansion gives
$$
 \tfrac14 x^TAx=p^TSp+s^TSs+2z^TBy-2c^TB_{22}d
                   +\tfrac14 x_3^TTx_3+E,\qquad |E|\le a,         \tag{11}
$$
where $E$ comes from the $2a$ single edges. In particular the corner
is subtracted because those interactions were replaced by $T$. Each
block in the table contributes the product of two doubled coordinates
in one direction, explaining the factor $1/4$.

Write $t=r/L$ and $u=(\|v\|^2+\|w\|^2)/L$. The total squared norm in
$p,s$ is $L(2-2t-u)$, and that in $z,y$ is $L(u+t)$. By (9)–(11),
using $2\|c\|\|d\|\le r$ and $t=1/h+o(1)$,
$$
 \frac{|x^TAx|}{4L^{3/2}}
 \le (2-2t-u)\sqrt{1-t}+u+t-\delta\mathbf1_{\{u+t\ge1/2\}}
       +3t^{3/2}+o(1).                                            \tag{12}
$$
Indeed the two costs are at most $(2/\sqrt{1-t}+o(1))t^{3/2}$ for the missing
corner and $(1/\sqrt2+o(1))t^{3/2}$ for the replacement. Their coefficients sum to
less than three in the limit since $t\le 1/10$. In this
normalization the target $N^{3/2}/(4L^{3/2})$ equals $2(1-t/2)^{3/2}$.
Before the saving and costs, the margin is at least
$$
 2(1-t/2)^{3/2}-(2-2t-u)\sqrt{1-t}-u-t
 \ \ge\ (1-u)t/2-t^2,                                            \tag{13}
$$
by the tangents at zero and $2-2t-u\ge0$.

Choose $h$ **after** (1), large enough that $\tau=1/h$ satisfies
$\tau+3\sqrt\tau\le1/8$ and $\tau\le\delta$. If $u+t<1/2$,
(13) leaves at least $t/4-t^2-3t^{3/2}\ge t/8$ before the $o(1)$.
If $u+t\ge1/2$, use $u\le2$ to leave at least
$\delta-t/2-t^2-3t^{3/2}\ge3t/8$. Thus for all large orders the
margin in (12) is at least $\tau/16$ uniformly over the cube. Since
$N\le4L$, this gives
$$
             \Phi(A)/N^{3/2}\le 1/2-\tau/64.                       \tag{14}
$$
In the two-group version $r=0$, the case $u=0$ has no such saving.
The third group gains order $t$ there at cost only $O(t^{3/2})$.

## 4. All orders and E(1)

Here $K,h$ are fixed. As $q$ runs through consecutive primes
$1\bmod4$, the orders $4K(q+1)-2\lfloor K(q+1)/h\rfloor$ have
successive ratios tending to one. Restrict the signing at the next
such order to any intervening order. Averaging over deleted signs
cannot increase the maximum on the restriction, and the normalization
factor tends uniformly to one. Thus (14) gives
$\limsup_n\alpha_n\le1/2-\tau/64$. $\square$

At $n=p^2+1$ for odd primes $p$, the reference value is exactly
$\Phi(C_n)=np/2$. To see this, partition $\mathbf F_{p^2}$ into
cosets of the subfield $\mathbf F_p$. Every nonzero subfield element
is a square in the extension, so a row sums to $p-1$ on its own coset.
The other coset sums are equal by multiplication of differences by
$\mathbf F_p^*$, which acts transitively on the nonzero cosets of
the one-dimensional quotient. Each such sum is $-1$ because the finite
row sum is zero. Assign constant signs to the cosets summing to one
across the $p$ cosets and take border sign $+1$. The resulting vector
has eigenvalue $p$, attaining the spectral bound. Hence
$$
 \liminf_{p\to\infty}
 \frac{\Phi(C_{p^2+1})-m_{p^2+1}}{(p^2+1)^{3/2}}\ge\tau/64>0.
$$
E(1) requires $\Phi(C_n)-m_n=o(n^{3/2})$ along Paley orders.
The positive lower bound contradicts E(1) even on the square orders.
In particular, for all sufficiently large such primes even the
historical gap-two inequality fails. This conclusion uses no residual
shell hypotheses and does not identify which step in a proposed proof
of that inequality must fail.

Combining with the separate [proof of E(2)](NOTE_2026-12-12_PALEY_SATURATION.md)
extends the same normalized gap to all admissible prime powers.
The argument leaves open whether $\liminf\alpha_n=\limsup\alpha_n$.
