# A symmetric orthogonal construction forces energy beyond small row masks

29 December 2026. Analytic draft for independent review.

Here is an alternative to the [interval construction](NOTE_2026-12-29_INTERVAL_SHUFFLES.md).
This time the normalized operator norm tends to one, so the
[conversion from width one to arbitrary width](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#5-a-bound-uniform-in-the-number-of-arguments)
has no asymptotic spectral overhead. We prove a necessary condition
for saturation at **any** allocation width. It concerns the full
signing with all edges present. There is no claim here that the
condition is impossible.

## 1. The construction and the test

Let $q-1$ be a prime congruent to $1\bmod4$. Take $q$ sites and
two layers at each site. A site in one layer contains $q$ physical
vertices, so $N=2q^2$. At site $i$ in layer $l$ choose an orthogonal
matrix $U_{il}$ obtained by arbitrary signed row and column
permutations of the normalized conference matrix of order $q$
from [December 12](NOTE_2026-12-12_STRICT_UPPER.md#2-nearly-flat-entries-and-a-small-corner).
Allow all choices independently. Define the orthogonal change of
variables $U$ by applying these matrices separately. On $x/\sqrt q$
write the result as two real matrices $g=(D,E)$ whose rows are the
transformed vectors at the sites. Define
$$
 T(D,E)=\left((D^T+E^T)/\sqrt2,(D^T-E^T)/\sqrt2\right).
$$
Transposition and the normalized sum and difference are commuting
symmetric involutions. The product $T$ is also one.

Let $V_{il}$ replace each entry of $U_{il}$ by its sign divided by
$\sqrt q$, choosing either sign at a zero. Then
$\|V-U\|_{\rm op}\le1-\sqrt{1-1/q}+1/\sqrt q$ by the one zero
per row and column. Each entry of $V^T T V$ has magnitude
$1/\sqrt N$. Indeed connecting site $i$ to site $j$ always uses
coordinate $j$ at $i$ and coordinate $i$ at $j$, with a layer
coefficient of magnitude $1/\sqrt2$. There is a single product,
also when $i=j$. Multiply by $\sqrt N$ and set the diagonal to zero
to get the complete symmetric signing $A$. In particular
$$
 \|A/\sqrt N-U^T T U\|_{\rm op}\le 6/\sqrt q .                       \tag{1}
$$
This construction does not require a search over signings.

For each row of both $D,E$ keep any at most $k$ entries, possibly
a different choice in each row. Denote the total squared norm
outside this mask by $R_k(g)$, using the specified mask. All array
norms below are Euclidean.

**Claim.** For all sufficiently large $q$, $k\le q^{1/8}/100$,
all ternary $x\in\{0,\pm1\}^N$ and $\sigma=\pm1$,
$$
  \|g\| \le 40\|Tg-\sigma g\|+10^5\sqrt{R_k(g)} .                    \tag{2}
$$
For instance, any sequence of nonzero ternary plays with
$\sigma x^TAx/(\sqrt N\|x\|^2)\to1$ must have
$\liminf R_k(g)/\|g\|^2\ge10^{-10}$. In §4 we give the corresponding
necessary condition for a fractional allocation, including widths
growing arbitrarily fast. The constants are conservative.

The two layers matter. Transposition alone fixes a matrix supported
on one diagonal position, and a single signed conference row realizes
that position up to vanishing error. At two sites the two opposite
positions of a single connection work as well. With $T$ as above,
a match requires $E\simeq\sigma\sqrt2\,D^T-D$. We will see the
obstruction on entries that can be rounded to half-integers.

## 2. A uniform estimate for one row mask

At one site and layer take a ternary input $x_0$ of length $q$ and
a restriction $a$ of $U_{il}x_0/\sqrt q$ to at most $k$ entries,
zero elsewhere. Write $r=\|U_{il}x_0/\sqrt q-a\|^2$ and
$A_0=\|x_0\|^2/q\le1$. Thus $\|a\|^2\le A_0$. We will prove
$$
 \sum_j \operatorname{dist}(a_j,\tfrac12\mathbb Z)^2
                        \le 2\cdot10^6(r+4A_0/q).                 \tag{3}
$$
In particular the small error scales with the input energy.

Let $Z=\sum_j a_j\varepsilon_j$, and consider both independent
fair signs (expectation $\mathbb E$) and a uniform column of
$\sqrt q\,V_{il}$ (expectation $\mathbb E_c$). With the latter
column also take $X$ to be the original spin at its index. Then
$$
         \mathbb E_c (Z-X)^2
          =\|V_{il}^Ta-x_0/\sqrt q\|^2\le 2r+8 A_0/q.              \tag{4}
$$

For any multilinear sign polynomial $F$ of degree at most four
in these $k$ arguments, containing only odd or only even degrees,
$$
        \tfrac34\mathbb E F^2\le \mathbb E_c F^2
                                \le \tfrac54\mathbb E F^2.         \tag{5}
$$
Indeed all distinct monomials in $F$ have products with between
two and eight distinct factors, an even number. Column sign changes
therefore cancel. On finite columns off the zeros the product is
a constant sign times a quadratic character of a product of distinct
linear factors. At most one border row occurs and at least one
finite row remains. The [distinct-root estimate](NOTE_2026-12-12_PALEY_SATURATION.md#12-simultaneous-choice-of-quadratic-class)
bounds the sum by $7\sqrt{q-1}$ before filling, with at most eight
zero changes and one border column. For large $q$ the off-diagonal
Gram entries have absolute value at most $10/\sqrt q$. There are
at most $5k^4$ monomials for $k\ge1$. The row sum error is at most
$50k^4/\sqrt q<1/4$. The case $k=0$ is immediate. This comparison
does not assume independence of the entire row list.

Put $P=Z^3-Z$ on the sign cube. It is an odd multilinear polynomial
of degree at most three after reducing squares. Under fair signs
$$
                   \mathbb E (ZP)^2\le14\,\mathbb E P^2.           \tag{6}
$$
For detail, multiplication by $Z$ adds or removes one variable
in a squarefree monomial. From degree $j$ to degree $j+1$ the
operator norm on coefficient lists is at most $\sqrt{j+1}\|a\|$,
by Cauchy–Schwarz on the $j+1$ contributions to each destination,
then summing their squares. The lowering part is the transpose of
the corresponding raising part. Distinct input degrees have distinct
output degrees for each part separately. Thus on degrees through
three the sum has norm at most $2+\sqrt3<\sqrt{14}$.

Apply (5) to $P$ and $ZP$. Under the column law the contribution to
$\mathbb E_c P^2$ from $|Z|>8$ is at most
$(5/4)(14/64)\mathbb E P^2$. The part with $|Z|\le8$ therefore
contributes at least $0.4\mathbb E P^2$. Since $X^3=X$, there
$|P|\le73|Z-X|$, so
$$
                  \mathbb E P^2\le 14000\,\mathbb E_c(Z-X)^2.      \tag{7}
$$

Under fair signs put $d=\sum_j\operatorname{dist}(a_j,\tfrac12\mathbb Z)^2
\le\|a\|^2\le1$. Then
$$
 1-\mathbb E\cos(2\pi Z)
    \ge 1-\prod_j|\cos(2\pi a_j)|
    \ge1-e^{-8d}\ge d/2.                                         \tag{8}
$$
Indeed $1-\cos(2\pi u)\ge8u^2$ on $[0,1/4]$, using the distance
to the nearest half-integer. On the other hand
$\operatorname{dist}(z,\mathbb Z)\le (4/3)|z^3-z|$ for real $z$.
For $|z|\le1/2$ use the root zero, and for $|z|\ge1/2$ use the
nearer of $\pm1$. Thus the left side of (8) is at most
$(32\pi^2/9)\mathbb E P^2$. Equations (4), (7) and (8) give (3),
since $2(32\pi^2/9)14000\cdot 2<2\cdot10^6$.

## 3. The two-layer obstruction

Round retained entries to their nearest half-integers and set the
rest to zero. The result $h$ has all entries in
$\{0,\pm1/2,\pm1\}$ since every input row has mean square at most
one. The rowwise bounds (3) give
$$
 \|g-h\|\le1415\sqrt{R_k(g)}+2829\,\|g\|/\sqrt q.
$$
At a nonzero position of $h$, the target $\sigma h$ has magnitude
$1/2$ or $1$, whereas $Th$ takes values in $(2\sqrt2)^{-1}\mathbb Z$.
The nearest multiples at these two magnitudes are $1/(2\sqrt2)$
and $3/(2\sqrt2)$ respectively. Both distances exceed $0.06$ times
the target magnitude. It follows that
$$
 \begin{aligned}
 0.06\|h\|&\le \|Th-\sigma h\|
                  \le\|Tg-\sigma g\|+2\|g-h\|,\\
 \|g\|&\le(50/3)\|Tg-\sigma g\|+(103/3)\|g-h\|.
 \end{aligned}
$$
Absorb the $1/\sqrt q$ term on the left at cost at most a factor
two for sufficiently large $q$. This proves (2). By (1) the
squared distance divided by $\|g\|^2$ is
$2(1-\sigma x^TAx/(\sqrt N\|x\|^2))+O(q^{-1/2})$ for $x\ne0$.

## 4. Arbitrary widths and an explicit remaining test

Suppose some allocations in one orientation on these boards have
scores $(1-o(1))N^{3/2}/2$ as $q\to\infty$. The orientation and
the width can vary. Write $\int$ for summation with the packet
weights. For every actual packet $x$, use $g=Ux/\sqrt q$ with its
own arbitrary row masks. Then
$$
          \liminf_{q\to\infty}\frac qN\int R_k(g)\ge 10^{-10}.      \tag{9}
$$
Indeed, by Parseval and (1), $N^{-1}\int\|x\|^2=1-o(1)$, and by
the identity for an orthogonal involution,
$$
                 \frac qN\int\|Tg-\sigma g\|^2=o(1).
$$
Round $x$ entrywise to its nearest ternary vector $z$. For the
coefficients supplied by every Boolean function the
[first-level bound (6)](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#5-a-bound-uniform-in-the-number-of-arguments)
charges this squared change at most 15 times the unused squared
budget. Counts of magnitudes at each vertex suffice. Thus
$\int\|z-x\|^2=o(N)$. Apply (2) to $Uz/\sqrt q$ with the **same**
masks chosen on $g$ and use the triangle inequality in the
weighted array norm $(\frac qN\int\|\cdot\|^2)^{1/2}$. The
left side tends to one. Replacing the rounded array by $g$ on the
right costs $o(1)$ because the two operators have norms at most
two and one. This proves (9).

**What would suffice next.** If for some choice of the local bases
one could bound the relative distance $\|Tg-\sigma g\|/\|g\|$
away from zero for all ternary inputs with
$R_k(g)\ge 10^{-11}\|g\|^2$ for the best mask, both signs, (2) would
cover the other inputs. By (1) this would give a width-one gap
relative to the spectral norm. The first-level conversion would
then give a gap for $W_*$ and restriction would give it at all
large orders. The uniform distance on this remaining range is
unproved. Proving it only for Boolean inputs would give a different
comparison. Neither conclusion by itself compares the actual
liminf and limsup.
