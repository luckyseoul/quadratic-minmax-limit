# Why independent site arrays fail at full density

29 December 2026. Analytic draft for independent review.

Consider the [transversal construction](NOTE_2026-12-29_TRANSVERSAL_ALLOCATIONS.md#1-the-design-and-the-bound)
at $n\to\infty$, $n=o(\log q)$. Each of $n$ fibers has $q$ sites
of $q$ spins. A line meets every fiber once. Two sites in distinct
fibers have a unique common line. Fix the complete order-$n$ signing
$A^\ell$ on **each** line before sampling the site arrays. Their
choices can be arbitrary and different. Write $N=nq^2$.

**Result.** Use a $q$ by $q$ array of independent fair signs at each
site, with the arrays at different sites independent. With probability
tending to one over these arrays, every completion $B$ of the edges
inside fibers satisfies
$$
 \frac{\Phi(B)}{N^{3/2}}\ \ge\ \frac{\sqrt3}{\pi}-o(1)>0.551 .         \tag{1}
$$
The error and failure probability are uniform in the prescribed
sources. This is **not** a simultaneous assertion over sources
chosen after seeing the arrays. The completion may be chosen last.

On the other hand, take the same width-$k$ minimizing source on
every line, where $1\le k=o(q)$. With probability tending to one these
very same arrays give masked cross score at most $1/2+o(1)$
simultaneously for every Boolean play and every such mask. Indeed
the net estimate in [the previous proof, (12)](NOTE_2026-12-29_TRANSVERSAL_ALLOCATIONS.md#6-the-game-keeping-any-vanishing-fraction-of-coefficients)
has failure probability at most $2\exp(-4k\log(eq/k))$ per site.
Take the union over $nq$ sites, then use its diagonal estimate for
the common source. We have $M_k(n)\le(1/2+o(1))n^{3/2}$ by the
[reviewed all-order spectral construction](../CORE.md), since a
feasible packet Gram matrix has trace at most $n$.
Thus there is a fixed positive loss on passing from sparse masks
to the full maximum **for these random arrays**.

The [earlier Gaussian test](NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md#2-variational-lower-bound-on-the-small-coefficient-residual)
assigned correlated Gaussians to one line at a time. The
[paired sign construction](NOTE_2026-09-23_TILTED_PAIRED_FIELD_LOWER.md)
uses the two linear maps $I\pm tH$. Here we replace $I$ by an even
field with two parts. One uses the Gram matrix inside the starting
site. The other traverses two **different** lines, retaining the
correlation of their rows at the intermediate site. This excludes the
two-step paths on a single source whose sizes depend on that source.

## 1. Matrices and assumptions on the sites

Use $v,w,b,c,d$ for sites and $i(v)$ for the fiber of $v$.
Let $U$ be block diagonal with site blocks equal to the sign arrays
divided by $\sqrt q$, taking physical columns to incidences $(v,\ell)$.
Let $L$ act on incidences along lines, with blocks $A^\ell/\sqrt n$.
Thus
$$
 G=UU^T=I+R,\quad P=U^TU,\quad H=U^TLU,\quad Z=U^TLRLU,\quad J=P+Z.
$$
The cross part of $B/\sqrt N$ is exactly $H$, since each cross pair
has only one line. Write $B/\sqrt N=H+F$, where $F$ is supported
inside fibers. We have $\|F\|_F\le\sqrt{N/n}$,
$\|H\|_F^2=N\theta$, $\theta=(n-1)/n$. Row and column norms of every
site block are one. The matrix $R$ is confined to sites and has
diagonal zero. In particular $Z$ has **zero block from any site to
itself**. A path coming straight back would have to use the same
line twice. The identity we need is
$$
              H^2=K+Z,\qquad K=U^TL^2U .                            \tag{2}
$$
Between distinct fibers $K$ is like $H$ with the coefficient
$(A^\ell_{ij}/\sqrt n)$ replaced by $((A^\ell)^2/n)_{ij}$ of
magnitude at most one. Inside fibers $K$ equals $\theta P$.

Condition on preliminary arrays, and multiply every row by an
independent fair sign $\omega_{v,\ell}$. This preserves the law
of independent arrays. Write $U_0$ for the preliminary matrix,
$R_0=U_0U_0^T-I$, so $P=U_0^TU_0$ and $R$ is the row-sign conjugate
of $R_0$. With probability tending to one we can assume
$$
 \|U_0\|_{\rm op}\le C,\quad
 \mu=\max_{a,b}|(R_0)_{ab}|\le C\sqrt{\log q/q},\qquad
 \max_a|(R_0^2)_{aa}-1|+\max_j|(P^2)_{jj}-2|\le Cq^{-1/4}.           \tag{3}
$$
Here $a,b$ as indices of $R_0$ are incidences and $j$ is a physical
coordinate. To verify the norm bound, take $1/4$-nets of both unit
spheres at each site, of size at most $9^q$ each. A fixed bilinear
form on unit vectors has tail at most $2e^{-qt^2/2}$ at $t$, by
the independent sign exponential moment. Take $t=5$ and approximate
on both nets to bound the norm by 10. The same tail controls each
off-diagonal inner product of rows or columns. For the squared sum,
condition on one row. Its inner products with the other rows at
that site are independent, each with second moment $1/q$. Clip the
squares at $100\log q/q$, losing $O(q^{-50})$ each in expectation,
using the tail and the bound one. With probability $1-o(1)$ none
are clipped anywhere. The independent bounded-sum inequality gives
tail $2\exp(-c\sqrt q/\log^2 q)$ at deviation $q^{-1/4}$ for the
clipped sum. Apply this to all rows and also to columns, including
the additional diagonal square one for $P^2$. Union bounds prove (3).

We now use only (3) and the fresh row signs. The following operator
norm bounds hold for every realization:
$$
 \|P\|_{\rm op}=O(1),\quad
 \|H\|_{\rm op}=O(\sqrt n),\quad
 \|J\|_{\rm op}+\|Z\|_{\rm op}+\|K\|_{\rm op}=O(n).                    \tag{4}
$$
Indeed $\|L\|_{\rm op}\le\sqrt n$. No bounded normalized operator
norm of the sources is assumed.

## 2. Closed paths of length at most four

For a line-preserving matrix $D$ the entries of a word
$$
     U^TD_1 R D_2 R\cdots R D_t U                                   \tag{5}
$$
are sums over site paths $v_0,\ldots,v_t$. Here each $D_j$ is a
power of $L$ or its part off the diagonal. A step between different
sites must be between different fibers, on their unique common
line. A factor $R$ changes lines at a site. If a step stays at its
site, its line is unchanged by that step. Denote the line of step
$j$ by $\ell_j$.

For paths without stationary steps the coefficient on fixed endpoint
columns is bounded in magnitude by
$$
  q^{-1}\prod_{j=1}^t |(D_j)_{v_{j-1},v_j}^{\ell_j}|
       \prod_{j=1}^{t-1}|(R_0)_{(v_j,\ell_j),(v_j,\ell_{j+1})}|.
                                                                        \tag{6}
$$
The entire random sign is the product of the two endpoint incidence
signs of each step. This follows by expanding $U,R$ with their row
signs. A stationary step contributes a squared sign, equal to one.

Consider a closed path $v_0=v_t$ of positive steps (no stationary
steps) with line changes at every internal site. Length one is
impossible, and length two would have to reverse a step along the
same line. At lengths three and four all sites except the final
return are distinct. Otherwise there is an immediate reversal.
Each internal site contributes two different signs and thereby
identifies its site in the product, even if the two endpoint signs
at $v_0$ cancel. With fixed $v_0$, the sign product therefore
determines the list of internal sites up to at most $(t-1)!$
orders. Once ordered, all lines are forced. Distinct square-free
sign products are orthogonal in expectation.

In particular, if each nonstationary step coefficient has magnitude
at most one, the diagonal sum from all such paths at a physical
coordinate has mean zero and second moment at most
$$
  (t-1)!\,(nq)^{t-1}q^{-2}\mu^{2(t-1)}
       \le q^{-2+o(1)},\qquad t=3,4.                                  \tag{7}
$$
Use Cauchy–Schwarz within each group of equal sign products.
Here and below (3) and $n=o(\log q)$ absorb fixed powers of $n$
and $\log q$ into $q^{o(1)}$.

We apply (7) to three products. The matrices $PZ$ and $PH$ have
zero diagonal, since $Z,H$ have zero block at every site. In the
following equations the notation $\operatorname{diag}$ extracts
a vector. An error $e$ denotes a possibly different random vector
in each occurrence, with
$\mathbb E\|e\|_1/N\le q^{-1+o(1)}$, conditional on (3).
We claim
$$
 \operatorname{diag}(HZ)=e,\qquad
 \operatorname{diag}(KZ)=e,\qquad
 \operatorname{diag}(Z^2)=\theta^2\mathbf1+O(q^{-1/4})+e .           \tag{8}
$$
The deterministic error is pointwise.

* Expand $HZ=U^T(L^2RL+LRLRL)U$. The first summand is zero
  on the diagonal, even using a stationary first step, since $L$
  has no stationary step. The second gives the three-step sum (7).
* Expand $KZ=U^T(L^3RL+L^2RLRL)U$. Again the first diagonal
  vanishes. The stationary part $\theta I$ of the first step of
  the second summand would leave two positive steps having to
  change lines before returning. This is impossible. Use (7) for
  the remainder, since $|(L^2)_{ab}|\le1$.
* Expand $Z^2=U^T(LRL^2RL+LRLRLRL)U$. The four-step term and
  the part using the off-diagonal of $L^2$ obey (7). The middle
  stationary step leaves $\theta U^T L R^2 L U$. On the diagonal
  the return must use the same line as the outgoing step, so only
  the diagonal of $R^2$ occurs. This is $1+O(q^{-1/4})$ by (3),
  and $\operatorname{diag}(U^TL^2U)=\theta\mathbf1$.

By Markov's inequality all random errors in (8) have average
absolute value at most $q^{-1/2}$ with probability tending to one.
By (2), using the block structure of $P$ and $K$,
$$
 \frac{\operatorname{tr}(H^2J)}{N}
   =\frac{\theta\operatorname{tr}P^2+
                  \operatorname{tr}(KZ)+\operatorname{tr} Z^2}{N}
   =2\theta+\theta^2+O(q^{-1/4}).                                    \tag{9}
$$
This counts two distinct sources of gain. Dropping the part $Z$
or the off-diagonal of $P$ would lose a term.

## 3. Allowing any completion of the fibers

For a matrix $D$ let $[D]$ retain the within-fiber blocks, including
the diagonal, and set all other entries to zero. We need
$$
                \mathbb E\|[HZ]\|_F^2=O(N) .                         \tag{10}
$$
This avoids paying the full operator bound for an adversarial
completion. The term $HP$ has no within-fiber entries.

Consider first the two-step term $U^TL^2 R L U$. A stationary first
step is impossible since the last positive step cannot join two
sites of the same fiber. This term vanishes within a single site.
For distinct sites $v,w$ of the same fiber, an intermediate site
$b$ identifies a path $v,b,w$. Different $b$ give orthogonal sign
products, since the two signs at $b$ are distinct. In the block
from $v$ to $w$, the total squared coefficient on this path, summed
over physical endpoint columns, is bounded by
$$
          n^{-1}|(R_0)_{(b,vb),(b,bw)}|^2 .
$$
Here $vb,bw$ denote the unique lines, and the factor $n^{-1}$
is the square of the last step. The $q^2$ column pairs cancel
$q^{-2}$ from (6). With $v,b$ fixed, summing over $w$ costs
$O(1)$ in squared row correlations since $bw$ is distinct for
each $w$ and $\|R_0\|_{\rm op}=O(1)$. For each $v$ there are at
most $nq$ choices of $b$. With $nq$ choices of $v$ the bound is
$O(nq^2)=O(N)$.

The three-step term $U^TLRLRL U$ has paths $v,b,c,w$ with $v,w$
in the same fiber. The sites $b,c$ are distinct from each other
and both endpoints, since reversal at $b$ or $c$ is prohibited.
This includes $v=w$. Their signs determine their unordered pair,
so the squared sum costs at most twice the sum of squared path
coefficients. Each block pays at most
$$
  \frac2{n^3}\sum_{b,c}
     |(R_0)_{(b,vb),(b,bc)}|^2 |(R_0)_{(c,bc),(c,cw)}|^2 .
$$
For fixed $v,b,c$ sum the last square over $w$ in the initial fiber
at cost $O(1)$. For fixed $v,b$ sum the first square over $c$ at
cost $O(n)$ since each line through $b$ occurs at most $n$ times.
There are at most $nq$ choices each of $b$ and $v$. This proves (10)
by the squared triangle inequality. Hence with probability tending
to one $\|[HZ]\|_F\le n^{1/4}\sqrt N$, giving **simultaneously**
$$
          |\operatorname{tr}(FHJ)|/N\le n^{-1/4}                     \tag{11}
$$
for all completions by Frobenius Cauchy–Schwarz.

## 4. Paired Gaussian rounding

Fix $t=\sqrt3$ and set
$$
 Y_s=(J+s t H)^2,\quad d=2+\theta^2+t^2\theta,\qquad s=\pm1.
$$
These are positive semidefinite matrices. Since $PZ$ and $PH$
vanish on the diagonal, (3) and (8) give, with probability tending
to one for both signs,
$$
     N^{-1}\sum_u |(Y_s)_{uu}-d|=O(q^{-1/4}).                         \tag{12}
$$
Put $D_s$ diagonal with entries $\max(d,(Y_s)_{uu})^{-1/2}$.
Use the correlation matrix
$$
 C_s=D_sY_sD_s+\operatorname{Diag}
               (\mathbf1-\operatorname{diag}(D_sY_sD_s)).
$$
The added diagonal is nonnegative. Relative to $Y_s/d$ the change
off the diagonal has Frobenius norm $o(\sqrt N)$. Indeed
$\|D_s-d^{-1/2}I\|_F^2=O(Nq^{-1/4})$ by (12) and boundedness
and Lipschitz continuity of the scalar function used. By (4)
$\|Y_s\|_{\rm op}=O(n^2)$, hence the change before diagonal
padding is $O(n^2 q^{-1/8}\sqrt N)$. The diagonal plays no role
against $B$.

Let $X_s$ be the signs of centered Gaussians of covariance $C_s$.
The [Gaussian sign identity](../CORE.md) gives
$\mathbb E X_s X_s^T=(2/\pi)\arcsin[C_s]$ entrywise.
For $|r|\le1$, $|\arcsin(r)-r|\le(\pi/2-1)|r|^3$ by the positive
power series. Since $\|C_s\|_{\rm op}=O(n^2)$ and the diagonal
is one, $\sum_{uv}|(C_s)_{uv}|^3\le\|C_s\|_F^2=O(n^2N)$.
Even the weaker bound $O(n^4N)$ would suffice. The normalized
contribution of the arcsine error is $O(n^2/\sqrt N)=o(1)$,
since entries of $B/\sqrt N$ are bounded by $1/\sqrt N$.
The off-diagonal replacement error above costs $o(1)$ by
$\|B/\sqrt N\|_F\le\sqrt N$.

Average the two oriented scores. The terms $J^2$ and $H^2$ cancel,
and the two trace terms with $JH$ and $HJ$ coincide by symmetry.
Thus (9) and (11) yield
$$
 \begin{aligned}
 \frac{\Phi(B)}{N^{3/2}}
 &\ge \frac12\sum_s \frac{\mathbb E\,sQ_B(X_s)}{N^{3/2}}\\
 &=\frac{2t}{\pi dN}\operatorname{tr}((H+F)HJ)+o(1)\\
 &=\frac{2t(2\theta+\theta^2)}{\pi(2+\theta^2+t^2\theta)}+o(1)
   =\frac{\sqrt3}{\pi}+o(1).
 \end{aligned}
$$
All the error estimates are simultaneous for all fillings once
the row events hold. The strict decimal bound follows by squaring
and using $\pi<22/7$. $\square$

## 5. Scope

The proof works also if one fixed preliminary array satisfying (3)
is used at every site with independent row signs. It supplies no
bound for an arbitrary *selected* choice of those signs. The two
uses of randomness, sparsely supported empirical approximation
and the extra paths in (8), are different. In particular, (3)
requires off-diagonal row correlations of total squared size
near one per row. The near-isometric arrays of [December 14](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#2-a-complete-signing-with-prescribed-cross-energies)
do not have that property. The lower bound here rejects a specific
extension of the sparse construction to the full game. It does
not bound the unrestricted minimum over arrays or the original
minimum over all complete signings.
