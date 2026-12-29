# Uniform approximation of the affine allocation by finite width

29 December 2026. Analytic draft for independent review.

For a real symmetric zero-diagonal matrix $A$ let $Q(x)=x^TAx/2$,
$\Phi(A)=\max_{x_i=\pm1}|Q(x)|$. Use the [unpriced allocation LP](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#3-the-finite-linear-program)
$W_{k,s}$ and $W_s=\sup_k W_{k,s}$, where $s\in\{-1,1\}$. For a
given orientation, the program packs signed vectors with reward
$sQ$ using the first Fourier coefficients of odd Boolean functions
of $k$ independent fair signs. Taking the maximum over orientations
gives $W_k$ and $W_*$ respectively.

**Theorem.** There is an absolute constant $C$ such that, for all
orders, all matrices as above and both orientations,
$$
 0\le W_s-W_{k,s}\le C k^{-1/8}\Phi(A).                             \tag{1}
$$
In particular, for **any** sequence $A_n$ with $\Phi(A_n)>0$,
$$
 W_*(A_n)/\Phi(A_n)\to1
 \quad\Longleftrightarrow\quad
 W_k(A_n)/\Phi(A_n)\to1\quad\text{for every fixed }k.               \tag{2}
$$
This interchanges an unbounded width and a growing order. Pointwise
convergence in width for one board would not suffice. There is
[no fixed width detecting every strict gain](NOTE_2026-12-29_AFFINE_WIDTH.md).
The separate estimate on the unmasked affine construction remains
necessary when using that lift.

## 1. Redistributing small first coefficients

Write $\mathcal B_d$ for the vectors of correlations against $d$
independent fair signs obtained from odd functions with values in
$[-1,1]$. It is compact, convex, and closed under changing signs and
decreasing any magnitudes (average a sign change). It is the convex
hull of the vectors obtained with odd Boolean functions by randomizing
one value on each antipodal pair. Its support function is
$$
 H_d(u)=\mathbb E|\sum_j u_j\varepsilon_j|.
$$
Indeed choose the sign of the sum, using zero at ties. Each member
has Euclidean norm at most one by Parseval.

**Redistribution lemma.** If $(h,v)\in\mathcal B_d$,
$\|z\|_2\le\|v\|_2$ and $\|v\|_\infty,\|z\|_\infty\le r$ for
$0<r\le1$, then $(h,z)$ is within $C_1\sqrt r$ in Euclidean
distance of the corresponding $\mathcal B_{d'}$. The two tails may
have different lengths. No bound on the length or size of the
unchanged part $h$ is needed.

Here is an elementary estimate used in the proof. If $\sum_j c_j^2=1$
and $G$ is standard normal, then for every 1-Lipschitz function $g$,
$$
 \left|\mathbb E g(\sum c_j\varepsilon_j)-\mathbb E g(G)\right|
 \le 20\max_j |c_j| .                                               \tag{3}
$$
To verify this, first assume $g$ smooth and set
$g_0=g-\mathbb E g(G)$,
$f(x)=-\int_0^\infty g_0(x+t)e^{-xt-t^2/2}\,dt$.
Then $f'-xf=g_0$. There is a uniform bound $|f''|\le 10$.
Indeed for $x\ge0$, $|g_0(x)|\le x+1$, so
$$
 |f(x)|\le\int_0^\infty(x+1+t)e^{-xt-t^2/2}\,dt
 =1+\int_0^\infty e^{-xt-t^2/2}\,dt <3 .
$$
For $x\ge1$, differentiating the integral gives
$|xf'(x)|\le1+(x+1)/x+2/x^2\le5$.
For $0\le x\le1$, $|xf'|\le5$ by the equation. The negative side
follows by reflecting $g$ and using $\int_{\mathbb R}g_0(t)e^{-t^2/2}dt=0$.
Now $f''=f+xf'+g'$ gives the claim. Write $X=\sum c_j\varepsilon_j$
and $X_j=X-c_j\varepsilon_j$. Taylor expansion at $X_j$ yields
$$
 |\mathbb E X f(X)-\sum_j c_j^2\mathbb E f'(X_j)|
 \le 5\sum_j |c_j|^3.
$$
Replacing $f'(X_j)$ by $f'(X)$ costs at most $10\sum |c_j|^3$.
This proves (3), with room to spare. Smooth general $g$ by adding
independent normal noise of variance tending to zero.

**Proof of the lemma.** Test against a unit vector $(u,w)$ and
write $U=\sum u_j\varepsilon_j$. If $\|v\|_2\le\sqrt r$, the point
$(h,0)$ suffices. Otherwise remove from $w$ the coordinates with
$|w_j|>\sqrt r$, leaving $w_0$. There are at most $1/r$ removed, so
their pairing with $z$ costs at most $\sqrt r$. They cannot decrease
the support function by conditional Jensen. Put $b=\|w_0\|_2$.
If $b>0$, (3) applied conditionally on $U$ gives
$$
 \begin{split}
 \langle u,h\rangle+\langle w_0,z\rangle
 &\le \langle u,h\rangle+b\|v\|_2\\
 &\le \mathbb E|U+b\sum_j(v_j/\|v\|_2)\varepsilon'_j|\\
 &\le \mathbb E|U+bG|+20\sqrt r
 \le H_{d'}(u,w_0)+40\sqrt r .
 \end{split}
$$
The primed signs and $G$ are independent of $U$. In the last step
the normalization of $w_0$ cancels the outside factor $b$.
When $b=0$ the same estimate is immediate. By separation, or testing
the unit normal at the nearest point, we may take $C_1=41$. $\square$

## 2. Grouping the packets

Start with a rational optimal allocation at an arbitrary finite
width $q$. As in [the placement argument](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths)
clear denominators by $D$. At each vertex there are $D$ bins, each
containing the signed first coefficients of one odd Boolean function.
Each nonzero coefficient is used once in a packet. Each packet uses
at most one entry per vertex and has weight $1/D$. The coefficients
can be given their desired signs by flipping input arguments.
Denote the packet vectors by $X_j$, allowing any number of packets.
For every vertex $i$,
$\sum_j X_{ji}^2\le D$ by Parseval and $\sum_j sQ(X_j)=DW_{q,s}$.

Let $k\ge256$, $r=k^{-1/4}$ and $M=\lfloor k^{3/4}\rfloor$.
Assign each packet independently and uniformly to one of $MD$
groups. Multiply each packet by an independent fair sign $\xi_j$.
The same grouping and signs are used at **all** vertices. The new
vectors $Y_g=\sum_{j\in g}\xi_j X_j$ satisfy
$$
 \mathbb E\sum_g sQ(Y_g)=DW_{q,s},\qquad
 \mathbb E\sum_g Y_{gi}^2=\sum_j X_{ji}^2\le D.                   \tag{4}
$$
These tentative packets need not be feasible. We show that one can
correct them to $Z_g$ feasible for odd $[-1,1]$-valued functions at
width $k$, with
$$
 \mathbb E\sum_g(Y_{gi}-Z_{gi})^2\le C_2 D r\qquad(\text{every }i). \tag{5}
$$
No event of simultaneous concentration over vertices is required.

### 2.1. Collisions and large entries

Work one vertex at a time, abbreviating $x_j=X_{ji}$. Call an entry
large when $|x_j|>r$. At most $D/r^2$ are large. Keep a large entry
only if it is the sole large one in its group, and retain its original
bin and new sign. In groups containing any large entry discard all
small entries. Given the grouping, the expected squared error from
all these discarded entries is the sum of their squares by independence
of the signs. Each entry is discarded with probability at most
$1/(Mr^2)$ by the union bound over other large entries. The total
expected cost is therefore at most $D/(Mr^2)$.

For each group let $v_g$ be the signed sum of its small entries and
$S_g$ the sum of their squares. In groups without large entries also
discard $v_g$ when $|v_g|>2r$. Conditional on the grouping, put
$T_g=S_g^2-\sum_{j\in g,\ |x_j|\le r}x_j^4$. Then
$$
 \mathbb E_\xi v_g^2=S_g,\qquad
 \mathbb E_\xi (v_g^2-S_g)^2=2T_g,\qquad
 \mathbb E_\xi[v_g^2\mathbf1_{|v_g|>2r}]\le2T_g/r^2 .
$$
For $S_g\le2r^2$, the event forces $(v_g^2-S_g)^2\ge r^2v_g^2$.
For $S_g>2r^2$ use $T_g\ge S_g(S_g-r^2)$. Since each pair of
distinct entries meets with probability $1/(MD)$,
$\mathbb E\sum_g T_g\le D/M$. This discard costs at most $2D/(Mr^2)$
in expectation. Finally discard small-group sums of magnitude below
$\sqrt{2/k}$. Their cost is at most $2MD/k$.

### 2.2. Returning to the original bins

For each original bin let its remaining squared budget be the sum
of squares of its **original small coefficients**, with no credit
for lost large entries. In each bin put as many of the retained
small-group sums as will fit in order. Move to the next bin if
the next item would exceed that squared budget. Discard any surplus
after the last bin. Each bin has at most $1/r^2$ large entries and
at most $k/2$ new small entries, hence at most $k$ in total.

If there is surplus, every bin left less than $4r^2$ unused.
Writing $S=\sum_g S_g$ for the total original small budget, the
squared mass discarded at this step is at most
$$
 (\sum_g v_g^2-S)_+ +4Dr^2 .
$$
Here it is safe to include *all* small sums, even those already
discarded. Conditional independence in different groups gives
$\mathbb E(\sum_g v_g^2-S)^2=2\mathbb E\sum_g T_g\le2D/M$.
In particular the expected cost is at most $\sqrt{2D/M}+4Dr^2$.

In each bin the remaining large entries and the original small
coefficients form a vector in the appropriate $\mathcal B$ by
deleting unused arguments (conditional expectation) and flipping
signs. Apply the redistribution lemma with parameter $2r$ to replace
that small list by the new small-group sums. The squared error of
projection in each bin is at most $2 C_1^2 r$. Assign these corrected
entries to their groups, using no other nonzero entries. No group
uses two bins at the same vertex. Pad to width $k$ by ignored signs.
Together the four discards and the projection give (5), by
$(a+b)^2\le2a^2+2b^2$ and
$$
 \frac{1}{Mr^2}+\frac{M}{k}+\frac1{\sqrt M}+r^2=O(r).
$$
The discarded groups and retained groups are disjoint in the
estimates on $v_g$. A singleton large entry and the lost small
entries in its group may share the same group, which is why we
allow the factor two when adding the projection error.

## 3. From expected errors to the score

The corrected packets have $\sum_g Z_{gi}^2\le D$ by Parseval.
They are feasible with bounded odd functions. To see that
$\sum_g sQ(Z_g)/D\le W_{k,s}$, independently choose a random odd
Boolean function in each bin with the specified mean function on
each sign input. Couple inputs in antipodal pairs to ensure oddness.
The resulting correlations on the assigned arguments have their
specified means. Send newly nonzero correlations on padded arguments
to singletons. Every realized packet now has an admissible Boolean
profile, and across distinct vertices its entries are independent
conditional on the corrected lists. Since the diagonal vanishes, the
conditional mean score equals the corrected score. The LP optimizes
the signs, hence dominates this mean.

Use the [diagonal majorizer (1)](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost)
$B\succeq\pm A$, $\operatorname{tr}B\le8\Phi(A)$. For all arrays,
$$
 \left|\sum_g Q(Y_g)-\sum_g Q(Z_g)\right|
 \le \tfrac12\sqrt{\sum_g \|B^{1/2}(Y_g-Z_g)\|^2}
             \sqrt{\sum_g \|B^{1/2}(Y_g+Z_g)\|^2}.
$$
This follows by polarization and the contraction
$B^{-1/2}AB^{-1/2}$ on the positive support of $B$. Use Cauchy–Schwarz
in expectation. The two sums have expectations bounded by
$C_2 Dr\operatorname{tr}B$ and $4D\operatorname{tr}B$ respectively,
by (4)–(5) and diagonality. Consequently
$$
 W_{q,s}\le W_{k,s}+8\sqrt{C_2 r}\,\Phi(A).
$$
Take the supremum over $q$. For $k<256$ use
$W_s\le\operatorname{tr}B/2$ from Parseval and enlarge the absolute
constant. This proves (1). For (2) take a fixed $k$, take the upper
limit over boards in (1), then send $k$ to infinity. The converse
uses $\Phi\le W_k\le W_*$. $\square$

**Scope.** The estimate applies to coefficients feasible in the
independent-sign program, with arbitrary rearrangement allowed by
its marginal constraints. An actual site of the
[affine lift](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#2-a-complete-signing-with-prescribed-cross-energies)
has many dependent row signs. Pairwise orthogonality alone would
give only the Euclidean ball in place of $\mathcal B_d$. In
particular (1) supplies no upper bound on the extra energy from
those dependencies. Nor does (2) give the required fixed-width
statement on a sequence of minimizing boards.
