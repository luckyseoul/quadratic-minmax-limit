# Rounding edges with constraints chosen from the old spins

14 December 2026. Research draft for independent review. The original
limit is **open**. All logarithms are natural.

Write $Q_A(x)=\sum_{i<j}A_{ij}x_ix_j$, $f_A(x)=|Q_A(x)|/n^{3/2}$,
$a(A)=\max_x f_A(x)$ and $\alpha_n=\min_A a(A)$ for complete symmetric
zero-diagonal signings of order $n$. The spin vectors are Boolean.
For a linear subspace $V\subseteq\mathbb R^n$ put
$$
 r_V(x)=\operatorname{dist}_2(x,V)^2/n,\qquad k=\dim V .
$$

For every source $A$, every $V$, $0\le\rho\le1$ and $\kappa>1$ there
exists a complete signing $B$ of the same order such that **simultaneously**
$$
 f_B(x)\le \rho f_A(x)+\sqrt{\kappa h}\,r_V(x)
                  +\sqrt{\frac{2h\kappa k}{(\kappa-1)n}},
 \qquad h=\frac{(n+1)\log 2}n .                                      \tag{1}
$$
For signed cell averages, the coefficient of $r_V(x)$ can be replaced
by $\sqrt{\kappa h(1-\rho^2)}$ at additive cost $8\kappa h/(3\sqrt n)$.
Section 3 gives a sharper formula with the entropy of each set of spins
in place of the common $h$. Section 4 gives an upper comparison between
**different** orders with the same freedom to choose $V$. Section 5
gives exponentially many separated spins of every exact minimizer
at every sufficiently large order. These spins resist collective
changes in the precise sense of (13).

The [sparse variational estimate](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md)
controls signed correlations of an ensemble. Here the discrepancy is
controlled for each spin in both orientations. The
[partial coloring proof](NOTE_2026-12-13_STABLE_PACKING_AND_ROUNDING.md)
constrains one incident row in successive phases. We constrain all
edges at once and allow starting points near the boundary of the cube.
The [replication comparison](NOTE_2026-12-14_SCALAR_REPLICATION.md)
chooses the old means first and a residual independently of the
source's maximizers. Here $V$ can be chosen after inspecting all
scores at the old order. The construction is existential.

## 1. A finite rounding lemma

Use real coordinates indexed by a finite set $E$. Start at
$b\in[-1,1]^E$. Fix a subspace $W$ of dimension $d$ and a nonempty
finite list of tests $v_j\in\mathbb R^E$. For each test choose
$u_j\in v_j+W$, a number $L_j>0$ with $\sum_j 2e^{-L_j}<1$,
and $\lambda_j>0$. There is a sign vector $c$ with
$$
 |\langle v_j,c-b\rangle|\le
 \frac{L_j+\max_{\pm}\kappa^{-1}\sum_i
 \log\mathbb E e^{\pm\kappa\lambda_j u_{ji}(X_i-b_i)}}{\lambda_j}
 +\sqrt{2L_j}\,\|v_j\|_{[D]},\qquad
 D=\left\lfloor\frac{\kappa d}{\kappa-1}\right\rfloor .              \tag{2}
$$
Here $X_i$ is a sign of mean $b_i$ and $\|v\|_{[D]}$ is the Euclidean
norm of its $D$ largest absolute coordinates, or of all if there are
fewer. The first term can separately be replaced, test by test, by
either of
$$
 \sqrt{2\kappa L_j}\|u_j\|_2,\qquad
 \sqrt{2\kappa L_j\sum_i(1-b_i^2)u_{ji}^2}
       +\frac{2\kappa L_j}3\|u_j\|_\infty .                            \tag{3}
$$

**Proof.** For each signed test let $t_i=\pm\kappa\lambda_j u_{ji}$
and $G_t(z)=\prod_i(\cosh t_i+z_i\sinh t_i)^{1/\kappa}$. Minimize
$$
 F(z)=\sum_{j,\pm} e^{-L_j}G_t(z)/G_t(b)
 \qquad(z\in[-1,1]^E,\ z-b\perp W).
$$
The feasible set is compact and nonempty. Among minima take one
with the fewest fractional coordinates $I=\{i:|z_i|<1\}$.
Let $p_t$ be the corresponding positive summands in $F$, and set
$g_{ti}=\sinh t_i/(\cosh t_i+z_i\sinh t_i)$ on $I$. The Hessian on
these coordinates, times $\kappa^2$, is
$$
 C-\kappa D_0,\quad C=\sum_t p_t g_tg_t^T,\quad D_0=\operatorname{diag} C .
$$
The notation $\operatorname{diag}C$ here denotes a diagonal matrix.
On the subspace of feasible directions supported on $I$ this form
is nonnegative by the second derivative test. That subspace has
codimension at most $d$ in $\mathbb R^I$.

Let $q$ diagonal entries be positive.
A direction supported on the zero entries leaves every summand
constant. A nonzero feasible one would reach a face with fewer
fractional coordinates, which contradicts our choice. Projection
onto the positive coordinates is therefore injective on the feasible
directions. On these $q$ coordinates conjugate the form by
$D_0^{-1/2}$. The positive semidefinite matrix
$D_0^{-1/2} C D_0^{-1/2}$ has trace $q$, so a subspace on which its
Rayleigh quotient is at least $\kappa$ has dimension at most $q/\kappa$.
Hence $|I|-d\le q/\kappa\le |I|/\kappa$, proving $|I|\le D$.

Since $F(z)\le F(b)<1$, each summand is below one. Jensen gives
$\log G_t(z)\ge\sum_i t_i z_i/\kappa$. Subtract the starting linear
term to get the first bound of (2) on $\langle u_j,z-b\rangle$,
which equals $\langle v_j,z-b\rangle$. Round only $I$ independently
to signs with means $z_i$. Hoeffding's inequality and the same
union bound give the last term of (2) for all tests together.
Only this last rounding may violate the constraints.

For (3) use $\log\mathbb E\exp(t(X_i-b_i))\le t^2/2$ or, for
$2|t|<3$, the bound $(1-b_i^2)t^2/[2(1-2|t|/3)]$. The latter follows
by the exponential series, $|X_i-b_i|\le2$ and
$m!\ge2\cdot3^{m-2}$ for $m\ge2$. Optimize the first estimate in
$\lambda_j$. For the second, with $S=\sum_i(1-b_i^2)u_{ji}^2$ and
$B=2\kappa\|u_j\|_\infty/3$, take
$\lambda_j^{-1}=B+\sqrt{\kappa S/(2L_j)}$. Degenerate cases and
equality in the union budget follow by limits since there are only
finitely many sign outputs. $\square$

## 2. Freezing a subspace in a complete signing

Use the unordered edges as coordinates and set $b_{ij}=\rho A_{ij}$.
Require the symmetric zero-diagonal displacement $Z$ to annihilate
$V$. These are at most $nk$ linear equations. Use their row space
as $W$. For every $x$ test $v_{ij}=x_ix_j$ and take
$$
 u_{ij}=(x_i-y_i)(x_j-y_j),\qquad y\in V .
$$
Indeed $Q_Z(x)=Q_Z(x-y)$ for every displacement satisfying the
equations. Thus $u-v\in W$. Also
$$
 \sum_{i<j}u_{ij}^2
  =\tfrac12\big(\|x-y\|_2^4-\|x-y\|_4^4\big),\qquad
 \|v\|_{[D]}\le\sqrt D .
$$
Use $y=P_Vx$, $L_j=nh$, and the first bound in (3) to obtain (1).
More generally each $x$ may choose any $y\in V$ and either bound
in (3). In particular the second gives the coefficient
$\sqrt{\kappa h(1-\rho^2)}$ on $\|x-y\|_2^2/n$ with additional cost
$2\kappa h\|x-y\|_\infty^2/(3\sqrt n)$. If $V$ is spanned by signed
indicators of disjoint cells, $\|x-P_Vx\|_\infty\le2$ and $r_V$ is
the within-cell variance for a partition. No independence between
the choice of cells and $A$ is needed.

## 3. How far a near-maximizer must be from prescribed centers

Choose $1\le k\le n$ arbitrary Boolean centers. Allow their negatives
and set $r(x)$ to the least Hamming distance to any of these signed
centers divided by $n$. Thus $0\le r(x)\le1/2$. Define
$$
 H_2(r)=-r\log r-(1-r)\log(1-r),\qquad
 h_r=H_2(r)+\log(4k(n+1))/n,\qquad p_r=4r(1-r)
$$
with the usual continuous endpoint convention. Take $V$ to be the
span of the centers. For the nearest signed center $z$ we can use
$y=(1-2r)z$, so $\|x-y\|_\infty\le2$ and
$\|x-y\|_2^2/n=p_r$. There are at most
$2k\binom{n}{nr}\le 2k\exp(n H_2(r))$ spins at this distance.
Taking $L_x=n h_{r(x)}$ meets the budget in (2). Thus for any
$\kappa>1$ and $0\le\rho\le1$ one complete signing satisfies
$$
 f_B(x)\le \rho f_A(x)+p_r\sqrt{\kappa(1-\rho^2)h_r}
 +\sqrt{\frac{2\kappa k h_r}{(\kappa-1)n}}+
 \frac{8\kappa h_r}{3\sqrt n}                                      \tag{4}
$$
for every spin at its own distance. For an exact minimizer $A$ this
implies, for at least one $x$ and its **own** $r=r(x)$,
$$
 (1-\rho)\alpha_n+\rho\Delta(x)\le
 p_r\sqrt{\kappa(1-\rho^2)h_r}
 +\sqrt{\frac{2\kappa k h_r}{(\kappa-1)n}}+
 \frac{8\kappa h_r}{3\sqrt n},\qquad
 \Delta(x)=\alpha_n-f_A(x).                                        \tag{5}
$$
Indeed take a maximizer of $B$ and use $a(B)\ge\alpha_n$.

**Consequence for every sufficiently large order.** There are absolute
constants $c_0,c_1>0$ such that for $0<\delta\le1/4$ and
$1\le k\le c_0 n\delta^2$, every exact minimizer has more than $k$
spins of deficit $\Delta\le 6\sqrt\delta$ separated from each other
up to sign by Hamming distance at least
$$
               c_1 n\left(\frac{\delta}{\log(e/\delta)}\right)^{1/3}.
                                                                         \tag{6}
$$
More precisely, for **any** nonempty list of at most $k$ Boolean
centers, there is a spin with
$$
 \delta/5+\tfrac34\Delta(x)
            \le 8\sqrt\delta\,r(x)\sqrt{h_{r(x)}} .                  \tag{7}
$$
For the proof use $\kappa=2,\rho=1-\delta$ in (5). We have
$\alpha_n\ge0.31$ eventually by [CORE](../CORE.md), $h_r\le1$
eventually, and $1/\sqrt n\le\sqrt{c_0}\delta$ since $k\ge1$.
Thus the last two errors sum to at most $(2+16/3)\sqrt{c_0}\delta$.
Take $c_0=10^{-4}$. This proves (7), hence the deficit bound.
Also $r^2 h_r\ge\delta/1600$. The additive part of $h_r$ is
$O(\log(n)/n)=o(\delta)$ uniformly. Since $H_2(r)\le r\log(e/r)$,
we have $r^3\log(e/r)\ge\delta/3200$ for large $n$. The function on
the left increases on $(0,1/2]$. Substituting
$r=10^{-2}(\delta/\log(e/\delta))^{1/3}$ gives less than
$\delta/3200$, using $\log u\le u$ for $u=\log(e/\delta)\ge1$.
This proves the distance bound with $c_1=10^{-2}$. Begin with a
maximizer, then apply (7) to the centers already selected until
there are $k+1$ such spins.

This applies for a fixed small $\delta$ or for $\delta\to0$ in the
specified range. In particular the deficit in (7) is small
relative to distance if the witness is close. The argument needs
neither a [deletion hypothesis](NOTE_2026-12-13_DELETION_AND_PACKING.md)
nor a nondecreasing step. The number and stability of witnesses in
those settings are different. No one-spin stability is claimed here.

## 4. Adding vertices

Now leave $A$ untouched and append $t\ge1$ vertices. Choose any
signing $C_t$ on the new ones, with the zero matrix at $t=1$.
For any subspace $V$ of dimension $k$, and any numbers $h_x$ with
$\sum_x 2e^{-nh_x}\le1$, there is a complete extension $A'$ with
$$
 \frac{\Phi(A')-\Phi(A)-\Phi(C_t)}{n\sqrt t}
 \le \max_x\left[
 \sqrt{2\kappa H_x r_V(x)}
 +\sqrt{\frac{2\kappa H_x k}{(\kappa-1)n}}
 -\frac{a(A)-f_A(x)}{\sqrt{t/n}}\right],\qquad
 H_x=h_x+(t/n)\log2 .                                               \tag{8}
$$
Here $\Phi(A)=n^{3/2}a(A)$. Indeed, in the $n$ by $t$ cross block,
start at zero and require every column to lie in $V^\perp$ before
the final independent rounding. There are $kt$ equations. For every
old and new pair $x,z$ take $L_{x,z}=n H_x$, test $v=xz^T$ and
use $u=(x-P_Vx)z^T$, whose squared norm is $nt\,r_V(x)$.
Apply (2) and the first bound in (3) and add the two internal
energies with their actual old deficit. More generally one may
replace $r_V(x)$ and $k$ in (8) by
$$
 \frac{\operatorname{dist}_F(xz^T,W)^2}{nt},\qquad
 \frac{\dim W}t
$$
for any subspace $W$ of rectangular matrices, taking the maximum over
both spins and using $u$ equal to the perpendicular projection.
The linear interaction between old and new vertices costs a square
root of the residual fraction. The old-edge change in (1) costs
the fraction itself.

For instance let $A$ be a minimizer, take the centers of Section 3,
$\kappa=2$, $h_x=h_{r(x)}$ and $u=t/n$. A fully explicit sufficient
condition at this order, using a signing with $\Phi(C_t)\le t^{3/2}$,
is
$$
 2\sqrt{(h_r+u\log2)p_r}
 + 2\sqrt{(h_r+u\log2)k/n}
 \le \frac{\Delta(x)}{\sqrt u}+
 \frac{\alpha_n((1+u)^{3/2}-1)-u^{3/2}}{\sqrt u}
 \quad\text{for all }x .                                            \tag{9}
$$
Then $\alpha_{n+t}\le\alpha_n$. A suitable $C_t$ follows by the
independent sign bound for $t\ge2$ (use the two-sided subgaussian
bound at $t^{3/2}$ over $2^{t-1}$ antipodal classes).
If (9) held with some $1\le t=t(n)=o(n)$ from **every** sufficiently
large order, then iteration gives a nonincreasing subsequence with
successive ratios tending to one. [CORE, §5](../CORE.md) would give
convergence. This implication is conditional.

### A consistency check at small dimension

For $u=t/n\to0$, no list with $1\le k\le10^{-6}nu^2$ can satisfy
(9) for all spins once $n$ is large. This concerns the displayed
sufficient condition only. To see it choose
$\rho=1-7u/4$ and $\kappa=15/14$ in (5). As $h_r\le1$ eventually,
$k/n\le10^{-6}u^2$ and $1/\sqrt n\le10^{-3}u$, the two final terms
of (5) sum to less than $0.009u$. Thus some $x$ satisfies
$$
  (7/4)\alpha_n u+\rho\Delta(x)
       \le\sqrt{15/4}\,p_r\sqrt{u h_r}+0.009u .                       \tag{10}
$$
By (9) we would have
$2\sqrt{p_r u h_r}\le\Delta(x)+(3/2+o(1))\alpha_n u$.
Since $p_r\le\sqrt{p_r}$ and $\rho>\sqrt{15}/4$ eventually,
substitution into (10) contradicts $\alpha_n\ge0.31$.
This argument imposes no such restriction on a different comparison
using the **actual** cross interaction.

## 5. Exponentially many centers at a shorter distance

Independent perturbations can also give an all-orders statement
with a different tradeoff. At every large order let $A$ be an exact
minimizer and take $10^5\log(en)/n\le\delta\le1/4$. Then there are
more than $\lfloor\exp(10^{-4}n\delta)\rfloor$ spins with
$\Delta(x)\le6\sqrt\delta$ and pairwise Hamming distances up to sign
at least
$$
           10^{-3} n\sqrt{\delta/\log(e/\delta)} .                   \tag{11}
$$
The distance exponent differs from (6). In both results the original
signing is fixed.

**Proof.** Fix any nonempty list of $k\le\exp(10^{-4} n\delta)$
centers, allowing both signs as before. Use the same $h_r,p_r$.
Draw an independent sign at each edge with mean $\rho A_{ij}$,
$\rho=1-\delta$. Set $Z=B-\rho A$ and $h_*=\log(8k)/n$. The ordinary
centered Bernstein bound for a sum with coefficients $v_e$ gives,
with two-sided failure probability at most $2e^{-L}$,
$$
 \left|\sum_e v_e Z_e\right|
 \le\sqrt{2(1-\rho^2)L}\|v\|_2+(2L/3)\|v\|_\infty .
$$
This is the exponential estimate used for (3) at factor one followed
by Markov's inequality. Use it at $L=nh_*$ on every center. For each
spin $x$ also apply it at $L=n h_r+\log 2$ to $Q_Z(x)-Q_Z(z)$
where $z$ is the closest signed center. Exactly $n^2r(1-r)$ edge
products change, by magnitude two. The total failure probability is
at most $1/4+1/2$. Since $a(B)\ge\alpha_n$, at its maximizing spin
one gets, with $h'_r=h_r+\log(2)/n$,
$$
 \delta\alpha_n+\rho\Delta(x)
 \le \sqrt{2\delta h_*}+\frac{2h_*}{3\sqrt n}
          +2\sqrt{\delta p_r h'_r}+\frac{4h'_r}{3\sqrt n}.           \tag{12}
$$
Here $h_*\le0.0002\delta$, $h'_r\le H_2(r)+0.0002\delta$ for all
large $n$. The center square root costs at most $0.02\delta$.
Split the other square root by subadditivity. Its contribution from
$0.0002\delta$ is below $0.029\delta$ by $p_r\le1$. The remaining
two terms proportional to $\delta/\sqrt n$ sum to at most
$0.0004\delta/\sqrt n$. This already rules out $r=0$. For $r\ge1/n$
use $p_r\le4r$, $H_2(r)\le r\log(e/r)$ and
$\log(e/r)\le\log(en)\le n\delta$. Thus (12) gives
$$
 \delta/4+(3/4)\Delta(x)
 \le 6\sqrt\delta\,r\sqrt{\log(e/r)} .
$$
In particular $\Delta(x)\le6\sqrt\delta$ since the increasing function
$r\sqrt{\log(e/r)}$ is less than $3/4$ at $1/2$.
Put $\ell=\log(e/\delta)$. We have $r^2\log(e/r)\ge\delta/576$.
At $r_0=0.002\sqrt{\delta/\ell}$ the logarithm is at most $8\ell$
by $\log\ell\le\ell$, so $r_0^2\log(e/r_0)<\delta/576$.
Consequently $r>r_0$ and $\Delta(x)\le 8\sqrt{8\delta\ell}\,r$.

**Collective improvements.** Write $d_\pm$ for Hamming distance
up to sign. We can require each selected spin $y$ to satisfy
$$
 |Q_A(z)|-|Q_A(y)|\le
     48\sqrt{n\delta\ell}\,d_\pm(y,z)\qquad\text{for every spin }z .    \tag{13}
$$
Use the penalization from the [deletion argument, §7](NOTE_2026-12-13_DELETION_AND_PACKING.md)
**before** adding each new center. Maximize
$f_A(y)-48\sqrt{\delta\ell}\,d_\pm(x,y)/n$ over $y$. Comparing
with $x$ gives $f_A(y)\ge f_A(x)$ and $d_\pm(x,y)< nr/2$ by the
last deficit bound. Thus $y$ is still at distance at least $nr_0/2$
from all previous centers. Comparing with any $z$ and using the
triangle inequality gives (13). Begin with a maximizer and repeat
until the list exceeds the claimed size. This proves (11) and (13)
together. $\square$

Unlike the [entropy of signings](NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md),
(11) counts separated spins of **one** minimizer. It requires no
hypothesis on a neighboring minimum. The
[deletion theorem](NOTE_2026-12-13_DELETION_AND_PACKING.md) gives a
stronger deficit bound and field patterns at its eligible orders.
There is no conflict with the [upper count](NOTE_2026-12-14_PREDICTABLE_SPINS.md)
as $\delta\to0$.

The remaining comparison in (8) concerns a single chosen cross block
against all old spins with their actual deficits. Neither the distance
lower bounds nor the bound on the number of near-maximizers supplies a
sufficient upper bound on that interaction. The
[finite checks](../tests/test_constrained_edge_rounding.py) cover the
algebra and selected constants only.
