# Replication below one half without a vector gain

Research proof for independent review, 14 December 2026.
The original MathOverflow limit remains **OPEN**.

For a symmetric zero-diagonal signing $A$ of order $n$ write
$M_A=A/\sqrt n$ and
$$
 a(A)=\max_{x\in\{\pm1\}^n}|x^TM_Ax|/(2n),\qquad
 v(A)=\max_{G\succeq0,\ G_{ii}=1}|\operatorname{tr}(M_A G)|/(2n).
$$
Write $U=U_{n,d}$ for the isometry which copies each coordinate $d$
times with factor $1/\sqrt d$.

**Theorem.** There is an absolute $\eta_0>0$ such that for every
$0<\eta<\eta_0$, for every sufficiently large $n$ divisible by ten
and every $d\ge n^4$ there are complete signings $A_n,B_{nd}$ with
$A_n$ independent of $d$, such that, uniformly in these multipliers,
$$
\begin{split}
 \|M_{B_{nd}}U-U M_{A_n}\|_{\rm op}&=o(1),\\
 a(A_n),\ a(B_{nd})&\longrightarrow (1-\eta)/2,\\
 \liminf_n v(A_n)&\ge [1+(2\sqrt5-21/5)\eta]/2 .
\end{split}                                                       \tag{1}
$$
The last lower bound is strictly above $1/2$. Both normalized
operator norms are bounded.

The first line transports the entire old linear action, hence every
normalized energy on repeated spins. The second controls **all** new
spin assignments. In the [Fourier lift](NOTE_2026-12-14_FOURIER_SIGN_GRAMS.md)
the adversary can attain the old vector score. This is avoidable even
at scores strictly below one half. The construction is outside the
[orthogonal block model](NOTE_2026-12-13_ORTHOGONAL_LIFT_GAP.md).
It uses specially chosen sources. There is no estimate here putting
their scores arbitrarily close to the unrestricted liminf.

For **arbitrary** sources, including exact minimizers, Section 5
gives a uniform comparison of energy functions. It charges a constant
strictly below one times the variance inside the copied cells in the
normalization without the factor $1/2$. This comparison has a cost
even for zero cell means.

The two difficulties are large fluctuations after subtracting cell means,
and small fluctuations around a maximizing sign pattern. We handle the
first by an entropy argument for translated alphabets, and the second
by sampling columns and switching signs. We use Sections 1–3 of the
[December 12 proof](NOTE_2026-12-12_STRICT_UPPER.md) for the shuffle,
its counting identities, and the conversion to complete signings.

## 1. Separation with translations

Use the random orthogonal map $Q$ of the December 12 proof on $L=2^k m$
coordinates. Independently permute and sign the entire input at each
node, split into normalized pair sums and differences, and at leaves
permute and sign once more before fixed orthogonal maps.

Here is the version we need. Each input coordinate is a ternary symbol
minus a shift, multiplied by a prescribed sign. The shifts lie in $[-1,1]$
and are constant on prescribed cells, with $o(L)$ cells. Targets have
absolute coordinates at most two and admit, at each fixed resolution
$\epsilon>0$, Euclidean $\epsilon\sqrt L$ nets of size
$\exp(CL+o_\epsilon(L))$ with the **same** finite $C$ for all resolutions.
The sets are specified independently of the shuffles.

For every $\gamma>0$ some fixed depth and $\delta>0$ give, with
probability tending to one,
$$
 \min_{\pm}\|Qx\pm y\|^2\ge\delta L
 \quad\text{if}\quad\|x\|^2+\|y\|^2\ge\gamma L.                    \tag{2}
$$
This is uniform in the prescribed signs and cells in the sense that
each fixed prescription has the probability bound. In our uses the
target nets consist of at most a constant to the power $L$ discrete
choices and $o(L)$ bounded shifts rounded to a mesh. The proof also
works along a specified sequence of sizes and prescriptions, with
$L$ padded by $o(L)$ coordinates to accommodate each fixed depth.

**Proof.** If this fails, take increasing depths with violations of
vanishing relative squared error occurring with probability bounded
away from zero at each fixed depth along arbitrarily large sizes.
First fix a depth and round the input shifts to a fixed mesh, then
let the size tend to infinity. Take target nets at that same resolution.
The mesh tends to zero along the depths. The change of distance divided
by $\sqrt L$ is at most twice the mesh. There are only $\exp(o(L))$
rounded shift choices. Fix them and fix the empirical ternary frequencies
within each class of common rounded shift and prescribed sign. There
are only polynomially many frequency records at fixed mesh. The number
of inputs is at most $\exp(Lh)$, where $h\le\log3$ is the conditional
symbol entropy given the class. Record also all split types, again
polynomially many at fixed depth and mesh. Choose a record with hit
probability at least $\exp(-o(L))$.

Use natural logs. At a node let $P$ be its absolute histogram given
fresh symmetric signs, $(X,Y)$ the paired input law, and $(V,W)$ the
rotated pair. Let $P_1,P_2$ be the symmetrized output laws. Put
$$
 f=D(P_{XY}\Vert P\otimes P),\qquad
 b=D(P_{VW}\Vert P_1\otimes P_2).
$$
Write $F_j,B_j$ for the sums through levels $0,\ldots,j-1$ of the
level averages of $f/2,b/2$, respectively. The signed orbit count
in Section 1.2 of the December 12 proof gives $F_j\le h+o(1)$.
Indeed the prescribed joint type at a node of length $2s$ costs
$\exp(-sf+O(\log L))$ for each fixed input, and one takes the union
over the recorded inputs.

Pass to limiting laws on every fixed prefix by diagonal extraction,
taking sizes sufficiently large for the fixed-depth counting errors
to vanish. All supports at fixed levels are in fixed compact intervals.
Use the same letters for the limits, including the limit of $h$.
Relative entropy is lower semicontinuous, so $F_j\le h$. Orthogonality
below each node and the target coordinate bound give second moment
at most four at every fixed node. The root second moment is at least
$\gamma/2$.

We give two details about entropy when the shift mesh vanishes.
Write $H(P)$ for the supremum of the entropies of finite interval
partitions, which is infinite for a law with a nonatomic part.

* $h\le H(P_{\rm root})$. Use a symmetric interval partition of mesh
  less than one with zero boundary mass for the limiting law. Within
  a class all symbols fall in distinct bins. Conditioning can only lower
  bin entropy, and symmetrization can only raise it.
* At each fixed level $j$, the average $h_j$ of $H(P_v)$ is at most
  $h+C$. To see this, expose all maps except the fresh signed
  permutations at level $j$, conditioning on the prefix types for a
  given input. For a fixed target net point invert the later orthogonal
  maps. A hit requires the newly shuffled arrays to approximate these
  fixed arrays in relative Euclidean distance tending to zero. Bin each
  node by any fixed finite symmetric interval partition with zero limiting
  boundary mass. The binned arrays must agree with the prescribed bins
  off $o(L)$ coordinates. Indeed discard coordinates within a vanishing
  distance of a boundary and use the squared distance bound elsewhere.
  One may first use a fixed boundary strip and then shrink it. Each
  particular binned array has probability at most
  $\exp(-L\,\mathbb E_{|v|=j}H_{\rm bins}(P_v)+o(L))$.
  This follows by permuting the absolute bin counts and giving each
  noncentral bin an independent fair sign per occurrence. The Hamming
  balls cost $\exp(o(L))$. Union over the inputs and target net and
  refine the partitions. The same argument applies at the leaves.

Thus all limiting laws are discrete with finite entropy. The split
identity $h_j=H(P_{\rm root})+B_j-F_j$ holds also for countable
laws, since the marginals have finite entropy and the rotation is
invertible. In particular $B_\infty<\infty$.

Along a fair random branch $f+b\to0$ almost surely. The entropies
there are bounded by $H(P_{\rm root})+\sum(f+b)$, by the individual
child bounds in (3) of the December 12 proof. The laws on that branch
converge weakly to the point mass $\delta_0$. Indeed any subsequential
limit has independent identically
distributed symmetric inputs and independent sum and difference by
Pinsker's inequality. Its characteristic function satisfies
$\psi(2u)=\psi(u)^4$. Iterating towards zero with the bounded second
moment gives a Gaussian. The uniform entropy bound on the branch
excludes a nondegenerate Gaussian by finite interval partitions.

For clarity, the entropy need not be continuous in that last limit.
Use the smoothed identity from Section 3 of the
[December 13 proof](NOTE_2026-12-13_GAUSSIAN_SHUFFLE_BOUND.md).
For $s>0$ let $I_s(P)=I(Z;Z+G/\sqrt s)$ with $Z\sim P$ and $G$
independent standard normal. Let $I_{s,j}$ be the level average.
Adding independent noise before rotation and using data processing
on the forward cost gives
$$
                F_j+I_{s,j}\ \text{nondecreasing in }j .
$$
For each fixed $s$, $I_{s,j}\to0$. Along a branch split at $|Z|>u$.
The binary flag costs its entropy, the small part at most
$\tfrac12\log(1+su^2)$, and the tail of mass $p$ at most
$\tfrac p2\log(1+4s/p)$. First take the branch limit, then $u\downarrow0$,
and use the bound $\frac12\log(1+4s)$ for dominated convergence.
Hence $F_j+I_{s,j}\le h$. As $s\to\infty$ the information recovers
every finite continuity partition by decoding the noisy value, so
$F_j+h_j\le h\le H(P_{\rm root})$. This forces every $b=0$.

The children are therefore independent and symmetric before any fresh
signs. Their essential absolute maxima obey
$a_v=(a_{v1}+a_{v2})/\sqrt2$ by inverting the split. Their level
average tends to zero. But each second moment is at most
$\min(4,a_v^2)\le2a_v$ and the average second moment is conserved
and positive. This proves (2).

## 2. One-sided sparse deviations

Use $\|z\|_{2,m}=\|z\|_2/\sqrt m$ and
$\langle z,w\rangle_m=z^Tw/m$. Let $R$ be symmetric of order $m$,
with entries bounded by $2/\sqrt m$. Switch by a diagonal matrix $D$
of fair independent signs, one sign per pair of coordinates. Fix
$0<\theta\le1$. There are $\rho,\kappa,p_0>0$ depending only on $\theta$
such that if $\|R\|\le1+\rho$, with probability tending to one,
$$
 |\langle z,DRDz\rangle_m|\le(1-\kappa)\|z\|_{2,m}^2                  \tag{3}
$$
simultaneously for $0\le z_i\le1$,
$p=m^{-1}\sum z_i\le p_0$ and $\|z\|_{2,m}^2\ge\theta p$.
Any fixed finite list of deterministic sign patterns multiplying
$z$ is allowed by the same argument.

Indeed a violation gives
$\|RDz\mp Dz\|_{2,m}^2\le(2\rho+\rho^2+2\kappa)p$ for one orientation.
The vector $RDz$ is $mp$ times a convex combination of signed columns.
Sample
$$
              s=\lceil C p^2m\log(e/p)\rceil
$$
columns independently with those weights. Multiply their average by
$mp$ to get $w$. We need **coordinate accuracy on most positions**.
Each sampled summand after scaling is bounded by $2p\sqrt m$ in each
coordinate. Hoeffding's inequality bounds the chance of coordinate
error above $\theta/16$ by
$2\exp[-c_\theta s/(p^2m)]$. Take $0<\theta\le1$ and $C$ large.
There is a sample for which at most $\theta pm/1000$ positions have
that error. Choose $\rho,\kappa$ small enough so the same exception
bound applies to the approximate eigenvector equation at tolerance
$\theta/16$. Thus outside $\theta pm/500$ exceptions, $w$ is within
$\theta/8$ of $\pm Dz$ coordinatewise.

At least $\theta pm/2$ positions have $z_i\ge\theta/2$, by subtracting
the contribution below that threshold to the squared norm. On the
$J=\lfloor\theta pm/4\rfloor$ largest absolute entries of $w$ (fixed
tie breaking), the sampled signs therefore predict the switched signs
up to a global orientation and at most $\theta pm/500$ errors.
For a fixed multiset of signed columns and $J$, this has probability
at most $2\exp(-cJ)$ by the independent pair switches. For example,
select one position from each represented pair, retaining at least
$J/2$ independent predictions. The ordering and signs do not depend
on the continuous factor $mp$.

The entry bound rules out violations for $p<\theta/(4\sqrt m)$
if $\kappa<1/2$. On each dyadic range $P/2<p\le P$ above this cutoff,
the log count of multisets is at most
$O_\theta(P^2m\log^2(e/P)+\log m)$ by stars and bars. The extra
choice of $J$ costs $O(\log m)$. Taking $p_0$ small makes the count
negligible against the probability exponent, uniformly since
$Pm\gtrsim_\theta\sqrt m$. This proves (3).

We state the two-scale consequence explicitly. Partition $nd$ positions
into $n$ equal cells. Let $z\in[0,1]^{nd}$, $a$ its cell averages,
$\bar a$ their replication, $p$ its overall mean. Suppose
$\|z\|_{2,nd}^2=p$, as for indicators. For independently switched
matrices $R_n,R_{nd}$ (notation now includes the switches), there are
absolute $\beta,p_*>0$ such that for $p\le p_*$,
$$
 |\langle a,R_n a\rangle_n|+
 |\langle z-\bar a,R_{nd}(z-\bar a)\rangle_{nd}|
 \le (1-\beta)p .                                                  \tag{4}
$$
Multiplication of $z$ by any of finitely many fixed signs constant
on cells is allowed, with the corresponding signed averages.
To see the order of constants, take (3) first with $\theta=1$ on
the fine scale, obtaining $\kappa_f$. Choose $\theta>0$ so small
that $4\sqrt\theta+4\theta<\kappa_f/2$. If
$\|a\|_{2,n}^2<\theta p$, replacing $z-\bar a$ by $z$ and dropping
the coarse term costs at most $(4\sqrt\theta+4\theta)p$ in the
upper bound. Otherwise apply (3) with this $\theta$ on the coarse
scale and charge operator norm on the fine scale, using
$\|z-\bar a\|_{2,nd}^2=p-\|a\|_{2,n}^2$. Reduce the common allowed
$\rho$ below $\theta\kappa_c/2$, where $\kappa_c$ is the coarse
saving. The smaller of the two savings works. The single-scale
version follows directly from (3). We impose both on the coarse
matrix, which can be chosen before $d$.

## 3. A residual with a strict bound after removing five means

All coordinates are paired. Use five equal classes of whole pairs on
the coarse scale, replicated on the fine scale. Denote averaging onto
the five classes by $P_5$ and averaging onto the old coordinates on
the fine scale by $P$. Write $R_n,R_{nd}$ for normalized complete
signings to be specified. On the two scales form
$$
 E_n=(I-P_5)R_n(I-P_5),\qquad
 E_{nd}=U E_n U^T+(I-P)R_{nd}(I-P).                               \tag{5}
$$
We claim that for some absolute $\xi>0$, at both orders $m=n,nd$,
$$
       |\langle x,E_m x\rangle_m|
       \le(1-\xi)\|(I-P_5)x\|_{2,m}^2
       \qquad (x\in\{\pm1\}^m).                                   \tag{6}
$$
The operators have norm at most $1+\rho$. In the proof all estimates
are for sufficiently large orders.

First put $r=\|(I-P_5)x\|_{2,m}^2$. At small $r$ take the signs of
the five means, replicated as $s$. Then $x=s-2sz$ with $z$ an
indicator of density $p\le r/2$. The class densities $p_i$ satisfy
$p_i\le5p$ and $r=4(p-\sum_i p_i^2/5)$. By (4) and its single-scale
version, the quadratic cost before removing the five means from $sz$
is at most $(1-\beta)p$. Removing them changes the cost by
$O(p^{3/2})$, since $\|P_5(sz)\|_{2,m}\le\sqrt5 p$ and the two
orthogonal sectors have bounded norms. This gives (6) with a fixed
saving for $r\le\epsilon$ for a sufficiently small absolute
$\epsilon>0$, fixed before the construction below.

### 3.1. The pair matrices

We recall the three-group construction and track the action on real
inputs. Use $a,a,b$ pairs in the three groups, $L=a+b$,
$t=b/L$, $m=2(2a+b)$, $D_t=\sqrt{1-t/2}$. Take a small fixed
rational parameter $\tau>0$ and round $b$ on the coarse scale to
make $t=\tau+o(1)$. On the fine scale multiply all counts by $d$,
pairing corresponding copies. For a real input $h$ denote pair
half-sums and half-differences by $(p,v),(s,w),(c,e)$ in the
three groups. Thus the pair energy $H$ is the sum of squares of all
six arrays and $\|h\|^2=2H$.

Use normalized near-contractions $S_1,S_2,T$ from the December 12
proof on the two sets of $a$ plus coordinates and on the $2b$ physical
vertices, respectively. Use the square sign matrix $B$ of order $L$
there, normalized here by $\sqrt L$, and partitioned after $a$ rows
and columns. Arrange $\|B_{22}\|\le 3\sqrt t+o(1)$.
Use exactly the edge table from Section 3 of that proof, then switch
both members of each pair by the same random sign as in Section 2.
In the following formula the arrays are taken **after** switching
the input. For $R$ the normalized switched matrix, put
$Z=(v,c)$, $Y=(w,e)$ and let $h_3$ be the switched third group.
Expansion gives
$$
 \frac{h^TRh}{2}
 = D_t^{-1}\left[
 \sqrt{1-t}(p^TS_1p+s^TS_2s)+2Z^TBY-2c^TB_{22}e
       +\frac{\sqrt{2t}}4 h_3^TT h_3\right]+o(1)H .              \tag{7}
$$
Here the within-pair edges in the first two groups cost $O(H/\sqrt m)$.
The factor for the third group follows from the raw term
$h_3^T(\sqrt{2b}\,T)h_3/(4\sqrt L)$.
Consequently $\|R\|\le1+O(\sqrt t)+o(1)$, sufficient for Section 2
by taking $\tau$ small. For bounded coordinates the corner and
third-group terms together are $O(t^{3/2}L)$.

### 3.2. Choice of shuffles and switches

For the fine scale, the inputs to (7) will be $h=x-Px$.
Thus $w$ on the column side is a signed ternary array minus its
signed cell means, and $e$ has the same form. The cell partition
is fixed, with at most $n=o(L)$ cells. Prescribe the column side
and its switches first. Apply (2) to $Y$ with these shifts, allowing
arbitrary shifts in $[-1,1]$ on its cells. The targets $Z$ have the
same form with half-sums in the third group. Allow all choices of
the $b$ rows that become the corner, retaining the original order
inside each part. Even allowing all pair switches on the target
side, the nets have the required size, bounded by
$2^L6^L(1+O(1)/\epsilon')^{n}$ at resolution $\epsilon'$.
The choice of the rows can therefore be made **after** the shuffle
by the small-corner argument of the December 12 proof. The column
set for the corner is fixed throughout. On the coarse scale we only
need separation on ordinary ternary arrays with no shifts.

For arbitrary $L$ take the next $L'=2^k(q+1)\ge L$ from the December
12 construction, with $L'/L\to1$ for each fixed depth. Pad the
prescribed inputs and targets by zeros. The corner selection may be
made on the full array with $b$ fixed columns, then retain those $b$
rows and the first $a$ other rows. Allow the padding positions in
the target nets, at most another $2^{L'}$ choices. Keep the first
$L$ columns. This preserves the corner estimate, the upper norm
bound, and the bilinear saving from (2) since the padded bilinear
product is unchanged. The sign approximation error and normalization
change are $o(1)$ in operator norm on restriction. In particular for
any prescribed fixed $\gamma>0$ we may require
$$
        2|Z^TBY|\le \|Z\|^2+\|Y\|^2
             -\delta L\,\mathbf1_{\{\|Z\|^2+\|Y\|^2\ge\gamma L\}}
             +o(L)                                                  \tag{8}
$$
on the indicated arrays, decreasing the input threshold and saving
by fixed factors to accommodate padding.

The random shuffles and the pair switches are drawn independently.
The corner rule depends only on the shuffles. Conditional on switches,
(8) holds with high probability by Section 1. Conditional on shuffles,
the switch estimates (3) hold with high probability by Section 2.
There is no conditioning on a successful separation in the switch
argument. The same observation will allow one more entry estimate
in Section 4.

### 3.3. Adding the two scales

For a fine spin $x$ let $x_0$ be its averages on the old coordinates.
Use (7) on $h_0=x_0-P_5 x_0$ at order $n$ and on $h_1=x-Px$ at
order $nd$. Weight the coarse estimates by $d$ to put all quantities
in fine pair units. Write $L_1=dL_0$ for the fine value of $L$ and set
$$
 H=dH_0+H_1=(2-t)L_1 r,\qquad
 u_i=(\|v_i\|^2+\|w_i\|^2)/L_i,\qquad u=u_0+u_1 .
$$
These identities use orthogonality of the two projections and the
fact that five-class means cancel in pair differences. For the
single-scale statement simply use $x_0=x$, $d=1$, and omit the
fine term.

When $u\ge\gamma$ there is a fixed saving $\Delta L_1$ in the
sum of the cross bounds, for all sufficiently small $\tau$. Here is
the order of choices.

1. Use coarse separation at threshold $\gamma/4$, giving $\delta_0>0$.
   If $u_1$ is small, the coarse pair differences before switching
   are close to ternary arrays. Their squared rounding error in the
   first two groups is at most $u_1 L_0$, since each is the mean of
   $d$ ternary differences and rounding costs at most their variance.
   Replace $c_0,e_0$ by zero at additional squared cost at most
   $4tL_0$. Switching commutes with this approximation up to signs.
   Thus when $u_1\le\lambda$ and $t$ is small, the rounded arrays have
   combined energy at least $\gamma L_0/4$. The cross product and
   squared norms change by at most $O(\sqrt{\lambda+t})L_0$ by the
   norm bound. Choose $\lambda>0$ small enough, then $t$ small enough,
   to retain half the coarse saving.
2. For $u_1>\lambda$ use the fine separation at threshold $\lambda$.
   On whichever scale is not used, apply the norm bound. This gives
   a common $\Delta>0$ independent of how small $\tau$ is subsequently
   chosen. The shuffle bounds above are uniform over the group sizes,
   since the input proof uses only the cell count and the target proof
   uses the same exponential net bound.

For each $i$, the plus energy in the first two groups is at least
$H_i-u_iL_i-4tL_i$. Therefore (7) gives
$$
 \frac{|x^T E_{nd}x|}{2}
 \le D_t^{-1}\left[
 \sqrt{1-t}\,H+(1-\sqrt{1-t})uL_1
 -\Delta L_1\mathbf1_{\{u\ge\gamma\}}+O(t^{3/2}L_1)+o(L_1)\right].
                                                                    \tag{9}
$$
For $r\ge\epsilon$ fix $\gamma=\epsilon/16$.
Since $D_t-\sqrt{1-t}\ge t/4$, $1-\sqrt{1-t}\le t$ and
$H\ge\epsilon L_1$, the case $u<\gamma$ saves a fixed positive
multiple of $t\epsilon L_1$ when $\tau$ is small. For $u\ge\gamma$
use $u\le2$ by the variance decomposition of the original ternary
differences, and choose $\tau$ small compared with $\Delta$.
This proves (6) in both cases, since $H\le2L_1$.
The choices of a coarse signing do not involve $d$.

## 4. From real operators to complete signings

Let $V_m:\mathbb R^5\to\mathbb R^m$ be normalized replication on
the five classes. Write $C$ for the five-cycle signing, positive on
cycle edges and negative on the other edges. Put
$$
 H_*=(1-21\eta/5)I+2\eta C,\qquad
 D_m=V_m H_* V_m^T+E_m .
$$
This time $D_m$ denotes the desired real operator. By (5),
$D_{nd}U=UD_n$. For $x$ a spin let $y$ be its five class means.
Then $\|y\|^2/5=1-r$. On the five-cube $\max|y^TCy|=8$.
Indeed the row sums vanish, and changing the signs at one or two
positions from the constant vector gives zero or $\pm8$.
Global negation covers the rest. Multiaffinity extends this to the box.
For $0<21\eta/5<\min(1,\xi)$, (6) gives
$$
 |\langle x,D_m x\rangle_m|
 \le (1-21\eta/5)(1-r)+16\eta/5+(1-\xi)r\le1-\eta .              \tag{10}
$$
Equality is attained on five-class signs with $y^TCy=8$.

The eigenvalues of $C$ on the two real frequency planes are
$\sqrt5,-\sqrt5$, by $C^2=5I-J$ and trace zero.
The orthogonal projection onto the positive plane has constant
diagonal $2/5$ by cyclic symmetry. Multiplying this projection by
$5/2$ gives a correlation matrix. Repeating its unit vectors across
classes of vertices gives normalized vector energy without the
factor $1/2$ equal to $1+(2\sqrt5-21/5)\eta$ on $D_m$.
Here each vertex receives the vector of its own class.

It remains to realize $D_m$ to $o(1)$ operator error. Let $P_*$ be
the projection used to remove means on the current scale, onto cells
of size $l=n/5$ at the coarse order and $l=d$ at the fine order.
With high probability
$$
 \max_{ij}|(R_m P_*)_{ij}|
       =O\left(\sqrt{\frac{\log m}{ml}}\right).
$$
Indeed, conditional on the unswitched signing, each row average before
its own final sign is a sum of independent switched terms with at most
two entries per switch. Apply the subgaussian bound and union over
the entries. This condition can be imposed together with the previous
ones. The double projection has the same bound by averaging.
The added five-class term is $O(1/m)$ entrywise. The replicated coarse
residual at fine order has entries $O(1/d)$ by bounded operator norm.
Hence for $m=n$ or $nd$,
$$
 \sqrt m\,\|D_m-R_m\|_{\max}
  \le e_m=O\left(\sqrt{\log m/l}+m^{-1/2}
                  +\mathbf1_{\{m=nd\}}\sqrt m/d\right).
$$
For $d\ge n^4$, $e_m\log m=o(1)$ uniformly. Divide $D_m$ by
$1+e_m$ and set its diagonal to zero, at cost $o(1)$ in operator
norm. The resulting off-diagonal entries are valid means for
independent signs above the diagonal scaled by $1/\sqrt m$.
Each has variance $O(e_m/m)$ since the base is a normalized signing.
The self-adjoint matrix Bernstein inequality bounds the norm of the
centered rounding by
$O(\sqrt{e_m\log m}+(\log m)/\sqrt m)=o(1)$ with high probability.
Indeed each edge contributes norm at most $2/\sqrt m$ and the
variance sum is diagonal with maximum entry $O(e_m)$.

Choose successful roundings independently at the two orders.
An operator error $o(1)$ changes each normalized scalar and vector
score by $o(1)$ since every Gram matrix is positive semidefinite
with trace $m$. The intertwining error is at most the sum of the
two operator errors. This proves (1).

## 5. A comparison for arbitrary sources

There is also an estimate that does not require selecting $A$.
For some universal $c<1$, every complete signing $A$ of order $n$
and every $d\ge n^4$ admit a complete signing $B$ of order $N=nd$
such that
$$
 \|M_B U-U M_A\|=o(1),\qquad
 \left|\langle x,M_Bx\rangle_N-\langle y,M_Ay\rangle_n\right|
       \le c(1-\|y\|_{2,n}^2)+o(1),                                \tag{11}
$$
simultaneously for all spins $x$, with $y$ their cell averages.
The errors tend to zero as $n\to\infty$ uniformly in $A,d$.
It suffices to use even $N$. For odd $N$, construct at $n(d+1)$
and delete one coordinate per cell. To see that this works even
without an operator cap on $A$, the ideal operator used below has norm
at most $\sqrt n+2$. The zero-padded replication isometry differs
from the full one by $O(d^{-1/2})$ in norm. Thus compression preserves
intertwining up to $O((\sqrt n+2)/\sqrt d)+o(1)$ including the change
of normalization. Extend spins by arbitrary signs on the deleted
coordinates. Their normalized vectors likewise change by $O(d^{-1/2})$
compared with zero padding, and their means change by at most
$2/(d+1)$ per coordinate. This proves the same estimate.

### Arbitrary cells and small variance

Place the $n$ equal cells by an independent uniform permutation of
the physical coordinates of a single three-group matrix $R$ of order
$N$. Let $P$ average onto cells. We prove that we can require
$$
 |\langle z,Rz\rangle_N|\le c r,\qquad z=x-Px,\quad
 r=\|z\|_{2,N}^2=1-\|y\|_{2,n}^2 .                                 \tag{12}
$$
The coordinates of $z$ have absolute value at most two. Crucially,
$N^{-1}\sum_i |z_i|=r$, since the mean absolute deviation of a sign
of mean $u$ from $u$ is $1-u^2$.

Here are details of the small-$r$ estimate, as the sign of $z$ is
no longer prescribed on every cell. Condition on the unswitched
matrix $R^0$ with norm at most $1+\rho$, independent of the placement
and the pair switches $D$. A violation of (12) with $c=1-\kappa$
gives $\|R^0Dz\mp Dz\|_{2,N}^2\le(2\rho+\rho^2+2\kappa)r$.
Sample $\lceil C r^2N\log(e/r)\rceil$ signed columns with weights
$|z_i|/(Nr)$, multiplying the average by $Nr$. Exactly as in Section 2,
choose $C$ large and $\rho,\kappa$ small to obtain a vector $w$
within $1/8$ of $\pm Dz$ off $rN/2000$ exceptions. At least
$rN/8$ entries of $z$ have magnitude at least $1/2$, since those
below contribute at most $rN/2$ to its squared norm. On the
$J=\lfloor rN/16\rfloor$ greatest absolute entries of $w$, all
nonexceptional positions have $|z_i|\ge1/4$ and the correct sign
up to the global orientation.

Call a cell bad when $|y_i|\le7/8$. The fraction of bad cells is at most
$64r/15$. On a good cell every coordinate with
$|z_i|\ge1/4$ has sign opposite to the mean. For each fixed sample
multiset, $J$, choice of bad labels and signs on the other labels,
the $J$ positions were specified independently of the random placement.
The probability that at least half belong to bad cells is at most
$2^J(64r/15)^{J/2}$ by sampling without replacement. Otherwise at
least $J/2$ positions have prescribed signs before switching, with
at most $rN/2000$ prediction errors. Retain one per represented pair.
The independent switches give probability $\exp(-\Omega(J))$ as in
Section 2. There are at most $3^n$ label prescriptions.
The entry bound excludes $0<r<1/(4\sqrt N)$ for $\kappa<1/2$.
Thus $n=o(rN)$ throughout the range that needs counting. The same
dyadic multiset bound as before, using the upper endpoint for the
bad fraction, proves (12) for all $r\le\epsilon'$ with high probability
for some absolute $\epsilon'>0$. No independence of the chosen
witness or its means from the placement has been assumed.

### Larger variance and rounding

For $r\ge\epsilon'$ apply the single-scale estimate (7)–(9) directly
to $h=z$. The differences and half-sums are ternary symbols minus
shifts of the form $(y_i\pm y_j)/2$ before switching. Conditional on
the placement and switches the input shifts are constant on at most
$n^2=o(L)$ cells of ordered label pairs, within each of the two
portions of the input. There are at most twice this many cells in
total. The target net bound still holds, allowing all corner row
choices. Thus (8) applies directly without coarse rounding. In (9)
we have $H=(2-t)Lr$ and $u\le 2$ from the total squared norm of $z$.
Take $\gamma=\epsilon'/16$ and $\tau$ sufficiently small to give a
strict saving proportional to $r$. As before, the shuffle estimate
is conditional on the placement and switches, whereas the sparse
estimate is conditional on the shuffles. Their failure probabilities
add. This proves (12) with a common $c<1$.

Relabel in cell order. The ideal operator is
$$
             U M_A U^T+(I-P)R(I-P).
$$
Its first term has entries bounded by $1/(d\sqrt n)$.
The same entry and rounding estimates as Section 4 apply, conditional
on the placement for the switched row averages. The error from
shrinking the entire operator now includes the factor $\sqrt n+2$.
It still vanishes since
$(\sqrt n+2)(\sqrt{\log N/d}+1/\sqrt d)=o(1)$ uniformly for
$d\ge n^4$. The rounding error is independent of this norm factor.
Equation (12) gives (11).

### Consequence and limitation

Define the following finite optimization, using the same $c$,
$$
 T_c(A)=\frac12\max_{y\in[-1,1]^n}
 \left\{|\langle y,M_Ay\rangle_n|+c(1-\|y\|_{2,n}^2)\right\}.
$$
Then
$$
 \limsup_{N\to\infty}\alpha_N
     \le\liminf_{n\to\infty}\min_{A\text{ of order }n}T_c(A).       \tag{13}
$$
For each fixed large $n$ take the next multiple of $n$ above any
sufficiently large target order and restrict, costing a factor tending
to one by averaging the missing spins. Then take the lower limit in $n$.

The term for $y=0$ is $c/2$. In fact any universal (11) with
the centered estimate (12) above has a useful consistency check.
Round the projected residual $(I-P)R(I-P)$ by itself as in Section 4.
It has scalar score at most $c/2+o(1)$, hence
$\limsup_N\alpha_N\le c/2$ for this construction. Thus (13) alone
cannot improve that absolute bound. Applying (11) to minimizers is
a genuine comparison of individual energy functions, but replacing
the variance cost by the actual joint maximum remains essential to
obtain convergence by this approach.

## 6. Even a sharp variance charge leaves a strict gap

The obstruction is independent of the residual construction. Let
$H=\limsup_N\alpha_N$. Allow arbitrary nonnegative weights $c_i$
fixed before choosing the spins, with mean $\bar c$. In (11) replace
the charge by $n^{-1}\sum_i c_i(1-y_i^2)$ and in $T_c$ make the same
replacement. Write $T_{\bf c}$ for the resulting functional.

**Necessary cost.** If this absolute error comparison holds for one
source per order along an unbounded subsequence, at every $d\ge n^4$
with uniform $o(1)$ error, then $\liminf\bar c\ge2H$ along it.
Indeed $F=M_B-UM_AU^T$ has doubled scalar score at most
$\bar c+o(1)$. If the mean charge is unbounded we need only consider
subsequences on which it stays bounded. Off the diagonal the entries
of $\sqrt N F$ are signs perturbed by at most $1/\sqrt d$, and
the diagonal vanishes. Divide by $1+1/\sqrt d$ and round independently
as in Section 4. The variance sum is $O(1/\sqrt d)$ and the operator
rounding error is $o(1)$ uniformly. The division only decreases the
scalar score. Restricting from the next multiple as in (13) proves
the claim. This argument needs no intertwining hypothesis.

**Strict loss.** For every $u>0$ and every source,
$$
 2T_{\bf c}(A)\ge
 \bar c+e^{-u}\left[\sqrt{1-1/n}\,u-\bar c\sinh u\right].           \tag{14}
$$
Use the two correlation matrices
$G_\pm=(I\pm A/\sqrt{n-1})^2/2$. For each orientation take centered
Gaussian $Z$ with covariance $G_\pm$ and set
$y_i=\sin(\sqrt u Z_i)$. Then
$\mathbb E y_i y_j=e^{-u}\sinh(u(G_\pm)_{ij})$ by the Gaussian
characteristic function. The expected variance charge is the same
for both signs. Test the positive quadratic on the first law and
the negative on the second and average. With $K=(G_++G_-)/2$,
the averaged quadratic contribution is
$$
 \frac{e^{-u}}{n\sqrt n}
 \sum_{i\ne j}\cosh(uK_{ij})\sinh(u/\sqrt{n-1}).
$$
Bounding the hyperbolic cosine by one from below and $\sinh t$
by $t$ for $t\ge0$ proves (14).

The coefficient of $\bar c$ in (14) is positive. Consequently for
any such comparisons and their corresponding sources,
$$
 \liminf T_{\bf c}(A)\ge H+\tfrac12 e^{-u}(u-2H\sinh u).
$$
If $H<1/2$ as in the December 12 draft, any sufficiently small fixed
$u>0$ gives a **strict** gap above $H$, even with optimally chosen
weights. This rules out closing the problem by optimizing this
separate variance bound. It says nothing adverse about the actual
joint maximum. The two orientations use the same weights, which is
essential to the stated scope. The earlier
[soft-spin estimate](NOTE_2026-09-05_SCALAR_TEMPLATE_GAMMA_BOUND.md)
concerns a bilinear template with a geometric-mean charge.

## Scope

The normalized optimum of these selected sources is locked to the
five-class game by (10). No such locking property is known for
minimizers. The target order can be arbitrarily large, and a restriction
from the next multiple of $n$ costs $o(1)$ in the upper bound. This
does not identify the unrestricted lower endpoint. In particular the
strict upper bound used as background already allows $\eta$ to be
chosen so small that this entire example lies above the best upper
bound. The new conclusion is transport of a whole signing with a
strict vector gap below one half.
