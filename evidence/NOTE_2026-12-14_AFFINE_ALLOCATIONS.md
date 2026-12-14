# Overlapping copies and a fractional allocation of coefficients

14 December 2026. Draft for independent review. The original limit is open.

Write $Q_A(x)=x^TAx/2$ for a complete symmetric zero-diagonal signing
of order $n\ge2$. Put $\Phi(A)=\max_{x_i=\pm1}|Q_A(x)|$,
$a(A)=\Phi(A)/n^{3/2}$, $\alpha_n=\min_A a(A)$,
$L=\liminf\alpha_n$, $H=\limsup\alpha_n$.

## 1. What the comparison gives

We construct complete signings of order $nq^2$ from any such $A$.
After a linear change of coordinates with norm at most $1+o(1)$,
their energy outside the $n$ fibers is a sum of energies of $q^2$
copies of $A$. Every site chooses how to distribute its coefficients
over the copies meeting there. This preserves the $3/2$ normalization.

For every fixed $k$ we determine exactly the limiting maximum obtained
by keeping at most $k$ coefficients at each site. The answer is the
finite linear program $W_k(A)$ below divided by $n^{3/2}$. Its value
is also a lower bound on the unrestricted maximum, even if the edges
within fibers are chosen adversarially. Set $W_*(A)=\sup_k W_k(A)$.
For any $k=q^{o(1)}$ tending to infinity we obtain the limit
$W_*(A)/n^{3/2}$ with a quantitative bound in (4b)–(4c).

For the five-cycle signing $C$ the results in old, unnormalized units are
$$
 \Phi(C)=4,\quad W_1(C)=W_2(C)=5,\quad W_3(C)=21/4,\quad
 \frac{2 W_*(C)}{5\sqrt5}\le
 1-\frac{1-2/\sqrt5}{31}<0.9966 .                                 \tag{1}
$$
The vector optimum in those units is $5\sqrt5/2$. Thus keeping any
subpolynomial number of coefficients cannot recover that optimum.
The unrestricted comparison remains open.

[Section 6](#6-the-open-comparison) gives the resulting comparison of
actual minima with an explicit remainder. There are two issues for
this approach to convergence. The allocation itself can gain over
the old cube, and many small coefficients can contribute at once.
We give a separate test for the second issue.

The [earlier Fourier lift](NOTE_2026-12-14_FOURIER_SIGN_GRAMS.md)
recovers the full vector optimum. Here a different geometry makes
the overlap of any two sites from distinct fibers consist of a single
copy. With an identical $A$ on every copy the cross blocks
have the isometry representation of the [orthogonal model](NOTE_2026-12-13_ORTHOGONAL_LIFT_GAP.md)
up to vanishing error for fixed $n$. Indeed the map from one fiber
to line coordinates uses $w/\sqrt q$ at every site and a permutation.
Divide these maps by $1+q^{-1/2}$ to make contractions, then pad into
mutually private spaces to obtain isometries. Their cross products
change by $o(1)$ in operator norm.
We make no universal threshold-preservation claim for that model.
One can vary the copies in the energy identity below. The equality
with the linear program uses identical sources.

## 2. A complete signing with prescribed cross energies

First fix $n$. Let $q$ tend to infinity through odd primes. Index
the old vertices by $1,\ldots,n$. Choose $K\to\infty$ integral with
$K^n=o(q)$ and set $c_i=K^{i-1}$ in $\mathbb F_q$. There are $q$
sites $(i,t)$ in each fiber, each with $q$ physical spins labelled by
$u\in\mathbb F_q$. Each line $\ell=(a,b)\in\mathbb F_q^2$ visits
exactly one site in each fiber, namely
$$
                         t_i(\ell)=b+c_i a .
$$
Each site sees $q$ lines indexed by slope $a$. Two sites in different
fibers have exactly one common line by subtraction.

At each site use a square array of signs $w_{a,u}$ with
$w_{a,u}=\chi(u-a)$ off $u=a$, setting the remaining entries to $+1$.
Here $\chi$ is the quadratic character. Independent permutations of
the rows or columns at each site are allowed. Two properties suffice.

1. $\|w/\sqrt q\|_{\rm op}\le 1+q^{-1/2}$. Before filling zeros the
   row Gram matrix is $qI-J$ by the character sum in [CORE §6](../CORE.md).
2. Any fixed number $k$ of distinct rows evaluated at a uniform
   column have joint law within $O_k(q^{-1/2})$ in total variation
   of independent fair signs, uniformly over the rows. This follows
   by expanding the pattern indicator as in
   [the distinct-root estimate (4)](NOTE_2026-12-12_PALEY_SATURATION.md).
   A nonempty product of $j$ distinct characters has sum of absolute
   value at most $(j-1)\sqrt q$ before filling zeros, by the
   multiplicative Weil bound there. Filling costs at most $k$ per
   pattern. No estimates for growing $k$ are assumed.

For every pair of sites in distinct fibers $i,j$, use their shared
slope $a$ to sign the edge at $u,v$ by
$A_{ij} w^{i,t}_{a,u} w^{j,t'}_{a,v}$. Denote this cross matrix by
$B^\circ$, setting all entries inside the fibers to zero. For a spin
$x$ define
$$
 z_{i\ell}=q^{-1}\sum_u w^{i,t_i(\ell)}_{a,u}\,x_{i,t_i(\ell),u}.
$$
Every site has $\sum_{\ell:t_i(\ell)=t}z_{i\ell}^2\le(1+q^{-1/2})^2$.
Writing $z_\ell=(z_{i\ell})_{i=1}^n$, we have the exact identity
$$
 \frac{Q_{B^\circ}(x)}{(nq^2)^{3/2}}
       =\frac{1}{q n^{3/2}}\sum_{\ell} Q_A(z_\ell).                  \tag{2}
$$
Indeed each pair of sites contributes $q^2 A_{ij} z_{i\ell}z_{j\ell}$.
One can even use a different $A^\ell$ on each line if the same
replacement is made on the right.

To get a complete signing $B$, fill each fiber with an order-$q^2$
minimizer. The normalized absolute error in (2) is then at most
$\alpha_{q^2}/\sqrt n$, which is $O(1/\sqrt n)$ by [CORE](../CORE.md).
For the lower bound in §4 we allow arbitrary fillings and incur no
such cost.

## 3. The finite linear program

Let $f$ range over odd Boolean functions of $k$ independent fair
signs $\varepsilon_1,\ldots,\varepsilon_k$. Put
$$
 b_j(f)=|\mathbb E f(\varepsilon)\varepsilon_j|,\qquad
 m_d(f)=|\{j:b_j(f)=d\}|.
$$
Let $\mathcal D_k$ consist of zero and all positive values of $b_j$.
For each $r\in\mathcal D_k^n\setminus\{0\}$ and $s=\pm1$ define
$$
             P_s(r)=\max_{\sigma_i=\pm1}sQ_A((\sigma_i r_i)_i).
$$
For fixed $s$ maximize $\sum_r p_r P_s(r)$ subject to
$$
 \begin{split}
 p_r\ge0,\quad u_{if}\ge0,\qquad &\sum_f u_{if}=1\quad(1\le i\le n),\\
 \sum_{r:r_i=d} p_r&=\sum_f u_{if}m_d(f)
                  \quad(i\le n,\ d\in\mathcal D_k,\ d>0).            \tag{3}
 \end{split}
$$
Write $W_{k,s}$ for the optimum and $W_k=\max_s W_{k,s}$. There is
no constraint that the $p_r$ sum to one. They count lines per $q$
sites, and their sum is at most $nk$. The constraints are feasible by
taking one coefficient of size one on every site and one all-ones
profile. All data are rational and an optimum with rational entries
exists. Ignoring another argument proves $W_k\le W_{k+1}$.

For any feasible solution
$\sum_r p_r r_i^2=\sum_f u_{if}\sum_j b_j(f)^2\le1$ by orthogonality.
Thus $(\sum_r p_r r_i r_j\sigma_i^r\sigma_j^r)_{ij}$ is a Gram matrix
with diagonal at most one. Complete each diagonal separately to one.
It follows that $W_k$ is bounded by the vector optimum since $A$ has
zero diagonal.

For $k=1$ the program is fractional packing of principal subsets with
vertex capacities one and reward equal to the oriented maximum on a
subset. Unused capacity can be spent on singletons. The integer packing
value is precisely the old oriented maximum by the
[disjoint-block inequality](NOTE_2026-09-24_STRICT_PRINCIPAL_RESTRICTION.md).
The fractional optimum may be larger. For $k=2$ every odd Boolean
function is a signed coordinate, giving exactly the same program.

## 4. Exact allocation at fixed and growing widths

Let $T_{k,s}(q)$ be the maximum of
$q^{-1}\sum_\ell sQ_A(z_\ell')$ over spins and masks retaining at most
$k$ entries per site in $z$, replacing all other entries by zero.
The mask may depend on the whole input and the orientation. Then
$$
 \lim_{q\to\infty}T_{k,s}(q)=W_{k,s},\qquad
 \liminf_{q\to\infty}\frac{\max_x sQ_B(x)}{q^3}\ge W_{k,s}
                \quad\text{for every sequence of fillings}.         \tag{4}
$$

**Upper bound.** At a site with a fixed set of $j\le k$ retained
slopes, sample a uniform column and condition the spin there on the
$j$ row signs. This yields a function in $[-1,1]$. Under independent
fair inputs its correlations with the inputs differ from the retained
coefficients by $O_k(q^{-1/2})$ by property 2. Passing to the odd part
does not change these correlations. An odd function valued in $[-1,1]$
is a convex combination of odd Boolean functions, by randomizing one
value per antipodal pair. Pad by ignored arguments if needed.

The change in total score divided by $q$ is $o(1)$ since at most
$nkq$ entries are retained and each partial derivative is bounded by
$n-1$. Each site enters linearly when all other sites are fixed.
Choose an extreme function of the $j$ arguments at each nonempty
site in turn without decreasing the oriented objective, then pad
by ignored arguments. For an empty site record a coordinate function
and put its coefficient in a formal singleton profile worth zero.
Count the functions in each fiber and the
nonzero absolute profiles on lines, dividing both counts by $q$.
They obey (3), and each signed profile contributes at most $P_s(r)$.
This proves the upper bound.

**Placement.** Clear a common denominator $D$ in an optimal solution
to (3). For each $i$ make $D$ bins, marking $D u_{if}$ of them with
$f$. Make $Dp_r$ packets of profile $r$. For each $i,d>0$ match the
packets requiring $r_i=d$ bijectively to arguments of magnitude $d$
in its bins, as allowed by (3). A packet thus requests at most one
bin in each fiber.

Use the $D$ intervals $[j/D,(j+1)/D)$ on the circle, placing site
$(i,t)$ in the bin containing $t/q$ using representatives in
$[0,q)$. For each packet choose a distinct slope $a$ with
$c_i a/q$ modulo one within $2/K$ of the start of its requested bin
for every $i$. To see existence, specify the first $n$ base-$K$ digits
of $a/q$ by rounding down $K$ times the desired starts (choose zero
for missing requests). Multiplication by $K^{i-1}$ brings digit $i$
to the first position. Each digit cylinder has length $K^{-n}$ and
contains at least $\lfloor q/K^n\rfloor$ choices, tending to infinity.

Use this slope on all lines with
$3/K\le b/q<1/D-3/K$. Each requested site lies in the prescribed
bin. A packet uses $q/D-o(q)$ lines. Within each argument the sites
are distinct by translation. Different arguments in the same bin
use distinct slopes. Consequently every argument of positive magnitude
is assigned at all but $o(q)$ of its sites. Discarding all assignments
at exceptional sites would change only $o(q)$ coefficients. Instead
leave any missing arguments unassigned.

**Realization, including the unmasked score.** Give every line an
independent fair sign. To generate spin $u$ of a site, evaluate
the function marking its bin. For each matched argument use the sign
of its assigned line times its row entry at $u$, with a fixed sign
flip making the correlation have the maximizing sign $\sigma_i^r$.
For unused arguments use fresh independent signs per site and column.
All arguments at a spin are independent fair signs. Conditional on an
assigned line sign $\xi_\ell$, the mean of the spin is
$\xi_\ell \sigma_i^r r_i w_{a,u}$. For a line without an assigned
argument the conditional mean given its sign is zero. Two sites
in different fibers are independent given their
unique common line sign. Consequently each used line contributes
exactly $P_s(r)$ in expectation to the oriented sum in (2), and every
unused line contributes zero. This holds both with no mask and with
the mask keeping the assigned coefficients. This proves the first
equality in (4) and the cross part of the second.

**Arbitrary fillings.** Distinct sites of the same fiber are
independent with fair spins. Within a site, dependence matters since
there are $O_n(q^3)$ such pairs. Choose the slope for each packet
uniformly and independently in its digit cylinder, conditioning on
distinctness, an event of probability $1-o(1)$. We show the signed
expected contribution from within sites is $o(q^3)$ in total.

For every slope realization at most $o(q)$ sites are missing any
requested argument. For the within-site calculation replace missing
positive arguments by their prescribed row with independent fair
signs shared across its columns. This changes the total expectation
by $o(q^3)$. The new within-site rule uses the same packet list on
every site of each bin. Drop conditioning on distinctness at another
$o(q^3)$ cost, retaining independent signs per argument even on a
collision. In the multilinear expansion of $f$, orthogonality of
independent signs shows that the correlation at distinct columns
$u,v$ is a sum, over nonempty argument sets $J$, of squared Fourier
coefficients times
$$
           \prod_{j\in J} w_{a_j,u} w_{a_j,v}.
$$
Terms meeting unused arguments with fresh column signs vanish.
Averaging a single such factor over a slope cylinder $I$ gives an
entry of $w_I^T w_I/|I|$, where $w_I$ consists of the rows in $I$.
Its root mean square over column pairs including the diagonal is
at most $(1+q^{-1/2})^2/\sqrt{|I|}$ by the operator bound and rank.
The remaining factors have magnitude at most one after independent
averaging. Since $|I|\to\infty$ and the squared Fourier coefficients
sum to one, the average absolute expected correlation within each
site tends uniformly to zero. This works for signs chosen by the
designer of the filling before the spin is selected. Summation and
the probabilistic method prove (4).

**Growing width.** In fact for $k=k(q)\to\infty$ with $\log k=o(\log q)$,
$$
             \lim_{q\to\infty}T_{k,s}(q)=W_{*,s}:=\sup_j W_{j,s}.
                                                                    \tag{4a}
$$
We prove a quantitative bound useful also at a small fixed power of
$q$. Take any $j\le k$ rows at a site. The vector of correlations
with the spin lies within Euclidean distance
$$
        E_r(q,k)=\frac{6}{\sqrt r}
           +8\sqrt r\,e^{\sqrt r/2} k^r/\sqrt q                       \tag{4b}
$$
of the set of first-level correlations of odd $[-1,1]$-valued
functions of $j$ independent fair signs, for every integer $r\ge1$.
This step avoids paying for the number of patterns or the number of
coordinates.

Indeed, for any unit vector $v$ on these rows let $X$ be the dot
product with a uniform column and $Y=v\cdot\varepsilon$ under the
fair law. The support functions of the two correlation sets (allowing
a spin in $[-1,1]$) are $\mathbb E|X|$ and $\mathbb E|Y|$ by pointwise
maximization. For $1\le h\le r$,
$$
 |\mathbb E X^{2h}-\mathbb E Y^{2h}|
       \le 4h \|v\|_1^{2h}/\sqrt q\le M:=4r k^r/\sqrt q .
$$
In the expansion, repeated indices cancel in pairs. When indices
remain, use the distinct-root bound of §2 plus at most $2h$ filled
entries. Also $\mathbb E Y^{2r}\le(2r)!/(2^r r!)$ by comparing
coefficients of $\prod_j\cosh(tv_j)$ with $\exp(t^2/2)$.

Use $|x|=(2/\pi)\int_0^\infty(1-\cos(tx))\,dt/t^2$ (substitute
$t^{-2}=\int_0^\infty u e^{-ut}\,du$ and integrate first in $t$).
Cut at $T=\sqrt r/2$. The difference on the tail costs at most
$2/T$ before multiplying by $2/\pi$. Up to $T$ use the cosine
polynomial through degree $2r-2$ and absolute Taylor remainder
$|tx|^{2r}/(2r)!$. The difference of the integrals there is bounded by
$$
 \frac{M}{T}\sum_{h=1}^r \frac{T^{2h}}{(2h)!(2h-1)}
 +\frac{2}{T}\frac{(T^2/2)^r}{r!(2r-1)}
 \le \frac{M e^T}{T}+\frac{2}{T}(e/8)^r .
$$
This gives (4b) by separation from the closed convex set of fair-law
correlations (or project to its nearest point and take the unit normal).

Replace all retained vectors by these fair-law correlations, padded
by zeros. The Frobenius difference across all lines is at most
$\sqrt{nq}\,E_r$. The original and new arrays have norms at most
$(1+q^{-1/2})\sqrt{nq}$ and $\sqrt{nq}$ respectively. Consequently
$$
      T_{k,s}(q)\le W_{k,s}
             + n\|A\|_{\rm op}(1+1/(2\sqrt q))E_r(q,k).              \tag{4c}
$$
Here rounding to Boolean functions after replacement uses the same
separate linearity as in the fixed-width proof. First send $q$ to
infinity for each fixed $r$, then send $r$ to infinity. For the lower
bound use (4) at each fixed width and monotonicity. This proves (4a).
For any fixed tolerance the upper bound also works at $k\le q^\theta$
for a sufficiently small **fixed** $\theta>0$. Choose $r$ first
for the tolerance, then take $\theta<1/(2r)$. No assertion of
uniformity in $n$ is needed.

## 5. A bound uniform in the number of arguments

Let $\lambda=\|A\|_{\rm op}>0$ and $w_k=2W_k/(n\lambda)$. Then
$$
                1-w_k\ge(1-w_1)/31 .                                \tag{5}
$$
Here the comparison is with the spectral norm. It applies whether or
not that norm gives the vector optimum.

First, for $b=b(f)$, put $l=\sum b_j^2$, $p=\max b_j$. There is a
coordinate vector $e_i$ with
$$
             \|b-e_i\|^2=1+l-2p\le15(1-l).                          \tag{6}
$$
Flip inputs to make all correlations nonnegative. Write
$R=\sum b_j\varepsilon_j$, so $\mathbb E(R-f)^2=1-l$. For
$V=\operatorname{Var}(R^2)=2(l^2-\sum b_j^4)$ the fourth and sixth
moments give
$$
 \mathbb E R^2(R^2-l)^2=10l^3-26l\sum b_j^4+16\sum b_j^6
                 \le 5l V.
$$
Since $f^2=1$,
$V=\mathbb E[(R^2-l)(R-f)(R+f)]\le\sqrt{(1-l)(10l+2)V}$
by Cauchy–Schwarz. Thus $l(l-p^2)\le6(1-l)$. For $l\ge6/7$,
$1+l-2p\le1-l+2(l-p^2)\le15(1-l)$. Below $6/7$ even $1+l$
suffices. This proves (6).

Use a rational optimum of (3), clearing denominators and matching
arguments to packets as in §4. On each packet put the signed
coefficient vector $y$ attaining its oriented value. Add singleton
packets of zero value if an all-zero function profile needs a place
to move to. Replace the entries in each bin by a signed coordinate
as in (6), moving to a new singleton if necessary. The resulting
packet vectors $z$ have a feasible one-choice profile when empty
packets are dropped. Use the sum of squared norms over packets
divided by $nD$ as squared norm on arrays. Thus
$$
 \|z\|^2=1,\qquad \|y\|^2=1-\delta,\qquad
 \|z-y\|^2\le15\delta .
$$
Apply the positive square root of $I-sA/\lambda$ separately to each
packet. Its norm is at most $\sqrt2$. The triangle inequality gives
$$
 \sqrt{1-w_1}\le\sqrt{1-\delta-w_k}+\sqrt{30\delta}
                    \le\sqrt{31(1-w_k)} .
$$
This proves (5).

**Five vertices.** Use $C_{ij}=+1$ at cyclic distance one and $-1$
at distance two. The [five-vertex calculation](NOTE_2026-12-14_FOURIER_SIGN_GRAMS.md)
gives $\Phi=4$, $\lambda=\sqrt5$ and vector optimum $5\sqrt5/2$.
Every ternary vector $v$ satisfies $|Q_C(v)|\le|\operatorname{supp}v|$.
For support at most three use the edge count, for support four use
restriction, and for support five use the full maximum. Cyclic
rotations of a balanced triangle (product of edge signs positive)
at weights $1/3$ attain five. An example is the triangle on $0,1,3$.

For three arguments the possible nonzero absolute profiles of a
function are a single one and three halves. To see this, on inputs
$\varepsilon_1=1$ the four values of the odd function give four
signs. Their normalized correlations against $1,\varepsilon_2,
\varepsilon_3,\varepsilon_2\varepsilon_3$ are a signed coordinate
or four signed halves, by parity and orthogonality. The last
correlation does not enter (3). For $v_i\in\{0,\pm1,\pm2\}$,
let $b_1,b_2$ count entries of magnitudes one and two. Direct
enumeration of $5^5$ vectors in the [exact checks](../tests/test_affine_allocations.py)
gives
$$
             5|Q_C(v)|\le 7(b_1+3b_2).                              \tag{7}
$$
Thus $Q_C(v/2)$ in either orientation costs at most $7/20$ per
half and $21/20$ per one, giving $W_3\le21/4$. The five rotations
of $(1,2,0,-2,-2)/2$ each have score $14/4$. Use weight $3/10$
on each. Every vertex needs $9/10$ ones and $3/10$ halves, obtained
by using a coordinate on $9/10$ of the sites and majority on $1/10$.
This proves the value in (1). Equation (5) gives its last bound.

## 6. The open comparison

There is a useful upper bound in which the residual is taken on
**whole lines**. For $\epsilon>0$ define
$$
 R_\epsilon(x)=\{\ell:\max_i |z_{i\ell}|\le\epsilon\},\quad
 D_{\epsilon,s}(x)=q^{-1}\sum_{\ell\in R_\epsilon(x)}
        [sQ_A(z_\ell)-\tfrac12\sum_i d_i z_{i\ell}^2] .
$$
For this comparison take nonnegative prices $d_i$. Define
$$
 W_{k,s}(d)=\max_{(3)}\sum_r p_r
             [P_s(r)-\tfrac12\sum_i d_i r_i^2],\qquad
 W_{*,s}(d)=\sup_k W_{k,s}(d).
$$
For nonzero prices use **all odd functions with values in $[-1,1]$**
in this definition, with finite mixtures of functions and profiles
in (3), taking a supremum in place of a maximum. This is important
since the penalty is concave. For zero prices the original Boolean
definition is enough as shown in §4. The zero allocation is possible
for $k\ge3$ by using a triple product. Put
$$
 D_s(d)=\limsup_{\epsilon\downarrow0}\limsup_{q\to\infty}
                        \max_x D_{\epsilon,s}(x).
$$
Then for each fixed $n$ and $A$, with possibly different prices for
the two signs,
$$
 H\le\frac{1}{2\sqrt n}
   +\frac1{n^{3/2}}\max_{s=\pm1}
    [\tfrac12\sum_i d_i^{(s)}+W_{*,s}(d^{(s)})+D_s(d^{(s)})].        \tag{8}
$$
One may replace $D_s$ by its positive part. All terms use the actual
construction, including the chosen row and column permutations.
Here the displayed $1/(2\sqrt n)$ uses [CORE §6](../CORE.md).

To verify (8), first fix $\epsilon$. There are at most
$n q(1+q^{-1/2})^2/\epsilon^2$ lines outside $R_\epsilon(x)$.
On these lines drop all coordinates smaller than $\gamma$ in absolute
value, for $0<\gamma<\epsilon$. This costs
$O_{n,d}(\gamma/\epsilon^2)$ in the penalized score divided by $q$.
At most $4/\gamma^2$ coefficients at each site remain. Apply the
upper argument of §4 at this fixed width. With prices use the odd
functions obtained by averaging under the fair law directly. Do not
randomize them to Boolean functions. The coefficients of an ignored
argument are exactly zero. Take $q\to\infty$, then $\gamma\downarrow0$ and then
$\epsilon\downarrow0$. Adding back the diagonal charge uses the
squared-weight bound following property 2. The internal block error
is at most $(1/2+o(1))/\sqrt n$. Since $nq^2$ for successive primes
has consecutive ratios tending to one, [CORE §5](../CORE.md) proves
(8).

**Polynomial cutoff.** The same bound holds with $D_s(d)$ replaced by
$$
   \liminf_{\beta\downarrow0}\limsup_{q\to\infty}
                          \max_x D_{q^{-\beta},s}(x).                \tag{9}
$$
Indeed take $\epsilon=q^{-\beta}$, $\gamma=q^{-3\beta}$. The deletion
error is $O_{n,d}(q^{-\beta})$. For the remaining width at most
$4q^{6\beta}$ use (4b) with $r=\lfloor1/(13\beta)\rfloor$ for small
$\beta>0$. Apply the norm estimate of (4c) with $sA-\operatorname{diag}d$
and keep the fair-law functions unrounded. The replacement error has
limsup $O_{n,d}(\sqrt\beta)$. This proves the bound for each orientation
separately before taking their maximum, so the liminf can be taken
inside the maximum. In particular, any fixed excess over $W_{*,s}$
in the unpriced cross score requires a positive contribution from
lines with **every** entry at most $q^{-\beta}$ for some fixed
$\beta>0$.

For clarity, one can also eliminate the continuum from the priced
formula. Quantize the values of each odd function on antipodal pairs
to a mesh of size $\rho$. For each occurrence of magnitude $d>0$
in a profile, draw a function and argument giving that magnitude
with probabilities proportional to their use in (3). Replace $d$
by the new magnitude of that argument. Drop zero profiles. Newly
nonzero arguments previously of magnitude zero can go on singleton
profiles. For fixed $k$ at most $nk$ extra weight is needed and
each changed magnitude moves by at most $\rho$. Hence the value
error is $O_{n,k,d}(\rho)$. This argument applies to finite mixtures
of functions of arbitrary real values.

In particular, with zero prices the part with at least one substantial
entry is bounded above in the indicated limits by $W_{*,s}$. At
the other extreme taking $d_i=\|A\|_{\rm op}$ makes the residual
nonpositive but pays the spectral bound. The open task is to bound
the joint cost in (8) at $\Phi(A)+o(n^{3/2})$ along orders with
$a(A)\to L$, or to improve on the separation used in (8). This
is a sufficient condition within this construction. Other comparisons
could also prove convergence. Vanishing of the small-coefficient part
cannot be inferred by counting large entries. Indeed for independent
fair spins Hoeffding and a union bound
give $\max_{i,\ell}|z_{i\ell}|=o(1)$ in probability at fixed $n$,
yet the expected squared weight per site is exactly one. The
site bound in §2 then implies convergence of the average weight to
one in probability.

**Provenance.** The fixed-width analysis uses the direct edge table
(2), the distinct-root estimate and a finite optimization. The
[checks](../tests/test_affine_allocations.py) verify the small exact
margins, the line accounting and the conditional sign argument.
They do not certify a large-order bound on $D_s$ or the original
limit.
