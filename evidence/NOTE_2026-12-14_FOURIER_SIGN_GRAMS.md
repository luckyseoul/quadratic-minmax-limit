# Mixed directions recover the vector optimum in a quadratic Fourier lift

14 December 2026. Research proof for independent review. The original limit remains open.

For each fixed source signing, the cross terms of this lift have two
different limiting maxima. Signs that depend on one linear form per
vertex recover the **Boolean** optimum. Unrestricted signs recover the
**vector** optimum. Even an adversarial choice of all edges inside the
fibers cannot bring the unrestricted maximum below the latter limit.

At order five the source can be an exact minimizer. The two numbers
are $4/(5\sqrt5)$ and $1/2$. This is an obstruction for a particular
construction. A large score for a constructed signing gives no lower
bound of the same size for the minimum over all signings at that order.

## 1. Statement

Write $e(s)=\exp(2\pi\mathrm i s)$ and $e_q(s)=e(s/q)$ on the field
of an odd prime $q$. For a symmetric zero-diagonal matrix $A$ of
order $n$, write
$$
 a(A)=n^{-3/2}\max_{x_i=\pm1}\left|\sum_{i<j} A_{ij}x_i x_j\right|,
 \qquad
 v(A)=n^{-3/2}\max_{\|w_i\|=1}\left|
                 \sum_{i<j} A_{ij}\langle w_i,w_j\rangle\right|.
$$
The vectors are real and dimension $n$ suffices. For complete signings
the original sequence is $\alpha_n=\min_A a(A)$.

On $G=\mathbb F_q^2$ use uniform probability, and define orthogonal
operators $U_c$ by Fourier multipliers on its characters:
$$
 \psi(u,v)=
 \begin{cases}u^2/v&v\ne0,\\0&v=0,\end{cases}
 \qquad
 U_c e_q(k\cdot z)=e_q(c\psi(k))e_q(k\cdot z).                       \tag{1}
$$
The operators preserve real functions since $\psi$ is odd.
Choose distinct $c_1,\ldots,c_n\in\mathbb F_q$, possibly depending
on $q$. Give each vertex a fiber $G$, so $N=nq^2$.

**Theorem 1 (sign correlations).** Fix $n$. As $q\to\infty$ the set
of Gram matrices
$$
 \left(\langle U_{c_i}X_i,U_{c_j}X_j\rangle_{L^2(G)}\right)_{ij},
 \qquad X_i:G\to\{-1,1\},                                           \tag{2}
$$
converges in Hausdorff distance to the entire set of real positive
semidefinite matrices with diagonal one. Convergence is uniform over
the distinct labels.

**Theorem 2 (complete signings).** For a fixed complete signing $A$,
take off-diagonal blocks $B_{ij}$ of signs with $B_{ji}=B_{ij}^T$ and
$$
 \max_{i\ne j}\left\|B_{ij}/q-A_{ij}U_{c_j-c_i}\right\|_{\rm op}=o(1).
                                                                         \tag{3}
$$
Such signs exist. Write $B^\circ$ for the matrix with those blocks and
zeros inside the fibers. Then
$$
 a(B^\circ)\longrightarrow v(A),\qquad
 a_{\rm line}(B^\circ)\longrightarrow a(A),                         \tag{4}
$$
where the latter maximum allows $X_i(z)=f_i(h_i\cdot z)$ with
arbitrary nonzero $h_i\in G$ and arbitrary sign functions $f_i$ on
$\mathbb F_q$, separately for each $i$.

For **every** completion $B$ by symmetric zero-diagonal signing blocks
$D_i$ inside the fibers,
$$
                       a(B)\ge v(A)-o(1).                            \tag{5}
$$
There are completions with $a_{\rm line}(B)=a(A)+o(1)$. Their
unrestricted maximum is subject to (5). Equality in (5) for such
completions is not asserted. All these limits hold with $n$ fixed.
Section 7 shows that the best iterated asymptotic value within this
family is exactly $1/2$. Section 8 certifies a finite strict gap on
a complete signing of order $125$.

**Proof plan.** First build sign functions on a torus. At any finite
list of distinct integer times a Fourier multiplier will align their
Fourier coefficients in prescribed proportions. Next transfer finitely
many modes to $G$ by a random linear map. The phases at different
directions become independent, subject to the integer relations among
the labels. A translation in the torus will keep the mean contribution
of each $D_i$ small even after conditioning on the desired phases.

## 2. The single-direction comparison and rounding

The normalized cross score on inputs $X_i$ differs uniformly by $o(1)$
from
$$
 n^{-3/2}\sum_{i<j} A_{ij}
        \langle U_{c_i}X_i,U_{c_j}X_j\rangle_{L^2(G)}.               \tag{6}
$$
Indeed, each input has Euclidean length $q$ and $N^{3/2}=n^{3/2}q^3$.
This proves the upper bound by $v(A)$ in (4). On one direction $h$,
$U_c$ just replaces $f(h\cdot z)$ by $f(h\cdot z+c\psi(h))$, by
homogeneity of $\psi$. The functions remain signs. Apply the Boolean
bound at each point $z$, then average. Constant functions give equality
for (6). Independent fair edge signs in each $D_i$ give within-fiber
contribution $o(q^3)$ uniformly over the at most $(q+1)2^q$
one-direction inputs in that fiber. For instance Hoeffding at
$q^{11/4}$ gives a tail $\le 2\exp(-q^{3/2})$ for each input.

To verify (3), for $c\ne0$ the convolution kernel of $qU_c$ at $(x,y)$
is
$$
                   \chi(x^2-4cy)+\mathbf1_{\{x=0\}},                \tag{7}
$$
where $\chi$ is the quadratic character, zero at zero. In the inverse
Fourier sum set $u=tv$ for $v\ne0$. Summing in $v$ gives the number
of roots of $ct^2+xt+y$ minus one, and the $v=0$ part supplies the
indicator. On $x=0$ replace (7) by $+1$. The change has every Fourier
sum at most $\sqrt q$ in absolute value, by the character Gauss sum
(the squared magnitude at nonzero frequency is $q$ by summing over
the ratio of the two nonzero indices). On $x\ne0$ fill the $q-1$
zeros with independent fair signs. Hoeffding on real and imaginary
parts and a union bound over $q^2$ frequencies give maximum Fourier
error $O(\sqrt{q\log q})$ for some filling. These unnormalized sums
are the convolution eigenvalues. Multiply by $A_{ij}$ and use the
transpose for the reverse block. This proves (3).

## 3. Aligning arbitrary real vectors by phases on a torus

Here is the main construction. Write $\mathbb T=\mathbb R/\mathbb Z$,
with probability Haar measure. The following statement allows the
integer times to be fixed in advance.

**Lemma 3.** Let $t_1,\ldots,t_n$ be any distinct integers and
$w_i\in\mathbb R^R$ unit vectors. For any tolerance there exist a
dimension $b$, real zero-mean sign functions $f_i$ on $\mathbb T^b$,
and a real function $\varphi$ on $\mathbb Z^b$ homogeneous under
integer multiples, such that
$$
       \langle V_{t_i} f_i,V_{t_j} f_j\rangle
                \ \simeq\ \langle w_i,w_j\rangle
       \quad\text{for all }i,j,\qquad
       \widehat{V_t f}(k)=e(t\varphi(k))\widehat f(k).               \tag{8}
$$
Here $\simeq$ means within the prescribed tolerance. We use Fourier
coefficients with the negative exponential. We may also use bounded
real trigonometric polynomials in $[-1,1]$ of mean zero in place of
the sign functions, by taking finite product Fejér means.

### 3.1. A family of quadratic phases with prescribed volumes

Perturb and renormalize the vectors if necessary so that no entry is
zero. Set $p_{ir}=w_{ir}^2$ and $b_{ir}=\sum_{j<r}p_{ij}$.
We shall place the mass for coordinate $r$ in a region of measure
$p_{ir}$ for input $i$.

Let $\ell(t)=(1,t,\ldots,t^{n-1})^T$. For each $r$ interpolate
real coefficient vectors $P_r,B_r$ with
$\ell(t_i)^TP_r=p_{ir}$ and $\ell(t_i)^TB_r=b_{ir}$.
Temporarily suppress $r$, index coefficients from zero, and extend
$P_j$ by zero beyond degree $n-1$. Let $S$ have ones immediately
above the diagonal and zeros elsewhere. Set
$$
 L(t)=I-tS,\quad E(t)_{jk}=-P_{j+k}+tP_{j+k+1},\quad
 D(t)=\begin{pmatrix}0&L(t)^T\\ L(t)&E(t)\end{pmatrix},
 \qquad m=\binom{e_0}{-P}.
$$
The identities $\ell^TL=e_0^T$ and $\ell^TE=-P^T$ telescope.
For $s=1+2n$ define the symmetric matrix and phase
$$
 H_r(t)=\begin{pmatrix}0&m^T\\m&D(t)\end{pmatrix},
 \qquad
 \phi_{r,t}(z)=\tfrac12 z^T H_r(t)z+\gamma_r^Tz,\quad
 \gamma_r=(0,0,-B_r).
$$
In particular $\phi_{r,t}=\phi_{r,0}+t\phi_{r,1}'$ with the prime
denoting the coefficient of $t$.

At $t=t_i$, $D$ is invertible with $|\det D|=1$, inertia $(n,n)$
and $D^{-1}m=(0,\ell)^T$ in block notation. The inertia follows by
a change of variables in $2v^TLu+v^TEv$. The Schur complement is
$-m^TD^{-1}m=p_{ir}>0$. Hence
$$
       |\det H_r(t_i)|=p_{ir},\qquad
       \#\text{positive}-\#\text{negative}=1.                       \tag{9}
$$

The map $F_{ir}(z)=\nabla\phi_{r,t_i}(z)$ modulo one sends
$[0,1)^s$ bijectively up to boundaries onto a region in $\mathbb T^s$.
To see this write $z=(x,u,v)$ in blocks of sizes $1,n,n$, and write
its image as $(X,Y,Z)$. Before taking residues,
$$
 X=u_0-P^Tv,\quad Y=e_0x+L^Tv,\quad Z=-Px+Lu+Ev-B_r,
 \qquad X-\ell^TZ=p_{ir}x+b_{ir}.                                   \tag{10}
$$
Since $\ell(t_i)$ is integral, the last identity survives modulo one.
The region is exactly the slab where the fractional part of
$X-\ell^TZ$ belongs to $[b_{ir},b_{ir}+p_{ir})$. Recover $x$ there,
then $v$ from $Y$, then $u$ from $Z$, using that $L$ and $L^T$ are
integer unimodular matrices. Use the representative of $v$ in its
cube before applying $E$. The slabs partition the torus for each
$i$. Integration on each slab uses the Jacobian $p_{ir}$.

### 3.2. Sign functions and their Fourier coefficients

Adjoin $R$ circle variables $\theta_r$, so $b=s+R$. Write
$g(y)=\operatorname{sgn}\cos(2\pi y)$ with Fourier coefficients $b_h^*$.
Its constant term vanishes and $\sum_h |b_h^*|^2=1$. For a large
positive integer $M$, on slab $r$ define
$$
 f_i(F_{ir}(z),\theta)=
     \operatorname{sgn}(w_{ir})\,g\!\left(\theta_r+
                  M z^T H_r(t_i)z/2\right).                         \tag{11}
$$
This is a mean-zero sign function. Its frequencies are of the form
$(k,h e_r)$ with $k\in\mathbb Z^s$ and $h\ne0$.
For those frequencies define
$$
 \varphi(k,h e_r)=hM\,\phi_{r,1}'\big(k/(hM)\big).
                                                                         \tag{12}
$$
Set it to zero elsewhere. This is homogeneous, including for
negative multiples.

For the Fourier calculation first multiply (11) by a smooth cutoff
$\rho(z)$ supported strictly inside the cube, with $0\le\rho\le1$.
The squared $L^2$ change in each function is $\int(1-\rho)^2$ by the
partition and $\sum_r p_{ir}=1$. Put $H=H_r(t_i)$, $\lambda=hM$ and
$z_0=k/\lambda$. By (10) and completion of the square the coefficient
of this modified function is
$$
 \operatorname{sgn}(w_{ir}) b_h^* p_{ir}\,
 e(-\lambda\phi_{r,t_i}(z_0))
 \int_{\mathbb R^s}\rho(z)
       e\!\left(\tfrac{\lambda}{2}(z-z_0)^T H(z-z_0)\right)dz.        \tag{13}
$$
The integral equals
$$
 \frac{e(\operatorname{sgn}(\lambda)/8)}
      {|\lambda|^{s/2}\sqrt{p_{ir}}}
           \left(\rho(z_0)+O_{\rho,H}(|\lambda|^{-1})\right),        \tag{14}
$$
uniformly in $z_0$. Indeed expand $\rho$ by Fourier inversion and
integrate the diagonalized quadratic exponential. The factor remaining
inside parentheses is the inverse transform at $z_0$ of
$\widehat\rho(\xi)e(-\xi^T H^{-1}\xi/(2\lambda))$.
This follows also by inserting $e^{-\pi\epsilon\|z-z_0\|^2}$ first
and using the ordinary Gaussian integral on each eigenspace. The
regularized factors are bounded in magnitude by the prefactor in
(14), so dominated convergence applies. Equation (9) gives the phase
in (14), and $\int \|\xi\|^2|\widehat\rho(\xi)|d\xi<\infty$ gives the error.

Multiplication by $e(t_i\varphi(k,h e_r))$ cancels the $t_i$ part
of the phase in (13). What remains to leading order is
$$
 w_{ir}\, b_h^* |\lambda|^{-s/2}
 e\!\left(\operatorname{sgn}(\lambda)/8-
                 \lambda\phi_{r,0}(z_0)\right)\rho(z_0).             \tag{15}
$$
Only $w_{ir}$ depends on $i$.

For rigor, first keep finitely many $h$ and $k/\lambda\in[0,1]^s$.
There are $O(|\lambda|^s)$ such $k$ for each $h$, so the errors
tend to zero in $\ell^2$. Riemann sums of (15) give the retained
inner products tending to
$\langle w_i,w_j\rangle\int\rho^2\sum_{h\ {\rm retained}}|b_h^*|^2$.
The total squared norm of each cutoff function is exactly $\int\rho^2$.
Thus Parseval and Cauchy–Schwarz bound the discarded contribution
without summing the pointwise error over infinitely many modes.
Take sufficiently many harmonics, $M$ large and the cutoff loss small.
Returning to (11) proves Lemma 3.

## 4. Transferring finitely many directions to a prime field

Work along any sequence of primes tending to infinity with arbitrary
distinct labels at each prime. Pass to a subsequence on which, for each
$m\in\mathbb Z^n$, the statement $m\cdot c=0\bmod q$ is eventually
always true or eventually always false. Denote the lattice of eventual
relations by $\mathcal L$. It is saturated since every fixed nonzero
integer is invertible for all sufficiently large primes. Write
$$
 \mathcal H=\{y\in\mathbb T^n:m\cdot y=0\bmod1
                              \text{ for }m\in\mathcal L\}.
$$
This is a torus whose trivial characters are exactly $\mathcal L$,
as seen by putting the lattice in Smith normal form. Choose an integer
vector $t$ orthogonal over the reals to $\mathcal L$ with pairwise
distinct entries. Indeed no $e_i-e_j$ is in the rational span of
$\mathcal L$, by saturation and distinctness. A finite union of proper
hyperplanes cannot cover the rational nullspace. Clear denominators.
In particular $t y\in\mathcal H$ for every scalar $y\in\mathbb T$.

Take a random linear map $R_q:\mathbb F_q^b\to\mathbb F_q^2$ with
independent uniform entries. For nonzero $p\in\mathbb Z^b$ define
$$
 Y_p=\left(c_i\psi(R_qp)/q\bmod1\right)_{i=1}^n\in\mathcal H.         \tag{16}
$$
Use integer representatives in the numerator after field operations.
Membership holds for large $q$ since the lattice has a finite basis.

**Lemma 4.** For a fixed finite list of pairwise nonparallel integer
vectors $p$, the $Y_p$ tend jointly to independent Haar points on
$\mathcal H$. The same holds conditional on $R_q k=z$ for a fixed
nonzero integer vector $k$, after excluding any $p$ parallel to $k$.
This conditional convergence against each continuous test is uniform
for $z=(z_1,z_2)$ with $z_2\ne0$.

**Proof.** Test a product of characters with indices $m_p$. Omit the
trivial characters. For a nonempty remaining list, all
$a_p=m_p\cdot c$ are nonzero in the field for large $q$. Write $X,Y$
for the two random rows. Except on an event of probability $O(1/q)$,
the character to average is
$$
               e_q\left(\sum_p a_p (p\cdot X)^2/(p\cdot Y)\right).
                                                                         \tag{17}
$$
In the conditional case choose coordinates over the rationals with
$k$ the first basis vector, reducing modulo sufficiently large primes.
Write $p=(p_0,p')$. Then $p'\ne0$, the first components of $X,Y$
are fixed to $z_1,z_2$, and the remaining coordinates are independent
uniform. The quadratic coefficient matrix in the free part of $X$ is
$$
                     \sum_p a_p\,\frac{p'(p')^T}{p_0z_2+p'\cdot Y'}.
                                                                         \tag{18}
$$
In the unconditional case use $p'=p$ and zero constant terms. The
linear denominators are pairwise nonproportional as affine polynomials,
since $z_2\ne0$ in the conditional case. The matrix is not identically
zero. Clear denominators and reduce modulo any one denominator.
The corresponding summand survives in some diagonal entry, since
the other factors are nonzero in this polynomial quotient.
Thus (18) is nonzero with probability $1-O(1/q)$, by the polynomial
zero bound at fixed degree, uniformly in $z$. The bound follows by
induction on the number of variables using the univariate root bound.
An empty list needs no estimate.

For a nonzero quadratic part, average in one direction with nonzero
quadratic coefficient, getting modulus at most $q^{-1/2}$. This follows
by squaring the one-variable sum and summing first over the base point
at fixed difference. Consequently (17) tends to zero. Approximation
by finite linear combinations of characters proves the lemma.
$\square$

## 5. Conditioning without concentrating on particular frequencies

Take the functions in Lemma 3 for the times just obtained. Use
mean-zero trigonometric polynomials $f_i$ bounded by one in absolute
value, of arbitrarily small $L^2$ distance to the sign functions.
Let $\mathcal P$ consist of the primitive integer representatives,
one up to sign for each direction in the union of their Fourier
supports. We use a common random translation $\zeta\in\mathbb T^b$
and additional translations $\Lambda_i\in\mathbb T^b$.
For $j=1,\ldots,b$ draw the columns $(\Lambda_{ij})_i$ independently
from Haar measure on $\mathcal H$, independently of $R_q$.
Then $\Lambda p$ denotes the $n$-tuple of shifts on mode $p$.

Choose a continuous nonnegative function $\kappa$ on $\mathcal H$,
of Haar integral one, supported in a sufficiently small neighborhood
of zero. Weight the joint choice of $R_q,\Lambda$ by
$$
 W=\prod_{p\in\mathcal P}
       \kappa\!\left(Y_p-t\varphi(p)-\Lambda p\right).               \tag{19}
$$
Lemma 4 gives $\mathbb E W\to1$. For the rest of the proof a choice
according to this weight uses the probability density $W/\mathbb E W$.
The translation $\zeta$ stays independent and uniform. At every
nonzero Fourier mode $k$ used by the polynomials, homogeneity and
(19) make
$$
       e_q(c_i\psi(R_qk))\,e(-k\cdot\Lambda_i)
                    \ \simeq\ e(t_i\varphi(k))                      \tag{20}
$$
on the support of the weight. Fix the finite supports first, then
shrink the neighborhood. This controls all integer multiples in those
supports, including negative ones.

We need a second property of the same weight. For each such $k$,
$$
       g_k(z)=\frac{\mathbb E[W\mid R_qk=z]}{\mathbb E W}
                      \longrightarrow 1\quad\text{in }L^2(G).        \tag{21}
$$
For $z_2\ne0$ integrate first over the remaining directions conditional
on $R_q k=z$. All factors other than the one parallel to $k$ give
$1+o(1)$ jointly by Lemma 4. This is uniform in the translations by
compactness and uniform continuity, or by a fixed trigonometric
approximation of $\kappa$. For the one parallel direction $p$, $Y_p$
is fixed, and $\Lambda p$ is Haar on $\mathcal H$ since $p$ is primitive.
The remaining integral is one. The exceptional line $z_2=0$ has
probability $1/q$, and $W$ is bounded independently of $q$.
This proves (21). In particular the phase conditioning preserves
the uniform marginal of an individual mode asymptotically even when
tested against any sequence of functions bounded in $L^2$.

## 6. From the torus to Boolean scores

On the finite fibers use the bounded real functions
$$
        X_i(z)=f_i\!\left(R_q^T z/q+\zeta-\Lambda_i\right).           \tag{22}
$$
All field coordinates are mapped to the torus using representatives
divided by $q$. With probability $1-o(1)$, the distinct frequencies
in the finite supports have distinct images under $R_q$, including
separation from zero. Indeed each fixed nonzero difference has collision
probability $q^{-2}$ before the bounded weighting. On this event
Parseval, (20) and the common $\zeta$ show that (2) is arbitrarily
close to the target Gram matrix in (8). The same holds in expectation
as the inner products have absolute value at most one.

For Theorem 1 replace the polynomials by the original torus sign
functions using the same map and translations. The expected squared
$L^2(G)$ error of each replacement is its squared torus error by the
uniform $\zeta$, conditionally on $R_q,\Lambda$. There is therefore
a noncolliding realization with all replacement errors small.
Orthogonality of $U_c$ and Cauchy–Schwarz give the desired Gram
approximation by actual signs. Every matrix (2) already has diagonal
one and is positive semidefinite. Compactness of the target set
upgrades approximation of fixed Gram matrices to Hausdorff convergence
by a finite net. Since the argument works on a further subsequence
of any sequence of labels and primes, this also proves uniformity.
Maximizing (6) proves the remaining equality of (4).

For (5), retain the bounded polynomials in (22). Let $\xi_a(z)=e_q(a\cdot z)$
and use the complex inner product with conjugation in the first argument.
Put
$$
           d_i(a)=\langle\xi_a,(D_i/q)\xi_a\rangle_{L^2(G)} .
$$
These Fourier diagonal elements have average zero by the zero trace.
Moreover
$$
 \frac1{q^2}\sum_a |d_i(a)|^2
           \le \frac{\|D_i\|_F^2}{q^4}\le1 .                       \tag{23}
$$
Averaging over $\zeta$ kills every off-diagonal Fourier term, even
in the event of collisions. With $\mathbb E_W$ denoting weighted
expectation, (21) and (23) give
$$
 \mathbb E_W\langle X_i,(D_i/q) X_i\rangle_{L^2(G)}
       =\sum_{k\ne0}|\widehat f_i(k)|^2\,
                     \mathbb E_{a\in G}[g_k(a)d_i(a)]=o(1).         \tag{24}
$$
There is no constant mode and the sum is finite. The order of limits
is important. The polynomials and the weight are fixed before $q$
increases, so no bounded-operator-norm assumption on $D_i/q$ is needed.

Choose vectors attaining $v(A)$ and the orientation of their score.
In that orientation the expected normalized cross score is at least
$v(A)$ minus an arbitrarily small error, by (6), (8), (20) and (22).
The within-fiber contribution is (24) summed with factor $1/(2n^{3/2})$.
Conditional on the bounded inputs, round each entry independently to a
sign with that mean. The full score is unchanged in expectation because
the diagonal is zero. Some sign choice attains at least the expected
oriented value. Letting the tolerance decrease proves (5), again
uniformly by the subsequence argument. $\square$

## 7. What is decided

**Five vertices.** Put positive signs on the cycle and negative signs
on its complement. All row sums vanish. Up to overall reversal,
flipping zero or one spin from all plus gives zero, and flipping two
gives $\pm4$. Every order-five signing has second moment $10$ and
even scores, so this signing is an exact minimizer. Here
$A^2=5I-J$, where $J$ is all ones. The spectral bound gives
$v(A)\le1/2$ and the correlation matrix
$\frac54(I-J/5+A/\sqrt5)$ gives equality. Thus for the completions
in Section 2,
$$
 a_{\rm line}(B)\longrightarrow\frac4{5\sqrt5},\qquad
 \liminf_q a(B)\ge\frac12.
$$
The gain cannot come from a single direction per vertex, even if
the directions are different at every vertex.

**Every source.** For any complete signing and $n\ge2$, the two
matrices $\frac12(I\pm A/\sqrt{n-1})^2$ are positive semidefinite with
diagonal one. Subtract their oriented tests before taking absolute
values to get
$$
                   v(A)\ge\frac12\sqrt{1-1/n}.                      \tag{25}
$$
Consequently for any sequence of exact minimizers (indeed, any
sources), and any completions satisfying (3) as $q\to\infty$ at fixed
$n$, the iterated lower limit of $a(B)$, first in $q$ and then in $n$,
is at least $1/2$. For completeness one can choose the within-fiber
blocks with norm at most $8q$ by a random-sign $1/4$-net bound.
For a unit vector the probability of absolute quadratic test above
$4q$ is at most $2e^{-4q^2}$ by Hoeffding, and the net has at most
$9^{q^2}$ points. These blocks change normalized scores by at most
$4/\sqrt n$. Thus the cross-only equality gives the full value
up to a vanishing error in this iterated limit with such completions.

In fact the **best iterated value of the family is exactly $1/2$**.
For each fixed $n$ take the infimum, over all choices of source,
labels and completions satisfying (3), of $\liminf_{q\to\infty}a(B)$.
The source may even vary with $q$ since there are finitely many at
order $n$. Equations (5) and (25) give a lower bound
$\sqrt{1-1/n}/2$. For the upper bound, [CORE, §6](../CORE.md)
gives source signings of operator norm $(1+o(1))\sqrt n$ by principal
restriction. Their vector values are at most $1/2+o(1)$ by testing a
positive semidefinite matrix of trace $n$. Use (3), (4) and the
$4/\sqrt n$ estimate. The sandwich works also with an inner limsup.

The separate [strict upper draft](NOTE_2026-12-12_STRICT_UPPER.md)
gives $\limsup_N\alpha_N<1/2$ subject to review. Combined with that
result, even starting from exact minimizers cannot make this family
asymptotically optimal in the iterated regime. The earlier
[orthogonal lift obstruction](NOTE_2026-12-13_ORTHOGONAL_LIFT_GAP.md)
used specially planted sources and arbitrary frames. Here the sources
are arbitrary and the frames are specific.

**Scope.** The proof gives no rate uniform in growing $n$ and does
not address every joint choice $q=q(n)$. It makes no claim about
arbitrary other matrices of order $nq^2$. In particular it settles
the mixed-direction question for this lift and proves neither
convergence nor nonconvergence of the original sequence.

## 8. A finite comparison with no limit estimates

Here are two integer certificates for $n=q=5$. Label the five vertices
$i=0,\ldots,4$ by $c_i=i$ and use the five-cycle signing
$A_{ij}=\chi(j-i)$. Coordinates $(i,x,y)$ have index $a=25i+5x+y$.
List a spin vector by five hexadecimal masks. Bit $5x+y$ set means
spin $+1$, and a clear bit means $-1$.

For the **ideal real cross matrix** use zero diagonal blocks and (7)
multiplied by $A_{ij}$ with $c=j-i$, acting by convolution.
The exact one-direction maximum of $|Q|$ is $4q^3=500$ by (6).
The following masks give $Q=624$.

    169c178  fb2739  e574bd  62fa9c  474252

For the **complete signing**, at entries $a<b$ write
$(r,s)=(x_a-x_b,y_a-y_b)$. Fill within a fiber by
$\chi(r^2-2s^2)$, nonzero for every distinct pair.
Between fibers replace (7) by $1$ if $r=0$ and multiply the result
by $A_{ij}$. For all remaining zeros use the following deterministic
sign directly, with products reduced modulo $2^{32}$.
The operations are unsigned right shift and bitwise xor.

    z = (125*a + b + 1) * 0x9e3779b9
    z = (z xor (z >> 16)) * 0x7feb352d
    z = (z xor (z >> 15)) * 0x846ca68b
    sign = +1 if z >= 2^31 else -1

Reflect across the diagonal. This specifies a finite filling. The
independent convolution rounding in Section 2 is used for the
all-prime existence proof.

| Input in the complete signing | Masks in fiber order | $Q$ |
|---|---|---:|
| One direction per fiber | `6318c6 c6318c 19ce739 19ce739 739ce7` | $996$ |
| Mixed | `19ce739 1c5d976 6318c6 c314c6 198e9b9` | $1008$ |

The second input also gives $576>500$ on the ideal cross matrix.
We only need a lower witness for the unrestricted maximum.

The [integer checker](../tests/test_fourier_sign_grams.py) proves the
one-direction maximum on the complete signing is exactly $996$.
There are $182$ choices per fiber after removing duplicates among the
six directions with $32$ words each. For each orientation absorb
terms incident to an already chosen fiber into the constant or into
single-fiber scores $u_j$. With remaining indices $j$ and pair scores
$P_{jk}$, a valid upper bound on their contribution is
$$
       \sum_j\max_a\left(u_j(a)+\sum_{k>j}\max_b P_{jk}(a,b)\right).
$$
Each term replaces its later endpoint by the best possible one for
that term. The checker branches only if this exceeds the remaining
budget, and is exact with just two indices left. Simultaneous negation
lets it fix the first spin. All entries, witnesses and bounds are
computed by integer arithmetic. The other tests verify the kernel
action and rational identities in the slab construction. These tests
do not verify the asymptotic steps.

From the repository root run

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -m unittest discover \
      -s tests -p 'test_fourier_sign_grams.py' -v
