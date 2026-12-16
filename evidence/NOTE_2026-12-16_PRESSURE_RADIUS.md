# Where the fair pressure series first breaks down

16 December 2026. Analytic draft for independent review.

The [pressure](NOTE_2026-12-16_PRESSURE_SERIES.md) has a limit
for every fixed Taylor coefficient. For the actual finite functions
the Taylor radius shrinks to zero. Even its first correction can
be read from a scalar integral. We need to handle both a zero
from one rare signing and the possibility of cancellation in the
average over **all** signings.

## 1. Statement

Let $A$ have independent fair signs above the diagonal, reflected
below it, with zero diagonal. For independent uniform spins
$x_i=\pm1$ put
$$
 Q_A(x)=\sum_{i<j}A_{ij}x_ix_j,\qquad
 Z_s(A;c)=\mathbb E_x e^{sc Q_A(x)/\sqrt n}\quad(s=\pm1).
$$
Fix $d,\lambda>0$. Near $c=0$ use the branches with logs zero at
the origin and powers equal to one there. Write
$$
 \begin{aligned}
 H_A(c)&=\tfrac12\left(Z_+(A;c)^{d/n}+Z_-(A;c)^{d/n}\right),\\
 F_d(A;c)&=(n/d)\log H_A(c),\\
 V_n(c)&=-\frac{1}{\lambda n^2}\log\mathbb E_A
                        \exp(-\lambda n F_d(A;c)).
 \end{aligned}                                                     \tag{1}
$$
Equivalently $F_d=a+(n/d)\log\cosh(db/n)$ where $a,b$ are the
half-sum and half-difference of the two spin logs. These expressions
agree on the real axis with ordinary real logs.

Define the entire function
$$
 \Psi(z)=\frac1{\sqrt{2\pi}}\int_{\mathbb R}
                       e^{zy^2/2-y^4/12}\,dy,\qquad
 a_*=\min_{\Psi(z)=0}\Re z .
$$

**Theorem.** We have $0<a_*<\infty$. The Taylor radius $R_n$
of $V_n$ at zero satisfies
$$
             \boxed{ R_n=n^{-1/2}+a_*n^{-1}+o(n^{-1}) . }          \tag{2}
$$
The same formula holds for the distance to the nearest zero of
any of the $Z_s$, minimized over signings and orientations.
This gives no divergence assertion on the positive real axis.

Write $t=\sqrt n\,c$ and
$W_B(t)=\mathbb E_x e^{t x^T B x/2}$, where $B=sA/n$.
On $|t|\le 1+b/\sqrt n$, for any fixed $b<a_*$, we will prove
uniformly
$$
 \begin{gathered}
 W_B\ne0,\qquad |\log W_B|=O_b(\log n),\\
 \mathbb E_A e^{-\lambda n(F_d(A;t/\sqrt n)-D_n(t))}=1+o(1),
 \qquad D_n(t)=\binom n2\log\cosh(t/n).                           \tag{3}
 \end{gathered}
$$
The second line uses the fair probabilities. Near the upper
boundary it is enough to continue around one spin zero and
show that the outer sum cannot return to its original value.

## 2. The scalar integral

Differentiation under the integral is justified on compact sets
by quartic decay. We have $|\Psi(z)|\le C e^{C |z|^2}$ by
absorbing half the quartic. If it had no zeros it would have an
entire logarithm $g$ real at zero with $\Re g\le C(1+|z|^2)$.
On a circle of radius $R$ the nonnegative difference
$C(1+R^2)-\Re g$ has mean $C(1+R^2)-g(0)$ and Fourier coefficient
$-R^k[z^k]g/2$ for $k\ge1$. Letting $R\to\infty$ forces $g$ to
be quadratic or lower. This contradicts
$\Psi(-r)\sim r^{-1/2}$ as $r\to+\infty$ by Gaussian rescaling.

After the change $u=y^2/2$ the integrand including the Jacobian
on the half-line is a positive constant times
$u^{-1/2}e^{-u^2/3+u\Re z}e^{\mathrm i u\Im z}$.
For $\Re z\le0$ the amplitude decreases strictly, so the
imaginary part has the sign of $\Im z$ when nonzero. Pair
successive half-waves of the sine to see this. On the real axis
the integral is positive. Finally for $|z|\to\infty$ with
$\Re z$ bounded above,
$\Psi(z)\sim(-z)^{-1/2}$ with the principal square root.
Indeed rotate $y$ through
$\theta=-\operatorname{sgn}(\arg(-z))\pi/10$. The quartic
decays on the swept sector and
$\Re(-ze^{2\mathrm i\theta})\ge c_0|z|$ eventually for some
$c_0>0$. After rescaling by $|z|^{-1/2}$ the quartic can be
removed by dominated convergence with error $o(1)$ inside
the rescaled integral. The remaining Gaussian gives the formula.
Thus each half-plane $\Re z\le b$ has only finitely many zeros,
proving the assertion about $a_*$.

## 3. Spin sums away from a single large eigenvalue

We have $\mathrm{tr}\, B=0$, $\|B\|_F^2=1-1/n$ and squared row
norms at most $1/n$. For every fixed $\epsilon>0$, uniformly
when $|t|\le2$ and $\lambda_{\max}((\Re t)B)\le1-\epsilon$,
$$
 W_B(t)=\det(I-t B)^{-1/2}+O_\epsilon(n^{-1}).                      \tag{4}
$$
The determinant uses logs with real parts of $1-t\xi$ positive
for all eigenvalues $\xi$ of $B$. Its analytic log in (4) has
bounded absolute value by summing
$|\log(1-t\xi)+t\xi|\le C_\epsilon\xi^2$.

Replace one sign at a time by a standard Gaussian. With the chosen
coordinate left out, write $q=x^T B^{(-i)}x/2$ and
$h=\sum_{j\ne i} B_{ij}x_j$, where $q$ omits coordinate $i$.
The change after averaging that coordinate is
$e^{tq}(e^{t^2 h^2/2}-\cosh(th))$. The second factor is bounded
in modulus by $C h^4 e^{C h^2}$ by Taylor expansion and the
bound for $|h|\ge1$. For any fixed $p>1$ sufficiently close to
one, $\mathbb E e^{p(\Re t)q}=O_\epsilon(1)$ for all mixtures
of signs and Gaussians. Indeed replacing all remaining signs
by Gaussians increases this real average by
$\cosh v\le e^{v^2/2}$, and the Gaussian integral is bounded
by the same determinant argument on the submatrix with gap
at least $\epsilon/2$. The linear form $\sqrt n h$ has moment
generating function at most $e^{u^2/2}$ at real $u$, by
independence. Its absolute tail is at most $2e^{-r^2/2}$ at
$r$ by exponential Markov. Hence the conjugate Hölder norm of
$h^4 e^{C h^2}$ is $O_\epsilon(n^{-2})$ for large $n$.
Summing the $n$ errors proves (4). It also bounds the continued
log along the straight path from zero, by the same relative
estimate there.

## 4. A uniform approximation close to the exceptional point

By (4) and the squared norm, on $|t|\le1+O(n^{-1/2})$ the only
remaining sequences, after taking subsequences and replacing
$(t,B)$ by $(-t,-B)$ if needed, have
$$
 t\to1,\quad \rho=\lambda_{\max}(B)\to1,\quad
 B=\rho vv^T+E,\qquad \|v\|=1,\quad Ev=0,\quad \|E\|_F=o(1).
$$
Also $|v_i|\le1/(\rho\sqrt n)$ by the row norm,
$n\sum v_i^4\to1$ by this bound and Cauchy–Schwarz,
$\mathrm{tr}\,E=-\rho$ and $E_{ii}=-\rho v_i^2$.

Let $a=1/(\rho t)-1$. The two approximations we need are
$$
 \begin{array}{ll}
 W_B(t)=e^{-1/2} n^{1/4}\big(\Psi(-\sqrt n\,a)+o(1)\big)
                     & (\sqrt n\,|a|=O(1)),\\
 W_B(t)\sim e^{-1/2}(1-\rho t)^{-1/2}
                     & (\sqrt n\,|a|\to\infty).
 \end{array}                                                       \tag{5}
$$
The second line uses the principal square root. Both assertions
are sequential, so hold uniformly in the indicated limits. We
give the details as an absolute-value estimate on the original
real spin sum can lose the second approximation for complex $t$.

**Complex fields.** Use a scalar Gaussian integral for the
rank-one part. Completing the square first for real positive
$\rho t$ and then continuing gives
$$
 W_B(t)=\frac1{\sqrt{2\pi\rho t}}\int
 e^{-y^2/(2\rho t)}
 \prod_i\cosh(yv_i)\,T(y)\,dy,\qquad
 T(y)=\mathbb E_y e^{t x^TE x/2}.                                  \tag{6}
$$
Here $\mathbb E_y$ uses independent spins of means
$m_i=\tanh(yv_i)$ with possibly complex weights. The contour
can be any line $y=e^{\mathrm i\theta}r$, $r\in\mathbb R$,
$|\theta|\le\pi/10$, oriented in order of increasing $r$.
The original finite sum with the Gaussian factor permits this
rotation by Gaussian decay at infinity. These sectors have no
zeros of the hyperbolic cosines. The $m_i$ are bounded by an
absolute constant there, by continuity and the limits at infinity.

We claim, uniformly on these contours,
$$
 |T(y)|\le C\exp\left(C\|E\|_F\min(r^6/n^2,r^2)\right),\qquad
 T(y)=e^{-1/2}+o(1)\quad (|r|\le C_1n^{1/4}) .                      \tag{7}
$$
In the second assertion $C_1$ is any fixed constant. Here
one can use ordinary probability to represent the complex
moments. For each spin with mean $m$ take an independent variable
$X=R e^{\mathrm i u}$ on a circle with probability density
relative to uniform angle
$$
 1+2\Re\sum_{k\ge1} a_k R^{-k}e^{-\mathrm i k u},\qquad
 a_k=\begin{cases}1&k\text{ even},\\m&k\text{ odd}.\end{cases}
$$
An absolute $R$ large enough makes this density positive. Then
$\mathbb E X^k=a_k$ for every $k\ge1$. The variables are bounded,
so for fixed $n,y$ Taylor expansion reproduces the entire average
in (6).

Write $\xi_i=X_i-m_i$, independent centered bounded complex
variables. Keep the diagonal as the constant $-\rho$ **before**
making this replacement. For $E_0$ equal to $E$ with diagonal
set to zero the remaining polynomial is
$$
      m^T E_0m+2(E_0m)^T\xi+\xi^TE_0\xi .
$$
Since $Ev=0$ and
$\|m-yv\|\le C\min(|r|^3/n,|r|)$ by the Taylor estimate for
$\tanh$ and the bound on $v_i$, we have, for $U=\min(|r|^3/n,|r|)$,
$$
 |m^T E_0m|\le C\|E\|_F U^2+C\min(r^2/n,1),\qquad
 \|E_0m\|\le C\|E\|_F U+C\min(|r|/n,1/\sqrt n).
$$
The last terms use the diagonal bound and
$\|m\|\le C\min(|r|,\sqrt n)$.

For clarity, for any fixed $L>0$ the absolute exponential moments
of the linear and quadratic random terms are bounded by
$$
 \mathbb E e^{L |w^T\xi|}\le4e^{C_L\|w\|^2},\qquad
 \mathbb E e^{L|\xi^T E_0\xi|}\le 4e^{C_L\|E_0\|_F^2}
$$
for all sufficiently large $n$. To see the first bound, use
$|z|\le|\Re z|+|\Im z|$ and the four choices of signs. Each
real centered summand bounded by $b$ has exponential moment
at most $\cosh b\le e^{b^2/2}$ by the chord inequality.
For the second bound split the indices by independent fair
coins into $I,J$. The quadratic form is four times the mean
of $\xi_I^T E_0[I,J]\xi_J$ over the split. Apply Jensen, then
the first bound conditionally to get at most
$4\mathbb E\exp(C_L\|E_0[I,J]\xi_J\|^2)$. For the latter use
a real standard Gaussian vector $g$ on the real and imaginary
parts, writing $e^{C_L\|u\|^2}=\mathbb E_g
e^{\sqrt{2C_L}\langle g,u\rangle}$. The chord bound conditionally
on $g$ gives an upper bound $\mathbb E_g e^{C'_L\|M^Tg\|^2}$
where $M$ is the real representation of $E_0[I,J]$. By Gaussian
integration this is at most $e^{C''_L\|E_0\|_F^2}$ since
$\|M\|_F^2\le2\|E_0\|_F^2=o(1)$.

These estimates and Cauchy–Schwarz give the first bound of (7).
For $|r|\le C_1 n^{1/4}$ both deterministic bounds tend to zero.
The linear and quadratic terms tend to zero in second moment
by independence and centering, since only equal unordered pairs
contribute for the latter. The exponential bounds give uniform
integrability. Restoring the diagonal constant proves (7).

**Decay and scaling.** For $|\theta|\le\pi/10$ we have
$$
 \log|\cosh(e^{\mathrm i\theta}u)|
 \le \tfrac12 u^2\cos(2\theta)-c_1\min(u^4,u^2)
                                                        \quad(u\in\mathbb R)
$$
for some absolute $c_1>0$. Indeed the square of the modulus equals
$(\cosh(2u\cos\theta)+\cos(2u\sin\theta))/2$.
Compare its coefficients with $e^{u^2\cos(2\theta)}$. The term
at degree two is equal. At $2k$, $k\ge2$, the coefficient is
at most $2^{2k-1}/(2k)!$ using
$\cos^{2k}\theta+\sin^{2k}\theta\le1$.
For $k=2$ use the sharper factor
$1-\tfrac12\sin^2(2\theta)=(1+\cos^2(2\theta))/2$ to get
strict inequality since $\cos^2(2\theta)>1/2$.
For $k\ge3$ the crude bound is already strict by checking
$k=3$ and ratios. This gives strictness on compact sets away
from zero, with a uniform fourth-order gain near zero. At
infinity use $\log|\cosh(e^{\mathrm i\theta}u)|\le|u|$.
At least a fixed positive proportion of the $|v_i|$ are
at least $1/(2\sqrt n)$ by their upper bound and unit norm.
Thus the summed gain is at least $c_2\min(r^4/n,r^2)$.
It absorbs the extra exponent in (7), and the integrand in (6)
has modulus at most
$$
 C\exp\left(-\tfrac12\Re(a e^{2\mathrm i\theta})r^2
                              -c_3\min(r^4/n,r^2)\right).
$$
In the first case of (5) take $\theta=0$ and $r=n^{1/4}u$.
This gives integrable tails uniformly, using the quartic
bound up to $|r|=\sqrt n$ and Gaussian decay thereafter.
On bounded $u$, Taylor expansion of the log of the product
gives $y^2/2-y^4\sum_i v_i^4/12+O(|y|^6/n^2)$. Apply (7)
to obtain the first line of (5).

In the second case $\Re a\ge-O(n^{-1/2})-O(|a|^2)$ since
$|1+a|\ge 1-O(n^{-1/2})$. Hence for
$\theta=-\operatorname{sgn}(\arg a)\pi/10$ we have
$\Re(a e^{2\mathrm i\theta})\ge c_4|a|$ eventually. Rescale by
$r=|a|^{-1/2}u=o(n^{1/4})u$ and use Gaussian domination.
On bounded $u$ the quartic now vanishes in the limit. Integrating
the complex Gaussian gives the second line of (5).

## 5. Uniform logarithms and the fair average

Fix $b<a_*$. In the bounded case of (5) on the disk in (3),
$\Re(-\sqrt n a)\le b+o(1)$ by the same bound on $|1+a|$
and $\rho\le1$. The limiting integral is bounded away from
zero on the compact sets involved. The other case of (5)
and (4) now exclude any sequence of spin zeros on this disk.

To bound the log, follow the segment from $0$ to $t$. We
detail the argument bound since absence of zeros alone would
not supply it. The part with $\Re(\rho t')\le1-\delta$ on
the segment has bounded argument by (4) for each fixed
$\delta>0$ in the exceptional case $t\to1$, $\rho\to1$.
For sufficiently small fixed $\delta$ and sufficiently large
fixed $M$, on the remaining segment where
$\sqrt n|1-\rho t'|\ge M$ the ratio to the second approximation
in (5) stays within $1/2$ of one. Otherwise a diagonal sequence
$\delta\to0$, $M\to\infty$ contradicts (5).
The principal argument of $1-\rho t'$ is continuous there
for $M>|b|+1$. On the interval with
$\sqrt n|1-\rho t'|\le M$ use the first approximation in (5).
Its limiting function has a continuous log on
$\Re z<a_*$, bounded on the compact set needed. These intervals
give bounded total net change in argument since a straight
segment meets a disk in an interval, and each relative error
lies in a disk about one of radius $1/2$. The moduli in
(4)–(5) are bounded below by a positive constant and above by
$O(n^{1/4})$ on the indicated pieces. This proves the first
line of (3), also when the opposite orientation is exceptional.

Consequently $H_A$ is uniformly $1+O((\log n)/n)$, and $F_d$
is analytic and $O(\log n)$ on this disk. Two stronger estimates
on most signings will handle its exponential. Put $K=\|A\|_{\rm op}$.
First, if $K\le n/4$, (4) and the even part of the log determinant
give
$$
 |F_d-D_n|\le C_d(n^{-1}+K^2/n^2).                                 \tag{8}
$$
Indeed the degree two term is $t^2(1-1/n)/4$, within $O(n^{-2})$
of $D_n$. The remaining even traces have total contribution
$O(K^2/n^2)$ by $\mathrm{tr}(B^2)\le1$ and the geometric series.
The spin logs are bounded, so the correction to their half-sum
is $O_d(1/n)$.

Second, at any one point of the disk, with uniform constants,
$$
             \mathbb E_A|e^{-D_n} W_B(t)-1|^2=O(n^{-3}).           \tag{9}
$$
Indeed the expansion in distinct edge factors
$1+s A_{ij} x_i x_j\tanh(t/n)$ retains exactly the even-degree
edge sets, and their sign products are orthogonal. For the
squared weights put $u=|\tanh(t/n)|^2=O(n^{-2})$. Every
nonempty even-degree set decomposes into distinct simple
cycles. Summing over arbitrary sets of cycles bounds the
left side by $\exp(\sum_{\ell\ge3}(nu)^\ell)-1$ since at
most $n^\ell$ cycles have length $\ell$. The same estimate
holds on $|t|\le2$. By the Cauchy formula on the latter circle
and Cauchy–Schwarz it also holds with the supremum over
$|t|\le3/2$ taken inside the expectation. Thus with probability
$1-o(1)$ both ratios are within $n^{-5/4}$ of one uniformly.
On that event $n|F_d-D_n|=o(1)$ by the branches at zero.

For the remaining signings use the elementary tail
$$
             \Pr\{K>r\}\le2\exp(n\log9-r^2/16).
$$
A maximal $1/4$-separated set on the unit sphere has size
at most $9^n$ by volume, and approximating a maximizing
unit vector by this set loses at most $K/2$ in the absolute
quadratic form. For a fixed unit vector the squared coefficients
of the independent signs sum to at most two, giving the tail
by $\cosh u\le e^{u^2/2}$ and exponential Markov.
The event $K>n/4$ costs $e^{-\Omega(n^2)}$ against the bound
$e^{O(n\log n)}$ for the exponential in (3). On
$C_5\sqrt n<K\le n/4$ use (8) on successive bands
$r<K\le2r$, starting at $r=C_5\sqrt n$. Their contributions
sum to $o(1)$ by the same tail against $e^{O(1+r^2/n)}$
for sufficiently large fixed $C_5$. On $K\le C_5\sqrt n$
the exponential is bounded, and (9) gives convergence to one.
This proves (3), hence the lower bound in (2).

## 6. A simple spin zero survives averaging

Integration by parts in the integral for $\Psi$ gives
$\Psi+2z\Psi'-(4/3)\Psi''=0$. Its zeros are simple, since
a vanishing value and derivative would force all derivatives
to vanish. Choose one such zero $\zeta$ with $\Re\zeta=a_*$.
For $A$ all positive and $s=1$ we have $\rho=1-1/n$.
By (5), uniformly for bounded complex $u$,
$$
        e^{1/2} n^{-1/4} W_B(1+u/\sqrt n)\to\Psi(u).
$$
The argument principle on arbitrarily small fixed circles
about $\zeta$ therefore gives a zero at
$t_n=1+(\zeta+o(1))/\sqrt n$. This proves the spin upper bound.

Every board and orientation vanishing at $t_n$ has **simple**
multiplicity there for all sufficiently large $n$. Indeed
on any such sequence (4) forces $\rho\to1$ and the second
line of (5) forces $\sqrt n(1-\rho)$ bounded. Passing to
a subsequence on which it tends to $h\ge0$, the rescaled
spin sums above converge on compact sets to $\Psi(u-h)$.
Thus $\Psi(\zeta-h)=0$, so $h=0$ by minimality of $a_*$.
The derivatives also converge by the Cauchy formula, giving
simplicity. The condition $\rho\to1$ and the squared norm
exclude zeros of both orientations of one board at $t_n$.

Take a small circle around $t_n$ excluding all other spin zeros
on and inside it, for this fixed $n$. Follow the real segment
from zero to one, then a straight segment to a point $w$ of
this circle avoiding all spin zeros, go once around it
counterclockwise and retrace the segments. The circle can
be arbitrarily small as there are only finitely many spin
sums at fixed $n$, each analytic and nonzero at zero. Choose
a direction from one avoiding the finitely many forbidden
rays in the region used. On the little disk, for each spin
sum divide out $t-t_n$ if it vanishes at the center and
otherwise leave it unchanged. By shrinking the disk, each
resulting nonzero function varies from its central value by
at most half that value in modulus. Its argument varies by
at most $\pi$ on the disk.

Along this loop each spin sum has continuous argument
$O(\log n)$ in modulus starting at zero. To check the straight
segment from one, consider the analytic function
$$
 P(u)=\tfrac12[W_B(1+u(w-1))+W_B(1+u(\bar w-1))].
$$
For real $u\in[0,1]$ this is the real part along the segment.
At zero it is at least one by Jensen. For $|u|\le2$ it is
$O(n^{1/4})$ uniformly by (4)–(5), which bound the modulus
also for $|t-1|\le C/\sqrt n$ with any fixed $C$. It has
$O(\log n)$ zeros on the unit disk. Indeed divide $P(2u)$
by $(u-w')/(1-\bar w' u)$ for each zero $w'$ with
$|w'|\le1/2$, counting multiplicity. Each division at least
doubles the central modulus, and leaves the boundary modulus
on the unit circle unchanged. Apply the maximum principle.
Between consecutive zeros of the real part the argument
remains in a half-plane and its net change has magnitude at
most $\pi$. The return segment has the same estimate and the
circle adds at most $3\pi$ by the simple factorization.
This proves the argument bound.

After multiplying the arguments by $d/n$, both continued
powers in $H_A$ stay in the right half-plane, and so does
$H_A$. Its log stays principal. On returning to zero the
boards with no spin zero at $t_n$ still give one in the
outer sum. Every board with a zero gives the **same** value
$$
 \exp\!\left[-\frac{\lambda n^2}d
         \log\left(e^{\mathrm i\pi d/n}\cos(\pi d/n)\right)\right].
$$
Its modulus is strictly greater than one. Since the all-positive
board has positive mass, the average does not return to one.
If $\sqrt n\, R_n>|t_n|$, the loop could be taken inside the
disk where $\exp(-\lambda n^2 V_n(t/\sqrt n))$ is analytic
and single valued. This contradicts uniqueness of analytic
continuation of its germ at zero. Thus
$\sqrt n\, R_n\le|t_n|=1+(a_*+o(1))/\sqrt n$, proving (2).

The argument concerns the exact finite functions including
exceptionally rare signings. A limit on the real line could
still be analytic near zero. The [second law with matching
coefficients](NOTE_2026-12-16_MATCHED_PRESSURE_COEFFICIENTS.md)
illustrates a different limitation when passing to large real
arguments.
