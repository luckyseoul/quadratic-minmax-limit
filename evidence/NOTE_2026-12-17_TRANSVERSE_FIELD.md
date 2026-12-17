# Comparing orders by allowing single-spin moves

17 December 2026. Analytic draft for review.

Add a transverse field to the maximizing problem, or equivalently
charge a player for the squared variation of an amplitude on the
spin cube. This gives an approximation to the hard problem with
the following deletion bounds.

* At a single deletion a two-dimensional subspace gives a
  sufficient test on the smaller game's optimal state. At low
  field this test uses the **root mean square** of the removed
  row, even for a field concentrated on rare spins.
* One can use several rows together by varying each new spin
  separately with the old spins. The cost of moving an old
  spin is at most the sum of its separate costs.
* A spectral test accounts for the part of the change that
  these constructions miss. The eigenvector used for the
  test need not be optimal for the smaller game.

The approximation uses the [cubic penalty](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#1-a-penalty-independent-of-the-order).
None of the sufficient tests below is known uniformly at optima.

## 1. Charging variation on the cube

For a complete signing $A$ on $n$ vertices, let
$Q_A(x)=\sum_{i<j}A_{ij}x_ix_j$ and $\Phi(A)=\max_x |Q_A(x)|$
over spins $x_i=\pm1$. Use counting measure on the cube and
$X_j f(x)=f(x^j)$, reversing spin $j$. For $T\ge0$ and $s=\pm1$
set
$$
 \begin{aligned}
 D&=\sum_{j=1}^n(I-X_j),&
 H_s(A,T)&=sQ_A-TD,\\
 U_s(A,T)&=\lambda_{\max}(H_s(A,T)),&
 U(A,T)&=\max_s U_s(A,T).
 \end{aligned}
$$
Here $Q_A$ is a diagonal multiplication operator. The player
chooses $s$ and a unit vector $f$. Taking absolute values of
$f$ can only increase the score
$$
  \langle f,H_s f\rangle=
  \mathbb E_{f^2}sQ_A-\tfrac T2\sum_{x,j}|f(x)-f(x^j)|^2 .
$$
At positive $T$ the optimal $f$ for each $s$ can be taken
strictly positive and is then unique. Indeed the eigenvector
equation at a zero of a nonnegative maximizer forces zeros on
all neighbors. Connectedness implies positivity and subtracting
an appropriate multiple of one positive vector from another
proves uniqueness.

Use a single $K\ge 1$ and put
$$
   F_n=\min_{A,T\ge0}\big(U(A,T)+K^2 T^3/3\big),\qquad
   m_n=\min_A\Phi(A).
$$
The notation means to minimize over complete signings and
nonnegative temperatures. Testing an amplitude on a single spin
configuration gives $U(A,T)\ge\Phi(A)-nT$. Uniform amplitudes
give zero. Hence the minimum is attained and
$$
         m_n-\frac{2n^{3/2}}{3K}\le F_n\le m_n .                    \tag{1}
$$

For $n\ge2$ each minimizing $T$ is positive. At $T=0$ every
maximizing amplitude in an active orientation is supported on
winners. No such unit amplitude is constant, since $\Phi(A)>0$
and the mean of $Q_A$ is zero. Its variation $\langle f,Df\rangle$
is therefore positive, uniformly over this compact set. Limits
of maximizing amplitudes as $T$ decreases to zero belong to
that set, so the value decreases initially. At positive $T$,
$U_s'=-\langle f,Df\rangle$ by uniqueness and comparison at two
temperatures. This gives, for a mixture of active orientations,
$$
   K^2 T^2=\mathbb E_s\langle f_s,Df_s\rangle\le n,\qquad
   F_n=\mathbb E_{s,f_s^2}sQ_A-\tfrac23 K^2T^3 .                    \tag{2}
$$
Indeed the two one-sided derivatives at the minimum bracket
zero. Every overlap $\langle f_s,X_j f_s\rangle$ is nonnegative.
Extending by a uniform amplitude on new spins shows $F_n$ is
nondecreasing in $n$.

There is also a uniform lower bound $T\ge c_0\sqrt n/K$ at a
joint minimum for $K\ge100$ and large $n$. To see this, let
$z_j$ be the conditional mean of spin $j$ given all the others
at $f_s^2$. Then
$$
   \langle f_s,X_j f_s\rangle
                  =\mathbb E\sqrt{1-z_j^2},\qquad
   \sum_j\mathbb E z_j^2\le 2\langle f_s,D f_s\rangle.
$$
The entropy deficit of $f_s^2$ from the uniform spins is at most
$\sum_j\mathbb E z_j^2$ by the chain rule, conditioning on more
variables and bounding the binary relative entropy by the
chi-square divergence $z_j^2$. Use the [prediction
estimate (6) and following active-set bound](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#2-a-dimension-independent-temperature-range)
on the mixture in (2), whose total deficit from uniform,
including the orientation, is at most $2K^2 T^2+\log 2$.
The score cap $\Phi(A)\le(3/5)n^{3/2}$ and mean deficit
$\Phi(A)-\mathbb E_{s,f_s^2}sQ_A\le n^{3/2}/100$ hold by (1),
(2) and [CORE §6](../CORE.md). Thus $2K^2 T^2+\log2>n/400$,
so e.g. $c_0=1/30$ works eventually.

## 2. One vertex and the field seen by a surviving spin

Take $B=A^{-i}$, $T>0$ fixed and $s$ an orientation attaining
$U(B,T)$. Put $H=H_s(B,T)$, $u=U(B,T)$, let $f$ be the positive
unit maximizing vector for $H$, and define
$$
 \begin{aligned}
 W(x)&=s\sum_{j\ne i}A_{ij}x_j,&
 v&=\mathbb E_{f^2} W^2,&
 l&=\sum_{j\ne i}\langle f,X_j f\rangle,&
 L&=uI-H .
 \end{aligned}
$$
In the uniform and alternating basis on spin $i$, the full
operator minus $uI$ is
$$
         \begin{pmatrix}-L&W\\W&-L-2T I\end{pmatrix}.               \tag{3}
$$
For any function $a$ on the smaller cube we have
$$
 \langle af,L af\rangle
    =\tfrac T2\sum_{x,j\ne i} f(x)f(x^j)(a(x)-a(x^j))^2.             \tag{4}
$$
Subtract $\langle a^2 f,Lf\rangle=0$ and symmetrize the
off-diagonal entries. In particular for $a=W$ this is $2Tl$.
Restrict (3) to the two orthonormal vectors $(f,0)$ and
$(0,Wf/\sqrt v)$. The resulting matrix has diagonal $0,-2T(1+l/v)$
and off-diagonal $\sqrt v$. Thus for every $p>0$,
$$
 \boxed{\quad
 v\ge p^2+2Tp(1+l/v)
    \quad\Longrightarrow\quad U(A,T)-U(B,T)\ge p .
 \quad}                                                           \tag{5}
$$
Here $v>0$ by full support when $n\ge2$. The second vector need
not give a nonnegative joint amplitude, since absolute values
can only improve the Rayleigh quotient.

More generally, abbreviate $L_b=L+b I$. The exact threshold in
this orientation is
$$
 U_s(A,T)-u\ge p
    \quad\Longleftrightarrow\quad
       \|L_{p+2T}^{-1/2}W L_p^{-1/2}\|_{\rm op}\ge1 .               \tag{6}
$$
Indeed (3) lies strictly below $pI$ exactly when its negative
after subtraction of $pI$ is positive definite. Use the Schur
complement. Testing only $f$ on the right yields the sufficient
condition $\langle Wf,L_{p+2T}^{-1}Wf\rangle\ge p$, which already
implies at least as much as (5) by Cauchy–Schwarz. The norm in (6)
also allows a change in the first component. If the opposite
orientation has smaller pressure on $B$ one may test that
orientation using its own $u$ and adding $U(B,T)-u$ to $p$.
Taking the better of the two tests is then exact.

For a minimizer in (1), a sufficient hypothesis for convergence
at fixed $K$ would be (5) or (6) on at least one row at all large
orders with
$$
       p=\frac{3F_n}{2n}-\frac{C_K\sqrt n}{(\log n)^2}.              \tag{7}
$$
In fact the cubic term cancels at the common $T$ so
$F_n-F_{n-1}\ge p$. Summing the normalized inequalities from
large to small as in [the deletion proof](NOTE_2026-12-16_SHRINKAGE.md#4-what-would-suffice-for-convergence)
proves the assertion. By (1) arbitrarily large fixed $K$ suffice
for the original problem. The scale required in (5) can be read
off directly. Since $l\le n-1$, $T\le\sqrt n/K$ and
$F_n\le(1/2+o(1))n^{3/2}$, for any $\epsilon>0$ and $K$ sufficiently
large depending on it,
$$
                v/n\ge 9/16+\epsilon                               \tag{8}
$$
would work even at the neutral price. A restriction with a
large field on some spin need not give (8) on the maximizing
state of the smaller game.

Indeed (8) **cannot hold at every large order** for a fixed
$\epsilon>0$ and sufficiently large fixed $K$. It would give
$p\ge(3/4+\epsilon')\sqrt n$ for a fixed $\epsilon'>0$ by (5)
at every large order. Summing the increments would contradict
$\limsup F_n/n^{3/2}\le1/2$. The comparison to seek is with the
actual moving threshold (7), including the possible improvement
in (6).

## 3. Simultaneous tests on a block

Take a nonempty set $S$ of $t<n$ vertices and put $B=A[S^c]$,
$W_i(x)=s\sum_{j\notin S}A_{ij}x_j$ for $i\in S$.
Take $f,s,H,u$ as in §2, now on $B$. Choose for each $i\in S$
a function $\theta_i$ of the remaining spin $x$, with values
in $[-\pi/2,\pi/2]$. Then
$$
 \begin{aligned}
 U(A,T)-u&\ge -\Phi(A[S])+\sum_{i\in S}\mathcal G_i(\theta_i),\\
 \mathcal G_i(\theta)&=\mathbb E_{f^2}
         [W_i\sin\theta-T(1-\cos\theta)]\\
 &\quad -T\sum_{x,j\notin S} f(x)f(x^j)
             \left[1-\cos((\theta(x)-\theta(x^j))/2)\right].
 \end{aligned}                                                       \tag{9}
$$
Each angle can be optimized independently. For example, given
$a>0$, choose $\theta_i(x)=\arctan(W_i(x)/a)$. Then
$$
 \mathcal G_i(\theta_i)
  \ge\mathbb E_{f^2}\left[\frac{W_i^2+Ta}{\sqrt{W_i^2+a^2}}-T\right]
       -\frac{T l}{2a^2}.                                          \tag{10}
$$
Here $l$ is defined on $B$. Use the Lipschitz bound $1/a$ for
the angle as a function of the field, the field change of
magnitude two and $1-\cos z\le z^2/2$.

**Proof of (9).** Given $x$, use a product unit amplitude on
new spins $y_i$ with entries
$$
        u_i(x,y_i)=\sqrt{(1+y_i\sin\theta_i(x))/2}
$$
and multiply it by $f(x)$. The diagonal cross score and new
flip contributions give the first expectation in (9). The
internal score is at least $-\Phi(A[S])$. An old flip at $j$
multiplies the corresponding term $f(x)f(x^j)$ by the product
of the inner products of the new amplitudes before and after
that flip. These inner products are exactly the cosines in the
second line of the cost in (9), all in $[0,1]$. The loss from
their product is bounded by the sum of the individual losses.
This proves the inequality. For just one row the product
estimate is an equality. In that case one can even optimize
the entire joint amplitude by allowing $f$ to vary, charging
$u-\langle f,Hf\rangle$ as an additional cost. This follows by
taking the Euclidean norm of the two amplitudes at each $x$
and using the angle to prescribe their ratio.

Averaging (9) over uniform $t$-sets costs at most $96t^{3/2}$
for the internal term by the [sampling proof](NOTE_2026-12-14_VERTEX_PRICES.md#3-comparing-variable-numbers-of-whole-rows)
since $\Phi(A)\le n^{3/2}$ at the joint minimum for $K\ge100$.
This fits the error for $t\le n/(\log n)^4$. Reaching $t$ times
(7) in the sum of the gains on average, at one size in this
range per large order, would suffice by the same downward
summation as in §2. Optimizing each angle with $f$ held fixed
need not capture the improvement from changing the old marginal.

## 4. A necessary tail bound when the comparison fails

Fix a set $S$ of size $t<n$, $T>0$, the optimal smaller
orientation and amplitude as in §3, and suppose
$U(A,T)-u<p$. Write
$$
   P=p+\Phi(A[S]),\qquad a=\sum_{i\in S}y_i W_i,\qquad y_i=\pm1 .
$$
For any real function $g$ on the smaller cube choose the
amplitude $fg$ with the added spins fixed to $y$. Multiplying
the Rayleigh inequality by $\mathbb E_{f^2}g^2$ and using (4)
gives
$$
 \mathbb E_{f^2}(a-P-tT) g^2
 \le \frac T2\sum_{x,j\notin S}f(x)f(x^j)(g(x)-g(x^j))^2.            \tag{11}
$$
The $tT$ is the whole charge for fixing the new spins.

Let $r\in\mathbb R^{n-t}$ be any vector, put $z(x)=r\cdot x$
and let $\mathbb E_r$ be expectation under the tilt of $f^2$ by
$\exp(z(x))$. Taking $g=\exp(z/2)$ gives the simultaneous family
of inequalities
$$
       \sum_{i\in S}|\,\mathbb E_r W_i\,|
       \le P+tT+T\sum_{j\notin S}(\cosh r_j-1).                     \tag{12}
$$
Indeed $(g(x)-g(x^j))^2=2g(x)g(x^j)(\cosh r_j-1)$,
and $\sum_x (fg)(x)(fg)(x^j)\le\mathbb E_{f^2}g^2$.
Choose $y_i$ separately after the tilt.

For a single row set $w=W/\sqrt n$,
$\tau=T/\sqrt n$ and $b=p/\sqrt n+\tau$. Take the tilt
$\exp(z w)$ and integrate (12) in $z$ from zero to $\lambda>0$.
For either choice of sign one obtains
$$
 \log\mathbb E_{f^2}\exp(\pm\lambda w)
 \le \lambda b+
    \tau(n-1)\big(\sqrt n\sinh(\lambda/\sqrt n)-\lambda\big).        \tag{13}
$$
In particular for $a>0$ use $\lambda=\sqrt{2a/\tau}$.
The exponential bound for a tail then gives
$$
 \Pr_{f^2}\{|w|\ge b+a\}
 \le 2\exp\left(-\frac{2\sqrt2\,a^{3/2}}{3\sqrt{\tau}}
         +O\left(\frac{a^{5/2}\cosh\sqrt{2a/(n\tau)}}
                          {n\tau^{3/2}}\right)\right) .            \tag{14}
$$
Use the third-degree expansion of $\sinh$ with its fifth-order
remainder. All moments and tilts concern the actual optimizing
state on the restriction at the full temperature.

Consequently, if at joint minima with $K\ge100$ **every**
deletion fails even the neutral comparison $p=3F_n/(2n)$,
then for every fixed $a>0$ at every sufficiently large such $n$
the tail above $3F_n/(2n^{3/2})+1/K+a$ is bounded, for **each**
deleted row, by
$2\exp(-2\sqrt2\,a^{3/2}\sqrt K/3+o_{K,a}(1))$.
Use (2) and the temperature lower bound. This is a constraint
on a different state for each row. Replacing them all by a
common law would need justification.
