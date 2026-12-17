# The real pressure agrees with the planar series at small coupling

16 December 2026. Analytic draft for independent review.

The [series](NOTE_2026-12-16_PRESSURE_SERIES.md) arises from a
soft minimum over the **original fair signings**, at a coupling
$c$ multiplying the spin score divided by $\sqrt n$. Its
[finite Taylor radii](NOTE_2026-12-16_PRESSURE_RADIUS.md)
shrink to zero. Here we pass to the limit at fixed positive $c$
directly, without using any uniform radius.

In the parameter range
$$
             0<c\le2^{-16},\qquad 0<128e^4\lambda c^2\le1,
$$
the [resolvent equation](NOTE_2026-12-16_SPECTRAL_ROW.md) gives
the real pressure limit explicitly. Only the scalar $d$ is needed.
A repeated root of a cubic determines it and yields precisely the
[planar series formula](NOTE_2026-12-16_PLANAR_SERIES.md).

Write $w=c^2$, $\gamma=\lambda w$ and
$$
   s(r)=\frac{r(1+\lambda r^2)}{1+r},\qquad
   W(r)=\frac r{1+r}
       \left(1+\frac{\lambda r^3}{1+2r}\right)^2
       \left(1+\frac{\lambda r^2}{1+r}\right).
$$
For $v\ge0$ let $r(v)$ be the unique nonnegative root of $W(r)=v$,
using strict increase from zero to infinity. Then, for all the
orientation costs $a\le H\le a+|b|$ of the
[orientation comparison](NOTE_2026-12-16_SMALL_C_ORIENTATION.md),
$$
 \lim_{n\to\infty}-\frac1{\lambda n^2}\log\mathbb E_U e^{-\lambda n H}
               =\frac14\int_0^{c^2} s(r(v))\,\frac{dv}{v}.         \tag{1}
$$
In particular the real pressure agrees with the germ from the
limiting Taylor coefficients for the power means of order $d'/n$
with any fixed $d'>0$. No interchange of limits with a Taylor
expansion is required.

## 1. A repeated root

Take a subsequential measure $\rho$ and $d,u,m(z),T$ from
the resolvent equation. For $D^2=d^2+\gamma d/u$ we have
$$
          T(x)=\frac1u-\frac{\gamma d}{u^2(D^2-x^2)} .
$$
Symmetry and $\int T\,d\rho=1$ imply
$$
 \int\frac{T(x)}{z-x}\,d\rho(x)=
          \frac{(d^2-z^2)m(z)+(1-u)z}{u(D^2-z^2)}.
$$
Indeed multiply by $D^2-z^2$ and use
$(D^2-z^2)/(z-x)=(D^2-x^2)/(z-x)-(z+x)$.
The formula holds away from $D$ for real $z\ge1/2$.
Consequently the resolvent satisfies
$$
 w(d^2-z^2)m(z)^2-z\big(u(D^2-z^2)-w(1-u)\big)m(z)
                                     +u(D^2-z^2)=0                \tag{2}
$$
by continuity also at $D$. Setting $z=d$ and using $m(d)=1$
shows $w(1-u)=\gamma(d-1)$, so
$$
                   u=1-\lambda(d-1).
$$
In particular the coefficient in parentheses in (2) simplifies
to $u(d^2-z^2)+\gamma$.

The discriminant as a polynomial in $Z=z^2$ is
$$
 \mathcal D(Z)=Z\big(u(d^2-Z)+\gamma\big)^2
           -4w(d^2-Z)\big(u(d^2-Z)+\gamma d\big).
$$
By (2), for real $z\ge d$ it is the square of
$$
  2w(d^2-z^2)m(z)-z\big(u(d^2-z^2)+\gamma\big).
$$
This continuous expression is strictly negative at
$z=\sqrt{d^2+\gamma/u}$ since $m(z)>0$. It is positive for large
$z$ since $m(z)\sim1/z$ and $u>0$. Hence there is a zero beyond
that point and the nonnegative discriminant has a repeated root
there.

Substitute $Z=d^2+\gamma k/u$. Multiplication by $u/\gamma^2$
gives a polynomial
$$
             P(k)=(u d^2+\lambda w k)(k-1)^2-4wk(k-d)
$$
with a repeated root $k>1$. Eliminating $u d^2+\lambda w k$ between
$P=P'=0$ gives
$$
          \lambda(k-1)^3+8k-4d(k+1)=0 .
$$
Set $r=(k-1)/2>0$. Then
$$
      d=\frac{1+2r+\lambda r^3}{1+r}=1+s(r),\qquad
      u=\frac{(1-\lambda r)(1+r+\lambda r^2)}{1+r}.
$$
In particular $1-\lambda r>0$. Now $P(k)=0$ gives
$w=u d^2r^2/[k(k-d-\lambda r^2)]$. Because
$k-d-\lambda r^2=r(1+2r)(1-\lambda r)/(1+r)$, this reads
$w=W(r)$. Thus every subsequential limit has the same scalar
$$
                         d=1+s(r(c^2)).                           \tag{3}
$$
This also gives uniqueness of the entire measure if desired. With
$d,u$ fixed the quadratic (2) selects a unique root asymptotic to
$1/z$ near infinity by the product of the roots, which tends to
$u/w>0$. Hence all moments coincide, and compact support determines
the measure.

## 2. Integration in the coupling

Use $p_*$ and $\pi_p$ from the
[spin cavity comparison](NOTE_2026-12-16_SPIN_CAVITY.md), now
displaying the coupling variable $t$ for $0\le t\le c$, with the
same $\lambda$. The hypotheses hold throughout the interval away
from zero. Uniformly over $A$, the $t$ derivatives of both $p(A,t)$
and $p_*(A,t)$ are $O(nt)$ and have Lipschitz constant $O(n)$.
Indeed the upper triangular gradient of $\phi$ is 4-Lipschitz and
vanishes at zero. On the line $t(A+g)/\sqrt n$ the derivative
Lipschitz bound is $4\sum_{i<j}(A+g)_{ij}^2/n$ before averaging,
whose expectation is $8\binom n2/n$. The subtracted quadratic
has the same order of second derivative.

On $E=\{\|A\|\le24\sqrt n\}$ the estimate $p_*-p=O(1)$ of the
comparison holds uniformly for $0\le t\le c$ by the same heat
integral bound. Taking a backward difference of step $n^{-1/2}$
at any fixed $0<t\le c$ and using the Lipschitz bounds gives
$$
         \partial_t p_*(A,t)=\partial_t p(A,t)+O(\sqrt n)
                                                   \quad(A\in E).
$$
For the unsmoothed action, differentiation at the maximizing
covariances gives
$$
  \frac{\partial_t p(A,t)}n=
          \frac{d_+(A,t)+d_-(A,t)-2}{4t}
                                                   \quad(A\in E),
$$
where $d_\pm(A,t)$ are the trace roots of
$\pm t A/\sqrt n$. Indeed for $Y=\pm t A/\sqrt n$ the trace of
$Y(d_\pm I-Y)^{-1}$ is $n(d_\pm-1)$. By (3) and §1 of the resolvent
argument, both roots on $E$ converge in probability to
$1+s(r(t^2))$ under the smoothed signing law at $t$. The convergence
holds along the full sequence since every subsequence admits a
further subsequence with this limit and $\pi_p(E^c)\to0$.

The derivative of $G(p_*(\cdot,t))$ is the expectation under
$\pi_p$ of $\partial_t p_*(A,t)/n$. It therefore tends to
$s(r(t^2))/(2t)$ for every fixed $0<t\le c$, dominated by $Ct$.
The value at zero is zero. Integrating by dominated convergence
and substituting $v=t^2$ gives (1) for $p_*$. The spin cavity and
orientation comparisons transfer it to $H$ as stated.

Formula (1) is local in the displayed parameter range. The large
coupling and large $\lambda$ obstructions in the planar series note
preclude extending this formula throughout the positive quadrant.
