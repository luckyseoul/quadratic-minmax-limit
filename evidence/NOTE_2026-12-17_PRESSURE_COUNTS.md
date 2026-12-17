# Counting signings by their spin pressure

17 December 2026. Analytic draft for independent review.

A consequence of [real convergence at small coupling](NOTE_2026-12-16_SMALL_C_LIMIT.md)
is an exact exponential count in part of the lower tail, at speed
$n^2$. The count holds for the original uniform law on signings.
It concerns **positive-temperature pressure**. The [counting
criterion](NOTE_2026-09-13_BERNOULLI_COUNTING_ENTROPY.md) for the
original problem concerns thresholds of the hard maximum. This
distinction matters because the present interval of temperatures
stays far from the hard maximum.

## 1. The rate

Take independent fair signs $A_{ij}$ for $i<j$. For $x$ uniform
over spins and $s=\pm1$ put
$$
 L_s(A)=\log\mathbb E_x e^{s c Q_A(x)/\sqrt n},\qquad
 \frac{L_++L_-}2\le H(A)\le\max(L_+,L_-),\qquad X_n=H(A)/n .
$$
Take **any** choice of $H$ in this interval, allowed to depend on
$n$, held fixed when varying $\lambda$. Write
$$
 0<c\le 2^{-16},\quad 0<\lambda<\frac1{128e^4 c^2},\qquad
 F(\lambda)=\lambda V(c;\lambda)
  =\lim_n -\frac1{n^2}\log\mathbb E_A e^{-\lambda n^2 X_n}.
$$
The last equality and the integral for $V$ are
[(1) of the small coupling theorem](NOTE_2026-12-16_SMALL_C_LIMIT.md).
For $r>0$ use
$$
 R=\frac r{1+r},\qquad D=\frac{\lambda r^2}{1+r}
             =\frac{\lambda R^2}{1-R},\qquad
 c^2=R(1+D)\left(1+\frac{D R}{1-R^2}\right)^2.                    \tag{1}
$$
This is exactly $W(r)=c^2$ there. Define
$$
 \begin{aligned}
 4 I&=\log(1+D)-D+\frac{D^2}2
       +\frac{\lambda^2}2\left[-\log(1-R^2)-R^2\right],\\
      a&=V(c;\lambda)-I/\lambda .
 \end{aligned}                                                      \tag{2}
$$

**Theorem.** As $\lambda$ increases in this interval, $I$
strictly increases from zero and $a$ strictly decreases from
$c^2/4$. For each of these parameters we have
$$
 \begin{aligned}
 \lim_n -n^{-2}\log\Pr\{X_n\le a\}&=I,\\
 \lim_n n^{-2}\log\#\{A:X_n\le a\}&=\tfrac12\log2-I .
 \end{aligned}                                                      \tag{3}
$$
The first limit also holds with strict inequality or thresholds
converging to $a$. The formula is the same for the geometric,
arithmetic and maximum choices of spin partition function before
taking the log. Since $\max(L_+,L_-)$ is one choice, we also have
the same rate for imposing $L_+/n\le a$ and $L_-/n\le a$
simultaneously.

## 2. Differentiation

Write $s(v,\lambda)=v(1+\lambda v^2)/(1+v)$ and $W(v,\lambda)$
for the right side of (1) with $v$ in place of $r$. Then
$$
 4V=\int_0^r s(v,\lambda)\partial_v\log W(v,\lambda)\,dv.
$$
Differentiate at fixed $c$, integrating the mixed derivative
term by parts. The moving endpoint cancels since $W(r,\lambda)$
is fixed, and $W(v,\lambda)/v$ is smooth and positive at zero.
This gives
$$
 \begin{aligned}
 4\partial_\lambda V
 &=\int_0^r(s_\lambda\partial_v\log W-s_v\partial_\lambda\log W)\,dv\\
 &=-\int_0^r\frac{v^3(1+3\lambda v^2+2\lambda v^3)}
                    {(1+v)^2(1+2v)(1+v+\lambda v^2)}\,dv.
 \end{aligned}
$$
For a direct check of (2), differentiate its first line in $r$
at fixed $\lambda$ using $D'=\lambda r(2+r)/(1+r)^2$ and
$R'=1/(1+r)^2$. The derivative is
$$
      \frac{D^2 D'}{1+D}+\frac{\lambda^2 R^3 R'}{1-R^2}.
$$
Substitution gives $\lambda^2$ times the last positive integrand
at $v=r$ and both primitives vanish at zero. Thus
$I=-\lambda^2\partial_\lambda V$ and $a=F'(\lambda)$.

At fixed $c>0$, $R$ decreases strictly and $D$ increases strictly
with $\lambda$, with nonzero derivatives. Indeed the right side
of (1) increases with each variable and $D=\lambda R^2/(1-R)$
increases with each of $\lambda,R$. In (2) the first three terms
are strictly increasing in $D>0$ as a group. The last term equals
$$
         \frac{D^2}2\int_0^1\frac{t(1-R)^2}{1-t R^2}\,dt .
$$
The integrand decreases in $R$ for $0<t\le1$ by differentiation.
Hence $I'>0$ and $a'=F''=-I'/\lambda<0$. For $c<1$, at
$\lambda=0$ the solution has $R=c^2$, $D=0$, $I=O_c(\lambda^2)$
and $s(r,0)=c^2$. Thus $V(c;0)=c^2/4$ by integration and the
limits of $I,a$ at zero follow. The differential identities
and strict monotonicity apply also to the real continuation
at all $c,\lambda>0$.

## 3. The probability estimate

Write $F_n(\lambda)=-n^{-2}\log\mathbb E e^{-\lambda n^2 X_n}$.
Under the probability law with density
$\exp(n^2(F_n(\lambda)-\lambda X_n))$ relative to the original
law, $X_n$ concentrates at $a$. Indeed for small fixed $h>0$
the upper tail at $a+\epsilon$ has log probability divided by
$n^2$ at most
$$
       F_n(\lambda)-F_n(\lambda-h)-h(a+\epsilon).
$$
The limit is negative for $h$ small by differentiability. The
other tail uses $\lambda+h$ in the same way. Undoing the tilt
on $|X_n-a|\le\epsilon$ therefore gives a lower bound of
$-F(\lambda)+\lambda(a-\epsilon)$ on the lower limit of the
log probability divided by $n^2$.

For a threshold tending to $a$, exponential Markov at $\lambda$
in the original law gives the upper limit $-F(\lambda)+\lambda a=-I$
as an upper bound. For the lower bound, apply the preceding
neighborhood estimate at $\lambda'>\lambda$ still in the stated
interval, taking $\epsilon>0$ small enough that
$a(\lambda')+\epsilon<a(\lambda)$. First send $\epsilon$ to zero,
then $\lambda'$ down to $\lambda$. Continuity gives (3).
Multiplication by $2^{\binom n2}$ proves the count.

## 4. Testing an extension

If the same pressure formula holds in a neighborhood of any
positive $\lambda$ at a fixed $c>0$, (3) and the existence of at
least one counted signing eventually require $I\le(\log2)/2$.
In fact the inequality must be strict at every interior point
of such a neighborhood by monotonicity. The same obstruction
follows by bounding the relative entropy of the tilt by
$\binom n2\log2$, or by differentiating the normalized log of
the finite sum. The rate explains a limitation of using just the
[planar formula](NOTE_2026-12-16_PLANAR_SERIES.md) outside its
proved range. Other breakdowns can occur earlier.
