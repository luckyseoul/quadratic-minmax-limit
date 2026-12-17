# Sharp feasibility boundary for the spectral equation

17 December 2026. Research draft for review.

This concerns the [spectral equation](NOTE_2026-12-16_SPECTRAL_ROW.md) itself. For its use as a
necessary condition on the pressures, the hypotheses yielding the
equation would need to hold in the parameter range being tested.

## 1. Statement

Let $w=c^2>0$, $\lambda>0$, $\gamma=\lambda w$. Seek a symmetric
probability measure $\rho$ supported on $[-D,D]$, where $D\ge1$
and its Stieltjes transform satisfies $m(D)=1$ as a finite
integral. Require $u\in\mathbb R$ and
$$
 \begin{aligned}
  T(x)&=\frac{1}{u+\gamma D/(D^2-x^2)},& d\nu(x)&=T(x)\,d\rho(x),\\
  m(z)&=\int\frac{d\rho(x)}{z-x},& n(z)&=\int\frac{d\nu(x)}{z-x}.
 \end{aligned}
$$
Assume $T$ is finite and positive $\rho$-almost everywhere,
$\nu$ is a probability measure, and
$$
                      m(z)(z-w n(z))=1                            \tag{1}
$$
for all sufficiently large real $z$. This suffices for (1) to
hold everywhere off $[-D,D]$ by analytic continuation.

Put
$$
 r_* = \frac{1+\sqrt{1+\lambda}}{\lambda},\qquad
 w_* = r_*(2+3r_*).
$$

**Theorem.** A solution exists exactly for $0<w<w_*$. When
it exists it is unique. Define $r>0$ by
$$
 \begin{aligned}
 D &=\frac{1+2r+\lambda r^3}{1+r},\\
 w &=\frac{rD^2(1+r+\lambda r^2)}{(1+2r)^2}.
 \end{aligned}                                                      \tag{2}
$$
The right side for $w$ is strictly increasing from zero to infinity
since it is
$$
    \frac r{1+r}
    \left(1+\frac{\lambda r^3}{1+2r}\right)^2
    \left(1+\frac{\lambda r^2}{1+r}\right).
$$
The solution has $D$ given by (2) and
$$
 R=\frac r{1+r},\quad C=R(1-\lambda r),\quad
 \Delta=R-C,\quad t=\frac{w}{1+\Delta},\quad
 u=1-\lambda(D-1).
$$
Write $H_b(x)=(1+b)^2-bx^2/t$,
$B(x)=(1+R)(1+C)-Cx^2/t$, and let $\sigma_t$ be the centered
semicircle law of variance $t$ with density
$\sqrt{4t-x^2}/(2\pi t)$ on $[-2\sqrt t,2\sqrt t]$. Then
$$
 d\rho(x)=\frac{B(x)}{H_R(x)}d\sigma_t(x),\qquad
 d\nu(x)=\frac{B(x)}{(1+\Delta)H_C(x)}d\sigma_t(x).                  \tag{3}
$$
In particular $u$ can be negative. What obstructs continuation
is $C=-1$, where the weighted measure would need to acquire an
atom at zero. At fixed $w$ the allowed interval is
$$
       0<\lambda<\frac{1+2s}{s^2},\qquad
                      s=\frac{\sqrt{1+3w}-1}{3}.
$$
As $w$ tends to zero the boundary is asymptotic to $4/w^2$.

## 2. Necessity

Equation (1) gives second moment $w$ for $\rho$ by expansion at
infinity. In particular $D>1$ because
$$
    1=m(D)=\int\frac{D}{D^2-x^2}\,d\rho(x)>1/D .
$$
The hypotheses give no mass at $\pm D$. To justify evaluations
at $D$, approach from the right in (1), obtaining
$n(D)=(D-1)/w$ by monotone convergence. Thus
$1=\int(u+\gamma D/(D^2-x^2))\,d\nu=u+\gamma n(D)$.
In particular $u=1-\lambda(D-1)$.

For $f(z)=u(D^2-z^2)+\gamma D$ and
$g(z)=u(D^2-z^2)+\gamma$, multiplying the measure identity
$f(x)d\nu(x)=(D^2-x^2)d\rho(x)$ by $1/(z-x)$ and integrating gives
$$
        f(z)n(z)=(D^2-z^2)m(z)+(1-u)z.
$$
Together with (1) this yields
$$
        w(D^2-z^2)m(z)^2-zg(z)m(z)+f(z)=0 .                        \tag{4}
$$
Necessarily $f(0)>0$. Indeed if $f(0)<0$, both measures have
a gap about zero by positivity of $T$. Their transforms vanish
at zero by symmetry, violating (1). If $f(0)=0$, neither measure
has an atom at zero by finiteness of $T$ almost everywhere. At
$z=\mathrm i\eta$, $\eta\downarrow0$, (4) gives
$m(\mathrm i\eta)=O(\eta)$ by the quadratic formula since its
constant term is $O(\eta^2)$. But $\eta n(\mathrm i\eta)\to0$
by dominated convergence, again contradicting (1).

First suppose $u\ne0$ and set
$$
 \begin{aligned}
 G&=D^2+\gamma/u,& H&=D^2+\gamma D/u,\\
 N(z)&=2w(D^2-z^2)m(z)-zg(z),\\
 P(y)&=y(G-y)^2-\frac{4w}u(D^2-y)(H-y).
 \end{aligned}
$$
By (4) we have $N(z)^2=u^2P(z^2)$. A real double root $Y$
of this cubic is forced in both cases.

* If $u>0$ then $H>D^2$. At $z=\sqrt H$, $m(z)>0$.
  By (4), $N(z)=zg(z)=z\gamma(1-D)<0$ there,
  while $N(z)\sim u z^3$ at positive infinity. Its zero between
  these points forces a double root $Y>H$ since $N$ is analytic
  throughout that interval.
* If $u<0$ then $H<0$ by $f(0)>0$. For $z=\mathrm i\eta$,
  $\eta>0$, write $m(z)=-\mathrm i b$ with $b>0$. The quantity
  $\mathrm i N(z)=2w(D^2+\eta^2)b+\eta g(z)$ is positive at
  $\eta=\sqrt{-H}$ since (4) again gives $N(z)=zg(z)$ there.
  It is asymptotic to $u\eta^3<0$ at infinity. Now we obtain
  a double root $Y<H$ by analyticity along this imaginary ray.

Hence $P(y)=(y-Y)^2(y-4t)$ for some $t>0$ since
$4tY^2=4wD^2 H/u>0$. Also $P(D^2)=D^2(\gamma/u)^2>0$,
so $4t<D^2$. Choosing the square root asymptotic to $z$ at
infinity gives
$$
           N(z)=u(z^2-Y)\sqrt{z^2-4t} .
$$
This holds off $[-D,D]$ by analytic continuation. Put
$1+2r=D/\sqrt{D^2-4t}>1$. At $D$ the last identity gives
$Y=D^2+(1+2r)\gamma/u$ since $N(D)=-D\gamma$.
Comparing the coefficients of $z$ at infinity then gives
$Y+2t=D^2+(\gamma+2w)/u$. Thus
$$
 t=\frac{D^2r(1+r)}{(1+2r)^2},\qquad
 ut=w(1-\lambda r).
$$
The formula for $N$ becomes
$$
  m(z)=\frac1{2w}\left[
     u(z-\sqrt{z^2-4t})+
     \gamma\frac{z-(1+2r)\sqrt{z^2-4t}}{D^2-z^2}
                \right].                                          \tag{5}
$$
Taking its limit at $D$ gives
$$
   1=\frac{uDr}{w(1+2r)}+\frac{\lambda r(1+r)}D
     =\frac{(1-\lambda r)(1+2r)}{D(1+r)}
                      +\frac{\lambda r(1+r)}D.
$$
This is precisely the first equation of (2). Substituting it
into $u=1-\lambda(D-1)$ gives
$u=(1-\lambda r)(1+r+\lambda r^2)/(1+r)$, and hence the
second equation of (2) since $ut=w(1-\lambda r)$.

If $u=0$ then $D=1+1/\lambda$ and
$T(x)=(D^2-x^2)/(\gamma D)$. Its integral gives
$D^2-w=\gamma D$. Setting $r=1/\lambda$ gives (2) directly.
The solution to (4) is unique near infinity from $m(z)\sim1/z$,
since in the variable $z m(z)$ the limiting quadratic has
simple root $1$ with derivative $-2w-\gamma$. This case
has $C=0$.

It remains to impose the threshold in the case $u\ne0$.
Using (5) along the positive imaginary axis yields
$$
    \lim_{\eta\downarrow0}\mathrm i m(\mathrm i\eta)
      =\frac{\sqrt t}{w}\left(u+\frac{\gamma(1+2r)}{D^2}\right)
      =\frac{1+2r-\lambda r^2}{\sqrt t(1+2r)} .
$$
This limit is nonnegative by positivity of $\rho$, and
strictly positive since a zero limit would contradict
$f(0)>0$ in (4). Thus $C>-1$, or $r<r_*$. Substitution of
$r_*$ in (2) gives $D_*=1+2r_*$ and $w_*=r_*(2+3r_*)$.
This proves necessity and uniqueness of the transforms, which
determine the measures by their moments on a compact interval.

## 3. Sufficiency

For $r<r_*$ we have $|C|<1$ and $0<R<1$. Both weights in
(3) are positive on the support since $H_b(x)\ge(1-|b|)^2$
for $|b|<1$. If $C\le0$, the numerator $B$ is minimized at
zero, and if $C\ge0$, its minimum is
$(1-R)(1-C)+2(R-C)>0$.

For $z>2\sqrt t$ choose $0<q<1$ such that
$z=\sqrt t(q+q^{-1})$. The transforms of (3) are
$$
 \begin{aligned}
 m(z)&=\frac q{\sqrt t}\frac{1-Cq^2}{1-Rq^2},\\
 n(z)&=\frac q{\sqrt t}\frac{1-Cq^2/(1+\Delta)}{1-Cq^2}.
 \end{aligned}                                                       \tag{6}
$$
To verify this directly put $x=2\sqrt t\cos\theta$ so that
$d\sigma_t=(2/\pi)\sin^2\theta\,d\theta$ on $[0,\pi]$. Write
$U_j=\sin((j+1)\theta)/\sin\theta$. The functions $U_j$ are
orthonormal by integration of the sines. Geometric series give
$$
 \frac1{z-x}=\frac q{\sqrt t}\sum_{j\ge0}q^j U_j,\qquad
 \frac{(1+a)(1+b)-b x^2/t}{H_a(x)}
       =1+(a-b)\sum_{j\ge1} a^{j-1} U_{2j}.
$$
Both series converge uniformly at fixed $q$ and $|a|<1$ since
$|U_j|\le j+1$. The second function integrates to one with
transform $(q/\sqrt t)(1-bq^2)/(1-aq^2)$. Use $(a,b)=(R,C)$
and $(a,b)=(C,C/(1+\Delta))$ for (6).

The ratio of (3) is indeed $T(x)$ since
$$
 H_R(x)=\frac R t(D^2-x^2),\qquad
 (1+\Delta)H_C(x)=\frac R t\left(u(D^2-x^2)+\gamma D\right)
$$
by (2). Substituting $q=\sqrt R$ gives $z=D>2\sqrt t$ and
$m(D)=(1-CR)/(D(1-R))=1$. Finally from (6),
$$
       z-w n(z)=\frac{\sqrt t}q\,\frac{1-Rq^2}{1-Cq^2}
$$
as desired. This completes the proof.

## 4. What is lost at the boundary

As $r$ increases to $r_*$ the first measure converges to (3)
with $C=-1$ by continuity and boundedness of its weight after
rescaling. The second measure can be written as
$$
 d\nu=\frac{1}{1+\Delta}\,d\sigma_t
       +\frac{\Delta}{1+\Delta}\,\frac{1+C}{H_C(x)}\,d\sigma_t .
$$
The last weight $(1+C)/H_C$ integrates to one by the same
series with $b=0$. It tends to zero uniformly away from
zero in the rescaled coordinates. Thus in the limit $\nu$
has an atom of mass $(1+R)/(2+R)$ at zero, while the limiting
$\rho$ has no atom. This is precisely the mass missing from
$T\rho$ at $C=-1$.

One can allow $\nu$ to be singular at zeros of
$f(x)=u(D^2-x^2)+\gamma D$ by replacing $d\nu=T\,d\rho$
with $f\,d\nu=(D^2-x^2)\,d\rho$ and retaining (1), the two
normalizations and symmetry. With this convention the boundary
case exists by the preceding limits. If $f(0)>0$ the proof
in §2 still applies, so continuation past the boundary would
need $f(0)\le0$.

## 5. The only continuation with an extra atom

Now use the relaxed equation $f\,d\nu=(D^2-x^2)\,d\rho$ just
described. Require $\nu$ symmetric, positive, of mass one and
supported on $[-D,D]$ as well. The case $f(0)<0$ is again
impossible, since on an open interval about zero positivity
forces both measures to vanish. We solve $f(0)=0$ completely.

**Theorem.** For each $w\ge w_*$ there is exactly one relaxed
solution. It has $u=-\gamma/D$ and
$$
 D=\frac{1+1/\lambda+\sqrt{(1+1/\lambda)^2+4w}}2,\qquad
 k=\frac D\lambda,\qquad B_0=D(D-1)=w+k.
$$
The law $\mu$ of $Y=D^2-X^2$ for $X$ distributed as $\rho$ is
$$
 d\mu(y)=\frac{\sqrt{(b-y)(y-a)}}{2\pi k y}
             \mathbf1_{[a,b]}(y)\,dy,\qquad
 a=(\sqrt{D+k}-\sqrt k)^2,\quad b=(\sqrt{D+k}+\sqrt k)^2.           \tag{7}
$$
This is a scaled Marchenko–Pastur law. In particular $\rho$ has
two symmetric intervals of support when $w>w_*$. The second
measure has the form
$$
 d\nu(x)=\frac{k(D^2-x^2)}{w x^2}\,d\rho(x)
          +\frac{B_0+\sqrt{B_0^2-4kD^2}}{2w}\,d\delta_0(x).        \tag{8}
$$
The density factor in (8) is used off zero only.

**Proof.** The evaluation at $D$ and identities through (4)
are unchanged, since (1) forces $n(D)$ finite. Now $f(0)=0$
gives $u=-\gamma/D$, hence the displayed $D$ and $B_0$.
Write $h(v)=\int(v-x^2)^{-1}d\rho(x)$ so that $m(z)=zh(z^2)$.
Equation (4) reduces to
$$
     k(D^2-v)h(v)^2-(v-B_0)h(v)+1=0 .
$$
Equivalently $M(s)=-h(D^2-s)$, the transform of $\mu$, obeys
$$
          k s M(s)^2+(D-s)M(s)+1=0 .
$$
The branch $M(s)\sim1/s$ has to be
$$
         M(s)=\frac{s-D-\sqrt{(s-a)(s-b)}}{2ks},                   \tag{9}
$$
with the square root asymptotic to $s$ at infinity. In particular
we must have $b\le D^2$ since a simple root of the discriminant
outside $[0,D^2]$ is impossible. As
$b=D(\sqrt{1+1/\lambda}+1/\sqrt\lambda)^2=D(1+2r_*)$,
this is just $D\ge1+2r_*$, equivalent to $w\ge w_*$.

For completeness, (9) is exactly the transform of the probability
in (7). Under $y=D+2k+2\sqrt{k(D+k)}\cos\theta$, the density
in (7) becomes
$$
  \frac{2}{\pi}\,\frac{\sin^2\theta}
                          {1+2p\cos\theta+p^2}\,d\theta,
   \qquad p=\sqrt{k/(D+k)}<1.
$$
Integration gives one by the same $U_j$ expansion as in §3
at $q=-p$. Equivalently (7) is the semicircle law $\xi$
with center $D+2k$ and variance $k(D+k)$ multiplied by
$(D+k)/y$. Thus
$$
  M(s)=\frac1s\left(1+(D+k)\int\frac{d\xi(y)}{s-y}\right),
$$
and the elementary semicircle transform in §3 gives (9).
Consequently $M(0)=-1/D$ by the quadratic, and
$m(D)=-DM(0)=1$. Also $\rho$ has no atom at zero.

The second measure is forced off zero by the relaxed equation.
The required integral of $x^{-2}$ is
$$
  \int x^{-2}d\rho(x)=M(D^2)=
         \frac{B_0-\sqrt{B_0^2-4kD^2}}{2kD^2}.
$$
At the boundary this follows by approaching from above and
monotone convergence. Its finiteness proves integrability
in (8), and the missing mass is the positive amount shown.
This constructs both measures. The polynomial relation (4)
and the identity for $f(z)n(z)$ now give (1) for all large $z$.
This proves sufficiency and uniqueness.

## 6. Entropy still obstructs the continued spectral derivative

Suppose the derivative of $\lambda V(c;\lambda)$ in $\lambda$
were given for all sufficiently large $\lambda$ at a fixed $c>0$
by the usual log-potential expression with the relaxed solution.
Then necessarily
$$
 \begin{aligned}
 \partial_\lambda(\lambda V)
     &=\frac{D-1}2-\frac12\int\log(D-x)\,d\rho(x)\\
     &=\frac{D-1}2-\frac{\log D}4+
                    \frac{1-(1+\lambda)\log(1+1/\lambda)}4.
 \end{aligned}                                                      \tag{10}
$$
Indeed, by symmetry the integral in the first line equals
$\frac12\int\log y\,d\mu(y)$. To evaluate this use the variable
$\theta$ from §5. Integrating against that density gives
$\int U_j\,d\mu=(-p)^j$ by the same orthogonality. Since
$2\cos(j\theta)=U_j-U_{j-2}$ for $j\ge2$ and
$2\cos\theta=U_1$, the convergent log series yields
$$
 \begin{aligned}
 \int\log y\,d\mu(y)
   &=\log(D+k)-p^2
       +\sum_{j\ge2}\frac{p^{2j-2}-p^{2j}}j\\
   &=\log(D+k)-1-\frac{1-p^2}{p^2}\log(1-p^2)\\
   &=\log D-1+(1+\lambda)\log(1+1/\lambda).
 \end{aligned}
$$

Put $D_0=(1+\sqrt{1+4w})/2$. Since
$D=D_0+D_0/((2D_0-1)\lambda)+O_w(\lambda^{-2})$, (10) gives
$$
 \partial_\lambda(\lambda V)
       =\frac{D_0-1}2-\frac{\log D_0}4
           +\frac{1}{8\lambda}+O_w(\lambda^{-2}).
$$
Thus for any integration constant,
$$
     V(c;\lambda)=\frac{D_0-1}2-\frac{\log D_0}4
        +\frac{\log\lambda}{8\lambda}+O_w(1/\lambda).             \tag{11}
$$
This rules out the proposed derivative for the limiting real
pressures on an entire tail of $\lambda$. As for the [planar
series](NOTE_2026-12-16_PLANAR_SERIES.md), the finite number of signings forces
$0\le V_n(c;\lambda)-\min_A F/n\le(\log2)/(2\lambda)$.
Agreement with (11) for unbounded $\lambda$, even along one
common subsequence of orders, would force the minima to converge
along that subsequence to $(D_0-1)/2-(\log D_0)/4$. Then
(11) violates the same entropy bound for large $\lambda$.
Thus allowing a singular weight fixes feasibility of the spectral
equations but cannot by itself justify the derivative at arbitrarily
large $\lambda$.
