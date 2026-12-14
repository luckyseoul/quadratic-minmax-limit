# A two-coordinate terminal decision for the lower bound

14 December 2026. Draft for independent review. The conclusion is a
bound on the lower endpoint and a comparison across orders. Convergence
remains open. The finite calculation can be reproduced with
`python3 -B scripts/centered_fields.py` using only the standard library.

## 1. Input and claim

This builds on Rob Sneiderman with Astra 6.3 at revision
`bc7206c82f0eae586bc1b2a97275d2ecba597001`. We use their
[four-slope profile](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/paired_rows.tex)
and the orthogonal Gaussian coordinate, partition and summation by
parts from their [terminal flip](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/terminal_flip.tex).
Their [bounds table](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/BOUNDS.md) reports $0.4551509127458$.
We give the details needed to check the calculation here. The new
steps are to integrate out the seed exactly, include negative first
coordinates in the upper decision region, and use a convex majorant
to control the conditional projection on the whole region. Our
[checker](../scripts/centered_fields.py) computes all the enclosures,
including the profile, independently of their verification scripts.

**Claim.** The tests in [the centered field theorem](NOTE_2026-12-14_CENTERED_FIELDS.md)
can approach coefficients $g>0.4552$ and $h>0.19$ simultaneously.
Consequently the draft gives $L>0.4552$ and, uniformly for signings
with $\Phi(A)=O(n^{3/2})$,
$$
 \Phi(A)/n^{3/2}\ \ge\ 0.4552+0.19|\tau(A)|-o(1),\qquad
 \tau(A)=\operatorname{tr}(A^3)/n^{5/2}.
$$
Use either the coefficient pair from the limit or any sufficiently
far fixed test, then take the order large. For all $t\le N$ with
$t\to\infty$ we can also use $0.4552$ in (6) of the centered field
note by monotonicity of the right side in $g$.

## 2. The base functions and the orthogonal coordinate

Let $p$ be the continuous odd polygon with positive side through

| $u_i$ | 0 | 0.727 | 1.012 | 1.168 | 1.238 |
| --- | --- | --- | --- | --- | --- |
| $v_i$ | 0 | 0.543 | 0.765 | 0.905 | 1 |

and constant after the last knot. Use $h_1,\ldots,h_4$ for its
successive slopes and $d_i=h_i-h_{i+1}$ with $h_5=0$. Put
$$
 q=\mathbb E[Xp(X)],\qquad
 K(r)=1-\mathbb E|p(X)-p(X')|-\mathbb E[p(X)p(X')]
$$
for standard normals of correlation $r$. Use independent standard
normals $Z_j$ and an independent uniform $U$ on $[-1,1]$.
For a partition $0=r_0<\dots<r_k=1$ let
$$
 \ell_j=\sqrt{r_j-r_{j-1}},\qquad G=\sum_j\ell_j Z_j,\qquad
 R=\operatorname{sgn}(p(G)-U),\qquad f(U,G)=R-p(G).
$$
The same-seed product expectation of $f(U,X),f(U,X')$ is $K(r)$.
Its Hermite expansion in the normal input therefore has the form
$\sum_{j\ge0}c_j r^j$ with nonnegative coefficients (squared
coefficients averaged over $U$). The constant term is positive
since $\mathbb E[f\mid U]$ is nonzero on a set of positive
measure. The function is not constant in the normal input at
almost every seed. Thus $K$ is convex and strictly increasing on
$[0,1]$, continuous there and smooth in the interior.

Set $D_0=t_0=0$ and
$$
 D_j=\mathbb E[f\mid U,Z_{<j}],\quad
 t_j=\mathbb E D_j^2=K(r_{j-1}),\quad
 a_j=\sqrt{t_j-t_{j-1}},\qquad e_j=(D_j-D_{j-1})/a_j.
$$
The identity for $t_j$ uses two independent suffixes. These
functions are centered in the seed for each history, odd and
orthonormal by conditional expectation. We have
$\mathbb E[R e_j]=a_j$, $\mathbb E[RZ_j]=q\ell_j$.

Take $a=0.403$, $c=1-a^2$, $s=K(c)/c$. Section 5 checks
$0<K'(c)<s$. Iterate $r_{j+1}=K(r_j)/s$ from zero up through
$r_J$, append $c$, and follow with a uniform partition to 1.
The initial iterates strictly increase to $c$ by the derivative
bound and monotonicity. On that part $a_j=\sqrt s\,\ell_j$.
Let both $J$ and the number of uniform intervals tend to infinity.
Write
$$
 b_k=\sum_j\ell_j a_j\ \longrightarrow\
 b=\sqrt{cK(c)}+\int_c^1\sqrt{K'(r)}\,dr,\quad
 \sigma_k^2=\sum_j a_j^2-b_k^2\ \longrightarrow\
 \sigma^2=K(1)-b^2.
$$
Indeed the two terms following the iterates vanish, and on the
remaining equal intervals the preceding secant slope of $K$ gives
the Riemann sum. The tail omitted near 1 is bounded by the square
root of its length times $\sqrt{K(1)}$, by Cauchy–Schwarz, also
for the integral. We check $\sigma>0$ below. Thus for large $k$
$$
       W=\sum_j(a_j-b_k\ell_j)Z_j/\sigma_k
$$
is a standard normal independent of $G$ and $U$.

## 3. Changing the decision

On the rectangle $D=[-0.6,1.238]\times[3,4.5]$ in $(G,W)$ choose
$T=1$ for all $U$. On $-D$ choose $T=-1$ and elsewhere keep $T=R$.
This preserves oddness almost surely. With $\Delta=T-R$, set
$$
 X_0=\mathbb E[\Delta G],\quad Y_0=\mathbb E[\Delta W],\quad
 E_0=-\mathbb E[\Delta f(U,G)],\qquad
 B_k=-\sum_j \ell_j\mathbb E[\Delta e_j].
$$
Let $\phi$ be the normal density and on $D$ let
$d\mu=2(1-p(x))\phi(x)\phi(y)\,dx\,dy$. On $D$ the change is twice
the indicator of $U>p(x)$ up to null sets, so
$$
           (X_0,Y_0,E_0)=\int_D(x,y,1+p(x))\,d\mu.
$$
In particular these are independent of the partition. By regression,
$$
 \mathbb E[T Z_j]=(q+X_0)\ell_j+Y_0(a_j-b_k\ell_j)/\sigma_k .
$$
Now $\sum a_j e_j=D_k$ converges to $f(U,G)$ in mean square in
the sense that their squared distance is $K(1)-t_k\to0$.
Multiplying the last regression by $a_j+\mathbb E[\Delta e_j]$,
summing and taking limits gives, if $B=\lim B_k$,
$$
\begin{aligned}
 g&=qb+bX_0+\sigma Y_0-
       (q+X_0-bY_0/\sigma)B-Y_0 E_0/\sigma,\\
 h&=((q+X_0)^2+Y_0^2)/2.                                    \tag{1}
\end{aligned}
$$
This multiplication keeps the original tests $e_j$. Reoptimizing
them for $T$ is unnecessary.

Write $w_0=1/\sqrt s$, $w(r)=1/\sqrt{K'(r)}$ on $[c,1)$, and
$w(1)=0$, the limiting value by Section 5. On $[c,1]$ set
$$
 z(r)=\frac{\int_r^1\sqrt{K'(v)}\,dv-b(1-r)}{\sigma},\qquad
 \nu=\nu_+-(w(c)-w_0)\delta_c,\qquad \nu_+=-dw.
$$
Here $\nu_+$ is the positive Stieltjes measure of the continuous
decreasing tail of mass $w(c)$. The function $z$ is concave, with
$z(1)=0$ and $z(c)=c(b-\sqrt s)/\sigma>0$ by Section 5.
For independent standard normal $N_0$ set
$$
  Y_r=rG-z(r)W+\sqrt{1-r^2-z(r)^2}\ N_0,\qquad
  F(r)=-\mathbb E[\Delta f(U,Y_r)].
$$
Then
$$
                         B=\int_c^1 F(r)\,d\nu(r).                \tag{2}
$$

To see this, replace the suffix starting at $j$ of $G$ by an
independent copy to evaluate $-\mathbb E[\Delta D_j]$. The new
variable has covariances $r=r_{j-1}$ and
$(\sum_{i<j}a_i\ell_i-b_k r)/\sigma_k$ with $G,W$. The latter tends
to $-z(r)$ on the tail by the partial sum argument above, also as
the iterates approach $c$. The limiting variance is therefore
nonnegative. The regression can be coupled with fixed $U,G,W,N_0$.
The only sign discontinuity in the limit has probability zero
because the seed is independent and continuous. Bounded convergence
applies even after multiplication by $\Delta$. This proves
convergence along any sequence of tail nodes tending to a point,
hence continuity and uniform approximation there.

In the weighted sum of the $D_j-D_{j-1}$ with weights $\ell_j/a_j$,
the initial part telescopes to $w_0D_J$. The next two summands have
combined squared norm $\ell_{J+1}^2+\ell_{J+2}^2\to0$. The remaining
weights decrease and approximate $w$ uniformly by the mean value
theorem on the preceding intervals and continuity up to 1.
Summation by parts on these terms gives the boundary contribution
$-w(c)F(c)$ and the integral against $\nu_+$ after multiplication
by $-\Delta$ and averaging. The last weight tends to zero and the
successive weight drops converge against continuous functions by
telescoping on subintervals and bounded total mass. The initial
part adds $w_0 F(c)$, proving (2).

## 4. Removing the seed and bounding the cost from above

For $u,v\in[-1,1]$ direct integration yields
$$
 -\mathbb E_U[2\mathbf1_{\{U>u\}}(\operatorname{sgn}(v-U)-v)]
 =(1-u)(1+v)-2(v-u)_+=1-uv-|u-v|\ \ge\ 0.
$$
The expression equals $(1-\max(u,v))(1+\min(u,v))$.
Apply it at $u=p(x),v=p(Y_r)$, with the reflected region included
by symmetry. Thus $F\ge0$, so the negative atom of (2) can be
dropped in an **upper** bound. The same calculation, dropping
$-2(v-u)_+$, gives
$$
 B\le \int_c^1\int_D
      \mathbb E_{N_0} C\big(rx-z(r)y+\sqrt{1-r^2-z(r)^2}\ N_0\big)
             \,d\mu(x,y)\,d\nu_+(r),                               \tag{3}
$$
where the increasing convex function
$$
 C(v)=h_1(v+1/h_1)_+
            +\sum_{i=1}^3(h_{i+1}-h_i)(v-u_i)_+
$$
majorizes $1+p(v)$. The slopes strictly increase on the four
positive pieces. There is equality on $[-u_1,u_4]$, the line
continues above the cap on the right, and on the left the graph
of $1+p$ falls at least as fast as the first line until it reaches
zero.

Here is the enclosure used for (3).

* At $t_i=i/512$ set $r_i=1-a^2 t_i^4$. On the cell $[r_i,r_{i-1}]$
  take $z_*$ the larger of zero and the smaller of the two lower
  bounds on $z$ at its ends. By concavity $z\ge z_*$. Use the
  upper mean $\max(r_i x,r_{i-1}x)-z_*y$ and upper deviation
  $\sqrt{1-r_i^2-z_*^2}$. The expectation increases with both
  parameters by monotonicity and Jensen's inequality after adding
  independent centered Gaussian noise. The positive mass of the
  cell is $w(r_i)-w(r_{i-1})$.
* At fixed $r$ the expected value in (3) is separately convex in
  $x,y$. Its bilinear interpolant on any rectangle is an upper
  bound by two applications of the chord inequality. It suffices
  to apply the preceding estimates at the interpolation nodes.
  On the $x$ axis start at $-0.6$, step by $0.05$ up to $1.2$,
  and include all positive knots. On the $y$ axis step by $0.25$.
  Integrate the linear interpolation weights against each marginal
  factor in $\mu$ and multiply, including the factor 2. The same
  weights integrate $x,y,1+p(x)$ exactly since the knots are included.
  On any interval $[l,r]$ the first three Gaussian moments are
  $\Phi_0(r)-\Phi_0(l)$, $\phi(l)-\phi(r)$ and the first mass plus
  $l\phi(l)-r\phi(r)$, with $\Phi_0$ the standard normal CDF.
* Each hinge uses $\mathbb E[(d+vN_0)_+]=d_++v\,J(|d|/v)$ for
  $v>0$, where $J(t)=\phi(t)-t(1-\Phi_0(t))$ is convex and decreasing.
  Interpolate its upper values by chords on $[0,9]$ with spacing
  $0.001$. Beyond 9 use $\phi(9)$. For $v=0$ use just $d_+$.

## 5. Rational enclosures for the profile

We spell out the profile evaluation and derivative estimates of the
[four-slope argument](https://github.com/Robby955/mo-413935-research/blob/bc7206c82f0eae586bc1b2a97275d2ecba597001/paper/paired_rows.tex)
so the numerical hypotheses are explicit. Set $\zeta=at^2$,
$y=2-\zeta^2$, $r=1-\zeta^2$ for $0\le t\le1$. Put
$$
 H_0(t)=\pi^{-1/2}\sum_i d_i(2\Phi_0(u_i\sqrt{2/y})-1),\quad
 G_0(t)=\mathbb E[p'(X)p'(X')],\qquad V=H_0-\zeta G_0.
$$
Then $V=\zeta K'(r)$ for $0<t\le1$. Indeed the correlated Gaussian
density $\rho_r$ satisfies $\partial_r\rho_r=\partial_{xx'}\rho_r$.
The derivative of the product expectation is $G_0$ by integration
by parts. Integrate the disagreement indicators at levels $v$ with
weight $p'(v)$ for the absolute difference. Their probability has
derivative $-2\rho_r(v,v)$ by the same density identity. Integrating
the diagonal density gives $H_0/\zeta$. Differentiation is justified
locally inside $0<r<1$ by Gaussian decay.

The initial quantities $q=\mathbb E p'(X)$, $K(1)=1-\mathbb E p(X)^2$,
$G_0(0)=\mathbb E[p'(X)^2]$ and $H_0(0)=q/\sqrt{\pi}$ use the same
Gaussian moments as above. Write $A_{ij}=(u_i+u_j)^2/4$,
$B_{ij}=(u_i-u_j)^2/4$, and $E(A,B)=\exp(-A/y-B/\zeta^2)$, extended
by its limit at 0. Differentiation and the four corner densities
on the rectangles $[-u_i,u_i]\times[-u_j,u_j]$ give
$$
\begin{aligned}
 H_0'&=\frac{4a^2 t^3}{\pi y^{3/2}}\sum_i d_i u_i e^{-u_i^2/y},\\
 G_0'&=\frac{-4at}{\pi\sqrt y}
   \sum_{i,j}d_i d_j(E(A_{ij},B_{ij})-E(B_{ij},A_{ij})).
\end{aligned}
$$
Consequently $w(r)=\sqrt{\zeta/V}$, and for $r=1-a^2 t^4$,
$$
 K(r)=K(1)-4a\int_0^t v V(v)\,dv,\qquad
 \int_r^1\sqrt{K'(u)}\,du=4a^{3/2}\int_0^t v^2\sqrt{V(v)}\,dv .
$$

For completeness, on $0\le t\le1$ and $0\le j\le4$ one has
$$
 |H_0^{(j+1)}|\le2 j!5^j,\qquad
 |G_0^{(j+1)}|\le6 j!5^j(1+600^{j/4}).
$$
Indeed $\sum|d_i|<2$, $u_i<1.25$ and
$\operatorname{Re}(2-a^2w^4)>1.5$ when $|w|\le1.2$. Here $H_0'$ and
the part of $G_0'$ with second argument of $E$ zero are bounded by
2 and 6 in modulus using the displayed formulas. Use Cauchy's
estimate with radius $1/5$. For the other terms use the smaller
disk $|w-t|\le t/5$ when $t>0$. On this disk
$\operatorname{Re}(w^{-4})\ge(5/6)^4\cos(4\arcsin(1/5))t^{-4}>0.3t^{-4}$.
The second argument is at least $0.001$, so those terms together
are bounded by $6\exp(-1/(600t^4))$. For this last bound one can
use $4a(1.2)\cdot 2(\sum|d_i|)^2/(\pi\sqrt{1.5})<6$.
Use Cauchy's estimate again and $v^{j/4}e^{-v}\le1$ for $v\ge0$.
These terms and their derivatives extend by zero.

Thus the first five derivative bounds for $G_0$ can be taken to be
$12,180,7800,560000,60000000$. Use $|G_0|\le G_0(0)<1$ and the
product rule to obtain $8,105,3800,260000$ for the first four of
$V$. At each node the checker bounds $V$ strictly between $0.1$
and $4$ with margin $8/4096$, so this holds throughout. For
$W_0=\sqrt V$, differentiate $W_0^2=V$ successively and divide by
$2W_0>0.6$ to get $14,850,126000,35000000$. The fourth derivatives
of $tV$ and $t^2 W_0$ are bounded by $300000$ and $40000000$.

With $n=4096$, integrate $H_0',G_0'$ on successive cells of length
$1/n$ using Simpson's rule with the midpoint. Each cumulative error
is at most $60000000/(2880n^4)$, since a panel of length $\ell$
costs at most $\ell^5\sup|f^{(4)}|/2880$. The outer integrals use
panels of length $2/n$, hence respective errors $300000/(180n^4)$
and $40000000/(180n^4)$ before the constant factors. For the normal
CDF on $[0,9]$ use the same midpoint rule with panel length $0.001$
and fourth derivative bound 10 for $\phi$, immediate from
$|\phi^{(4)}|\le(x^4+6x^2+3)\phi(x)$. Reflect for negative arguments.

## 6. Arithmetic and scope

The checker rounds outwards to multiples of $1/S$, $S=10^{22}$,
using integer division and integer square roots. It encloses $\pi$
by the alternating series in Machin's identity
$\pi=16\arctan(1/5)-4\arctan(1/239)$. For $0\le x\le64$ approximate
$e^{-x}$ by $(1-x/M)^M$ with $M=2^{90}$. The error is at most
$4096/M$ by the logarithm series since $x/M<1/2$. Rounding the
initial base up and each square down at scale $10^{55}$ costs less
than $2M/10^{55}$ since squaring is 2-Lipschitz on $[0,1]$.
Their sum is less than $1/S$. After final truncation use two units
on each side. For $x>64$ use $e^{-64}<1/S$ by $e>2.7$.
All bounds on hinge expectations are rounded up. The cost sum
combines four scaled integer factors (mass, weight drop, slope,
hinge) before division by $S^3$ to give an upper numerator.

The [receipt](centered_fields_20261214/result.json) records the
outward intervals and the two one-sided bounds. The coefficient of
$B$ inside the subtraction in (1) is positive, so (3) gives the
claimed lower bound. The finite checks do not verify the graph
expansion or the passage to arbitrarily fine partitions. Independent
review of both arguments remains necessary.
