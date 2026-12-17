# Unique correlations and deletion with a changed survivor law

16 December 2026. Analytic draft. Two changes to quadratic
[shrinkage](NOTE_2026-12-16_SHRINKAGE.md) give unique optimal signed correlations at every fixed
signing. One permits all real coefficients at fixed small scale.
The other permits a scale proportional to $\sqrt n$ and bounds
enlargements by a small constant. The formulas below include
the [cubic temperature](NOTE_2026-12-15_CUBIC_TEMPERATURE.md).
The estimate needed in (8) remains open.

## 1. Two approximations

Let $A$ be a complete signing, $s,x_i$ independent fair signs
under $\pi$, $Q_C(x)=\sum_{i<j}C_{ij}x_ix_j$ and
$\Phi(C)=\max sQ_C(x)$. Write $C_e=A_e(1-h_e)$,
$U_C(T)=T\log\mathbb E_\pi\exp(sQ_C/T)$ and $U_C(0)=\Phi(C)$.
For $\lambda>0$ use
$$
 J(A)=\min_h\left\{U_C(T)+\frac1\lambda\sum_e k(h_e)\right\},
 \qquad p=\frac1\lambda\sum_e k(h_e).                                \tag{1}
$$

* **Fixed scale.** Use $k(h)=h^2/2$ on the real line, fixing
  $0<\lambda<1$. Set $P=0$.
* **Variable scale.** Fix $0<\delta,\tau<1$ and use $k(h)=h^2/2$
  when $0\le h\le2$. For $-\delta<h<0$ use
  $k(h)=\delta^2(h/\delta-\log(1+h/\delta))$, and for
  $2<h<2+\delta$ use $k(h)=k(2-h)+2(h-1)$. Outside
  $(-\delta,2+\delta)$ take infinite cost. Set $P=\lambda^3/(3\tau^4)$.

Either take $T=0$ throughout, or optimize $T\ge0$ with
$K^2T^3/3$ added, $K\ge1$. Let $F_n$ be the minimum of
$J(A)+P+K^2 T^3/3$ over order-$n$ signings and the free scales.
In the variable case include the limiting choice $\lambda=0$
which requires $h=0$. For $m_n=\min_A\Phi(A)$ we have
$$
 0\le \frac{m_n-F_n}{n^{3/2}}
 \le O\left(n^{-1/2}+K^{-1}+
 \begin{cases}
  \sqrt\lambda&\text{fixed},\\
  \sqrt\delta+\sqrt\tau&\text{variable}.
 \end{cases}\right)                                                 \tag{2}
$$
Omit $K^{-1}$ in the hard maximum case.

Indeed $k(h)\ge h^2/2$. Coercivity of the penalized terms and
continuity at $T=0$ give attainment, using lower semicontinuity
at $\lambda=0$. At a joint minimum $h_e\le1$ since reversing
$A_e$ and replacing $h_e>1$ by $2-h_e$ keeps $C_e$ and decreases
cost by $2(h_e-1)/\lambda$. This is why the large-$h$ branch
of the variable penalty is needed. In the fixed case $|h_e|\le
\lambda$ by the Lipschitz constant one of $U_C(T)$ in each edge.
In the variable case $F_n\le m_n\le n^{3/2}$ by choosing
$h=0$ at zero temperature.
For $n\ge2$ the optimum has $\lambda>0$. At $\lambda=0$,
reducing all magnitudes by $\epsilon$ lowers $U_A(T)$ to
first order since the maximizing signed energy, or Gibbs mean
at finite positive temperature, is positive. Taking
$\lambda=\sqrt\epsilon$ costs only $O_{n,\tau}(\epsilon^{3/2})$.
Thus at an optimum in this case $p=3P$ by differentiation.

Round $C/(1+a)$ to independent signs with $a=\lambda$ or
$\delta$ respectively. The total variance is at most
$2\sum_e(a+|h_e|)$. Apply the
[sparse rounding bound](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#1-uniform-sparse-rounding-near-the-sign-domain).
The deficit $\Phi(C)-U_C(T)-K^2T^3/3$ is at most
$O(n^{3/2}/K)$ by testing a maximizing antipodal pair, which
has relative entropy $n\log2$. This proves (2) in the fixed case.
In the variable case $p=3P$ implies
$\|h\|\le\sqrt2\lambda^2/\tau^2$. With
$B=n^{-1/2}+K^{-1}+\sqrt\delta$ (dropping $K^{-1}$ at zero
temperature), the rounding and entropy bounds give
$$
 \lambda^3/\tau^4\le m_n-U_C(T)-K^2T^3/3
       \le C_1(Bn^{3/2}+n\lambda/\tau).
$$
If the first term in the parentheses dominates we are done.
Otherwise $\lambda\le\sqrt{2C_1}\tau^{3/2}\sqrt n$ and (2)
follows as well. In particular $\lambda=O_{\delta,\tau,K}(\sqrt n)$
in both cases.

## 2. The unique correlations

For a signed spin law $\mu$ write $z_e(\mu)=\mathbb E_\mu sA_e x_i x_j$
and $D_\mu=D(\mu\Vert\pi)$. Define
$$
 b(v)=\max_h\{hv-k(h)/\lambda\},\qquad u(v)=b'(v)=(k')^{-1}(\lambda v).
$$
In the fixed case $u(v)=\lambda v$. In the variable case, with
$q=\lambda v$, one has
$$
 u(v)=
 \begin{cases}
 q/(1+|q|/\delta)&q<0,\\
 q&0\le q\le2,\\
 2+(q-2)/(1+(q-2)/\delta)&q>2 .
 \end{cases}
$$
Both functions $b$ are strictly convex. The optimum has a
**unique vector** $z=z(\mu)$ in
$$
 J(A)=\max_\mu \left\{\sum_e (z_e(\mu)-b(z_e(\mu)))-T D_\mu\right\},
 \qquad h_e=u(z_e).                                                \tag{3}
$$
Indeed minimizing at any prescribed law proves one inequality.
At the primal optimum the Gibbs law of $C$ satisfies stationarity
$k'(h_e)=\lambda z_e$, and hence gives equality. At $T=0$ one
can use a convex combination of active gradients by separation,
so $\mu$ can be chosen supported on winners for $C$. Strict
concavity in the correlations gives uniqueness even then. For
$T>0$ the whole law is unique, and if $T$ is optimized then
$D_\mu=K^2T^2$ by differentiating at fixed $C$. In this case
$T>0$ for $n\ge2$, since $C=0$ is impossible by (3) at
positive temperature and at $T=0$, $C=0$ would allow a
simultaneous perturbation $h_e=1-\epsilon$, $T=\sqrt\epsilon$.
Indeed $U_{\epsilon A}(\sqrt\epsilon)=O_n(\epsilon^{3/2})$
by centering, while the penalty decreases to first order.
For $C\ne0$ the right derivative at zero is strictly negative.

In the fixed case $z$ is the Euclidean projection of the vector
with entries $1/\lambda$ onto the signed spin hull in the
$A$ coordinates when $T=0$. In the variable case, at small
fixed parameters $\delta,\tau,1/K$ and all large $n$ we have
$\lambda\ge c\tau^2\sqrt n$ as well. Indeed
$E=\mathbb E_\mu sQ_C\ge c n^{3/2}$ by (2), the lower bound in [CORE](../CORE.md), the same rounding
argument applied to $C$, and $E\ge\Phi(C)-T n\log2$ with
$T\le \sqrt{n\log 2}/K$. On $0\le h_e\le1$ we have $z_e=h_e/\lambda$
and elsewhere $(1-h_e)z_e\le0$. Therefore
$E\le n\|h\|/(\sqrt2\lambda)\le n\lambda/\tau^2$, as claimed.

At a joint minimum with $T>0$, $h_e=1$ is impossible.
Indeed reversing $A_e$ there preserves $C$ and $h$, so the
same Gibbs law would have to give $1/\lambda$ at a coordinate
and its negative. Reversing $A_e$ with $h$ fixed at any other
edge cannot improve the value. Consequently
$$
 1\le \cosh(2(1-h_e)/T)-z_e\sinh(2(1-h_e)/T)
 \quad\Longrightarrow\quad
 z_e\le \tanh((1-h_e)/T)\le (1-h_e)/T .
$$
In particular $z_e\le1/(T+\lambda)$ since $h_e=\lambda z_e$
when $z_e\ge0$. There is no lower bound of this form in the argument.

## 3. The two directions of deletion

Take a joint minimum. For each vertex $i$, let $A^{-i},C^{-i}$
denote restrictions and choose $\nu_i$ attaining (3) for $A^{-i}$
at the **same** scales. Let $v=z(\nu_i)$, $r=z|_{E^{-i}}$ and
$\rho_i$ be the marginal of $\mu$ retaining $s,x_{-i}$. Write
$$
 \begin{aligned}
 B(v,r)&=\sum_{e\in E^{-i}}[b(v_e)-b(r_e)-u(r_e)(v_e-r_e)],\\
 H_i(x)&=T\log\cosh((C x)_i/T),\\
 p_i&=\sum_{j\ne i} k(h_{ij})/\lambda,\qquad
 L_i= D_\mu-D_{\rho_i}.
 \end{aligned}
$$
Use $H_i=|(C x)_i|$ for $T=0$. Define two nonnegative costs
$$
 \begin{aligned}
 R_i^+&=B(v,r)+U_C(T)-\mathbb E_{\nu_i}[sQ_{C^{-i}}+H_i]+T D_{\nu_i},\\
 R_i^-&=J(A^{-i})-
 \left[\sum_{e\in E^{-i}}(r_e-b(r_e))-T D_{\rho_i}\right].
 \end{aligned}
$$
At $T>0$ these are exactly
$$
 \begin{aligned}
 R_i^+&=B(v,r)+T D(\nu_i\Vert\rho_i),\\
 R_i^-&=B(r,v)+T D(\rho_i\Vert\nu_i).
 \end{aligned}                                                     \tag{4}
$$
At $T=0$ each still dominates the corresponding $B$.
For $R_i^+$ this follows by summing or maximizing the old
Hamiltonian over $x_i$. For $R_i^-$ expand at $v$ and use the
Gibbs law or the winner condition on the new survivor.
Both costs dominate
$\|u(v)-u(r)\|^2/(2\lambda)$, by $k''\ge1$ and conjugacy.
At fixed scale the corresponding $B$ equals
$\lambda\|v-r\|^2/2$ exactly.

There are two equivalent expressions for the change in value,
$$
 \begin{aligned}
 J(A)-J(A^{-i})-p_i
     &=\mathbb E_{\nu_i} H_i+R_i^+\\
     &=\mathbb E_{\mu} s x_i(C x)_i-TL_i-R_i^-.                     \tag{5}
 \end{aligned}
$$
For the first line expand (3) at $r$ and use the definition of
$R_i^+$. For the second use the marginal in (3). In particular
the change of correlation between the survivor and the original
law has a cost in **both** directions. At $T>0$ subtracting the
lines gives
$$
 \mathbb E_{\rho_i}H_i-\mathbb E_{\nu_i}H_i=R_i^++R_i^-,           \tag{6}
$$
since $T L_i$ is the mean conditional entropy deficit times
temperature. At $T=0$ use the fact that a winner maximizes in
$x_i$ at every fixed $s,x_{-i}$ in its support. Thus (6) holds
there too. In particular, writing $E=\mathbb E_\mu sQ_C$,
$$
 \sum_i \|u(v^{(i)})-u(r^{(i)})\|^2
     \le\lambda\sum_i(R_i^++R_i^-)\le2\lambda E .                   \tag{7}
$$
Here $v^{(i)},r^{(i)}$ denote the two survivor vectors for each $i$.

To see the remaining target, $D=D_\mu$ and
$\sum_i\mathbb E_\mu s x_i(Cx)_i=2E$. If $T=0$ simply ignore
entropy terms. Since $F_n=E+p+P-2TD/3$ and
$\sum_i p_i=2p$, a sufficient estimate for convergence is
$$
 \boxed{\displaystyle\sum_i R_i^-+T\left(\sum_i L_i-D\right)
 \le \frac E2+\frac{p-3P}2+
     O\left(\frac{n^{3/2}}{(\log n)^2}\right).}                       \tag{8}
$$
Indeed (5) gives $F_n-F_{n-1}\ge 3F_n/(2n)-O(\sqrt n/\log^2 n)$
after averaging. Summation proves convergence of $F_n/n^{3/2}$
if (8) holds at one minimum at each large order for fixed
parameters. Then use (2) along arbitrarily accurate choices of
parameters. For the variable scale $p=3P$. In the fixed case
$p/2$ is an additional allowance. Equation (7) alone gives a
total bound on changes too coarse to certify (8).

## 4. Optimizing the extension at a fixed marginal

Keep the survivor law $\nu_i$ and choose
$t(s,x)=\mathbb E[sx_i\mid s,x_{-i}=x]\in[-1,1]$. Put
$w_j=\mathbb E_{\nu_i}t A_{ij}x_j$,
$I(t)=((1+t)\log(1+t)+(1-t)\log(1-t))/2$ and $a_j=A_{ij}$.
By the chain rule the optimum gain with this marginal is
$$
 \begin{aligned}
 G_i &=\max_t\left\{\sum_{j\ne i}(w_j-b(w_j))-T\mathbb E_{\nu_i}I(t)\right\}\\
 &=\min_{d}\left\{\sum_{j\ne i} k(d_j)/\lambda+
   \mathbb E_{\nu_i}T\log\cosh\left(\frac{\sum_{j\ne i}a_j(1-d_j)x_j}{T}\right)
       \right\}.
 \end{aligned}                                                     \tag{9}
$$
As in (3), minimize at fixed conditional law first and for
equality use the active gradients at a minimizing row.
At $T=0$ use the absolute value. In particular
$$
  0\le G_i\le p_i+\mathbb E_{\nu_i}H_i
               \le J(A)-J(A^{-i}).
$$
The middle upper bound tests the original row. Formula (5)
counts the gain from allowing a change in marginal, which a
test of (9) alone can miss.
