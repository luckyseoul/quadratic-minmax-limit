# Two-endpoint order selection, price-regular contact concentration and average-deletion obstructions

24 December 2026. Analytic draft for independent review. The original
MathOverflow 413935 convergence problem is OPEN. Nothing here is entered
in `src/original_mo_status.py`, and inequality (8) of
[contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md) remains unproved.

**Summary of implications.** Let $\mathcal S_n$ be the symmetric
$n\times n$ complete signings with zero diagonal, $Q_A(x)=x^TAx/2$,
$\Phi(A)=\max_{x\in\{\pm1\}^n}|Q_A(x)|$, $m_n=\min_{A\in\mathcal S_n}\Phi(A)$,
$\alpha_n=m_n/n^{3/2}$, $L=\liminf\alpha_n$ and $H=\limsup\alpha_n$.

1. **Two-endpoint order-price selection (§1).** For *any* nondecreasing
   sequence $M(k)\ge0$ with $M(0)=M(1)=0$, $c_1 k^{3/2}\le M(k)\le c_2 k^{3/2}$
   ($k\ge2$) and $\underline\mu=\liminf M(k)/k^{3/2}<\overline\mu=\limsup M(k)/k^{3/2}$,
   not only do lower-supported orders $m_j\to\infty$ ($\mu(m_j)\to\underline\mu$)
   satisfy the global quadratic price lower bound for all $k\ge0$ with
   curvature $\gamma=\underline\mu/5$, but maximizing $\mu(k)\mp c/\log k$
   on oscillating windows also yields **upper-limit orders**
   ($\mu(N_j)\to\overline\mu$ and $\mu(K_j)\to\overline\mu$) at which
   deletion savings fall strictly below the tangent threshold
   $3M(N_j)/(2N_j)-c\sqrt{N_j}/(\log N_j)^2$ and one-vertex extension
   costs strictly exceed $M(K_j)[(1+1/K_j)^{3/2}-1]+c\sqrt{K_j}/(\log K_j)^2$.
2. **Exponential-free moment prices and pointwise contact concentration to amplitude one (§2).**
   Extending the duality and single-deletion bounds of
   [moment prices](NOTE_2026-12-21_MOMENT_PRICES.md) to the unrestricted-sign
   interpolation $F_t(A)=F_{p,0}(A)$ ($0<t<1$, $p=2/(1-t)$), any signing
   $A\in\mathcal S_n$ ($n\ge3$) satisfying a single-deletion cap
   $\max_i(F_{p,\epsilon}(A)-F_{p,\epsilon}(A^{-i}))\le\kappa\bar d$
   ($\bar d=2F_{p,\epsilon}(A)/n$) has linear-in-$p$ price ceiling
   $d_{\max}\le\kappa p\bar d$ (eliminating the $2^p-1$ duplication
   factor), active spectral ceiling $\lambda_{\max}(s_* A)\le\kappa p(p-1)\bar d$
   (and $\|A\|_{\rm op}\le\kappa p(p-1)\epsilon^{-(p-2)/p}\bar d$ when
   $\epsilon>0$), and at $\epsilon=0$ every contact point
   $(s,x)\in\mathcal K_t(A)$ satisfies
   $$
    |x_i|\ \ge\
    \left(\frac{(1-1/n)^2}{4\kappa\,p(p-1)(2p+1)f_{\mathrm{norm}}^2}\right)^{\frac{1}{p-2}}
    =1-O_{\kappa,f_{\mathrm{norm}}}\!\left(\frac{\log p}{p}\right)
    \longrightarrow 1\qquad(p\to\infty)
   $$
   uniformly across all vertices $1\le i\le n$, where
   $f_{\mathrm{norm}}=F_t(A)/n^{3/2}$. Under oscillation
   $L_{p,\epsilon}<H_{p,\epsilon}$, Theorem 1 supplies $\kappa=3/4$ along
   sequences approaching *both* $L_{p,\epsilon}$ and $H_{p,\epsilon}$.
3. **Envelope calculus and price-regular, plateau-separated reduction of contact spread (§3).**
   For $f_n(t)=\log(\min_{A\in\mathcal S_n} F_t(A)/n^{3/2})$, the order-limit
   envelopes $\underline f=\liminf f_n$ and $\overline f=\limsup f_n$ are
   nonincreasing and absolutely continuous on $[0,1]$ with common derivative
   bound $B(t)\le 4\log(4/(1-t))$. Combining Theorem 1 on an integrated
   monotone functional $\mathcal W(k)$ with Markov rearrangement and a
   last-exit Grönwall estimate proves that inequality (8) of
   [contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md) needs only be
   established on the restricted domain where $f_N(t)-f_m(t)\ge 2\delta$,
   $f_m(t)\le\log(1/2)-\delta$ (macroscopically separated in operator
   norm from every flat conference plateau signing), and both orders
   $N,m$ are $\kappa$-price-regular.
4. **All-orders average-deletion and scarcity obstructions under continuous readjustment (§4).**
   Coupling continuous edge reductions $B\odot(1-h)$ to complete signings
   by rescaled sparse rounding transfers the fixed-fraction edit bound of
   [repair cost](NOTE_2026-12-21_REPAIR_COST.md) as a black box to
   [quadratic shrinkage](NOTE_2026-12-16_SHRINKAGE.md),
   [unique correlations](NOTE_2026-12-16_UNIQUE_CORRELATIONS.md),
   [moment prices](NOTE_2026-12-21_MOMENT_PRICES.md) and
   [transverse field](NOTE_2026-12-17_TRANSVERSE_FIELD.md). Even allowing
   full continuous readjustment of every surviving edge magnitude, moment
   law or spin amplitude, near-optimal boards (including restrictions of
   exact global minimizers) at arbitrarily large orders fail the averaged
   single-vertex deletion tests by at least $(\delta/4)\sqrt m$, and
   $d_*$-locally-optimal boards exhibit exponential scarcity of successful
   $t$-deletions across all $1\le t\le n/2$.

---

## 1. Two-endpoint order-price selection

Let $M:\mathbb Z_{\ge0}\to[0,\infty)$ be any nondecreasing sequence with
$M(0)=M(1)=0$ and $c_1 k^{3/2}\le M(k)\le c_2 k^{3/2}$ for all $k\ge2$,
where $0<c_1\le c_2<\infty$. Set $\mu(k)=M(k)/k^{3/2}$ for $k\ge2$,
$\underline\mu=\liminf_{k\to\infty}\mu(k)\ge c_1$ and
$\overline\mu=\limsup_{k\to\infty}\mu(k)\le c_2$.

**Theorem 1 (Lower and upper order-price selection).** *Suppose
$\underline\mu<\overline\mu$, and fix any $c>0$.*

1. *(Global lower-envelope support.) For each $\sigma\in\{-1,0,1\}$ there
   exist orders $m_j\to\infty$ with $\mu(m_j)\to\underline\mu$ such that
   for every integer $k\ge0$,*
   $$
    M(k)\ \ge\ M(m_j)
    +\left(\frac{3M(m_j)}{2m_j}
           +\sigma\frac{c\sqrt{m_j}}{(\log m_j)^2}\right)(k-m_j)
    +\gamma\,\frac{(k-m_j)^2}{\sqrt{m_j+k}},
    \qquad \gamma=\frac{\underline\mu}{5}.                             \tag{1}
   $$
2. *(Upper-envelope right window and shifted upper-limit deletion cap.)
   Fix $b\in(\underline\mu,\overline\mu)$ and put
   $\eta_0=\tfrac12[(\overline\mu/b)^{2/3}-1]>0$. There exist orders
   $n_j\to\infty$ with $\mu(n_j)\to\overline\mu$ such that for every
   integer $1\le s\le\eta_0 n_j$,*
   $$
    M(n_j+s)\ \le\ M(n_j)\left(1+\frac{s}{n_j}\right)^{3/2}
    -(n_j+s)^{3/2}\,c\left(\frac{1}{\log n_j}-\frac{1}{\log(n_j+s)}\right).
                                                                      \tag{2}
   $$
   *Consequently, for any integer sequence $1\le t_j=o(n_j/(\log n_j)^2)$,
   the shifted orders $N_j=n_j+t_j$ satisfy $\mu(N_j)\to\overline\mu$ and*
   $$
    M(N_j)-M(N_j-t_j)\ \le\
    \left(\frac{3M(N_j)}{2N_j}
          -\frac{c\sqrt{N_j}}{(\log N_j)^2}\bigl(1-o(1)\bigr)\right)t_j.
                                                                      \tag{3}
   $$
3. *(Upper-envelope left window and shifted upper-limit extension floor.)
   Assume in addition that $M(r)-M(r-1)\le C_* r^\beta$ for all $r\ge2$
   with some $C_*<\infty$ and $\beta\in[1/2,1]$. Set
   $\eta_1=(\overline\mu-b)/(2C_*)>0$. There exist orders $n_j\to\infty$
   with $\mu(n_j)\to\overline\mu$ such that for every integer sequence
   $1\le t_j\le\eta_1 n_j^{3/2-\beta}$ with $t_j=o(n_j/(\log n_j)^2)$,*
   $$
    M(n_j)-M(n_j-t_j)\ \ge\
    \left(\frac{3M(n_j)}{2n_j}
          +\frac{c\sqrt{n_j}}{(\log n_j)^2}\bigl(1-o(1)\bigr)\right)t_j.
                                                                      \tag{4}
   $$
   *In particular, taking $t_j=1$ gives orders $K_j=n_j-1\to\infty$ with
   $\mu(K_j)\to\overline\mu$ and*
   $$
    M(K_j+1)-M(K_j)\ \ge\
    M(K_j)\left[\left(1+\frac{1}{K_j}\right)^{3/2}-1\right]
    +\frac{c\sqrt{K_j}}{(\log K_j)^2}\bigl(1-o(1)\bigr).               \tag{5}
   $$

**Proof.** *Part 1.* Follow the selection argument of
[vertex prices §2](NOTE_2026-12-14_VERTEX_PRICES.md#2-what-a-gap-forces-even-under-arbitrarily-slow-drift)
with constants tracked for general $M$. Fix $a\in(\underline\mu,\overline\mu)$
and choose triples $u_j<v_j<w_j\to\infty$ with $\mu(u_j),\mu(w_j)\ge a$
and $\mu(v_j)\to\underline\mu$. Let $m=m_j\in[u_j,w_j]$ minimize
$\mu(k)+\sigma c/\log k$ on $[u_j,w_j]$. Then $\mu(m_j)\to\underline\mu$,
and for $k\in[u_j,w_j]$ we have $M(k)\ge b_m(k):=k^{3/2}(\mu(m)+\sigma c(1/\log m-1/\log k))$.
Here $b_m(m)=M(m)$ and $b_m'(m)=3M(m)/(2m)+\sigma c\sqrt m/(\log m)^2$.
On any fixed compact ratio range $0<d\le k/m\le D<\infty$,
$\sqrt k\,b_m''(k)=\tfrac34\mu(m)+O_{d,D,c}((\log m)^{-2})\to\tfrac34\underline\mu$.
By Taylor's formula at $m$, $b_m(k)-b_m(m)-b_m'(m)(k-m)=\tfrac12 b_m''(\xi)(k-m)^2$
with $\xi\in[\min(m,k),\max(m,k)]$, so $\xi<m+k$ and
$\tfrac12 b_m''(\xi)\ge(\tfrac38\underline\mu-o(1))/\sqrt{m+k}>\gamma/\sqrt{m+k}$
for large $j$.

Suppose (1) failed along a subsequence $k_j\ge0$, and pass to a further
subsequence with $k_j/m_j\to r\in[0,\infty]$. If $r=\infty$, dividing
the violation by $k_j^{3/2}$ gives $\underline\mu\le\gamma=\underline\mu/5$,
impossible since $\underline\mu\ge c_1>0$. If $r\in(0,\infty)\setminus\{1\}$,
dividing by $m_j^{3/2}$ gives
$\underline\mu[r^{3/2}-1-\tfrac32(r-1)]\le\gamma(r-1)^2/\sqrt{1+r}$;
Taylor's integral remainder at $1$ bounds the bracket below by
$3(r-1)^2/(8\sqrt{\max(1,r)})\ge 3(r-1)^2/(8\sqrt{1+r})$, contradicting
$3\underline\mu/8>\underline\mu/5$. If $r=0$, using $M(k_j)\ge0$ and
dividing the violation by $m_j^{3/2}$ yields
$0\le-\tfrac12\underline\mu+\gamma=-\tfrac{3}{10}\underline\mu<0$,
contradiction. Finally, if $r=1$, the Taylor check already covers
$k_j\in[u_j,w_j]$; outside the window, $k_j<u_j$ forces
$M(m_j)\ge M(u_j)\ge a u_j^{3/2}$ with $u_j/m_j\to1$, while $k_j>w_j$
forces $M(k_j)\ge M(w_j)\ge a w_j^{3/2}$ with $w_j/m_j\to1$, both
contradicting $\mu(m_j)\to\underline\mu<a$. This proves (1).

*Part 2.* Choose triples $u_j<v_j<w_j\to\infty$ with
$\mu(u_j),\mu(w_j)\le b$ and $\mu(v_j)\to\overline\mu$. Let
$n=n_j\in[u_j,w_j]$ maximize $\mu(k)-c/\log k$ over $k\in[u_j,w_j]$.
Then $\mu(n_j)\to\overline\mu$. By monotonicity of $M$,
$b w_j^{3/2}\ge M(w_j)\ge M(n_j)=(\overline\mu-o(1))n_j^{3/2}$, so
$w_j/n_j\ge(\overline\mu/b)^{2/3}-o(1)\ge 1+\eta_0$ for all large $j$.
Thus $n_j+s\in[u_j,w_j]$ for all $1\le s\le\eta_0 n_j$, and comparing
$n_j+s$ to the maximizer $n_j$ gives (2). For $N_j=n_j+t_j$ with
$1\le t_j=o(n_j/(\log n_j)^2)$, monotonicity and (2) give
$\mu(n_j)(n_j/N_j)^{3/2}\le\mu(N_j)\le\mu(n_j)$, hence
$\mu(N_j)\to\overline\mu$. Using $M(n_j)\le M(N_j)\le c_2 N_j^{3/2}$,
$$
 M(n_j)\left[\left(1+\frac{t_j}{n_j}\right)^{3/2}-1\right]
 =M(n_j)\left(\frac{3t_j}{2N_j}+O\!\left(\frac{t_j^2}{N_j^2}\right)\right)
 \le\frac{3M(N_j)}{2N_j}t_j+O\!\left(\frac{t_j^2}{\sqrt{N_j}}\right),
$$
while $N_j^{3/2}c(1/\log n_j-1/\log N_j)=c t_j\sqrt{N_j}(\log N_j)^{-2}(1-o(1))$
dominates $O(t_j^2/\sqrt{N_j})$ because $t_j(\log N_j)^2/N_j\to0$.
This gives (3).

*Part 3.* On the same windows, let $n=n_j\in[u_j,w_j]$ maximize
$\mu(k)+c/\log k$. Then $\mu(n_j)\to\overline\mu$, and since $u_j\le n_j$,
$$
 (\overline\mu-b-o(1))n_j^{3/2}\ \le\ M(n_j)-M(u_j)
 \ \le\ C_*(n_j-u_j)n_j^\beta,
$$
so $n_j-u_j\ge\eta_1 n_j^{3/2-\beta}$ eventually. Hence
$n_j-t_j\in[u_j,w_j]$ in the stated range, and comparing $n_j-t_j$ to
$n_j$ gives
$$
 M(n_j-t_j)\ \le\ M(n_j)\left(1-\frac{t_j}{n_j}\right)^{3/2}
 -(n_j-t_j)^{3/2}c\left(\frac{1}{\log(n_j-t_j)}-\frac{1}{\log n_j}\right).
$$
Using $1-(1-u)^{3/2}\ge 3u/2-3u^2/8$ for $u=t_j/n_j\in(0,1)$ and
$O(t_j^2/\sqrt{n_j})=o(t_j\sqrt{n_j}/(\log n_j)^2)$ gives (4). At
$t_j=1$, put $K_j=n_j-1$; then $|\mu(n_j)-\mu(K_j)|=O(n_j^{\beta-3/2})\to0$
for every $\beta\le1$, and multiplying
$\mu(K_j+1)+c/\log(K_j+1)\ge\mu(K_j)+c/\log K_j$ directly by
$(K_j+1)^{3/2}$ yields (5). $\square$

**Remark (Boolean deletion and extension at the upper limit).** For
$M(k)=m_k$, [CORE §§2–3](../CORE.md) give $c_1=1/5$, $c_2=1$ and the
step bound $m_r-m_{r-1}\le r-1$ ($\beta=1$). Thus if $L<H$, for every
$c>0$ there exist orders $N_j\to\infty$ with $\alpha_{N_j}\to H$ where
every order-$N_j$ minimizer $A$ and every $1\le i\le N_j$ satisfy
$\Phi(A)-\Phi(A^{-i})\le 3m_{N_j}/(2N_j)-c\sqrt{N_j}/(\log N_j)^2$, and
orders $K_j\to\infty$ with $\alpha_{K_j}\to H$ where every order-$K_j$
minimizer $A$ and every $a\in\{\pm1\}^{K_j}$ satisfy
$\Phi(A+a)-m_{K_j}\ge m_{K_j}[(1+1/K_j)^{3/2}-1]+c\sqrt{K_j}/(\log K_j)^2$.

---

## 2. Exponential-free moment prices and pointwise contact concentration

For $p>2$, $t=(p-2)/p\in(0,1)$, $q=p/(p-1)$ and $0\le\epsilon<1/2$,
consider the coordinate-moment objective of
[moment prices §1](NOTE_2026-12-21_MOMENT_PRICES.md#1-the-approximation),
$$
 F_{p,\epsilon}(A)=\sup\Bigl\{\mathbb E[s Q_A(X)]:
 \ \mathbb E|X_i|^p\le1\ (1\le i\le n),\ \Pr(s=1),\Pr(s=-1)\ge\epsilon\Bigr\},
$$
so $F_{p,0}(A)=F_t(A)$ is the unrestricted-orientation path of
[contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md), and write
$M_{p,\epsilon}(n)=\min_{A\in\mathcal S_n}F_{p,\epsilon}(A)$,
$M_t(n)=M_{p,0}(n)$.

**Lemma 2.1 ($\epsilon=0$ prices, deletion bounds and Gaussian norm cap).**
*Let $n\ge3$, $t\in(0,1)$ and $p=2/(1-t)>2$.*

1. *For every $A\in\mathcal S_n$, the dual representation
   $F_t(A)=\min_{d\in(0,\infty)^n}\{\max_{s=\pm1}b_s(d)+p^{-1}\sum_{j=1}^n d_j\}$
   with $b_s(d)=\max_{x\in\mathbb R^n}(sQ_A(x)-p^{-1}\sum_{j=1}^n d_j|x_j|^p)$
   attains its minimum at a unique price vector $d\in(0,\infty)^n$. On
   every optimal play $(s,X)$ of $F_t(A)$, $d_i=\mathbb E[sX_i(AX)_i]>0$,
   $\sum_{i=1}^n d_i=2F_t(A)$ and $\max_{s=\pm1}b_s(d)=tF_t(A)$. Every
   contact point $(s,x)\in\mathcal K_t(A)$ (meaning $b_s(d)=tF_t(A)$ and
   $sQ_A(x)-p^{-1}\sum_{j=1}^n d_j|x_j|^p=tF_t(A)$) satisfies
   $s(Ax)_i=d_i|x_i|^{p-2}x_i$ and $\sum_{j=1}^n d_j|x_j|^p=2F_t(A)$,
   so its normalized budget vector $\rho_i=|x_i|^p/\bar R$ equals
   $|x_i|^p$ identically.*
2. *For every $A\in\mathcal S_n$, every $1\le i\le n$, $B=A^{-i}$,
   $\Delta_i=F_t(A)-F_t(B)$ and any optimal play $(s,Y)$ of $F_t(B)$
   with $h_i=\sum_{k\ne i}A_{ik}Y_k$, $l_i=\|h_i\|_{L^q}$ and $\mu=\mathbb Es$,*
   $$
    \frac{d_i}{p}+\frac{1}{q}d_i^{1-q}l_i^q\ \le\ \Delta_i\ \le\ d_i,  \tag{6}
   $$
   *and with $a=(A_{ik})_{k\ne i}$, $C_i=(p-1)F_t(B)-\mu Q_B(a)\in[(p-2)F_t(B),pF_t(B)]$
   and $R_i=(n-1)^2/(4C_i)$, for every $0\le z\le z_{\max,i}:=2C_i/(\sqrt{p-1}(n-1))$,*
   $$
    \Delta_i\ \ge\ \frac{d_i}{p}+R_i z^2-\frac{d_i}{p}z^p.             \tag{7}
   $$
   *If $A$ minimizes $F_t$ on $\mathcal S_n$, then $d_i\le(2^p-1)d_j+p$
   for all $1\le i,j\le n$.*
3. *For $G\sim\mathcal N(0,1)$ and every real $p\ge2$ ($t=(p-2)/p\in[0,1)$),
   $\|G\|_p^2\le(p+2)/2$ and $C(t):=2^t\|G\|_p^2\le p+2$. Consequently
   $F_0(A)/F_t(A)\le C(t)\le p+2$ for every $A\in\mathcal S_n$ and
   $B(t):=(2/t)\log C(t)\le 4\log(4/(1-t))$ for all $t\in(0,1)$.*

**Proof.** *Part 1.* Tightness, attainment and existence of nonnegative
supporting multipliers $d_j/p$ follow as in
[moment prices §2](NOTE_2026-12-21_MOMENT_PRICES.md#2-one-set-of-prices-and-two-signs);
for $\epsilon=0$ the maximization over $u=\Pr(s=1)\in[0,1]$ yields the
single constant $b(d)=\max_{s=\pm1}b_s(d)<\infty$. If some $d_i=0$,
pick $j\ne i$ with $A_{ij}\in\{\pm1\}$, fix $x_j$ with
$\operatorname{sgn}(x_j)=s A_{ij}$ for an active sign $s$, set other
coordinates to zero and send $x_i\to+\infty$ to contradict $b_s(d)<\infty$;
thus $d_i>0$ for all $i$. Every optimal play $(s,X)$ uses full budgets
$\mathbb E|X_j|^p=1$ and concentrates on contacts $(s,x)\in\mathcal K_t(A)$.
Differentiation at any contact gives $s(Ax)_i=d_i|x_i|^{p-2}x_i$;
multiplying by $x_i$ and summing gives $2sQ_A(x)=\sum_j d_j|x_j|^p$,
while equality in the dual bound gives
$(\tfrac12-\tfrac1p)\sum_j d_j|x_j|^p=b(d)$. Taking expectations under
$(s,X)$ gives $d_i=\mathbb E[sX_i(AX)_i]$, $\sum_j d_j=2F_t(A)$ and
$b(d)=(1-2/p)F_t(A)=tF_t(A)$, which in turn forces both uniqueness of
$d$ and $\sum_j d_j|x_j|^p=2F_t(A)$ ($\bar R=1$, $\rho_i=|x_i|^p$) at
every contact $(s,x)\in\mathcal K_t(A)$.

*Part 2.* Restricting an optimal play of $F_t(A)$ to $x_i=0$ gives
$\Delta_i\le d_i$. Testing $sQ_A(x)-p^{-1}\sum_j d_j|x_j|^p\le tF_t(A)$
at $x_{-i}=Y$ and $x_i$ maximizing $s x_i h_i-d_i|x_i|^p/p$ pointwise
(value $q^{-1}d_i^{1-q}|h_i|^q$), then taking expectations with
$\mathbb E|Y_j|^p\le1$, gives (6). For (7), since $a\in\{\pm1\}^{n-1}$
and $|\mu|\le1$, $|Q_B(a)|\le\Phi(B)\le F_t(B)$, so
$(p-2)F_t(B)\le C_i\le pF_t(B)$ holds without any $\epsilon$-floor; the
two-point trial $x_i=zW$, $x_{-i}=\sqrt{1-(p-1)b^2}\,Y+b s a W$ with
$b=(n-1)z/(2C_i)$ and an independent fair sign $W$ satisfies
$\|x_k\|_{L^p}\le1$ ($k\ne i$) by inequality (13) of
[moment prices](NOTE_2026-12-21_MOMENT_PRICES.md#6-restoring-a-row-even-when-its-field-vanishes)
whenever $(p-1)b^2\le1$ (i.e. $0\le z\le z_{\max,i}$) and has exact
$p$th moment $z^p$ at coordinate $i$, giving (7). The duplication test
for $d_i\le(2^p-1)d_j+p$ uses only $\|\tilde X_j+\tilde X_{j'}\|_{L^p}\le2$
and $|\mathbb E[sA'_{jj'}\tilde X_j\tilde X_{j'}]|\le1$, which require no
sign-probability floor.

*Part 3.* For any even integer $k=2m\ge2$, AM–GM on the odd factors of
$\mathbb E[G^{2m}]=(2m-1)!!=\prod_{r=1}^m(2r-1)$ gives
$$
 \|G\|_{2m}^2=\left(\prod_{r=1}^m(2r-1)\right)^{1/m}
 \le\frac1m\sum_{r=1}^m(2r-1)=m=\frac{k}{2}.
$$
For real $p\ge2$, choose the integer $m\ge1$ with $2(m-1)<p\le 2m$
(taking $m=1$ at $p=2$); then $\|G\|_p^2\le\|G\|_{2m}^2\le m<(p+2)/2$
for $p>2$ and $\|G\|_2^2=1\le2$, so $\|G\|_p^2\le(p+2)/2$ and
$C(t)=2^t\|G\|_p^2\le 2(p+2)/2=p+2$ for all $p\ge2$. On $t\in(0,1/2]$,
[contact spread §3](NOTE_2026-12-21_CONTACT_SPREAD.md#3-a-dimension-free-tail-estimate-on-every-signing)
gives $B(t)\le 2\log 6<4\log 4\le 4\log(4/(1-t))$; on $t\in(1/2,1)$,
$2/t<4$ and $C(t)\le p+2=(4-2t)/(1-t)<4/(1-t)$, so
$B(t)\le 4\log(4/(1-t))$ holds throughout $(0,1)$. $\square$

Call $A\in\mathcal S_n$ ($n\ge3$) *$\kappa$-price-regular* for
$F_{p,\epsilon}$ if
$$
 \max_{1\le i\le n}\bigl(F_{p,\epsilon}(A)-F_{p,\epsilon}(A^{-i})\bigr)
 \ \le\ \kappa\,\bar d,
 \qquad \bar d:=\frac{2F_{p,\epsilon}(A)}{n}.                      \tag{8}
$$

**Theorem 2 (Consequences of price regularity and pointwise Boolean concentration).**
*Let $n\ge3$, $p>2$, $t=(p-2)/p\in(0,1)$, $0\le\epsilon<1/2$, and let
$A\in\mathcal S_n$ satisfy (8) with $\kappa>0$.*

1. *(Linear-in-$p$ price ceiling.) Every price $d_i$ of $F_{p,\epsilon}(A)$
   satisfies $d_i\le\kappa p\,\bar d$ ($1\le i\le n$).*
2. *(Polynomial-in-$p$ spectral ceilings.) If $\epsilon>0$, then
   $\|A\|_{\rm op}\le\kappa p(p-1)\epsilon^{-(p-2)/p}\bar d$. If
   $\epsilon=0$, every active orientation $s_*\in\{\pm1\}$ (one with
   $F_{t,s_*}(A)=F_t(A)$, where $F_{t,s_*}(A)=\sup_{\mathbb E|X_j|^p\le1}\mathbb E[s_* Q_A(X)]$)
   satisfies $\lambda_{\max}(s_* A)\le\kappa p(p-1)\bar d$.*
3. *(Pointwise all-vertices contact concentration at $\epsilon=0$.) Let
   $\epsilon=0$ and $f_{\mathrm{norm}}=F_t(A)/n^{3/2}$. At every contact
   point $(s,x)\in\mathcal K_t(A)$ and every vertex $1\le i\le n$,*
   $$
    |x_i|^{p-2}=\rho_i^t
    \ \ge\ \frac{(1-1/n)^2}{4\kappa\,p(p-1)\bigl(p-1+C(t)\bigr)f_{\mathrm{norm}}^2}
    \ \ge\ \frac{(1-1/n)^2}{4\kappa\,p(p-1)(2p+1)f_{\mathrm{norm}}^2},  \tag{9}
   $$
   *so the price-weighted contact marginal $\mu_A(t)$ assigns zero mass
   to $[0,b_*)$ with
   $b_*=[(1-1/n)^2/(4\kappa p(p-1)(2p+1)f_{\mathrm{norm}}^2)]^{1/t}$, and*
   $$
    |x_i|\ \ge\
    \left(\frac{(1-1/n)^2}{4\kappa\,p(p-1)(2p+1)f_{\mathrm{norm}}^2}\right)^{\frac{1}{p-2}}
    =\exp\!\left(-\frac{3\log p+O_{\kappa,f_{\mathrm{norm}}}(1)}{p-2}\right)
    \longrightarrow 1\qquad(p\to\infty).                           \tag{10}
   $$
4. *(Survivor moments and single-deletion price lower bound at $\epsilon=0$.)
   At $\epsilon=0$, every survivor $A^{-i}$ satisfies
   $d_i/p+q^{-1}d_i^{1-q}l_i^q+r_i\le\kappa\bar d$ (where $r_i\ge0$ is
   the slack residual). Moreover, whenever
   $n>2\kappa[1+p(p-1)/(p-2)^2]$, the unconstrained maximizer
   $z_{*,i}=(2R_i/d_i)^{1/(p-2)}$ in (7) satisfies $z_{*,i}\le z_{\max,i}$
   for every $1\le i\le n$, yielding*
   $$
    d_i\ \ge\ 2R_i\left(\frac{tR_i}{\kappa\bar d}\right)^{\frac{t}{1-t}},
    \qquad R_i\ \ge\ \frac{(1-1/n)^2}{8p f_{\mathrm{norm}}^2}\,\bar d. \tag{11}
   $$

*In particular, if $L_{p,\epsilon}=\liminf M_{p,\epsilon}(n)/n^{3/2}
<\limsup M_{p,\epsilon}(n)/n^{3/2}=H_{p,\epsilon}$, Theorem 1 (parts 1
and 2 with $t_j=1$) supplies sequences $m_j\to\infty$ with
$M_{p,\epsilon}(m_j)/m_j^{3/2}\to L_{p,\epsilon}$ and $N_j\to\infty$ with
$M_{p,\epsilon}(N_j)/N_j^{3/2}\to H_{p,\epsilon}$ along both of which
every global minimizer $A$ of $F_{p,\epsilon}$ satisfies (8)–(11) with
$\kappa=3/4$.*

**Proof.** *Part 1.* By (5) of [moment prices](NOTE_2026-12-21_MOMENT_PRICES.md)
(for $\epsilon>0$) and (6) above (for $\epsilon=0$),
$d_i/p\le\Delta_i\le\kappa\bar d$.

*Part 2.* For $\epsilon>0$, combine Part 1 with (8) of
[moment prices](NOTE_2026-12-21_MOMENT_PRICES.md#4-consequences-for-the-full-matrix-and-every-field).
For $\epsilon=0$ and an active orientation $s_*$ with
$F_{t,s_*}(A)=F_t(A)$, let $X$ be an optimal law for $F_{t,s_*}(A)$.
Then $(s_*,X)$ is an optimal play of $F_t(A)$, so almost every point in
its support belongs to $\mathcal K_t(A)$ and satisfies
$(p-1)\operatorname{diag}(d_j|x_j|^{p-2})\succeq s_* A$ by Lemma 2.1 of
[contact projections](NOTE_2026-12-23_CONTACT_PROJECTIONS.md#2-contact-hessians-and-proofs-of-the-four-contact-floor-estimates).
Since $\mathbb E|X_j|^{p-2}\le(\mathbb E|X_j|^p)^{(p-2)/p}=1$, averaging
gives $(p-1)d_{\max}I_n\succeq(p-1)\operatorname{diag}(d_j)\succeq s_* A$.

*Part 3.* At $\epsilon=0$, inequality (10) of
[contact projections](NOTE_2026-12-23_CONTACT_PROJECTIONS.md#2-contact-hessians-and-proofs-of-the-four-contact-floor-estimates)
gives $(n-1)^2\le(p-1)d_i\rho_i^t((p-1)D+D_0)$ for every contact
$(s,x)\in\mathcal K_t(A)$ and every $1\le i\le n$, where
$D=2F_t(A)=n\bar d=2f_{\mathrm{norm}}n^{3/2}$ and $D_0=2F_0(A)$. By
Lemma 2.1(1) and (3), $\rho_i=|x_i|^p$ and $D_0\le C(t)D\le(p+2)D$.
Substituting $d_i\le\kappa p D/n$ yields
$$
 (n-1)^2\ \le\ 4\kappa\,p(p-1)\bigl(p-1+C(t)\bigr)f_{\mathrm{norm}}^2\,n^2\,\rho_i^t,
$$
giving (9) and (10).

*Part 4.* On $[0,\infty)$, $\psi(z)=R_i z^2-(d_i/p)z^p$ increases
strictly on $[0,z_{*,i}]$ to $\psi(z_{*,i})=tR_i(2R_i/d_i)^{(1-t)/t}$.
If $z_{*,i}>z_{\max,i}$, then testing $z=z_{\max,i}$ in (7) gives
$$
 \kappa\bar d\ \ge\ \Delta_i\ \ge\ \psi(z_{\max,i})
 \ >\ \left(1-\frac2p\right)R_i z_{\max,i}^2
 =\frac{t}{p-1}C_i.
$$
Since $F_t(A^{-i})\ge F_t(A)-\kappa\bar d=(\tfrac12 n-\kappa)\bar d$ and
$C_i\ge(p-2)F_t(A^{-i})$, this requires
$\kappa>\tfrac{t(p-2)}{p-1}(\tfrac12 n-\kappa)$, contradicting
$n>2\kappa[1+p(p-1)/(p-2)^2]$ because $t=(p-2)/p$. Thus
$z_{*,i}\le z_{\max,i}$, so $\kappa\bar d\ge\Delta_i\ge\psi(z_{*,i})$,
and $C_i\le pF_t(A^{-i})\le pF_t(A)$ gives the lower bound on $R_i$ in
(11). Finally, $M_{p,\epsilon}(n)$ is nondecreasing with
$(1-\epsilon)m_n\le M_{p,\epsilon}(n)\le[1+\Gamma(\eta_p+\eta_p^2/2)]m_n$
([moment prices (2)](NOTE_2026-12-21_MOMENT_PRICES.md#1-the-approximation)),
so Theorem 1 applies whenever $L_{p,\epsilon}<H_{p,\epsilon}$. $\square$

---

## 3. Envelope calculus and price-regular reduction of contact spread

For $n\ge2$ and $t\in[0,1]$, recall $f_n(t)=\log(M_t(n)/n^{3/2})$
with $f_n(0)\to\log(1/2)$, $f_n(1)=\log\alpha_n$ and
$-f_n'(t)=I_n(t)\in[0,B(t)]$ almost everywhere
([contact spread §§1–3](NOTE_2026-12-21_CONTACT_SPREAD.md)). Define the
order-limit envelopes and gap on $[0,1]$:
$$
 \underline f(t):=\liminf_{n\to\infty}f_n(t),\qquad
 \overline f(t):=\limsup_{n\to\infty}f_n(t),\qquad
 G(t):=\overline f(t)-\underline f(t)\ge0.
$$

**Theorem 3 (Envelope regularity and simultaneous price-regular separation).**

1. *(Envelope regularity and local entropy sandwich.) Both $\underline f$
   and $\overline f$ are nonincreasing and absolutely continuous on
   $[0,1]$ with $\underline f(0)=\overline f(0)=\log(1/2)$,
   $\underline f(1)=\log L$, $\overline f(1)=\log H$, and
   $0\le-\underline f'(t),-\overline f'(t)\le B(t)$ for almost every
   $t\in(0,1)$. For any measurable $E\subseteq[0,1]$ of Lebesgue measure
   $|E|\le\delta\in(0,1]$,*
   $$
    \int_E B(t)\,dt\ \le\ 4\delta\left(1+\log\frac{4}{\delta}\right). \tag{12}
   $$
   *If $L<H$ ($\Delta:=\log(H/L)>0$), then $f_n\to\underline f=\overline f$
   uniformly on $[0,t_{\mathrm{bif}}]$ where
   $t_{\mathrm{bif}}:=\inf\{t\in[0,1]:G(t)>0\}\in[0,1)$, the growth set
   $\mathcal E_+:=\{t\in(0,1):G(t)>0,\ G'(t)>0\}$ has positive Lebesgue
   measure with $\int_{\mathcal E_+}G'(t)\,dt\ge\Delta$, and at every
   common differentiability point $t_0\in\mathcal E_+$ of $\underline f$
   and $\overline f$, the $\kappa=3/4$ price-regular lower and shifted-upper
   sequences $m_j,N_j\to\infty$ selected for $M_{t_0}$ by Theorem 1 satisfy,
   for every $h\in(0,t_0)$,*
   $$
    \liminf_{j\to\infty}\frac1h\int_{t_0-h}^{t_0}
      \bigl(I_{m_j}(t)-I_{N_j}(t)\bigr)\,dt
    \ \ge\ \frac{G(t_0)-G(t_0-h)}{h}\ =\ G'(t_0)-o_h(1)\ >\ 0.        \tag{13}
   $$
2. *(Simultaneous cross-order price regularity along the exponent path.)
   Suppose $L<H$ ($\Delta=\log(H/L)>0$). There exist orders
   $m_j,N_j\to\infty$ and a finite constant $K_*(\Delta)<\infty$ such
   that $\lim_{j\to\infty}(f_{N_j}(0)-f_{m_j}(0))=0$,
   $\liminf_{j\to\infty}(f_{N_j}(1)-f_{m_j}(1))\ge 7\Delta/8$, and for
   all sufficiently large $j$,*
   $$
    \int_0^1\left(
      \frac{M_t(m_j)-M_t(m_j-1)}{\bar d_t(m_j)}
      +\frac{M_t(N_j)-M_t(N_j-1)}{\bar d_t(N_j)}
    \right)dt\ \le\ K_*(\Delta),                                      \tag{14}
   $$
   *where $\bar d_t(k)=2M_t(k)/k$. Consequently, for a sufficiently
   large $\kappa_*=\kappa_*(\Delta)<\infty$ and suitable $0<a<b<1$, the
   set $E_j^{\mathrm{reg}}$ of exponents $t\in[a,b]$ at which
   $f_{N_j}(t)-f_{m_j}(t)\in(\Delta/4,3\Delta/4)$,
   $f_{m_j}(t)\le\log(1/2)-\Delta/5$, and every $F_t$-minimizer at both
   orders $m_j$ and $N_j$ is $\kappa_*$-price-regular satisfies*
   $$
    \int_{E_j^{\mathrm{reg}}}\bigl(I_{m_j}(t)-I_{N_j}(t)\bigr)\,dt
    \ \ge\ \frac{\Delta}{4}.                                          \tag{15}
   $$
   *On $E_j^{\mathrm{reg}}$, every $F_t$-minimizer $A_{m_j}\in\mathcal S_{m_j}$
   has strict quadratic-to-$t$ drop
   $\log(F_0(A_{m_j})/F_t(A_{m_j}))\ge\Delta/5-o_j(1)$ and operator-norm
   separation $\|A_{m_j}-C\|_{\rm op}\ge(1-e^{-\Delta/5}-o_j(1))\sqrt{m_j}$
   from every flat plateau signing $C\in\mathcal S_{m_j}$ attaining
   $F_t(C)=\tfrac12 m_j\sqrt{m_j-1}$, while the weak-transport hinge excess
   satisfies $\overline{\mathcal T}_+(\mu_{N_j}(t)\mid\mu_{m_j}(t))
   =\sup_{h>0}[S_{N_j}(t,h)-S_{m_j}(t,h)]_+\ge c_0(\Delta)>0$ on a
   subset of $E_j^{\mathrm{reg}}$ of measure at least $c_0(\Delta)$.*

**Proof.** *Part 1.* For every $n\ge2$ and $0\le s\le t\le1$,
$0\le f_n(s)-f_n(t)=\int_s^t I_n(u)\,du\le\int_s^t B(u)\,du$. Taking
upper and lower limits preserves $0\le\overline f(s)-\overline f(t)\le\int_s^t B(u)\,du$
and $0\le\underline f(s)-\underline f(t)\le\int_s^t B(u)\,du$, proving
monotonicity, absolute continuity and the almost-everywhere derivative
bounds. By Lemma 2.1(3), $B(t)\le\widetilde B(t):=4\log(4/(1-t))$, which
is strictly increasing on $(0,1)$, so
$\int_E B(t)\,dt\le\int_{1-\delta}^1\widetilde B(t)\,dt=4\delta(1+\log(4/\delta))$,
giving (12). Uniform convergence on $[0,t_{\mathrm{bif}}]$ follows from
equicontinuity and $\underline f=\overline f$ there. Since $G(0)=0$,
$G(1)=\Delta$ and $G\ge0$ has $G'(t)=0$ at every differentiability point
where $G(t)=0$, $\int_{\mathcal E_+}G'(t)\,dt\ge\int_0^1 G'(t)\,dt=\Delta$.
At a differentiability point $t_0\in\mathcal E_+$, any sequences with
$f_{m_j}(t_0)\to\underline f(t_0)$ and $f_{N_j}(t_0)\to\overline f(t_0)$
satisfy $\liminf_j f_{m_j}(t_0-h)\ge\underline f(t_0-h)$ and
$\limsup_j f_{N_j}(t_0-h)\le\overline f(t_0-h)$, whence
$$
 \liminf_{j\to\infty}\int_{t_0-h}^{t_0}\bigl(I_{m_j}(t)-I_{N_j}(t)\bigr)\,dt
 =\liminf_{j\to\infty}\Bigl[\bigl(f_{N_j}(t_0)-f_{m_j}(t_0)\bigr)
   -\bigl(f_{N_j}(t_0-h)-f_{m_j}(t_0-h)\bigr)\Bigr]
 \ge G(t_0)-G(t_0-h),
$$
proving (13).

*Part 2.* Choose $s_1\in(0,1)$ so $\int_{s_1}^1 B(u)\,du\le\Delta/32$;
then $\alpha_k\le M_t(k)/k^{3/2}\le e^{\Delta/32}\alpha_k$ for all
$k\ge2$ and $t\in[s_1,1]$. By [CORE §§2–3](../CORE.md) and
[diagonal prices §1](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost),
$k^{3/2}/5\le m_k\le M_t(k)\le 4m_k\le 4k^{3/2}$ for all $k\ge2$ and
$t\in[0,1]$, while $\limsup_{k\to\infty}M_0(k)/k^{3/2}=1/2$. Set
$\epsilon_0:=\tfrac18 L(e^{\Delta/16}-e^{\Delta/32})>0$ and define
$$
 \mathcal W(k):=\frac{1}{1-s_1}\int_{s_1}^1 M_t(k)\,dt
                +\epsilon_0\int_0^1 M_t(k)\,dt\qquad(k\ge0).
$$
Then $\mathcal W$ is nondecreasing with $\mathcal W(0)=\mathcal W(1)=0$
and $(1+\epsilon_0)k^{3/2}/5\le\mathcal W(k)\le 4(1+\epsilon_0)k^{3/2}$
for $k\ge2$. Moreover,
$\underline w:=\liminf_k\mathcal W(k)/k^{3/2}\le e^{\Delta/32}L+\epsilon_0/2$
and $\overline w:=\limsup_k\mathcal W(k)/k^{3/2}\ge H$. Since
$H=e^\Delta L>e^{\Delta/16}L>e^{\Delta/32}L+\epsilon_0/2$, we have
$\underline w<\overline w$. Apply Theorem 1 to $\mathcal W$ (Part 1 with
$\sigma=0$ for $m_j\to\infty$, and Part 2 with $t_j=1$ and $c=1$ for
$N_j\to\infty$). Then $\mathcal W(m_j)/m_j^{3/2}\to\underline w$ forces
$\limsup_j\alpha_{m_j}\le e^{\Delta/32}L+\epsilon_0/2<e^{\Delta/16}L$,
while $\mathcal W(N_j)/N_j^{3/2}\to\overline w$ forces
$e^{\Delta/32}\liminf_j\alpha_{N_j}+\epsilon_0/2\ge H$, so
$\liminf_j\alpha_{N_j}\ge e^{-\Delta/32}(H-\epsilon_0/2)\ge e^{-\Delta/16}H$.
Thus $\liminf_j(f_{N_j}(1)-f_{m_j}(1))\ge 7\Delta/8$. At both
$k\in\{m_j,N_j\}$, $\mathcal W(k)-\mathcal W(k-1)\le\tfrac32\mathcal W(k)/k$
for large $j$; since $M_t(k)-M_t(k-1)\ge0$ and
$\bar d_t(k)=2M_t(k)/k\ge 2m_k/k\ge\tfrac25\sqrt k$,
$$
 \int_0^1\frac{M_t(k)-M_t(k-1)}{\bar d_t(k)}\,dt
 \ \le\ \frac{5}{2\sqrt k}\cdot\frac{\mathcal W(k)-\mathcal W(k-1)}{\epsilon_0}
 \ \le\ \frac{15\,\mathcal W(k)}{4\epsilon_0\,k^{3/2}}
 \ \le\ \frac{15(1+\epsilon_0)}{\epsilon_0},
$$
proving (14) with $K_*(\Delta)=30(1+\epsilon_0)/\epsilon_0$.

Choose $0<a<b<1$ with $\int_{[0,1]\setminus[a,b]}B(u)\,du\le\Delta/16$.
For large $j$, $|g_j(0)|<\Delta/20$ ($g_j:=f_{N_j}-f_{m_j}$),
$f_{N_j}(0)\le\log(1/2)+\Delta/20$ and $g_j(1)>3\Delta/4$. On
$E_j:=\{a\le t\le b:\Delta/4<g_j(t)<3\Delta/4\}$ we have
$f_{m_j}(t)=f_{N_j}(t)-g_j(t)\le f_{N_j}(0)-\Delta/4\le\log(1/2)-\Delta/5$
and $\int_{E_j}(I_{m_j}(t)-I_{N_j}(t))\,dt\ge 7\Delta/16$. Let
$\mathcal B_j(\kappa)$ be the set of $t\in[0,1]$ where
$M_t(m_j)-M_t(m_j-1)>\kappa\bar d_t(m_j)$ or
$M_t(N_j)-M_t(N_j-1)>\kappa\bar d_t(N_j)$. By Markov's inequality and
(14), $|\mathcal B_j(\kappa)|\le K_*(\Delta)/\kappa$. Since every
$F_t$-minimizer $A$ at order $k$ satisfies
$F_t(A)-F_t(A^{-i})\le M_t(k)-M_t(k-1)$, choosing $\kappa_*(\Delta)$ via
(12) so that $\int_{\mathcal B_j(\kappa_*)}B(t)\,dt\le 3\Delta/16$ gives
(15) on $E_j^{\mathrm{reg}}:=E_j\setminus\mathcal B_j(\kappa_*)$.

On $E_j^{\mathrm{reg}}$, $F_0(A_{m_j})\ge\tfrac12 m_j\sqrt{m_j-1}$ gives
$\log(F_0(A_{m_j})/F_t(A_{m_j}))\ge\log(\tfrac12\sqrt{1-1/m_j})-f_{m_j}(t)
\ge\Delta/5-o_j(1)$. Moreover, for any two signings $A,C\in\mathcal S_m$
and any optimal play $(s,X)$ of $F_t(C)$,
$\mathbb E\|X\|_2^2=\sum_{i=1}^m\mathbb EX_i^2\le\sum_{i=1}^m(\mathbb E|X_i|^p)^{2/p}\le m$,
so $F_t(C)-F_t(A)\le\tfrac12\mathbb E[sX^T(C-A)X]\le\tfrac12 m\|C-A\|_{\rm op}$.
Whenever $F_t(C)=\tfrac12 m_j\sqrt{m_j-1}$ (in particular on any
Boolean-attaining conference plateau signing), this gives
$\|A_{m_j}-C\|_{\rm op}\ge(1-e^{-\Delta/5}-o_j(1))\sqrt{m_j}$. Finally,
truncation (6) of [contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md) and
Theorem 3 of
[contact projections](NOTE_2026-12-23_CONTACT_PROJECTIONS.md#3-exact-1d-weak-transport-hinge-duality-and-the-compact-height-comparison)
yield the hinge lower bound on $E_j^{\mathrm{reg}}$. $\square$

**Corollary 3.1 (Price-regular, plateau-separated reduction of contact spread (8)).**
*For $\kappa\ge1$, $\delta>0$ and orders $N,m\ge3$, let
$\mathcal D_{N,m}(\kappa,\delta)$ be the set of $t\in(0,1)$ at which
$f_N(t)-f_m(t)\ge 2\delta$, $f_m(t)\le\log(1/2)-\delta$, and some pair
of $F_t$-minimizers $(A_N,A_m)$ is $\kappa$-price-regular at both orders.
Suppose that for a sequence $(\kappa_\ell,\delta_\ell)$ with
$\kappa_\ell\to\infty$ and $\delta_\ell\downarrow0$ there exist
integrable functions $k_\ell(t)\ge0$ on $(0,1)$ with
$K_\ell:=\int_0^1 k_\ell(t)\,dt$ satisfying*
$$
 \lim_{\ell\to\infty}e^{K_\ell}
   \left(\delta_\ell+\frac{\log\kappa_\ell}{\kappa_\ell}\right)=0,    \tag{16}
$$
*such that for each fixed $\ell$ and almost every
$t\in\mathcal D_{N,m}(\kappa_\ell,\delta_\ell)$,*
$$
 \int_0^\infty\bigl[S_N(t,h)-S_m(t,h)\bigr]_+\,\frac{dh}{h}
 \ \le\ k_\ell(t)\bigl(f_N(t)-f_m(t)\bigr)+e_{N,m}^{(\ell)}(t),
 \qquad \lim_{M\to\infty}\sup_{N,m\ge M}\int_0^1\bigl|e_{N,m}^{(\ell)}(t)\bigr|\,dt=0,
                                                                      \tag{17}
$$
*using contact marginals of $\kappa_\ell$-price-regular minimizers. Then
$H=L$ (i.e. $\alpha_n$ converges).*

**Proof.** Assume for contradiction that $H>L$, so $\Delta=\log(H/L)>0$,
and let $(m_j,N_j)$ and $K_*(\Delta)$ be the $(\kappa,\delta)$-independent
sequences and constant of Theorem 3(2), with $g_j=f_{N_j}-f_{m_j}$. Fix
$\ell$ large enough that $2\delta_\ell<7\Delta/16$ and
$K_*(\Delta)/\kappa_\ell\le1$. For all sufficiently large $j$ (depending
on $\ell$), $g_j(0)<2\delta_\ell<7\Delta/8-\Delta/16\le g_j(1)$ and
$f_{N_j}(0)\le\log(1/2)+\delta_\ell$. Set
$\tau_j:=\sup\{t\in[0,1]:g_j(t)\le 2\delta_\ell\}\in(0,1)$. By continuity
of $g_j$, $g_j(\tau_j)=2\delta_\ell$ and $g_j(t)\ge 2\delta_\ell$ for all
$t\in[\tau_j,1]$, whence
$f_{m_j}(t)=f_{N_j}(t)-g_j(t)\le f_{N_j}(0)-2\delta_\ell\le\log(1/2)-\delta_\ell$
on $[\tau_j,1]$. Thus $[\tau_j,1]\setminus\mathcal B_j(\kappa_\ell)\subseteq\mathcal D_{N_j,m_j}(\kappa_\ell,\delta_\ell)$,
where $|\mathcal B_j(\kappa_\ell)|\le K_*(\Delta)/\kappa_\ell=:d_\ell$.
For almost every $t\in[\tau_j,1]$,
$$
 g_j'(t)=I_{m_j}(t)-I_{N_j}(t)
 \ \le\ \mathbf 1_{t\notin\mathcal B_j(\kappa_\ell)}
        \Bigl(k_\ell(t)g_j(t)+\bigl|e_{N_j,m_j}^{(\ell)}(t)\bigr|\Bigr)
        +\mathbf 1_{t\in\mathcal B_j(\kappa_\ell)}B(t).
$$
Applying Grönwall's inequality on $[\tau_j,1]$ and (12) gives
$$
 \frac{13}{16}\Delta\ \le\ g_j(1)
 \ \le\ e^{K_\ell}\left(
   2\delta_\ell+\int_0^1\bigl|e_{N_j,m_j}^{(\ell)}(t)\bigr|\,dt
   +4d_\ell\Bigl(1+\log\frac{4}{d_\ell}\Bigr)
 \right).
$$
Send $j\to\infty$ at fixed $\ell$, then send $\ell\to\infty$ using (16)
to obtain $\tfrac{13}{16}\Delta\le0$, contradiction. Note that (16) holds
automatically when $k_\ell=k$ is independent of $\ell$, as in (8) of
[contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md). $\square$

---

## 4. Average-deletion and scarcity obstructions under continuous readjustment

We next show that even when every surviving edge magnitude, moment play
or transverse-field state is continuously reoptimized after a vertex
deletion, the averaged single-vertex deletion tests of
[quadratic shrinkage (12)](NOTE_2026-12-16_SHRINKAGE.md#4-what-would-suffice-for-convergence),
[unique correlations (8)](NOTE_2026-12-16_UNIQUE_CORRELATIONS.md#3-the-two-directions-of-deletion),
[moment prices (10)](NOTE_2026-12-21_MOMENT_PRICES.md#5-the-comparison-still-needed)
and [transverse field (7)](NOTE_2026-12-17_TRANSVERSE_FIELD.md#2-one-vertex-and-the-field-seen-by-a-surviving-spin)
fail by at least $(\delta/4)\sqrt m$ on near-optimal principal
restrictions of exact global minimizers, and fail with exponential
scarcity across all block sizes $1\le t\le n/2$ on $d_*$-locally-optimal
boards.

**Lemma 4.1 (Deterministic sparse rounding of continuously adjusted signings).**
*Let $k\ge2$, $0\le\delta_{\mathrm{var}}\le1$, $B\in\mathcal S_k$ and
$h\in[-\delta_{\mathrm{var}},2+\delta_{\mathrm{var}}]^{E([k])}$, and put
$C=B\odot(1-h)$. There exists a complete signing
$\widetilde B\in\mathcal S_k$ satisfying simultaneously*
$$
 d_E(\widetilde B,B)\ \le\ \|h\|_2^2
   +\frac{\delta_{\mathrm{var}}}{2}k^2+\frac{1}{\sqrt2}k\|h\|_2       \tag{18}
$$
*and, with $L_k=(k+1)\log2+2$ and
$V=\delta_{\mathrm{var}}k^2+\sqrt2\,k\|h\|_2$,*
$$
 \Phi(C)\ \ge\ \Phi(\widetilde B)-\sqrt{2VL_k}-\frac43 L_k.           \tag{19}
$$

**Proof.** On the set $F=\{e\in E([k]):h_e>1\}$, $|F|\le\|h\|_2^2$.
Define $B'\in\mathcal S_k$ and $\hat h\in[-\delta_{\mathrm{var}},1]^{E([k])}$
by reversing $B_e$ and replacing $h_e$ with $2-h_e$ on $F$, leaving all
other edges unchanged. Since $(-B_e)(1-(2-h_e))=B_e(1-h_e)$ and
$|2-h_e|\le h_e$ for $h_e>1$, we have $B'\odot(1-\hat h)=C$,
$d_E(B',B)=|F|\le\|h\|_2^2$ and $\|\hat h\|_2\le\|h\|_2$. Now put
$H=C/(1+\delta_{\mathrm{var}})\in[-1,1]^{k\times k}$ and draw independent
edge signs $\widetilde B_e\in\{\pm1\}$ with mean
$H_e=B'_e(1-\hat h_e)/(1+\delta_{\mathrm{var}})$. Relative to $B'_e$ each
edge flips with probability
$p_e=(\delta_{\mathrm{var}}+\hat h_e)/(2(1+\delta_{\mathrm{var}}))\in[0,1]$,
so
$$
 \mathbb E\bigl[d_E(\widetilde B,B')\bigr]=\sum_e p_e
 \le\frac12\sum_e\bigl(\delta_{\mathrm{var}}+|\hat h_e|\bigr)
 \le\frac{\delta_{\mathrm{var}}}{4}k^2+\frac{1}{2\sqrt2}k\|h\|_2,
$$
and the total variance of $\widetilde B_e-H_e$ is
$\sum_e 4p_e(1-p_e)\le 4\sum_e p_e\le V$. By Markov's inequality,
$\Pr\{d_E(\widetilde B,B')>2\mathbb E[d_E(\widetilde B,B')]\}\le 1/2$,
while Bernstein's inequality and a union bound over the $2^{k+1}$ signed
spin states (as in
[variational control §1 (1)](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#1-uniform-sparse-rounding-near-the-sign-domain))
give $\Pr\{\Phi(\widetilde B-H)>\sqrt{2VL_k}+\tfrac43 L_k\}\le 2^{k+1}e^{-L_k}=e^{-2}<1/2$.
Thus a deterministic realization $\widetilde B\in\mathcal S_k$ satisfies
both bounds; using $d_E(\widetilde B,B)\le d_E(B',B)+d_E(\widetilde B,B')$
and $\Phi(C)=(1+\delta_{\mathrm{var}})\Phi(H)\ge\Phi(H)$ yields (18)–(19). $\square$

Consider now the four parameterized approximations on $A\in\mathcal S_m$
($m\ge2$):

* **Quadratic shrinkage:**
  $\mathcal F_m(A)=\min_{\lambda>0}\{J_\lambda(A)+\lambda^3/(3\tau^4)\}$
  with $J_\lambda(A)=\min_{h\in[0,1]^E}\{\Phi(A\odot(1-h))+\|h\|_2^2/(2\lambda)\}$
  ($0<\tau\le\tau_0$).
* **Unique correlations:**
  either fixed scale
  $\mathcal F_m(A)=\min_{T\ge0}\{J_{\lambda,T}^{\mathrm{fix}}(A)+K^2T^3/3\}$
  ($0<\lambda\le\lambda_0$, $K\ge K_0$, or $T\equiv0$) or variable scale
  $\mathcal F_m(A)=\min_{\lambda,T\ge0}\{J_{\lambda,T,\delta_{\mathrm{var}}}^{\mathrm{var}}(A)+\lambda^3/(3\tau^4)+K^2T^3/3\}$
  ($0<\delta_{\mathrm{var}},\tau\le\tau_0$, $K\ge K_0$, or $T\equiv0$).
* **Coordinate moments:** $\mathcal F_m(A)=F_{p,\epsilon}(A)$
  ($p\ge p_0$, $0\le\epsilon\le\epsilon_0$).
* **Transverse field:**
  $\mathcal F_m(A)=\min_{T\ge0}\{U(A,T)+K^2T^3/3\}$ ($K\ge K_0$).

In every case $\mathcal F_m(A)\ge0$ is invariant under vertex
permutations, vertex switchings and global negation (the free symmetries
defining $d_*$), $F_m:=\min_{A\in\mathcal S_m}\mathcal F_m(A)$ is
nondecreasing in $m$, and we write
$\underline f_{\mathcal F}:=\liminf_{m\to\infty}F_m/m^{3/2}$. For
$A\in\mathcal S_m$ and $1\le i\le m$, let
$\Delta_i^{\mathrm{reopt}}(A):=\mathcal F_m(A)-\mathcal F_{m-1}(A^{-i})$
and let $\Delta_i^{\mathrm{fixed}}(A)$ evaluate $A^{-i}$ at the scales
$(\lambda,T)$ attaining $\mathcal F_m(A)$ (with
$\Delta_i^{\mathrm{fixed}}=\Delta_i^{\mathrm{reopt}}$ for
$F_{p,\epsilon}$), so
$\Delta_i^{\mathrm{fixed}}(A)\le\Delta_i^{\mathrm{reopt}}(A)$.

**Theorem 4 (All-orders obstructions for averaged deletion and bounded-edit repairs).**
*There exist absolute constants $b_0,c_0,C_0>0$ and thresholds
$\tau_0,\lambda_0,\epsilon_0>0$ and $p_0,K_0<\infty$ such that for every
objective $\mathcal F$ in the four families above within those thresholds
and every $0<\delta<1/100$:*

1. *(Failure of the averaged single-vertex deletion threshold on principal
   restrictions of global minimizers.) There exist arbitrarily large
   orders $m\to\infty$ and signings $A\in\mathcal S_m$ (obtained as
   principal restrictions of exact global minimizers of $\mathcal F$)
   satisfying $\mathcal F_m(A)/m^{3/2}<\underline f_{\mathcal F}+\delta/2$
   and*
   $$
    \frac1m\sum_{i=1}^m\Delta_i^{\mathrm{fixed}}(A)
    \ \le\ \frac1m\sum_{i=1}^m\Delta_i^{\mathrm{reopt}}(A)
    \ <\ \frac{3\mathcal F_m(A)}{2m}-\frac{\delta}{4}\sqrt m.         \tag{20}
   $$
   *Equivalently, on these boards:*
   * *for quadratic shrinkage at its optimal $\lambda$,
     $\tfrac1m\sum_{i=1}^m(d_{\{i\}}+R_{\{i\}})<\tfrac{3}{2m}\Phi(C)-\tfrac{\delta}{4}\sqrt m$;*
   * *for unique correlations at its optimal scales,
     $\sum_{i=1}^m R_i^-+T(\sum_{i=1}^m L_i-D)>\tfrac12 E+\tfrac12(p-3P)+\tfrac{\delta}{4}m^{3/2}$;*
   * *for coordinate moments,
     $(\sum_i d_i(l_i/d_i)^q+q\sum_i r_i)/(\sum_i d_i)<\tfrac{3p-4}{4(p-1)}-\tfrac{\delta}{5}$.*
2. *(Scarcity across all block sizes on $d_*$-locally-optimal near-minima.)
   There exist arbitrarily large orders $n\to\infty$ and signings
   $A\in\mathcal S_n$ with $\mathcal F_n(A)/n^{3/2}\le\underline f_{\mathcal F}+\delta$
   such that $\mathcal F_n(A)-\mathcal F_n(D)\le(C_0\delta/\sqrt n)d_*(A,D)$
   for every $D\in\mathcal S_n$, and simultaneously for every
   $1\le t\le n/2$, the fraction of $t$-subsets $J\subseteq[n]$ admitting
   some $B\in\mathcal S_{n-t}$ with $d_*(A^{-J},B)\le b_0 t n$ and
   $\mathcal F_{n-t}(B)/(n-t)^{3/2}\le\mathcal F_n(A)/n^{3/2}+\delta t/(8n)$
   is at most $e^{-c_0 t}$.*

**Proof.** Fix the absolute constants $c_1,\eta>0$ of the uniform
fixed-fraction estimate for $k\in[N/4,N/2]$ at score cap $2$ and
threshold $z=0.52$ ([repair cost §1 (1)](NOTE_2026-12-21_REPAIR_COST.md#1-the-fixed-fraction-estimate),
[local optima](NOTE_2026-12-21_LOCAL_OPTIMA.md#proof)): for any host
$A_N\in\mathcal S_N$ with $\Phi(A_N)\le 2N^{3/2}$ and all large $N$, a
uniform $k$-set $S\subseteq[N]$ satisfies
$$
 \Pr\Bigl\{\exists\widehat B\in\mathcal S_k:\ d_E(\widehat B,A_N[S])\le\eta N^2,
           \ \Phi(\widehat B)\le 0.52\,k^{3/2}\Bigr\}\ \le\ e^{-c_1 N}.
                                                                      \tag{21}
$$
We first verify that for sufficiently accurate fixed parameters
$(\tau_0,\lambda_0,\epsilon_0,p_0,K_0)$, we have
$\underline f_{\mathcal F}\le L+0.005\le 0.505$ (using $L\le1/2$ from
[CORE §6](../CORE.md) and the uniform approximation bounds of the four
models), every global minimizer $A_N$ of $\mathcal F_N$ satisfies
$\Phi(A_N)\le 2N^{3/2}$ for large $N$, and for $k\in[N/4,N/2]$, any
$B\in\mathcal S_k$ with $d_E(B,A_N[S])\le\tfrac12\eta N^2$ and
$\mathcal F_k(B)\le 0.515\,k^{3/2}$ produces a witness $\widehat B\in\mathcal S_k$
in the event of (21).

Indeed, for $F_{p,\epsilon}(B)\ge(1-\epsilon)\Phi(B)$ and
$U(B,T)+K^2T^3/3\ge\Phi(B)-kT+K^2T^3/3\ge\Phi(B)-\tfrac23 k^{3/2}/K$,
taking $\widehat B=B$ works once $(1-\epsilon_0)^{-1}0.515\le 0.52$ and
$0.515+2/(3K_0)\le 0.52$. For quadratic shrinkage and unique correlations,
$\mathcal F_k(B)\le 0.515\,k^{3/2}\le k^{3/2}$ implies at optimal
$(\lambda,T,h)$:
(a) in variable scale, $\lambda^3/(3\tau^4)\le k^{3/2}\implies\lambda\le 3^{1/3}\tau^{4/3}\sqrt k$,
and $\|h\|_2^2/(2\lambda)\le\lambda^{-1}\sum_e k(h_e)\le k^{3/2}\implies\|h\|_2^2\le 2\cdot 3^{1/3}\tau^{4/3}k^2$,
with $h\in[-\delta_{\mathrm{var}},2+\delta_{\mathrm{var}}]^E$ (where
$\delta_{\mathrm{var}}=0$ for pure shrinkage);
(b) in fixed scale, $|h_e|\le\lambda\le\lambda_0$ (so
$\delta_{\mathrm{var}}=\lambda_0$) and $\|h\|_2^2\le 2\lambda_0 k^{3/2}$;
(c) when $T>0$ is optimized, $K^2T^3/3\le k^{3/2}\implies T\le 3^{1/3}K^{-2/3}\sqrt k$,
and $U_C(T)\ge\Phi(C)-(k+1)T\log2$.
Applying Lemma 4.1 to $(B,h,\delta_{\mathrm{var}})$ yields
$\widehat B=\widetilde B\in\mathcal S_k$ with
$d_E(\widehat B,A_N[S])\le\tfrac12\eta N^2+d_E(\widetilde B,B)\le\eta N^2$
and $\Phi(\widehat B)\le 0.52\,k^{3/2}$ for all large $N$ once
$\tau_0,\lambda_0,1/K_0$ are chosen small relative to $\eta$ and $0.005$.

*Part 1.* Choose $N\to\infty$ with $F_N/N^{3/2}\to\underline f_{\mathcal F}$
and start from an exact global minimizer $A_N\in\mathcal S_N$ of
$\mathcal F_N$. Delete one uniformly chosen remaining vertex at each step
$m\to m-1$, stopping at the first order $\tau\ge k:=\lfloor N/2\rfloor$
where $f(A_\tau):=\mathcal F_\tau(A_\tau)/\tau^{3/2}\ge\underline f_{\mathcal F}+\delta/2$,
or at $\tau=k$. For any $A\in\mathcal S_m$ ($m>k$), with
$\bar\Delta^{\mathrm{reopt}}(A)=m^{-1}\sum_{i=1}^m\Delta_i^{\mathrm{reopt}}(A)$
and $1-(1-1/m)^{3/2}\le 3/(2m)$, a uniform vertex $I\in[m]$ satisfies
$$
 \mathbb E_I\bigl[f(A^{-I})-f(A)\bigr]
 =\frac{\mathcal F_m(A)[1-(1-1/m)^{3/2}]-\bar\Delta^{\mathrm{reopt}}(A)}{(m-1)^{3/2}}
 \le\frac{\tfrac{3}{2m}\mathcal F_m(A)-\bar\Delta^{\mathrm{reopt}}(A)}{(m-1)^{3/2}}.
$$
Suppose (20) failed on every state reached before stopping. Then every
step $m\in(\tau,N]$ would satisfy
$\mathbb E_I[f(A_{m-1})-f(A_m)\mid A_m]\le(\delta/4)\sqrt m/(m-1)^{3/2}$.
For $N\ge16$ and $m\ge 9$, $(m-1)^{3/2}\ge\tfrac56 m^{3/2}$ and
$\sum_{m=k+1}^N\sqrt m/(m-1)^{3/2}\le\tfrac65\sum_{m=k+1}^N m^{-1}
\le\tfrac65(\log2+2/N)<1$, so optional stopping gives
$\mathbb E[f(A_\tau)]\le f(A_N)+\delta/4=\underline f_{\mathcal F}+\delta/4+o_N(1)$.
On the other hand, $f\ge0$, $f(A_\tau)\ge\underline f_{\mathcal F}+\delta/2$
whenever $\tau>k$, and at $\tau=k$ the terminal survivor $A_k=A_N[S]$ is
an unconditionally uniform $k$-restriction of $A_N$ with zero edits, so
by (21) and $\underline f_{\mathcal F}+\delta/2<0.51<0.515$,
$\Pr\{f(A_k)<\underline f_{\mathcal F}+\delta/2\}\le e^{-c_1 N}$. Hence
$\mathbb E[f(A_\tau)]\ge(1-e^{-c_1 N})(\underline f_{\mathcal F}+\delta/2)
=\underline f_{\mathcal F}+\delta/2-o_N(1)$, a contradiction for large $N$.
The three bulleted forms are algebraic rewritings of
$m^{-1}\sum_{i=1}^m\Delta_i^{\mathrm{fixed}}(A)<\tfrac{3}{2m}\mathcal F_m(A)-\tfrac{\delta}{4}\sqrt m$
using $p=\lambda^3/\tau^4$ in
[shrinkage (2), (11)](NOTE_2026-12-16_SHRINKAGE.md), $TD=K^2T^3$ and
$\sum_i\mathbb E_\mu[sx_i(Cx)_i]=2E$ in
[unique correlations (5), (8)](NOTE_2026-12-16_UNIQUE_CORRELATIONS.md),
and $\sum_i d_i=2F_{p,\epsilon}(A)$ with $3q/4-q/p=(3p-4)/(4(p-1))$ and
$q\delta m^{3/2}/(8F_{p,\epsilon}(A))>\delta/(8\cdot 0.51)>\delta/5$ in
[moment prices §5](NOTE_2026-12-21_MOMENT_PRICES.md).

*Part 2.* Run the penalized local-repair descent of
[local optima](NOTE_2026-12-21_LOCAL_OPTIMA.md#proof) directly on
$a_{\mathcal F}(D):=\mathcal F_m(D)/m^{3/2}$ from an order-$N$ minimizer
$A_N$ with $F_N/N^{3/2}\le\underline f_{\mathcal F}+\delta/8$, setting
$\lambda_{\mathrm{edit}}:=8\delta/(\eta N^2)$, $b_0:=\eta/8$,
$C_0:=8/\eta$ and $c_0:=c_1/2$. At each step replace the current board
$U$ by $D\in\arg\min_{E\in\mathcal S_m}(a_{\mathcal F}(E)+\lambda_{\mathrm{edit}}d_*(U,E))$,
which satisfies $\mathcal F_m(D)-\mathcal F_m(E)\le(C_0\delta/\sqrt m)d_*(D,E)$
for all $E\in\mathcal S_m$. Because $\mathcal F_m$ is $d_*$-invariant and
$F_m/m^{3/2}\ge\underline f_{\mathcal F}-\delta/8$ for all $m\in[N/4,N]$
when $N$ is large, any successful path down to $k\in(N/4,N/2]$ ends at a
board $B_{\mathrm{term}}$ with
$a_{\mathcal F}(B_{\mathrm{term}})\le\underline f_{\mathcal F}+3\delta/8<0.515$
and total $d_*$-cost at most
$(\delta/2)/\lambda_{\mathrm{edit}}+b_0\sum t m\le(\tfrac{1}{16}+\tfrac18)\eta N^2<\tfrac12\eta N^2$.
Undoing the free symmetries gives $B\in\mathcal S_k$ with
$d_E(B,A_N[S])<\tfrac12\eta N^2$ and $\mathcal F_k(B)\le 0.515\,k^{3/2}$;
by the Lemma 4.1 transfer above, the union bound over $k\in(N/4,N/2]$ is
at most $Ne^{-c_1 N}<e^{-c_0 N}$, completing the proof. $\square$

---

## 5. Scope

* **What changes.** Theorem 1 shows that hypothetical oscillation imposes
  one-sided deletion and extension obstructions at **both** limit
  endpoints ($L$ and $H$), not only near $L$. Theorem 2 removes the
  exponential $2^p$ duplication factor on price-regular boards in the
  moment game and proves uniform pointwise convergence $|x_i|\to1$ at
  every contact coordinate as $p\to\infty$. Theorem 3 and Corollary 3.1
  supply the cross-order selection mechanism requested after the
  order-ten crossover obstruction of
  [contact projections](NOTE_2026-12-23_CONTACT_PROJECTIONS.md), reducing
  (8) of [contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md) to pairs of
  orders that are simultaneously $\kappa$-price-regular and separated
  from flat conference plateaus. Theorem 4 proves that any valid proof of
  the averaged deletion tests for quadratic shrinkage, unique
  correlations, moment prices or transverse-field energy must use global
  minimality at the tested order itself rather than near-optimality or
  bounded-edit local optimality.
* **What remains open.** Corollary 3.1 reduces the domain of inequality
  (8) of [contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md) to
  price-regular, plateau-separated pairs $(N,m)$, and Theorem 4 rules out
  near-optimal shortcuts for the averaged deletion tests, without proving
  that (17) holds on $\mathcal D_{N,m}(\kappa,\delta)$ or that exact
  global minimizers satisfy the averaged deletion tests. Consequently
  $H=L$ remains **OPEN**.
