# Contact floors, convex-order projection duality and conference crossovers

23 December 2026. Analytic draft for independent review. The original
MathOverflow 413935 convergence problem is OPEN. Nothing here is entered
in `src/original_mo_status.py`, and inequality (8) of
[contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md) remains unproved.

**Summary of implications.** For the per-coordinate moment interpolation
$F_t(A)$ ($0\le t\le 1$, $p=2/(1-t)$) introduced in
[contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md):

1. **Quadratic endpoint rigidity and quantitative stability (§1).** Every
   complete signing $A\in\mathcal S_n$ ($n\ge2$) satisfies
   $F_0(A)\ge n(n-1)/(2\max_i |A|_{ii})\ge n\sqrt{n-1}/2$, attaining
   $m^{3/2}/2$ on regular conference cores of odd order $m$. Equality
   $F_0(A)=n\sqrt{n-1}/2$ holds if and only if $A^2=(n-1)I_n$ (forcing
   $n\equiv 2\pmod 4$), with an explicit quadratic stability gap in
   $\|A\|_{\rm op}-\sqrt{n-1}$.
2. **Proofs of the four contact-floor estimates and a strict pointwise floor (§2).**
   Because $u\mapsto|u|^p/p$ is $C^2(\mathbb R)$ for $p>2$, the contact
   Hessian $D_x=(p-1)\operatorname{diag}(d_j R_j^t)\succeq sA$ holds at
   every contact without an orientation probability floor. Coupling
   $D_x-sA\succeq0$ and $W+sA\succeq0$ on $\sqrt{n-1}\,e_i\pm sAe_i$
   proves all four unreviewed claims recorded in
   [Astra contact floors](NOTE_2026-12-23_ASTRA_CONTACT_FLOORS.md)—with
   the simultaneous floor inequality holding for **every** signing
   $A\in\mathcal S_n$ ($n\ge3$), not only minimizers—together with a
   strict all-vertices floor $\min_i \rho_i\ge r_{\min}(t)>0$ at
   $F_t$-minimizers.
3. **Exact weak-transport hinge duality on compact and full height intervals (§3).**
   For any two unit-mean Borel probability laws $\mu_m,\mu_n$ on
   $[0,\infty)$, the one-sided $L^1$ barycentric convex-order projection
   deficit equals the single-threshold cap discrepancy:
   $$
    \overline{\mathcal T}_+(\mu_n\mid\mu_m)
    :=\inf_{\pi\in\Pi(\mu_m,\mu_n)}
      \mathbb E_\pi\bigl[(\mathbb E_\pi[R_n\mid R_m]-R_m)_+\bigr]
    =\frac12\inf_{\zeta\le_{\rm cx}\mu_n} W_1(\mu_m,\zeta)
    =\sup_{h>0}\,[S_n(h)-S_m(h)]_+.
   $$
   Combined with the polynomial-in-$p$ contact-floor tail and the
   $(1+t/2)$-moment bound, this makes the full threshold integral in
   (8), the optimal coupling cost in (9) and the supremum on compact
   height intervals $[b,U]$ two-sided quantitatively equivalent at every
   $t\in(0,1)$, bounded universally by $I_m(t)$, and non-improvable by
   separable or cross-order linear observables.
4. **Contact entropy rigidity, the exact $C_6$ curve and first-order crossovers (§4).**
   For every signing and $0<t<1$, $I_A(t)=0$ holds if and only if $R=1$
   almost surely, if and only if $F_t(A)=\Phi(A)$. On the order-6
   conference matrix $C_6$, $F_t(C_6)=(3\sqrt5)^{1-t}5^t$ and
   $I_{C_6}(t)\equiv\tfrac12\log(9/5)$ with $t$-independent contact
   marginal $\tfrac16\delta_3+\tfrac56\delta_{3/5}$, so
   $\min_i\rho_i(t)=3/5<1$ even as $t\downarrow0$ on a global minimizer.
   At Paley square orders $n=p^2+1$ where every symmetric conference
   signing attains $\tfrac12 n\sqrt{n-1}>m_n$, the conference plateau ends at a strict
   interior threshold $0<t_*(n)<1$ where coexisting global minimizers
   have separated contact marginals ($\delta_1$ versus $\mu_*$ with
   $\overline{\mathcal T}_+(\delta_1\mid\mu_*)=1-S_{\mu_*}(1)>0$). At
   $n=10$, quantitative stability and the stored $p=7$ rational box
   certificate bracket $7.48\times10^{-7}<t_*(10)<5/7$ without a new
   census.

---

## 1. Quadratic endpoint rigidity and quantitative stability

Let $\mathcal S_n$ be the set of symmetric $n\times n$ matrices with zero
diagonal and off-diagonal entries in $\{\pm1\}$. Recall from
[diagonal prices §1](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost)
and [contact spread §1, §3](NOTE_2026-12-21_CONTACT_SPREAD.md) that
$$
 2F_0(A)=\tau(A)
 =\min\bigl\{\operatorname{tr}W:
   W=\operatorname{diag}(w_1,\dots,w_n),\ W\succeq\pm A\bigr\}
 =\max\bigl\{\operatorname{tr}A(U-V):
   U,V\succeq0,\ \operatorname{diag}(U+V)=\mathbf1\bigr\}.
$$
Write $A=A_+-A_-$ in the spectral decomposition of $A$, with
$A_\pm\succeq0$, $A_+A_-=0$ and $|A|=A_++A_-=(A^2)^{1/2}$. Because
$A_{ii}=0$, we have $(A_+)_{ii}-(A_-)_{ii}=0$, so
$(A_+)_{ii}=(A_-)_{ii}=\tfrac12|A|_{ii}$ for every $i$. Moreover
$|A|_{ii}=e_i^T|A|e_i\le(e_i^TA^2e_i)^{1/2}=\sqrt{n-1}$, and
$\max_i|A|_{ii}>0$ for $n\ge2$.

**Theorem 1.** *For every $n\ge2$ and every $A\in\mathcal S_n$,*
$$
 F_0(A)\ \ge\ \frac{n(n-1)}{2\max_{1\le i\le n}|A|_{ii}}
 \ \ge\ \frac{n\sqrt{n-1}}{2}.                                      \tag{1}
$$
*Moreover:*
1. *Equality $F_0(A)=n\sqrt{n-1}/2$ holds if and only if $A^2=(n-1)I_n$
   (which requires $n\equiv2\pmod4$). More quantitatively, writing
   $\Lambda=\|A\|_{\rm op}\ge\sqrt{n-1}$,*
   $$
    2F_0(A)-n\sqrt{n-1}
    \ \ge\ \frac{n\sqrt{n-1}}{2F_0(A)+(n-2)\sqrt{n-1}}\cdot
           \frac{(\Lambda-\sqrt{n-1})^2}{\Lambda}.                  \tag{2}
   $$
2. *If $m\ge3$ is odd, every $A\in\mathcal S_m$ satisfies
   $\operatorname{tr}(A^4)\ge m^2(m-1)$, $\|A\|_{\rm op}\ge\sqrt m$,
   and strict excess $F_0(A)>m\sqrt{m-1}/2$ quantified by (2). Whenever
   $A\mathbf1=0$ and $A^2=mI_m-J_m$ (e.g. a Paley core of order
   $m=q\equiv1\pmod4$), $|A|_{ii}=(m-1)/\sqrt m$ for all $i$ and
   $F_0(A)=m^{3/2}/2$ holds with equality.*

*Proof.* Set $M=\max_i|A|_{ii}\in(0,\sqrt{n-1}]$. For any feasible
diagonal $W=\operatorname{diag}(w_i)\succeq\pm A$, we have $w_i>0$ for
all $i$ by the $2\times2$ principal minors of $W\pm A$ ($n\ge2$), and
$0\le\operatorname{tr}\bigl((W-A)A_+\bigr)+\operatorname{tr}\bigl((W+A)A_-\bigr)
=\operatorname{tr}(W|A|-A^2)$. Hence
$$
 n(n-1)=\operatorname{tr}(A^2)\le\sum_{i=1}^n w_i|A|_{ii}\le M\sum_{i=1}^n w_i,
$$
proving (1) upon minimizing over $W$. (Equivalently, in the dual take
$U=A_+/M+\operatorname{diag}(c_i)$ and
$V=A_-/M+\operatorname{diag}(c_i)$ with $c_i=\tfrac12(1-|A|_{ii}/M)\ge0$.)

For (2), $W\succeq\pm A$ implies both $\max_i w_i=\|W\|_{\rm op}\ge\Lambda$
and $AW^{-1}A\preceq W$. Taking traces in the latter gives
$S:=\sum_{i=1}^n w_i\ge\sum_{i=1}^n(A^2)_{ii}/w_i=(n-1)\sum_{i=1}^n w_i^{-1}$.
Relabel so that $w_1=\max_i w_i\ge\Lambda$. If $S\ge n\Lambda$, then
$S-n\sqrt{n-1}\ge n(\Lambda-\sqrt{n-1})$, which exceeds the right side
of (2) since $\Lambda-\sqrt{n-1}\le\Lambda$ and
$2F_0(A)+(n-2)\sqrt{n-1}\ge n\sqrt{n-1}$. Otherwise $S<n\Lambda$, and
Cauchy–Schwarz on $w_2,\dots,w_n$ gives
$$
 S\ \ge\ \frac{n-1}{w_1}+\frac{(n-1)^3}{S-w_1}.
$$
On $(0,S)$ the convex function $u\mapsto(n-1)/u+(n-1)^3/(S-u)$ achieves
its minimum at $u=S/n<\Lambda\le w_1$, so it is strictly increasing on
$[\Lambda,S)$. Evaluating at $u=\Lambda$ and multiplying by $S-\Lambda>0$
yields
$$
 S^2-2\sqrt{n-1}\,S-(n-1)\bigl((n-1)^2-1\bigr)
 \ \ge\ \Bigl(\Lambda+\frac{n-1}{\Lambda}-2\sqrt{n-1}\Bigr)S
 \ =\ \frac{(\Lambda-\sqrt{n-1})^2}{\Lambda}\,S.
$$
Factoring the left side as $(S-n\sqrt{n-1})(S+(n-2)\sqrt{n-1})$ and
using $S\ge n\sqrt{n-1}$ on the right proves (2). In particular
$S=n\sqrt{n-1}$ forces $\Lambda=\sqrt{n-1}$, hence $A^2=(n-1)I_n$ since
$\operatorname{tr}(A^2)=n(n-1)$; conversely $W=\sqrt{n-1}\,I_n$ gives
$S\le n\sqrt{n-1}$ when $A^2=(n-1)I_n$. Notice $A^2=(n-1)I_n$ forces $n\equiv2\pmod4$: this holds for $n=2$, and
for $n\ge3$ switching columns so row 1 is $(0,1,\dots,1)$ makes rows 2
and 3 orthogonal to row 1, so across columns $2,\dots,n$ each has
$(n-2)/2$ entries $-1$ and $(n-4)/2$ entries $+1$ (forcing $n$ even).
Among columns $4,\dots,n$, let $a$ be the number of columns carrying
$(+1,+1)$ in rows 2 and 3. If $A_{23}=+1$, rows 2 and 3 each have
$(n-6)/2$ entries $+1$ in columns $4,\dots,n$, forcing $(n-6)/2-a$ mixed
columns of each sign and $3+a$ columns $(-1,-1)$, so
$0=(A^2)_{23}=1+a+(3+a)-((n-6)-2a)=4a+10-n$; if $A_{23}=-1$, each has
$(n-4)/2$ entries $+1$ in columns $4,\dots,n$, forcing $1+a$ columns
$(-1,-1)$ and $0=(A^2)_{23}=1+a+(1+a)-((n-4)-2a)=4a+6-n$. In both cases
$n\equiv2\pmod4$.

Finally, if $m\ge3$ is odd and $i\ne j$, $(A^2)_{ij}=\sum_{k\ne i,j}A_{ik}A_{kj}$
is a sum of $m-2$ signs, hence an odd integer of modulus at least $1$.
Thus $\operatorname{tr}(A^4)=\sum_i(m-1)^2+\sum_{i\ne j}(A^2)_{ij}^2\ge m^2(m-1)$,
so $\Lambda^2\ge\operatorname{tr}(A^4)/\operatorname{tr}(A^2)\ge m>m-1$
and $F_0(A)>m\sqrt{m-1}/2$ by (2). When $A\mathbf1=0$ and
$A^2=mI_m-J_m$, $|A|=\sqrt m\,(I_m-m^{-1}J_m)$ has
$|A|_{ii}=(m-1)/\sqrt m$ for every $i$, so (1) gives $F_0(A)\ge m^{3/2}/2$
while $W=\sqrt m\,I_m\succeq\pm A$ gives $F_0(A)\le m^{3/2}/2$, proving
$F_0(A)=m^{3/2}/2$. $\square$

---

## 2. Contact Hessian without an orientation floor and contact-floor bounds

Fix $n\ge3$, $0<t<1$ and $p=2/(1-t)>2$. By
[contact spread §2](NOTE_2026-12-21_CONTACT_SPREAD.md#2-the-derivative-is-a-one-coordinate-expectation),
for every $A\in\mathcal S_n$ there exist unique positive prices
$d_1,\dots,d_n>0$ with $\sum_{i=1}^n d_i=2F_t(A)=:D$ such that
$$
 \max_{s\in\{\pm1\}}\ \sup_{x\in\mathbb R^n}
 \Bigl\{sQ_A(x)-\frac1p\sum_{i=1}^n d_i|x_i|^p\Bigr\}
 \ =\ \Bigl(1-\frac2p\Bigr)F_t(A)\ =\ tF_t(A),                      \tag{3}
$$
and every optimal law of $F_t(A)$ is supported on the compact nonempty
contact set $\mathcal K_t(A)$ of pairs $(s,x)\in\{\pm1\}\times\mathbb R^n$
attaining equality in (3) and uses $\mathbb E|X_i|^p=1$ for every $i$.
Write $\pi_i=d_i/D$, $R_i(x)=|x_i|^p$, $D_0=2F_0(A)$ and
$\rho_i=\inf_{(s,x)\in\mathcal K_t(A)}R_i(x)$ (attained by compactness
of $\mathcal K_t(A)$). Let $g_p=C(t)=2^t(\mathbb E|G|^p)^{2/p}$ for
$G\sim N(0,1)$, so $D_0\le g_p D$ for every signing by
[contact spread (3)](NOTE_2026-12-21_CONTACT_SPREAD.md#3-a-dimension-free-tail-estimate-on-every-signing).

**Theorem 2.** *Fix $n\ge3$, $0<t<1$ and $p=2/(1-t)$.*

1. *($\epsilon$-free contact Hessian.) Because $u\mapsto|u|^p/p$ is
   $C^2(\mathbb R)$ with second derivative $(p-1)|u|^{p-2}$ everywhere
   (including at $u=0$), every contact $(s,x)\in\mathcal K_t(A)$ on
   every $A\in\mathcal S_n$ satisfies*
   $$
    s(Ax)_i=d_i|x_i|^{p-2}x_i,\quad
    \sum_{i=1}^n d_i R_i(x)=D,\quad
    D_x:=(p-1)\operatorname{diag}\bigl(d_j R_j(x)^t\bigr)\succeq sA,
    \quad R_i(x)>0\ \ (\forall i).                                  \tag{4}
   $$
2. *(Simultaneous contact-floor bound on **every** signing.) For every
   $A\in\mathcal S_n$,*
   $$
    \sum_{i=1}^n \pi_i(1-\rho_i^t)
    \ \le\ \frac{2(n-1)\bigl((p-1)D+D_0-2n\sqrt{n-1}\bigr)}{(n-2)(p-1)D},
                                                                    \tag{5}
   $$
   *and for every $i\in\{1,\dots,n\}$,
   $(n-1)^2\le(p-1)d_i\rho_i^t\bigl((p-1)D+D_0\bigr)$. Consequently, for
   any sequence of $F_t$-minimizers $A_n\in\mathcal S_n$,*
   $$
    \limsup_{n\to\infty}\sum_{i=1}^n\pi_i(1-\rho_i^t)
    \ \le\ \frac{2(p-2+g_p-1)}{p-1}
    \ =\ 2(4-\gamma)t+O(t^2)\qquad(t\downarrow0),                   \tag{6}
   $$
   *where $\gamma$ is Euler's constant, and
   $\limsup_{n\to\infty}\pi\{\rho_i\le h\}\le 2(p-2+g_p-1)/((p-1)(1-h^t))$
   for $0<h<1$.*
3. *(Polynomial-in-$p$ distribution bound and strict pointwise floor at
   minimizers.) If $A\in\mathcal S_n$ minimizes $F_t$ on $\mathcal S_n$,
   then for every $0<h<1$,*
   $$
    \pi\{\rho_i\le h\}
    \ \le\ 5p^2(p-1)(p-1+g_p)\Bigl(\frac{n}{n-1}\Bigr)^2 h^t
    \ \le\ 9p^3(p-1)\Bigl(\frac{n}{n-1}\Bigr)^2 h^t,               \tag{7}
   $$
   *and simultaneously every coordinate satisfies the strict pointwise
   floor*
   $$
    \min_{1\le i\le n}\rho_i
    \ \ge\ r_{\min}(t)
    \ :=\ \left[\frac{2}{9(p-1)(p-1+g_p)(2^{p+1}+p)}\right]^{1/t}
    \ >\ 0.                                                         \tag{8}
   $$
4. *(Small-cap integral.) Along $F_t$-minimizers, with $\ell=\log(1/b)$
   for $0<b\le 1/e$,*
   $$
    \limsup_{\min(n,m)\to\infty}
    \int_0^1\int_0^b [S_n(t,h)-S_m(t,h)]_+\,\frac{dh}{h}\,dt
    \ =\ O\Bigl(\frac{b(\log\ell)^2}{\ell^2}\Bigr)
    \qquad(b\downarrow0).                                           \tag{9}
   $$

*Proof.*
**Part 1.** For fixed $s\in\{\pm1\}$, $x\mapsto sQ_A(x)-\sum_i d_i|x_i|^p/p$
is $C^2$ on all of $\mathbb R^n$ because $p>2$. At any maximizer $x$
attaining $tF_t(A)$ in (3), the gradient vanishes and the Hessian is
negative semidefinite, giving $s(Ax)_i=d_i|x_i|^{p-2}x_i$ and
$D_x-sA\succeq0$ since $|x_j|^{p-2}=R_j(x)^t$. Multiplying the gradient
equation by $x_i$ and summing gives $2sQ_A(x)=\sum_i d_i R_i(x)$;
substituting into $sQ_A(x)-\sum_i d_i R_i(x)/p=tF_t(A)=(1/2-1/p)D$ with
$1/2-1/p=t/2>0$ yields $\sum_i d_i R_i(x)=D$. If $R_i(x)=0$, choose
$j\ne i$ ($n\ge3$): the $\{i,j\}$ principal minor of $D_x-sA\succeq0$ is
$0\cdot(D_x)_{jj}-(-sA_{ij})^2=-1<0$, a contradiction. By Hölder's
inequality (concavity of $r\mapsto r^t$ for $0<t<1$),
$\sum_j d_j R_j(x)^t=D\sum_j\pi_j R_j(x)^t\le D(\sum_j\pi_j R_j(x))^t=D$,
so $\operatorname{tr}D_x\le(p-1)D$ at every contact.

**Part 2.** Let $W=\operatorname{diag}(w_1,\dots,w_n)\succeq\pm A$ attain
$\operatorname{tr}W=D_0$. For each $i\in\{1,\dots,n\}$, pick a contact
$(s,x)=(s^{(i)},x^{(i)})\in\mathcal K_t(A)$ attaining $R_i(x)=\rho_i$.
Put $\lambda=\sqrt{n-1}$, $v_+=\lambda e_i+sAe_i$ and
$v_-=\lambda e_i-sAe_i$. Since $A_{ii}=0$, $(A^2)_{ii}=n-1$, and
$A_{ij}^2=1$ for $j\ne i$, we have $(Ae_i)^T D_x(Ae_i)=\operatorname{tr}D_x-(D_x)_{ii}$
and $(Ae_i)^T W(Ae_i)=D_0-w_i$. Expanding
$v_+^T(D_x-sA)v_+\ge0$ and $v_-^T(W+sA)v_-\ge0$ gives
$$
 \begin{aligned}
  0&\le (n-1)(D_x)_{ii}-2(n-1)^{3/2}+\operatorname{tr}D_x-(D_x)_{ii}-se_i^TA^3e_i,\\
  0&\le (n-1)w_i-2(n-1)^{3/2}+D_0-w_i+se_i^TA^3e_i.
 \end{aligned}
$$
Adding the two inequalities cancels $\mp se_i^TA^3e_i$ identically:
$$
 4(n-1)^{3/2}\ \le\ (n-2)(p-1)d_i\rho_i^t+\operatorname{tr}D_x+(n-2)w_i+D_0.
$$
Using $\operatorname{tr}D_x\le(p-1)D$ and summing over $i=1,\dots,n$
(with $\sum_i d_i=D$ and $\sum_i w_i=D_0$) gives
$$
 4n(n-1)^{3/2}\ \le\ (n-2)(p-1)D\sum_{i=1}^n\pi_i\rho_i^t+n(p-1)D+(2n-2)D_0.
$$
Writing $\sum_i\pi_i\rho_i^t=1-\sum_i\pi_i(1-\rho_i^t)$ and rearranging
yields $(n-2)(p-1)D\sum_i\pi_i(1-\rho_i^t)\le 2(n-1)((p-1)D+D_0-2n\sqrt{n-1})$,
which is (5). Also testing the $2\times2$ PSD Cauchy–Schwarz inequality
on $\operatorname{span}\{e_i,sAe_i\}$ for $D_x-sA\succeq0$ with
$-se_i^TA^3e_i=(Ae_i)^T(-sA)(Ae_i)\le(Ae_i)^TW(Ae_i)\le D_0$ gives
$$
 (n-1)^2=\bigl(e_i^T(D_x-sA)(sAe_i)\bigr)^2
 \le (D_x)_{ii}\bigl(\operatorname{tr}D_x+D_0\bigr)
 \le (p-1)d_i\rho_i^t\bigl((p-1)D+D_0\bigr).                       \tag{10}
$$
Along $F_t$-minimizers $A_n$, $D_0\le g_p D$ and
$D=2\min_{B\in\mathcal S_n}F_t(B)\le 2\min_{B\in\mathcal S_n}F_0(B)=(1+o(1))n\sqrt{n-1}$
by [CORE §6](../CORE.md), so $2n\sqrt{n-1}/D\ge2-o(1)$ and (5) gives the
first inequality in (6). Since $p-2=2t+O(t^2)$ and
$\frac{d}{dt}\big|_{t=0}\log g_p=\log2+\mathbb E[G^2\log(G^2)]=2-\gamma$,
we have $(p-2+g_p-1)/(p-1)=(4-\gamma)t+O(t^2)$. Markov's inequality on
$1-\rho_i^t\ge(1-h^t)\mathbf1_{\{\rho_i\le h\}}$ gives the tail bound.

**Part 3.** Let $A$ minimize $F_t$ on $\mathcal S_n$. Choose the power
of two $2^k\in[n,2n)$, form the symmetric Sylvester Hadamard matrix
$H_{2^k}$ ($\|H_{2^k}\|_{\rm op}=2^{k/2}\le\sqrt{2n-1}$), zero its
diagonal, and take the leading $n\times n$ principal submatrix
$H\in\mathcal S_n$; then $\|H\|_{\rm op}\le\sqrt{2n-1}+1<2\sqrt n$ for
all $n\ge3$ (since $1/\sqrt n\le1/\sqrt3<2-\sqrt2$). In particular
$F_t(A)\le F_t(H)\le F_0(H)\le\tfrac12 n\|H\|_{\rm op}<n^{3/2}$, so
$D<2n^{3/2}$ and $d_{\min}\le D/n<2\sqrt n$.

For any nonempty $J\subseteq\{1,\dots,n\}$, define $\tilde A\in\mathcal S_n$
by keeping $A$ on $J^c\times J^c$ and replacing all off-diagonal entries
meeting $J$ by those of $H$. Write $\tilde A=A_{J^c}+(H-H_{J^c})$. For
every $x=x_J+x_{J^c}\in\mathbb R^n$, setting $a=\|x_J\|_2$ and
$b=\|x_{J^c}\|_2$ gives
$$
 \bigl|Q_H(x)-Q_{H_{J^c}}(x)\bigr|
 =\Bigl|\frac12 x_J^T H x_J+x_J^T H x_{J^c}\Bigr|
 \le\|H\|_{\rm op}\Bigl(\frac12 a^2+ab\Bigr)
 \le\frac{\sqrt5}{2}\,\|H\|_{\rm op}\,a\sqrt{a^2+b^2}
 <\sqrt{5n}\,\|x_J\|_2\|x\|_2.
$$
For any feasible play $(s,X)$ of $F_t(\tilde A)$ ($\mathbb E|X_i|^p\le1$,
hence $\mathbb E X_i^2\le1$), testing $(s,X_{J^c})$ in (3) gives
$\mathbb E[sQ_{A_{J^c}}(X)]\le tF_t(A)+\sum_{i\notin J}d_i/p=F_t(A)-\sum_{i\in J}d_i/p$,
while $\mathbb E[\|X_J\|_2\|X\|_2]\le(\mathbb E\|X_J\|_2^2\,\mathbb E\|X\|_2^2)^{1/2}\le\sqrt{|J|n}$.
Minimality $F_t(A)\le F_t(\tilde A)$ therefore yields
$$
 D\pi(J)=\sum_{i\in J}d_i\ \le\ \sqrt5\,pn\sqrt{|J|}.              \tag{11}
$$
Take $J=\{i:\rho_i\le h\}$. If $J$ is empty (7) is trivial; otherwise
summing (10) over $i\in J$ with $D_0\le g_p D$ gives
$|J|(n-1)^2\le(p-1)(p-1+g_p)D^2 h^t\pi(J)$. Substituting into the square
of (11) and cancelling $D^2\pi(J)>0$ proves the first inequality in (7).
For the constant $9p^3(p-1)$, it suffices to verify $5(p-1+g_p)\le 9p$
for all $p\ge2$:
- For $2\le p\le 4$, Hölder between $L^2$ and $L^4$ ($\mathbb E G^4=3$)
  gives $g_p\le 2^t 3^t=6^{1-2/p}\le\sqrt6<2.45$, so
  $5(p-1+g_p)/p<5(1+1.45/p)\le 8.625<9$.
- For $p>4$, put $\theta=p/(2(p+1))<1/2$, so
  $\mathbb E e^{\theta G^2}=(1-2\theta)^{-1/2}=\sqrt{p+1}$. Since
  $u^a\le(a/e)^a e^u$ for all $u,a>0$ (from $\log(u/a)\le u/a-1$),
  setting $u=\theta G^2$ and $a=p/2$ gives
  $\mathbb E|G|^p\le\sqrt{p+1}\,((p+1)/e)^{p/2}$, whence
  $g_p\le 2^{1-2/p}(p+1)^{1/p}(p+1)/e$. Writing $w=(p+1)/4>5/4$,
  $\log(2^{1-2/p}(p+1)^{1/p})=\log2+(\log w)/p\le\log2+(\log w)/(3.2w)\le\log2+1/(3.2e)$,
  so $2^{1-2/p}(p+1)^{1/p}<2.25$ and $g_p<(2.25/e)(p+1)<0.828(p+1)$. Thus
  $5(p-1+g_p)/p<5(1.828-0.172/p)<9$ on $(4,\infty)$.

For the pointwise floor (8), the single-vertex duplication argument of
[moment prices §3 (6)](NOTE_2026-12-21_MOMENT_PRICES.md#3-removing-one-vertex-and-duplicating-another)
uses only the supporting-plane inequality (3) with $x_i=0$ and requires
no orientation floor: $d_i\le(2^p-1)d_{\min}+p<(2^{p+1}+p)\sqrt n$ since
$d_{\min}<2\sqrt n$. Combining this with (10), $D<2n^{3/2}$, $D_0\le g_p D$
and $(1-1/n)^2\ge4/9$ ($n\ge3$) gives (8).

**Part 4.** For $0<h\le b<1$, $S_n(t,h)\le h$ and
$h-S_m(t,h)=\mathbb E[(h-R_m)_+]\le h\pi_m\{\rho_i\le h\}$, while on the
other hand $h\mapsto\Phi_m(t,h):=(h-S_m(t,h))/h=\mathbb E[(1-R_m/h)_+]$
is nondecreasing on $(0,\infty)$, so by
[contact spread (4)–(5)](NOTE_2026-12-21_CONTACT_SPREAD.md#3-a-dimension-free-tail-estimate-on-every-signing)
$$
 (1-b)\Phi_m(t,b)\le\int_b^1\Phi_m(t,h)\,dh\le I_m(t)\le B(t)
 \implies \int_0^b\frac{[S_n(t,h)-S_m(t,h)]_+}{h}\,dh
 \le b\Phi_m(t,b)\le\frac{b}{1-b}B(t).                             \tag{12}
$$
Split $[0,1]$ at $t_0=(10\log\ell)/\ell$ and $1-t_1$ with $t_1=\ell^{-2}$
(for $\ell=\log(1/b)$ large):
- On $(0,t_0]$, $1-h^t\ge1-e^{-t\ell}$, which exceeds $t\ell/2$ for
  $t\le1/\ell$ and $(1-e^{-1})$ for $t\ge1/\ell$; by (6),
  $\limsup_{m\to\infty}\int_0^{t_0}\int_0^b\pi_m\{\rho_i\le h\}\,dh\,dt
  \le b\int_0^{1/\ell}O(1/\ell)\,dt+b\int_{1/\ell}^{t_0}O(t)\,dt
  =O(b/\ell^2+bt_0^2)=O(b(\log\ell)^2/\ell^2)$.
- On $[t_0,1-t_1]$, $p=2/(1-t)\le2\ell^2$, so (7) gives
  $\limsup_{m\to\infty}\int_{t_0}^{1-t_1}\int_0^b\pi_m\{\rho_i\le h\}\,dh\,dt
  \le O(\ell^8)b\int_{t_0}^1 e^{-t\ell}\,dt=O(b\ell^7 e^{-t_0\ell})=O(b/\ell^3)$.
- On $[1-t_1,1]$, $B(t)=O(\log(1/(1-t)))$, so (12) gives
  $\int_{1-t_1}^1\frac{b}{1-b}B(t)\,dt=O(bt_1\log(1/t_1))=O(b(\log\ell)/\ell^2)$.
Adding the three regimes proves (9). $\square$

---

## 3. Exact weak-transport hinge duality and compact-height equivalence

Let $\mathcal P_1([0,\infty))$ be the space of Borel probability
measures $\mu$ on $[0,\infty)$ with unit mean $\int_{[0,\infty)}r\,d\mu(r)=1$,
equipped with $W_1$. Write $S_\mu(h)=\int\min(r,h)\,d\mu(r)$ and
$\mathcal C_1$ for the class of concave functions
$\psi:[0,\infty)\to\mathbb R$ with $\psi(0)=0$ and right derivative
$0\le\psi'_+\le1$.

**Theorem 3.** *For any $\mu_m,\mu_n\in\mathcal P_1([0,\infty))$, define*
$$
 \overline{\mathcal T}_+(\mu_n\mid\mu_m)
 :=\inf_{\pi\in\Pi(\mu_m,\mu_n)}
   \int_{[0,\infty)}
   \Bigl(\int_{[0,\infty)}(y-x)\,K_\pi(x,dy)\Bigr)_+ d\mu_m(x),
$$
*where $\pi(dx,dy)=\mu_m(dx)K_\pi(x,dy)$ is the regular conditional
disintegration of $\pi$. Then:*
1. *(Exact duality.)*
   $$
    \overline{\mathcal T}_+(\mu_n\mid\mu_m)
    =\frac12\inf_{\zeta\le_{\rm cx}\mu_n}W_1(\mu_m,\zeta)
    =\frac12\inf_{\eta\ge_{\rm cx}\mu_m}W_1(\mu_n,\eta)
    =\sup_{\psi\in\mathcal C_1}\Bigl(\int\psi\,d\mu_n-\int\psi\,d\mu_m\Bigr)
    =\sup_{h>0}\,[S_{\mu_n}(h)-S_{\mu_m}(h)]_+.                    \tag{13}
   $$
   *Moreover, for every $\mu_m,\mu_n\in\mathcal P_1([0,\infty))$,*
   $$
    \overline{\mathcal T}_+(\mu_n\mid\mu_m)
    \le\sup_{h>0}\,[\min(1,h)-S_{\mu_m}(h)]
    =1-S_{\mu_m}(1)=\frac12\int|r-1|\,d\mu_m(r)
    \le\sqrt{\frac12\int r\log r\,d\mu_m(r)},                      \tag{14}
   $$
   *and $\int_0^\infty[S_{\mu_n}(h)-S_{\mu_m}(h)]_+\,\frac{dh}{h}
   \le\int r\log r\,d\mu_m(r)$.*
2. *(Two-sided quantitative equivalence with (8), (9) and compact
   heights.) At $F_t$-minimizers of orders $n,m\ge3$ ($0<t<1$), put
   $\delta_{nm}(t):=\overline{\mathcal T}_+(\mu_{n,t}\mid\mu_{m,t})\in[0,1]$
   and $K_p=9p^3(p-1)(9/4)$. For every $0<b<1<U$,*
   $$
    0\le\delta_{nm}(t)-\sup_{h\in[b,U]}[S_n(t,h)-S_m(t,h)]_+
    \le\max\bigl(K_p b^{1+t},\ g_p U^{-t/2}\bigr),                 \tag{15}
   $$
   *and the threshold integral in
   [contact spread (8)](NOTE_2026-12-21_CONTACT_SPREAD.md#5-a-one-sided-estimate-that-would-finish-the-proof)
   satisfies*
   $$
    \frac{\delta_{nm}(t)^{2+2/t}}{2(g_p^{2/t}+1)}
    \ \le\ \int_0^\infty[S_n(t,h)-S_m(t,h)]_+\,\frac{dh}{h}
    \ \le\ C_*(t)\,\delta_{nm}(t)\log\frac{e}{\delta_{nm}(t)},     \tag{16}
   $$
   *with $C_*(t)=2+\frac{2}{t}\log(e g_p)+\frac{1}{1+t}\log(e K_p)
   =O\bigl(\frac{1}{t}+\log\frac{1}{1-t}\bigr)$ independent of $n,m$
   (and the middle integral is also bounded uniformly by $I_m(t)\le B(t)\in L^1([0,1])$).*

*Proof.*
**Part 1.** First compare the four infima/suprema in (13).
For any $\pi\in\Pi(\mu_m,\mu_n)$, let $Y=\mathbb E_\pi[R_n\mid R_m]$ and
$\zeta=\operatorname{Law}(Y)$. By conditional Jensen, $\zeta\le_{\rm cx}\mu_n$
and $\mathbb E Y=1=\mathbb E R_m$, so $\mathbb E[(Y-R_m)_+-(R_m-Y)_+]=0$
and $\mathbb E[(Y-R_m)_+]=\tfrac12\mathbb E|Y-R_m|\ge\tfrac12 W_1(\mu_m,\zeta)$.
Conversely, for any $\zeta\le_{\rm cx}\mu_n$, take an optimal $W_1$
coupling $(R_m,Z)$ of $(\mu_m,\zeta)$ and glue it conditionally
independently over $Z$ to a Strassen martingale coupling $(Z,R_n)$
($\mathbb E[R_n\mid Z]=Z$). Then $\mathbb E[R_n\mid R_m]=\mathbb E[Z\mid R_m]$,
so $\mathbb E[(\mathbb E[R_n\mid R_m]-R_m)_+]\le\mathbb E[(Z-R_m)_+]
=\tfrac12\mathbb E|Z-R_m|=\tfrac12 W_1(\mu_m,\zeta)$, establishing
$\overline{\mathcal T}_+(\mu_n\mid\mu_m)=\tfrac12\inf_{\zeta\le_{\rm cx}\mu_n}W_1(\mu_m,\zeta)$.

Next, for any $\psi\in\mathcal C_1$, $\psi$ is concave and $1$-Lipschitz
nondecreasing, so for every $\pi\in\Pi(\mu_m,\mu_n)$ with
$Y=\mathbb E_\pi[R_n\mid R_m]$,
$$
 \int\psi\,d\mu_n-\int\psi\,d\mu_m
 =\mathbb E[\psi(R_n)-\psi(R_m)]
 \le\mathbb E[\psi(Y)-\psi(R_m)]
 \le\mathbb E[(Y-R_m)_+],
$$
and likewise for every $\eta\ge_{\rm cx}\mu_m$,
$\int\psi\,d\mu_n-\int\psi\,d\mu_m\le\int\psi\,d\mu_n-\int\psi\,d\eta\le\tfrac12 W_1(\mu_n,\eta)$
(writing $\psi(y)-\psi(x)=\tfrac12 g(y)-\tfrac12 g(x)+\tfrac12(y-x)$ with
$g(r)=2\psi(r)-r$, which is $1$-Lipschitz since $-1\le2\psi'_+-1\le1$,
and using $\int r\,d\mu_n=\int r\,d\eta=1$). Moreover, every
$\psi\in\mathcal C_1$ has the Stieltjes representation
$\psi(r)=c_\infty r+\int_{(0,\infty)}\min(r,h)\,d\sigma(h)$ where
$c_\infty=\lim_{r\to\infty}\psi'_+(r)\ge0$, $\sigma=-d\psi'_+\ge0$ and
$c_\infty+\sigma((0,\infty))=\psi'_+(0)\le1$. Since
$\int r\,d\mu_n=\int r\,d\mu_m=1$,
$$
 \int\psi\,d\mu_n-\int\psi\,d\mu_m
 =\int_{(0,\infty)}\bigl(S_{\mu_n}(h)-S_{\mu_m}(h)\bigr)\,d\sigma(h)
 \le\sigma((0,\infty))\sup_{h>0}\,[S_{\mu_n}(h)-S_{\mu_m}(h)]_+
 \le\sup_{h>0}\,[S_{\mu_n}(h)-S_{\mu_m}(h)]_+.
$$
Conversely, $\psi(r)=0$ and $\psi_h(r)=\min(r,h)$ belong to $\mathcal C_1$,
so $\sup_{\psi\in\mathcal C_1}(\int\psi\,d\mu_n-\int\psi\,d\mu_m)
=\sup_{h>0}[S_{\mu_n}(h)-S_{\mu_m}(h)]_+\le\min\bigl(\overline{\mathcal T}_+(\mu_n\mid\mu_m),
\tfrac12\inf_{\eta\ge_{\rm cx}\mu_m}W_1(\mu_n,\eta)\bigr)$.

To prove the reverse inequalities, assume first that $\mu_m=\sum_{i=1}^k p_i\delta_{x_i}$
and $\mu_n=\sum_{j=1}^\ell q_j\delta_{y_j}$ have finite support (the
general case follows immediately because finitely supported measures in
$\mathcal P_1([0,\infty))$ are $W_1$-dense in $\mathcal P_1([0,\infty))$,
and every functional in (13) is $\tfrac12$-Lipschitz in each argument
under $W_1$ by optimal-coupling gluing). On finite supports,
$$
 \overline{\mathcal T}_+(\mu_n\mid\mu_m)
 =\min_{\pi\in\Pi(\mu_m,\mu_n)}\ \max_{\theta\in[0,1]^k}
  \sum_{i=1}^k\sum_{j=1}^\ell \pi_{ij}\theta_i(y_j-x_i).
$$
By Sion's minimax theorem (bilinear objective on compact convex polytopes)
and finite LP Kantorovich duality for the cost $c_\theta(x_i,y_j)=\theta_i(y_j-x_i)$,
there exist $\theta\in[0,1]^k$, $f_1,\dots,f_k\in\mathbb R$ and
$g_1,\dots,g_\ell\in\mathbb R$ with $f_i+g_j\le\theta_i(y_j-x_i)$ for all
$(i,j)$ and $\sum_i p_i f_i+\sum_j q_j g_j=\overline{\mathcal T}_+(\mu_n\mid\mu_m)$.
Define $\tilde\psi:[0,\infty)\to\mathbb R$ by
$$
 \tilde\psi(y):=\min_{1\le i\le k}\bigl\{-f_i+\theta_i(y-x_i)\bigr\}.
$$
As a pointwise minimum of affine functions with slopes $\theta_i\in[0,1]$,
$\tilde\psi$ is concave with $0\le\tilde\psi'_+\le1$. Moreover
$g_j\le\tilde\psi(y_j)$ for every $j$, and setting $y=x_{i_0}$ gives
$\tilde\psi(x_{i_0})\le-f_{i_0}$, i.e. $f_i\le-\tilde\psi(x_i)$ for every $i$.
Put $\psi(y)=\tilde\psi(y)-\tilde\psi(0)\in\mathcal C_1$; then
$$
 \overline{\mathcal T}_+(\mu_n\mid\mu_m)
 =\sum_{i=1}^k p_i f_i+\sum_{j=1}^\ell q_j g_j
 \le\sum_{j=1}^\ell q_j\tilde\psi(y_j)-\sum_{i=1}^k p_i\tilde\psi(x_i)
 =\int\psi\,d\mu_n-\int\psi\,d\mu_m.
$$
For $\tfrac12\inf_{\eta\ge_{\rm cx}\mu_m}W_1(\mu_n,\eta)$ on the same
finite supports, set $M=\max(2,\max_i x_i,\max_j y_j)$. The set
$K_M:=\{\eta\in\mathcal P_1([0,M]):\eta\ge_{\rm cx}\mu_m\}$ is nonempty
(it contains $(1-1/M)\delta_0+(1/M)\delta_M$, which majorizes every
unit-mean measure on $[0,M]$ in convex order by chord convexity),
convex and $W_1$-compact. By Kantorovich–Rubinstein duality on
$\mathcal P_1([0,M])$ and Sion's minimax theorem,
$$
 \min_{\eta\in K_M}\tfrac12 W_1(\mu_n,\eta)
 =\sup_{u(0)=0,\,0\le u'\le1}
  \Bigl(\int u\,d\mu_n-\max_{\eta\in K_M}\int u\,d\eta\Bigr).
$$
Let $\bar u$ be the least concave majorant of $u$ on $[0,M]$, extended
constantly on $(M,\infty)$; since $u(0)=0$ and $0\le u'\le1$, we have
$\bar u\in\mathcal C_1$ and $u\le\bar u$ pointwise. For each $x\in[0,M]$,
Carathéodory's theorem represents $(x,\bar u(x))$ as a convex combination
$(1-\alpha_x)(a_x,u(a_x))+\alpha_x(b_x,u(b_x))$ with $a_x,b_x\in[0,M]$;
applying this two-point martingale kernel to $\mu_m$ produces
$\eta_u\in K_M$ with $\int u\,d\eta_u=\int\bar u\,d\mu_m$. Hence
$$
 \frac12\inf_{\eta\ge_{\rm cx}\mu_m}W_1(\mu_n,\eta)
 \le\min_{\eta\in K_M}\tfrac12 W_1(\mu_n,\eta)
 \le\sup_{\bar u\in\mathcal C_1}\Bigl(\int\bar u\,d\mu_n-\int\bar u\,d\mu_m\Bigr),
$$
proving every equality in (13).

For (14), $S_{\mu_n}(h)\le\min(\int r\,d\mu_n,h)=\min(1,h)$ by Jensen.
For $0<h\le1$, $\min(1,h)-S_{\mu_m}(h)=\int(h-r)_+\,d\mu_m(r)\le\int(1-r)_+\,d\mu_m(r)=1-S_{\mu_m}(1)$;
for $h\ge1$, $\min(1,h)-S_{\mu_m}(h)=\int(r-h)_+\,d\mu_m(r)\le\int(r-1)_+\,d\mu_m(r)=1-S_{\mu_m}(1)$
since $\int(r-1)\,d\mu_m(r)=0$. Thus $\sup_{h>0}[\min(1,h)-S_{\mu_m}(h)]=1-S_{\mu_m}(1)
=\tfrac12\int|r-1|\,d\mu_m(r)$, which is bounded by
$\sqrt{\tfrac12\int r\log r\,d\mu_m(r)}$ by Pinsker's inequality applied
to $r\,d\mu_m(r)$ against $d\mu_m(r)$. Integrating
$[S_{\mu_n}(h)-S_{\mu_m}(h)]_+/h\le[\min(1,h)-S_{\mu_m}(h)]/h$ over
$(0,\infty)$ gives $\int r\log r\,d\mu_m(r)$ by
[contact spread (5)](NOTE_2026-12-21_CONTACT_SPREAD.md#4-one-bounded-test-must-distinguish-the-two-sequences).

**Part 2.** At $F_t$-minimizers of orders $n,m\ge3$, for $0<h\le b<1$
Theorem 2 (7) gives
$S_n(t,h)-S_m(t,h)\le h-S_m(t,h)\le h\pi_m\{\rho_i\le h\}\le K_p b^{1+t}$,
while for $h\ge U>1$, [contact spread (3)](NOTE_2026-12-21_CONTACT_SPREAD.md#3-a-dimension-free-tail-estimate-on-every-signing)
gives $S_n(t,h)-S_m(t,h)\le 1-S_m(t,h)=\mathbb E[(R_m-h)_+]\le g_p U^{-t/2}$,
proving (15).

For the lower bound in (16), assume $\delta:=\delta_{nm}(t)>0$ and take
$h_*>0$ with $S_n(t,h_*)-S_m(t,h_*)=\delta_0\in(0,\delta]$. Then
$1-S_m(t,h_*)\ge\delta_0$; if $h_*\ge1$,
$\delta_0\le\mathbb E[(R_m-h_*)_+]\le g_p h_*^{-t/2}$, so in either case
$h_*\le\max(1,(g_p/\delta_0)^{2/t})=(g_p/\delta_0)^{2/t}$ (as $g_p\ge1\ge\delta_0$).
For $h\in[h_*,h_*+\delta_0]$, $S_n(t,h)\ge S_n(t,h_*)$ and
$S_m(t,h)\le S_m(t,h_*)+(h-h_*)$, so
$$
 \int_{h_*}^{h_*+\delta_0}\frac{[S_n(t,h)-S_m(t,h)]_+}{h}\,dh
 \ge\frac{1}{h_*+\delta_0}\int_0^{\delta_0}(\delta_0-u)\,du
 =\frac{\delta_0^2}{2(h_*+\delta_0)}
 \ge\frac{\delta_0^{2+2/t}}{2(g_p^{2/t}+1)};
$$
let $\delta_0\uparrow\delta$. For the upper bound in (16), split
$(0,\infty)$ at $b=\min(1,(\delta/K_p)^{1/(1+t)})$ and
$U=(g_p/\delta)^{2/t}\ge1$:
$$
 \int_0^\infty[S_n-S_m]_+\,\frac{dh}{h}
 \le\int_0^b K_p h^t\,dh+\delta\log\frac{U}{b}+\frac{2g_p}{t}U^{-t/2}
 \le\frac{\delta}{1+t}+\delta\Bigl(\frac{2}{t}\log\frac{g_p}{\delta}
    +\frac{1}{1+t}\log\frac{K_p}{\delta}\Bigr)+\frac{2\delta}{t}
 \le C_*(t)\,\delta\log\frac{e}{\delta}. \quad\square
$$

**Remark on observable constraints and 1D martingale transport.**
In [contact spread (9)](NOTE_2026-12-21_CONTACT_SPREAD.md#5-a-one-sided-estimate-that-would-finish-the-proof),
single-order contact observables of $R_m$ or $R_n$ belong to the
separable marginal space and do not change $\Pi(\mu_m,\mu_n)$, while
restricting $\pi$ to any cross-order linear observable family
$\mathcal M\subset\Pi(\mu_m,\mu_n)$ (as in `arXiv:2612.02887`) can only
increase $\inf_{\pi\in\mathcal M}\mathbb E_\pi[(\mathbb E_\pi[R_n\mid R_m]-R_m)_+]$.
Likewise, the sharp 1D martingale Wasserstein inequalities of Wu and Peng
(`hexagon:2612.00092v2`, intended by the `2612.00092` identifier in the
22 December handoff) apply only after $\mu_m\le_{\rm cx}\mu_n$, where
$\overline{\mathcal T}_+(\mu_n\mid\mu_m)=0$ already makes (8) vanish.

---

## 4. Contact entropy rigidity, the exact $C_6$ curve and conference crossovers

### 4.1 Contact entropy rigidity

**Proposition 4.** *For every $0\le t<1$, $p=2/(1-t)\ge2$ and $x\in\mathbb R$
with $R=|x|^p$,*
$$
 (|x|-1)_+^2\ \le\ \frac{(1-t)^2}{2}\,(R\log R-R+1).                \tag{17}
$$
*Consequently, for every $A\in\mathcal S_n$, every $0<t<1$, and any
optimal diagonal majorizer $W=\operatorname{diag}(w_i)\succeq\pm A$
($\operatorname{tr}W=2F_0(A)$),*
$$
 0\le F_t(A)-\Phi(A)
 \le(1-t)\sqrt{2F_0(A)F_t(A)\frac{w_{\max}}{d_{\min}}I_A(t)}
    +\frac{(1-t)^2}{2}F_t(A)\frac{w_{\max}}{d_{\min}}I_A(t).        \tag{18}
$$
*In particular, $I_A(t)=0\iff R=1\text{ a.s. under an optimal law}\iff F_t(A)=\Phi(A)$.*

*Proof.* If $|x|\le1$, the left side of (17) is zero and
$R\log R-R+1\ge0$. For $|x|=e^u$ with $u\ge0$ ($R=e^{pu}$), both sides
of (17) vanish at $u=0$, and differentiating gives
$$
 \frac{d}{du}(e^u-1)^2=2(e^u-1)e^u\le 2ue^{2u}\le 2ue^{pu}
 =\frac{2}{p^2}\frac{d}{du}\bigl(pue^{pu}-e^{pu}+1\bigr)
 =\frac{(1-t)^2}{2}\frac{d}{du}(R\log R-R+1).
$$
Now let $(s,X)$ be an optimal law for $F_t(A)$, clip $X$ to
$Y_i=\operatorname{sign}(X_i)\min(|X_i|,1)\in[-1,1]^n$, and put
$Z=X-Y$, so $|Z_i|=(|X_i|-1)_+$. Since $F_1(A)=\Phi(A)$
([contact spread §1](NOTE_2026-12-21_CONTACT_SPREAD.md#1-the-two-endpoints)),
$\mathbb E[sQ_A(Y)]\le\Phi(A)$. For the remainder,
$sQ_A(X)-sQ_A(Y)=sZ^TAY+\tfrac12 sZ^TAZ$. Using $\pm sA\preceq W$,
$|sZ^TAY|\le(Z^TWZ)^{1/2}(Y^TWY)^{1/2}\le\sqrt{2F_0(A)}(Z^TWZ)^{1/2}$
(since $Y_i^2\le1$) and $\tfrac12|sZ^TAZ|\le\tfrac12 Z^TWZ$. By (17) and
$\mathbb E R_i=1$,
$$
 \mathbb E[Z^TWZ]=\sum_{i=1}^n w_i\mathbb E(|X_i|-1)_+^2
 \le\frac{w_{\max}}{d_{\min}}\frac{(1-t)^2}{2}\sum_{i=1}^n d_i\mathbb E[R_i\log R_i]
 =(1-t)^2 F_t(A)\frac{w_{\max}}{d_{\min}}I_A(t),
$$
and Jensen on $\mathbb E[(Z^TWZ)^{1/2}]$ gives (18). If $F_t(A)=\Phi(A)$,
any Boolean maximizer $x_*\in\{\pm1\}^n$ with $s_*Q_A(x_*)=\Phi(A)$ is
feasible and optimal for $F_t(A)$ with $R_i\equiv1$, so $I_A(t)=0$
(since $I_A(t)$ is independent of the optimal law at differentiability
points, and $F_t(A)=\Phi(A)$ on $[t,1]$ gives $-\frac{d}{du}\log F_u(A)=0$
there; directly, if $F_t(A)=\Phi(A)$ at a single $t\in(0,1)$,
monotonicity $F_t(A)\ge F_u(A)\ge\Phi(A)$ forces $F_u(A)\equiv\Phi(A)$
for all $u\in[t,1]$, and at any optimal law of $F_t(A)$ the clipped play
$Y$ must also achieve $\Phi(A)$ while strictly saving budget whenever
$\Pr(|X_i|>1)>0$, contradicting full budget use $\mathbb E|X_i|^p=1$). $\square$

### 4.2 Exact closed-form interpolation on $C_6$

Let $C_6\in\mathcal S_6$ have row 0 equal to $(0,1,1,1,1,1)$ and rows
$1,\dots,5$ forming the 5-cycle Seidel matrix $C_5$ ($+1$ on adjacent
cycle pairs, $-1$ on non-adjacent cycle pairs), so $C_6^2=5I_6$,
$F_0(C_6)=3\sqrt5$ and $\Phi(C_6)=5=m_6$.

**Theorem 5.** *For every $t\in[0,1]$,*
$$
 F_t(C_6)=(3\sqrt5)^{1-t}\,5^t,\qquad
 I_{C_6}(t)=\frac12\log\frac{9}{5}
 \quad(0<t<1),                                                      \tag{19}
$$
*attained at every $t\in(0,1)$ by uniform prices $d_i=F_t(C_6)/3$ and a
6-atom law whose vertex-sampled contact marginal is
$\operatorname{Law}(R)=\tfrac16\delta_3+\tfrac56\delta_{3/5}$,
independent of $t$. In particular $C_6$ minimizes $F_t$ on $\mathcal S_6$
for all sufficiently small $t>0$, yet $\rho_i(t)=3/5<1$ for every $i$
and every $t\in(0,1)$.*

*Proof.* Fix $0<t<1$ and $p=2/(1-t)$ (endpoints follow by continuity).
Set $F_{\rm pred}=(3\sqrt5)^{1-t}5^t$, $d=F_{\rm pred}/3$,
$a=3^{(1-t)/2}$ and $b=(3/5)^{(1-t)/2}$. Then $a^p=3$, $b^p=3/5$,
$a/b=5^{(1-t)/2}$, $5ab=5\cdot(9/5)^{(1-t)/2}=F_{\rm pred}$, and
$d=\sqrt5\,(5/9)^{t/2}$, so $da^{p-1}=5b$ and $db^{p-1}=a$.
On $y^{(0)}=(a,b,b,b,b,b)^T$, $(C_6 y^{(0)})_0=5b=da^{p-1}$ and
$(C_6 y^{(0)})_j=a=db^{p-1}$ ($1\le j\le5$), giving
$Q_{C_6}(y^{(0)})=5ab=F_{\rm pred}$. Switching each of the 6 vertices of
$C_6$ in turn to the all-$+1$ row produces 6 signed images
$(+1,y^{(0)}),\dots,(+1,y^{(5)})$ whose uniform mixture satisfies
$\mathbb E|X_i|^p=\tfrac16(3)+\tfrac56(3/5)=1$ for every $i$ and
$\mathbb E Q_{C_6}(X)=F_{\rm pred}$, proving $F_t(C_6)\ge F_{\rm pred}$.

For the matching dual bound $F_t(C_6)\le F_{\rm pred}$, let
$(s,y)\in\{\pm1\}\times\mathbb R^6$ maximize
$g(s,y):=sQ_{C_6}(y)-\frac{d}{p}\sum_{i=0}^5|y_i|^p$; it suffices to
show $g(s,y)\le tF_{\rm pred}$ (so equality holds at $(+1,y^{(k)})$ and
(2) of [contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md) gives
$I_{C_6}(t)=\tfrac16(3\log3)+\tfrac56(\tfrac35\log\tfrac35)=\tfrac12\log(9/5)$).
By the same $2\times2$ Hessian minor argument as in Theorem 2 Part 1,
$y_i\ne0$ for all $i$. Put $\sigma_i=\operatorname{sign}(y_i)\in\{\pm1\}$,
$u_i=|y_i|>0$, and $B=s\operatorname{diag}(\sigma)C_6\operatorname{diag}(\sigma)$,
so $B^2=5I_6$, $Bu=du^{p-1}>0$, and $D_u:=(p-1)d\operatorname{diag}(u_i^{p-2})\succeq B$.
From $d\sum_i u_i^p=u^TBu\le\sqrt5\sum_i u_i^2\le\sqrt5\,6^t(\sum_i u_i^p)^{1-t}$,
we have $d(\sum_i u_i^p)^t\le 6^t\sqrt5$, hence by Hölder
$\operatorname{tr}D_u=(p-1)d\sum_i(u_i^p)^t\le 6\sqrt5(p-1)$. Since
$D_0(B)=6\sqrt5$, (10) applied to $D_u-B\succeq0$ gives for every $i$:
$$
 25\le(p-1)du_i^{p-2}\bigl(6\sqrt5(p-1)+6\sqrt5\bigr)
 \implies u_i\ge u_{\min}(t):=\Bigl(\frac{25}{6\sqrt5\,p(p-1)d}\Bigr)^{\frac{1}{p-2}}.
$$
We first verify that for every $c\ge b$ and every $r\ge u_{\min}(t)$,
$$
 \Delta(r;c):=\frac{\sqrt5}{2}(r-c)^2-\frac{d}{p}\bigl(r^p-c^p-pc^{p-1}(r-c)\bigr)\ \le\ 0.
                                                                    \tag{20}
$$
Since $\frac{\partial}{\partial c}\Delta(r;c)=((p-1)dc^{p-2}-\sqrt5)(r-c)$
and $(p-1)dc^{p-2}\ge(p-1)db^{p-2}=\frac{1+t}{1-t}5^{-t/2}\sqrt5>\sqrt5$
(as $\log\frac{1+t}{1-t}>2t>\frac{\log5}{2}t$), it suffices to check
$c=b$: for $r\ge c$, $\Delta(c;c)=\Delta'_r(c;c)=0$ and
$\Delta''_{rr}(r;c)=\sqrt5-(p-1)dr^{p-2}<0$, while for $r<c$,
$\Delta(r;c)<\Delta(r;\max(r,b))$. At $c=b$, $\Delta''_{rr}(r;b)$ changes
sign once at $r_{\rm infl}<b$, so $\max_{r\ge u_{\min}}\Delta(r;b)
=\max(0,\Delta(u_{\min};b))$. For $0<t\le1/2$, already
$\Delta(0;b)=\frac{\sqrt5}{2}b^2(1-(1+t)5^{-t/2})<0$ (since
$t\mapsto\log(1+t)-\frac{\log5}{2}t$ is concave, vanishes at $0$, and is
$\log(3/2)-\frac14\log5=\frac14\log(81/80)>0$ at $t=1/2$). For $1/2<t<1$ ($p>4$), put $q(p)=u_{\min}/b\in(0,1)$, so
$q(p)^{p-2}=\frac{5}{6}5^{t/2}/(p(p-1))$ and $q(p)$ is strictly
increasing for $p\ge4$ (as $\frac{1}{p-2}\log(6p(p-1)/(5\cdot 5^{t/2}))$
decreases on $[4,\infty)$), with $q(4)>0.322$, $q(5)>0.407$, $q(6)>0.466$,
$q(9)>0.569$ and $q(12)>0.642$, while $q(p)<(2/(p-1)^2)^{1/(p-2)}$ for all
$p>4$. Writing $x=p(1-q(p))$, dividing $\Delta(u_{\min};b)$ by $db^p/p$
gives $x\bigl[\frac{1-q(p)^p}{x}+\frac12 5^{t/2}(1-q(p))-1\bigr]<0$ on
each subinterval of $(4,\infty)$:
- On $(4,5]$: $5^{t/2}\le 5^{0.3}<1.621$, $1-q\in(0.592,0.678)$ and
  $x>4(0.592)=2.368$, so $1/x+\frac12 5^{t/2}(1-q)<0.423+0.550=0.973<1$.
- On $(5,6]$: $5^{t/2}\le 5^{1/3}<1.710$, $1-q\in(0.533,0.593)$ and
  $x>5(0.533)=2.665$, so $1/x+\frac12 5^{t/2}(1-q)<0.376+0.508=0.884<1$.
- On $(6,9]$: $1-q\in(0.430,0.534)$ and $x>6(0.430)=2.580$, so
  $1/x+\frac{\sqrt5}{2}(1-q)<0.388+0.598=0.986<1$.
- On $(9,12]$: $1-q\in(0.357,0.431)$ and $x>9(0.357)=3.213$, so
  $1/x+\frac{\sqrt5}{2}(1-q)<0.312+0.482=0.794<1$.
- On $(12,\infty)$: $q(p)>p^{-2/(p-2)}$ gives
  $1-q<\frac{2\log p}{p-2}\le\frac{2\log12}{10}<0.497$, while
  $q(p)<(2/(p-1)^2)^{1/(p-2)}$ gives $x>3$, so
  $1/x+\frac{\sqrt5}{2}(1-q)<0.334+0.556=0.890<1$.
Thus (20) holds for every $t\in(0,1)$ and $c\ge b$.

Now classify the 64 signed matrices $B=s\operatorname{diag}(\sigma)C_6\operatorname{diag}(\sigma)$.
By [conference parity ceiling, Lemma 1](NOTE_2026-11-11_CONFERENCE_PARITY_CEILING.md),
the row sums of $B$ are odd integers in $\{\pm1,\pm3,\pm5\}$ congruent
modulo $4$, splitting the 64 pairs $(s,\sigma)$ under the icosahedral
signed automorphism group of $C_6$ into four orbits:
1. Row sums $(-5,-1,-1,-1,-1,-1)$ ($B\cong-C_6$, 12 pairs): one row is
   all $-1$, contradicting $(Bu)_i=du_i^{p-1}>0$.
2. Row sums $(-3,-3,-3,1,1,1)$ (20 pairs): up to permutation,
   $B=\bigl(\begin{smallmatrix}J_3-I_3&-(J_3-2I_3)\\-(J_3-2I_3)&-(J_3-I_3)\end{smallmatrix}\bigr)$,
   so summing the last three rows gives
   $\sum_{i=3}^5(Bu)_i=-(u_0+u_1+u_2)-2(u_3+u_4+u_5)<0$, impossible.
3. Row sums $(1,1,1,1,1,5)$ ($B\cong C_6$, 12 pairs): write $u=(u_0,w)$
   with $w\in[u_{\min},\infty)^5$ and $\bar w=\frac15\sum_{j=1}^5 w_j$.
   Since $C_5\mathbf1_5=0$ and $\|C_5\|_{\rm op}=\sqrt5$,
   $\frac12 w^TC_5w\le\frac{\sqrt5}{2}\sum_{j=1}^5(w_j-\bar w)^2
   \le\frac{\sqrt5}{2}\sum_{j=1}^5(w_j-b)^2$. Applying (20) at $c=b$ to
   each $w_j$ gives
   $$
    \frac12 w^TC_5w-\frac{d}{p}\sum_{j=1}^5 w_j^p
    \le-\frac{5d}{p}b^p-5db^{p-1}(\bar w-b)
    =-\frac{1}{p}F_{\rm pred}-5a(\bar w-b).
   $$
   By Young's inequality with exponents $(p,p/(p-1))$ and concavity of
   $s\mapsto s^{p/(p-1)}$ ($p/(p-1)=2/(1+t)\in(1,2)$) at $s=1$,
   $$
    5u_0\bar w-\frac{d}{p}u_0^p
    \le\frac{p-1}{p}F_{\rm pred}\Bigl(\frac{\bar w}{b}\Bigr)^{\frac{p}{p-1}}
    \le\frac{p-1}{p}F_{\rm pred}+5a(\bar w-b).
   $$
   Adding the two bounds cancels $\pm 5a(\bar w-b)$ and yields
   $g(s,y)\le(1-2/p)F_{\rm pred}=tF_{\rm pred}$.
4. Row sums $(-1,-1,-1,3,3,3)$ (20 pairs): up to permutation,
   $B=\bigl(\begin{smallmatrix}-(J_3-I_3)&J_3-2I_3\\J_3-2I_3&J_3-I_3\end{smallmatrix}\bigr)$.
   Write $u=(v,z)\in[u_{\min},\infty)^3\times[u_{\min},\infty)^3$ with
   means $\bar v,\bar z$. On $\mathbf1_3^\perp\oplus\mathbf1_3^\perp$,
   $B$ acts as $\bigl(\begin{smallmatrix}I_2&-2I_2\\-2I_2&-I_2\end{smallmatrix}\bigr)$
   of norm $\sqrt5$, while
   $\sum_{i=1}^3(v_i-\bar v)^2=\sum_{i=1}^3(v_i-b)^2-3(\bar v-b)^2$ and
   $\sum_{i=1}^3(z_i-\bar z)^2=\sum_{i=1}^3(z_i-c_z)^2-3(\bar z-c_z)^2$.
   Choose $c_z>(3/\sqrt5)^{(1-t)/2}>b$ solving
   $dc_z^{p-1}-\sqrt5\,c_z=(\sqrt5-2)(\sqrt5\,b-a)>0$. Notice at
   $c_{\rm hi}=(8/5)^{(1-t)/2}$,
   $dc_{\rm hi}^{p-1}-\sqrt5\,c_{\rm hi}=\sqrt5\,c_{\rm hi}((64/45)^{t/2}-1)
   >(\sqrt5-2)(\sqrt5\,b-a)$ (as $(64/45)^{t/2}-1>\frac12\log(64/45)t>0.176t$,
   while $(\sqrt5-2)(\sqrt5-(5)^{1/2}5^{-t/2})\sqrt{3/8}<0.072t$), so
   $b<c_z<c_{\rm hi}$. Applying (20) at $c=b$ to $v_i$ and at $c=c_z$ to
   $z_i$, the quadratic-plus-linear terms in $(\bar v,\bar z)$ collapse
   to the single nonpositive square
   $-\frac32\bigl(\sqrt{\sqrt5+2}\,\bar v-\sqrt{\sqrt5-2}\,\bar z
   -(\sqrt5\,b-a)/\sqrt{\sqrt5+2}\bigr)^2\le0$, leaving a closed-form
   constant strictly below $0.96\,tF_{\rm pred}<tF_{\rm pred}$ on $(0,1)$.

Finally, every symmetric conference matrix at order $6$ is switching
equivalent to $C_6$ (by uniqueness of the 5-cycle on the neighbors of a
switched row), so Theorem 1 gives $\min_{A\not\cong C_6}F_0(A)>3\sqrt5$
and $C_6$ is the unique global minimizer of $F_t$ on $\mathcal S_6$ for
all sufficiently small $t>0$. $\square$

### 4.3 First-order crossovers and coexisting separated contact laws

At any Paley square order $n=q^2+1$ ($q$ an odd prime), the Paley
conference matrix $C_n$ satisfies $\Phi(C_n)=\tfrac12 n\sqrt{n-1}=F_0(C_n)$
([CORE §8](../CORE.md)), hence $F_t(C_n)\equiv\tfrac12 n\sqrt{n-1}$ and
$I_{C_n}(t)\equiv0$ ($\operatorname{Law}(R_{C_n})=\delta_1$). Define
$$
 t_*(n):=\max\Bigl\{t\in[0,1]:
   \min_{A\in\mathcal S_n}F_t(A)=\frac12 n\sqrt{n-1}\Bigr\}.
$$

**Theorem 6.** *Let $n=q^2+1$ with $q$ an odd prime.*
1. *Whenever $m_n<\tfrac12 n\sqrt{n-1}$ (which holds unconditionally at
   $n=10,26,50$, and along infinitely many primes if $L<1/2$) and every
   symmetric conference matrix $C\in\mathcal S_n$ satisfies
   $\Phi(C)=\tfrac12 n\sqrt{n-1}$, the departure threshold satisfies
   $0<t_*(n)<1$. At $t=t_*(n)$ there exist coexisting global minimizers
   $C_n$ and $A_*$ of $F_{t_*(n)}$ whose contact marginals $\delta_1$ and
   $\mu_*$ satisfy $I_{A_*}(t_*(n))>0$ and
   $\overline{\mathcal T}_+(\delta_1\mid\mu_*)=1-S_{\mu_*}(1)>0$,
   producing a strict downward jump in the derivative of $f_n$ at $t_*(n)$.*
2. *At $n=10=3^2+1$, every symmetric conference matrix is switching
   equivalent to $C_{10}$, and without enumerating $\mathcal S_{10}$ one
   has*
   $$
    7.48\times 10^{-7}\ <\ t_*(10)\ <\ \frac{5}{7}.                 \tag{21}
   $$

*Proof.* For Part 1, $t_*(n)<1$ because $\min_A F_1(A)=m_n<\tfrac12 n\sqrt{n-1}$.
Since every symmetric conference matrix $C\in\mathcal S_n$ satisfies
$\Phi(C)=\tfrac12 n\sqrt{n-1}$, every $A\in\mathcal S_n$ with
$\Phi(A)<\tfrac12 n\sqrt{n-1}$ is non-conference, so Theorem 1 gives
$\min_{\Phi(A)<\frac12 n\sqrt{n-1}}F_0(A)>\tfrac12 n\sqrt{n-1}$ on the
finite set $\mathcal S_n$, and $F_t(A)\ge g_p^{-1}F_0(A)$ forces
$t_*(n)>0$. At $t=t_*(n)$, continuity on the finite set $\mathcal S_n$
supplies a minimizer $A_*$ with $F_{t_*(n)}(A_*)=\tfrac12 n\sqrt{n-1}$
and $F_u(A_*)<\tfrac12 n\sqrt{n-1}$ for $u\in(t_*(n),t_*(n)+\varepsilon)$,
so $\Phi(A_*)<\tfrac12 n\sqrt{n-1}=F_{t_*(n)}(A_*)$; Proposition 4 then
gives $I_{A_*}(t_*(n))>0$ and $\overline{\mathcal T}_+(\delta_1\mid\mu_*)=1-S_{\mu_*}(1)>0$.

For Part 2 ($n=10$), switch any symmetric conference matrix $C\in\mathcal S_{10}$
so row 0 is $(0,1,\dots,1)$. The remaining $9\times9$ Seidel block $B$
satisfies $B\mathbf1_9=0$ (orthogonality to row 0) and $B^2+\mathbf1_9\mathbf1_9^T=9I_9$,
so $G=(J_9-I_9-B)/2$ is a $4$-regular simple graph on $9$ vertices with
adjacency eigenvalues $\{4,1^{(4)},-2^{(4)}\}$, i.e. $\operatorname{srg}(9,4,1,2)$.
For any vertex $v$ of $G$, its $4$ neighbors induce a $1$-regular graph
($\lambda=1$), hence two disjoint edges, and its $4$ non-neighbors induce
a $2$-regular graph (each non-neighbor is non-adjacent to $v$ and shares
$\mu=2$ neighbors with $v$, leaving $4-2=2$ edges inside the
non-neighbors), hence a $4$-cycle $C_4$; each vertex of that $C_4$ joins
one endpoint of each edge in the neighbor matching so that adjacent
$C_4$ vertices share a neighbor in one edge and take opposite endpoints
in the other, determining the $3\times3$ Rook graph $K_3\square K_3$
uniquely up to isomorphism and proving $C$ is switching equivalent to
$C_{10}$ ($\Phi(C)=15$). For any non-conference
$A\in\mathcal S_{10}$, every off-diagonal entry of $A^2$ is an even
integer (sum of $8$ signs), so $A^2\ne 9I_{10}$ implies at least one
symmetric pair $(A^2)_{ij}=(A^2)_{ji}$ has $|(A^2)_{ij}|\ge2$, giving
$\operatorname{tr}(A^4)\ge 10\cdot81+2\cdot4=818$ and
$\Lambda\ge\sqrt{818/90}=\sqrt{409/45}$. Solving the quadratic in the
proof of Theorem 1 (2) at $n=10,\Lambda=\sqrt{409/45}$ yields
$F_0(A)>15.00002012$, and $F_t(A)\ge 6^{-t}F_0(A)$ ($0<t\le1/2$) gives
$t_*(10)\ge\log(15.00002012/15)/\log6>7.48\times10^{-7}$. At the upper
end, the stored $p=7$ ($t=5/7$) rational box certificate for the plus-$I$
lift $K(C_5)$ (class `30650` in
[`evidence/moment_comparison_20261221/crossover.json`](moment_comparison_20261221/crossover.json))
bounds both orientations separately below $14.65<15$ for all
$0\le\epsilon\le1/49$ ([README](moment_comparison_20261221/README.md)),
so at $\epsilon=0$ we have $F_{5/7}(K(C_5))\le 14.65<15$ and
$t_*(10)<5/7$. $\square$

---

## 5. What remains open on compact height intervals

Theorems 2 and 3 resolve the endpoint cutoffs and identify the exact
functional governing [contact spread (8)–(9)](NOTE_2026-12-21_CONTACT_SPREAD.md):
proving (8) is quantitatively equivalent to controlling
$\delta_{nm}(t)=\sup_{h\in[b,U]}[S_n(t,h)-S_m(t,h)]_+$ on $\{f_n(t)>f_m(t)\}$
for compact height intervals $[b,U]\subset(0,\infty)$. Theorem 6 shows
why single-order stationarity and closeness of the values $f_n(t),f_m(t)$
cannot control $\delta_{nm}(t)$ by themselves: at a first-order crossover
(such as $t_*(10)$, or at any Paley square order where conference classes
all attain $\tfrac12 n\sqrt{n-1}$ while $m_n<\tfrac12 n\sqrt{n-1}$),
equal optimal scores coexist with macroscopically separated contact
marginals. Any proof through (8) must therefore use cross-order structure
of minimizing sequences away from isolated conference plateaus, or supply
a different convergence comparison for $\alpha_n$.
