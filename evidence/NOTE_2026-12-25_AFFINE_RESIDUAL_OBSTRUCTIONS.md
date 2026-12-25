# Small-coefficient residuals, Bondareva–Shapley cores and obstructions to affine-line blow-ups

25 December 2026. Analytic draft for independent review. The original
MathOverflow 413935 convergence problem is OPEN. Nothing here is entered
in `src/original_mo_status.py`.

**Summary of implications.** Write $\mathcal S_n$ for the symmetric
$n\times n$ complete signings with zero diagonal, $Q_A(x)=x^TAx/2$,
$P_s(A)=\max_{x\in\{\pm1\}^n}sQ_A(x)$ ($s=\pm1$),
$\Phi(A)=\max_{s=\pm1}P_s(A)$, $a(A)=\Phi(A)/n^{3/2}$,
$\alpha_n=\min_{A\in\mathcal S_n}a(A)$, $L=\liminf\alpha_n$ and
$H=\limsup\alpha_n$. Let $V_s(A)=\max_{\Sigma\succeq0,\ \Sigma_{ii}=1}\sum_{i<j}sA_{ij}\Sigma_{ij}$
and $v(A)=n^{-3/2}\max_{s=\pm1}V_s(A)$. For the order-$nq^2$ affine-line
blow-up $B$ of $A\in\mathcal S_n$ and its priced upper bound
$$
 H\ \le\ \frac{1}{2\sqrt n}
 +\frac{1}{n^{3/2}}\max_{s=\pm1}
   \Bigl[\tfrac12\sum_{i=1}^n d_i^{(s)}+W_{*,s}(d^{(s)})+D_s(d^{(s)})\Bigr]
 \qquad\bigl(d^{(s)}\in[0,\infty)^n\bigr)
$$
in (8)–(9) of [affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#6-the-open-comparison):

1. **Price-floor invariance, Bondareva–Shapley cores and the exact $C_6$ and small-order gaps (§1).**
   For every $A\in\mathcal S_n$, $s\in\{\pm1\}$ and $d\in[0,\infty)^n$,
   $$
    \frac12\sum_{i=1}^n d_i+W_{*,s}(d)
    \ \ge\ \max\left\{W_{*,s}(0),\ \max_{y\in[-1,1]^n}
      \Bigl(sQ_A(y)+\tfrac12\sum_{i=1}^n d_i(1-y_i^2)\Bigr)\right\}
    \ \ge\ W_{1,s}(A)\ \ge\ P_s(A).
   $$
   Hence nonnegative diagonal prices cannot reduce the allocation term
   below the unpriced optimum $W_*(A)$. By Bondareva–Shapley duality,
   $W_{1,s}(A)=P_s(A)$ holds if and only if the coalition game
   $S\mapsto P_s(A[S])$ has a nonempty core, yielding an explicit
   all-block-sizes deletion deficit lower bound on $W_{1,s}(A)-P_s(A)$.
   While every Boolean-attaining conference matrix (including all Paley
   square orders $n=q^2+1$) satisfies
   $W_1(C_n)=W_*(C_n)=\Phi(C_n)=\tfrac12 n\sqrt{n-1}$, the order-6 global
   minimizer $C_6$ ($\Phi(C_6)=5$) has $W_1(C_6)=W_2(C_6)=6$,
   $W_3(C_6)=63/10$ and $2W_*(C_6)/(6\sqrt5)\le 1-(1-2/\sqrt5)/31<0.9966$,
   and **every** exact Boolean minimizer at orders $5\le n\le10$ and the
   stored order-15 exact minimizer has $W_1(A)>\Phi(A)$ (with
   $W_1(A)/n^{3/2}>1/2$ on all exact minimizers of orders $7,10,15$,
   reversing the ordering against $C_{10}$ at order ten).
2. **Variational lower bound on the small-coefficient residual $D_s(d)$ (§2).**
   A hybrid deterministic and smoothed-Gaussian line construction puts
   all active lines inside the polynomial small-coefficient set
   $R_{q^{-\beta}}(X)$ with high probability and proves, for every
   $A\in\mathcal S_n$, $s\in\{\pm1\}$, $d\in[0,\infty)^n$ and
   $0<\beta<1/4$ (and all $0<\beta<1/2$ on permuted Paley site matrices),
   $$
    \liminf_{q\to\infty}\max_{x\in\{\pm1\}^{nq^2}}D_{q^{-\beta},s}(x)
    \ \ge\ \max_{u\in[0,1]^n,\ \Sigma\succeq0,\ \Sigma_{ii}=1}
      \left\{\frac{2}{\pi}\sum_{1\le i<j\le n}sA_{ij}u_i u_j\Sigma_{ij}
             -\frac12\sum_{i=1}^n d_i u_i\right\}.
   $$
   In particular, $D_s(0)\ge(2/\pi)V_s(A)\ge(2/\pi)P_s(A)$ never vanishes
   on any signing ($\tfrac12(D_+(0)+D_-(0))\ge n\sqrt{n-1}/\pi$), every
   fiber completion $B\in\mathcal S_{nq^2}$ satisfies
   $\liminf_{q\to\infty}a(B)\ge\max(W_*(A)/n^{3/2},(2/\pi)v(A))$, and
   achieving $\Phi(A)+\varepsilon n^{3/2}$ in (8)–(9) of
   [affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md) forces
   $\sum_{i\in S}d_i^{(s_*)}\ge(4/\pi)V_{s_*}(A[S])-2\varepsilon n^{3/2}$
   for every $S\subseteq[n]$.
3. **Elementary $C_5$-triangle obstruction at arbitrarily large orders near $L$ (§3).**
   For every $t>0$, planting a weak five-class $C_5$ block alongside a
   spectrally regularized near-minimizer produces arbitrarily large
   complete signings $A\in\mathcal S_n$ with $\|A\|_{\rm op}=O_t(\sqrt n)$
   and $a(A)\le L+0.99t$, yet already at width $k=1$ (with no
   high-dimensional Grothendieck input) $W_1(A)/n^{3/2}\ge L+1.21t$.
   Consequently both $\liminf_{q\to\infty}a(B)$ (for every fiber
   completion) and the priced bound in (8)–(9) of
   [affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md) (for every
   choice of $d^{(+)},d^{(-)}\in[0,\infty)^n$) exceed $L+1.21t$ on these
   sources. Likewise, on the $(1-\eta)/2$ sources $A_n$ of
   [scalar replication](NOTE_2026-12-14_SCALAR_REPLICATION.md),
   $W_1(A_n)/n^{3/2}\ge(1-\eta/5)/2>(1-\eta)/2+o(1)$.

---

## 1. Price-floor invariance, Bondareva–Shapley cores and exact small-order gaps

Use the definitions of $W_{k,s}=W_{k,s}(0)$, $W_k=\max_{s=\pm1}W_{k,s}$,
$W_*=\sup_k W_k$, $W_{k,s}(d)$ and $W_{*,s}(d)=\sup_k W_{k,s}(d)$ from
§§3 and 6 of [affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md):
for $d\in[0,\infty)^n$, $W_{k,s}(d)$ takes the supremum of
$\sum_r p_r[P_s(r)-\tfrac12\sum_{i=1}^n d_i r_i^2]$ over finite mixtures
of odd functions $f:\{\pm1\}^k\to[-1,1]$ and profiles $r$ obeying the
marginal constraints (3) there, while for $d=0$ odd Boolean functions
$f:\{\pm1\}^k\to\{\pm1\}$ suffice.

**Theorem 1 (Nonnegative prices, core duality and conference vs minimizer values).**
*Let $n\ge2$ and $A\in\mathcal S_n$.*

1. *(Invariance of the allocation floor and link to variance charges.)
   For every $s\in\{\pm1\}$, every integer $k\ge1$ and every
   $d\in[0,\infty)^n$,*
   $$
    \frac12\sum_{i=1}^n d_i+W_{k,s}(d)
    \ \ge\ \max\left\{W_{k,s}(0),\ \max_{y\in[-1,1]^n}
      \Bigl(sQ_A(y)+\tfrac12\sum_{i=1}^n d_i(1-y_i^2)\Bigr)\right\},    \tag{1}
   $$
   *and hence $\tfrac12\sum_{i=1}^n d_i+W_{*,s}(d)\ge W_{*,s}(0)\ge W_{1,s}(0)\ge P_s(A)$.*
2. *(Bondareva–Shapley core characterization and deletion deficit floor.)
   At width $k=1$,*
   $$
    W_{1,s}(0)
    =\max\left\{\sum_{\varnothing\ne S\subseteq[n]}p_S P_s(A[S]):
      \ p_S\ge0,\ \sum_{S\ni i}p_S\le1\ (1\le i\le n)\right\}
    =\min\left\{\sum_{i=1}^n w_i:\ w_i\ge0,\ \sum_{i\in S}w_i\ge P_s(A[S])
      \ (\forall S\subseteq[n])\right\}.                                \tag{2}
   $$
   *Thus $W_{1,s}(0)=P_s(A)$ holds if and only if the cooperative game
   $v_s(S)=P_s(A[S])$ has a nonempty core, and for every $1\le t\le n-1$,*
   $$
    W_{1,s}(0)-P_s(A)\ \ge\ \frac{n}{n-t}
      \left(\frac{t}{n}P_s(A)-\mathbb E_{|J|=t}\bigl[P_s(A)-P_s(A^{-J})\bigr]\right).
                                                                        \tag{3}
   $$
3. *(Tightness on Boolean-attaining conference signings vs strict gaps on
   $C_6$ and small exact minimizers.)*
   * *Every symmetric conference signing $C\in\mathcal S_n$ ($C^2=(n-1)I_n$)
     that attains $\Phi(C)=\tfrac12 n\sqrt{n-1}$ (in particular every
     Paley square conference signing at $n=q^2+1$ for an odd prime power
     $q$) satisfies
     $\Phi(C)=W_1(C)=W_*(C)=v(C)n^{3/2}=\tfrac12 n\sqrt{n-1}$.*
   * *On the order-6 global minimizer $C_6$, $\Phi(C_6)=5$, while*
     $$
      W_1(C_6)=W_2(C_6)=6,\qquad W_3(C_6)=\frac{63}{10},\qquad
      \frac{2W_*(C_6)}{6\sqrt5}\ \le\ 1-\frac{1-2/\sqrt5}{31}\ <\ 0.9966.
                                                                        \tag{4}
     $$
   * *Every exact Boolean minimizer $A\in\mathcal S_n$ at orders
     $5\le n\le10$, the order-14 Paley conference minimizer $C_{14}$,
     and the stored order-15 exact minimizer satisfy $W_1(A)>\Phi(A)$.
     Moreover, at orders $7,10$ and $15$ every such minimizer satisfies
     $W_1(A)/n^{3/2}>1/2$: at $n=10$, the two exact minimizer classes
     ($\Phi=13$) have $W_1=50/3$ and $33/2$, both strictly exceeding
     $W_*(C_{10})=\Phi(C_{10})=15$.*

**Proof.** *Part 1.* Let $(p_r,u_{if})$ be any feasible Boolean solution
for $W_{k,s}(0)$. Because odd Boolean functions take values in $[-1,1]$,
$(p_r,u_{if})$ is admissible for $W_{k,s}(d)$, and Parseval on the first
Walsh level gives $\sum_r p_r r_i^2=\sum_f u_{if}\sum_{j=1}^k b_j(f)^2\le\sum_f u_{if}=1$
for every $1\le i\le n$. Since $d_i\ge0$,
$$
 W_{k,s}(d)\ \ge\ \sum_r p_r P_s(r)
   -\frac12\sum_{i=1}^n d_i\left(\sum_r p_r r_i^2\right)
 \ \ge\ \sum_r p_r P_s(r)-\frac12\sum_{i=1}^n d_i;
$$
taking the maximum over $(p_r,u_{if})$ gives the first branch of (1).
For the second branch, fix any $y\in[-1,1]^n$. If $y=0$, test the empty
allocation $p=0$ (using $u_{i,0}=1$ on the zero odd function $f\equiv0$
valued in $[-1,1]$) to get $W_{k,s}(d)\ge0$, so
$\tfrac12\sum_i d_i+W_{k,s}(d)\ge\tfrac12\sum_i d_i$. If $y\ne0$, put
$r=(|y_1|,\dots,|y_n|)\in[0,1]^n\setminus\{0\}$ and at each vertex $i$
use the odd $[-1,1]$-valued coordinate function
$f_i(\varepsilon)=|y_i|\varepsilon_1$, which has $b_1(f_i)=|y_i|$ and
$b_j(f_i)=0$ for $j\ge2$. Taking $u_{i,f_i}=1$ and $p_r=1$ satisfies the
marginal constraints (3) of
[affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#3-the-finite-linear-program)
and gives $W_{k,s}(d)\ge P_s(r)-\tfrac12\sum_i d_i y_i^2\ge sQ_A(y)-\tfrac12\sum_i d_i y_i^2$.
Adding $\tfrac12\sum_i d_i$ completes (1).

*Part 2.* For $k=1$ and Boolean odd functions $f(\varepsilon)=\pm\varepsilon_1$,
every nonzero profile is an indicator $r=\mathbf 1_S$ ($\varnothing\ne S\subseteq[n]$)
with $P_s(\mathbf 1_S)=P_s(A[S])$; strong linear-programming duality
(the Bondareva–Shapley theorem) gives (2). Testing the uniform weight
$p_{[n]\setminus J}=1/\binom{n-1}{n-t-1}$ across all $t$-element deletion
sets $J\in\binom{[n]}{t}$ uses capacity $\binom{n-1}{n-t-1}/\binom{n-1}{n-t-1}=1$
at every vertex and achieves
$[n/(n-t)]\mathbb E_{|J|=t}[P_s(A^{-J})]$, which rearranges to (3).

*Part 3.* For any $A\in\mathcal S_n$, $\Phi(A)\le W_1(A)\le W_*(A)\le v(A)n^{3/2}
\le\tfrac12 n\|A\|_{\rm op}$ ([affine allocations §3](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#3-the-finite-linear-program));
when $C^2=(n-1)I_n$ and $\Phi(C)=\tfrac12 n\sqrt{n-1}$, the two outer
terms agree, forcing equality throughout. On $C_6$ ($C_6^2=5I_6$,
$\|C_6\|_{\rm op}=\sqrt5$), putting weight $1/5$ on each of its $10$
balanced triangles gives $W_1(C_6)\ge 10\cdot(1/5)\cdot3=6$; conversely
every nonempty subset $S\subseteq[6]$ satisfies $P_s(C_6[S])\le|S|$
(checked directly by size: $|S|\le3$ has at most $\binom{|S|}{2}\le|S|$
edges, $|S|=4$ has two balanced and two unbalanced triangles so
$\Phi\le4$, $|S|=5$ gives $\Phi(C_5)=4<5$, and $|S|=6$ has $\Phi(C_6)=5<6$),
so $w_i\equiv1$ is dual feasible in (2) and $W_1(C_6)=W_2(C_6)=6$. For
$k=3$, the nonzero Boolean correlation profiles on three fair bits are
$(1,0,0)$ and $(1/2,1/2,1/2)$, so eliminating $u_{if}$ reduces (3) of
[affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md) to
$\sum_{r:r_i=1}p_r+\tfrac13\sum_{r:r_i=1/2}p_r\le1$ ($1\le i\le6$).
Exhaustive verification on $v=2r\in\{-2,-1,0,1,2\}^6$ gives
$5|Q_{C_6}(v)|\le 7(b_1+3b_2)$, where $b_1,b_2$ count coordinates of
magnitude $1$ and $2$, so $P_s(r)=\tfrac14\max_{\sigma_i=\pm1}sQ_{C_6}((\sigma_i v_i)_i)
\le\tfrac{7}{20}(b_1+3b_2)=\tfrac{21}{20}(\tfrac13 b_1+b_2)$; summing
against $p_r$ yields $W_3(C_6)\le 6\cdot\tfrac{21}{20}=63/10$. Equality
is attained by giving weight $3/50$ to each of the $30$ profiles having
$r_i=1$ on one of the $10$ balanced triangles and $r_z=1/2$ on one of
its $3$ outside vertices (each outside vertex $z$ has row sum $\pm1$
against the balanced triangle's winning spin, giving $P_+(r)=3+1/2=7/2$,
capacity $(30\cdot\tfrac12\cdot1+30\cdot\tfrac16\cdot\tfrac13)\cdot\tfrac{3}{50}=1$
per vertex, and total score $30\cdot\tfrac{3}{50}\cdot\tfrac72=63/10$).
Since $2W_1(C_6)/(6\sqrt5)=2/\sqrt5$, inequality (5) of
[affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#5-a-bound-uniform-in-the-number-of-arguments)
yields the last bound in (4). The finite LP values on the stored exact
minimizers for $5\le n\le10$, $C_{14}$ ($W_1=49/2$ via $8$-subsets
scoring $14$) and order $15$ ($W_1=61/2$) are certified directly by
primal-dual feasibility in the test suite. $\square$

---

## 2. Variational lower bound on the small-coefficient residual

Recall the affine-line construction of
[affine allocations §2](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#2-a-complete-signing-with-prescribed-cross-energies)
at odd primes $q\to\infty$: for $1\le i\le n$, fiber $i$ has $q$ sites
$(i,t)$ ($t\in\mathbb F_q$), each holding $q$ physical spins
$x_{i,t,u}\in\{\pm1\}$ ($u\in\mathbb F_q$), with distinct shifts
$c_1,\dots,c_n\in\mathbb F_q$ so each line $\ell=(a,b)\in\mathbb F_q^2$
visits $t_i(\ell)=b+c_i a$, and each site uses a sign matrix $w^{i,t}$
satisfying $\|w^{i,t}/\sqrt q\|_{\rm op}\le 1+q^{-1/2}$. For
$x\in\{\pm1\}^{nq^2}$,
$z_{i\ell}=q^{-1}\sum_{u\in\mathbb F_q}w^{i,t_i(\ell)}_{a,u}x_{i,t_i(\ell),u}$,
$R_\epsilon(x)=\{\ell\in\mathbb F_q^2:\max_{1\le i\le n}|z_{i\ell}|\le\epsilon\}$
and $D_{\epsilon,s}(x)=q^{-1}\sum_{\ell\in R_\epsilon(x)}[sQ_A(z_\ell)-\tfrac12\sum_{i=1}^n d_i z_{i\ell}^2]$.

**Theorem 2 (Gaussian-line concentration inside $R_{q^{-\beta}}$ and price-free floors).**
*Let $n\ge2$, $A\in\mathcal S_n$, $s\in\{\pm1\}$ and $d\in[0,\infty)^n$.*

1. *(Small-coefficient variational lower bound.) For every $0<\beta<1/4$
   under the operator condition $\|w^{i,t}/\sqrt q\|_{\rm op}\le 1+q^{-1/2}$
   alone (and for every $0<\beta<1/2$ when each $w^{i,t}$ is obtained by
   row and column permutations from the Paley array of
   [affine allocations §2](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#2-a-complete-signing-with-prescribed-cross-energies)),*
   $$
    \liminf_{q\to\infty}\max_{x\in\{\pm1\}^{nq^2}}D_{q^{-\beta},s}(x)
    \ \ge\ \max_{u\in[0,1]^n,\ \Sigma\succeq0,\ \Sigma_{ii}=1}
      \left\{\frac{2}{\pi}\sum_{1\le i<j\le n}sA_{ij}u_i u_j\Sigma_{ij}
             -\frac12\sum_{i=1}^n d_i u_i\right\}.                      \tag{5}
   $$
   *The same lower bound therefore holds for $D_s(d)$ and its polynomial-cutoff
   refinement (9) in [affine allocations §6](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#6-the-open-comparison).*
2. *(Non-vanishing at zero prices and unrestricted fiber-completion floor.)
   For every $A\in\mathcal S_n$,
   $D_s(0)\ge(2/\pi)V_s(A)\ge(2/\pi)P_s(A)$ and
   $\tfrac12(D_+(0)+D_-(0))\ge n\sqrt{n-1}/\pi$, so
   $\max_{s=\pm1}[W_{*,s}(0)+D_s(0)]\ge W_*(A)+(2/\pi)\Phi(A)$. Moreover,
   for every sequence of symmetric zero-diagonal fiber fillings
   $D_1,\dots,D_n$, the completed signing $B\in\mathcal S_{nq^2}$
   satisfies*
   $$
    \liminf_{q\to\infty}\frac{\Phi(B)}{(nq^2)^{3/2}}
    \ \ge\ \max\left\{\frac{W_*(A)}{n^{3/2}},\ \frac{2}{\pi}\,v(A)\right\}.
                                                                        \tag{6}
   $$
3. *(Price-free partition bounds and necessary subset prices.) For every
   $d\in[0,\infty)^n$,*
   $$
    \frac12\sum_{i=1}^n d_i+W_{*,s}(d)+D_s(d)
    \ \ge\ \max\left\{
      W_{*,s}(0),\
      P_s(A)+\max_{S\subseteq[n]}\Bigl(\tfrac{2}{\pi}V_s(A[S])-\tfrac12\sum_{i\in S}d_i\Bigr),\
      \max_{T\subseteq[n]}\Bigl(P_s(A[T])+\tfrac{2}{\pi}V_s(A[T^c])\Bigr)
    \right\}.                                                           \tag{7}
   $$
   *In particular, if $\mathcal M(A;d^{(+)},d^{(-)})\le\Phi(A)+\varepsilon n^{3/2}$
   and $P_{s_*}(A)=\Phi(A)$, then
   $\sum_{i\in S}d_i^{(s_*)}\ge(4/\pi)V_{s_*}(A[S])-2\varepsilon n^{3/2}$
   simultaneously for every subset $S\subseteq[n]$.*

**Proof.** *Part 1.* Fix $u=(u_1,\dots,u_n)\in[0,1]^n$, any correlation
matrix $\Sigma\succeq0$ with $\Sigma_{ii}=1$, and any smoothing scale
$0<\eta\le1$. Using representatives $t\in\{0,1,\dots,q-1\}$ in
$\mathbb F_q$, partition fiber $i$ into deterministic sites
$T_i^{\mathrm{det}}:=\{t<\lfloor(1-u_i)q\rfloor\}$ and Gaussian sites
$T_i^{\mathrm{gauss}}:=\{t\ge\lfloor(1-u_i)q\rfloor\}$, so
$|T_i^{\mathrm{gauss}}|=u_i q+O(1)$. Draw independently across all lines
$\ell\in\mathbb F_q^2$ centered Gaussian vectors
$(G_{1,\ell},\dots,G_{n,\ell})\sim\mathcal N(0,\Sigma)$.

* For $t\in T_i^{\mathrm{det}}$, set $X_{i,t,u}:=w^{i,t}_{0,u}\in\{\pm1\}$
  (row $a=0$ of $w^{i,t}$). Then $z_{i,(0,t)}=1$, and by
  $\sum_{a\in\mathbb F_q}z_{i,(a,t-c_i a)}^2\le(1+q^{-1/2})^2$ we have
  $\sum_{a\ne0}z_{i,(a,t-c_i a)}^2\le 2q^{-1/2}+q^{-1}\le 3q^{-1/2}$.
  Thus at most $3q^{2\beta-1/2}$ nonzero slopes $a$ at $(i,t)$ can have
  $|z_{i,(a,t-c_i a)}|>q^{-\beta}$ (and **none** when $w^{i,t}=P W_{\mathrm{Paley}}Q$,
  since $w^{i,t}(w^{i,t})^T=PW_{\mathrm{Paley}}W_{\mathrm{Paley}}^T P^T$
  has all off-diagonal entries in $\{-3,-1,1\}$, giving
  $|z_{i,(a,t-c_i a)}|\le 3/q<q^{-\beta}$ for all $0<\beta<1/2$ and large
  $q$).
* For $t\in T_i^{\mathrm{gauss}}$, put
  $Y_{i,t,u}:=q^{-1/2}\sum_{a\in\mathbb F_q}w^{i,t}_{a,u}G_{i,(a,t-c_i a)}$.
  Since the $q$ lines $\{(a,t-c_i a):a\in\mathbb F_q\}$ are distinct,
  each $Y_{i,t,u}\sim\mathcal N(0,1)$. Set
  $\psi_\eta(y):=\operatorname{clip}(y/\eta,-1,1)$ and draw
  $X_{i,t,u}\in\{\pm1\}$ independently across $(i,t,u)$ conditional on
  $G$ with $\mathbb E[X_{i,t,u}\mid G]=\psi_\eta(Y_{i,t,u})$.

Check sub-Gaussian concentration of $z_{i,\ell}(X)$ for every
$(i,\ell)$ with $t=t_i(\ell)\in T_i^{\mathrm{gauss}}$. As a function of
the independent standard Gaussian vector
$g=(G_{i,(a',t-c_i a')})_{a'\in\mathbb F_q}$, the conditional mean
$\tilde z_{i,\ell}(g):=q^{-1}\sum_u w^{i,t}_{a,u}\psi_\eta(Y_{i,t,u}(g))$
is globally $2/(\eta\sqrt q)$-Lipschitz on $\mathbb R^q$: since
$\psi_\eta$ is $(1/\eta)$-Lipschitz,
$$
 \bigl|\tilde z_{i,\ell}(g)-\tilde z_{i,\ell}(g')\bigr|
 \ \le\ \frac{1}{\eta\sqrt q}\bigl\|Y(g)-Y(g')\bigr\|_2
 \ \le\ \frac{1}{\eta\sqrt q}\left\|\frac{(w^{i,t})^T}{\sqrt q}\right\|_{\rm op}\|g-g'\|_2
 \ \le\ \frac{2}{\eta\sqrt q}\|g-g'\|_2\qquad(q\ge1),
$$
so Gaussian Lipschitz concentration bounds
$\Pr\{|\tilde z_{i,\ell}(g)|>\tfrac12 q^{-\beta}\}\le 2\exp(-\eta^2 q^{1-2\beta}/32)$
(note $\mathbb E[\tilde z_{i,\ell}(g)]=0$ by oddness of $\psi_\eta$),
while conditional Hoeffding bounds
$\Pr\{|z_{i,\ell}(X)-\tilde z_{i,\ell}(g)|>\tfrac12 q^{-\beta}\mid g\}\le 2\exp(-q^{1-2\beta}/8)$.
By a union bound over all at most $nq^2$ pairs $(i,\ell)$ with
$t_i(\ell)\in T_i^{\mathrm{gauss}}$, the bad event
$\mathcal E_{\mathrm{bad}}:=\{\exists(i,\ell),\ t_i(\ell)\in T_i^{\mathrm{gauss}}:\ |z_{i,\ell}(X)|>q^{-\beta}\}$
has probability $\Pr(\mathcal E_{\mathrm{bad}})=O_{n,\eta}(q^{-2})$ for
every fixed $\beta<1/2$.

Let $\mathcal L_{\mathrm{good}}$ be the set of non-horizontal lines
$\ell=(a,b)$ ($a\ne0$) for which no fiber $i$ with
$t_i(\ell)\in T_i^{\mathrm{det}}$ violates $|z_{i,\ell}|\le q^{-\beta}$.
Then $|\mathbb F_q^2\setminus\mathcal L_{\mathrm{good}}|\le q+3nq^{2\beta+1/2}=o(q^2)$
for $\beta<1/4$ (and $\le q$ on permuted Paley matrices for all
$\beta<1/2$). On $\mathcal E_{\mathrm{bad}}^c$,
$\mathcal L_{\mathrm{good}}\subseteq R_{q^{-\beta}}(X)$, and the only
possible extra lines in $R_{q^{-\beta}}(X)\setminus\mathcal L_{\mathrm{good}}$
are at most $q$ horizontal lines $(0,b)$ (whose entries satisfy
$|z_{i,(0,b)}|\le q^{-\beta}$ when in $R_{q^{-\beta}}(X)$, contributing
$O_{n,d}(q^{-2\beta})$ to $D_{q^{-\beta},s}(X)$). Meanwhile, on every
discarded non-horizontal line $\ell\in(\mathbb F_q^2\setminus\{a=0\})\setminus\mathcal L_{\mathrm{good}}$,
if $t_i(\ell)\in T_i^{\mathrm{det}}$ then $|z_{i,\ell}|\le 1$, and on
$\mathcal E_{\mathrm{bad}}^c$ if $t_i(\ell)\in T_i^{\mathrm{gauss}}$
then $|z_{i,\ell}|\le q^{-\beta}\le1$; since any site $(i,t)\in T_i^{\mathrm{det}}$
satisfies $\sum_{a\ne0}z_{i,(a,t-c_i a)}^2\le 3q^{-1/2}$, Cauchy–Schwarz
shows that removing $(\mathbb F_q^2\setminus\mathcal L_{\mathrm{good}})$
from the full sum $\Sigma_{\mathrm{all}}(X):=q^{-1}\sum_{\ell\in\mathbb F_q^2}[sQ_A(z_\ell)-\tfrac12\sum_i d_i z_{i\ell}^2]$
after subtracting the deterministic horizontal lines
$\mathcal H_{\mathrm{det}}:=\{(0,b):b<\max_i\lfloor(1-u_i)q\rfloor\}$
changes the sum by $o_{q\to\infty}(1)$ on $\mathcal E_{\mathrm{bad}}^c$.
More directly, set
$F(x):=q^{-1}\sum_{\ell\in\mathcal L_{\mathrm{good}}}[sQ_A(z_\ell)-\tfrac12\sum_i d_i z_{i\ell}^2]$.
Because $\sum_{\ell\in\mathbb F_q^2}z_{i\ell}^2\le 4q$ holds pointwise
for every $x\in\{\pm1\}^{nq^2}$, $|F(x)|\le 2n(\|A\|_{\rm op}+d_{\max})=O_{n,d}(1)$
pointwise, so
$$
 \mathbb E\bigl[\max_x D_{q^{-\beta},s}(x)\bigr]
 \ \ge\ \mathbb E\bigl[F(X)\mathbf 1_{\mathcal E_{\mathrm{bad}}^c}\bigr]
        -O_{n,d}(q^{-2\beta})
 \ \ge\ \mathbb E[F(X)]-O_{n,d,\eta}(q^{-2}+q^{-2\beta}).
$$

Now evaluate $\mathbb E[F(X)]$. For the penalty term, $d_i\ge0$,
$\sum_{a\in\mathbb F_q}z_{i,(a,t-c_i a)}^2\le(1+q^{-1/2})^2$ on the
$u_i q+O(1)$ Gaussian sites, and $\sum_{a\ne0}z_{i,(a,t-c_i a)}^2\le 3q^{-1/2}$
on the deterministic sites give
$$
 \frac1q\sum_{\ell\in\mathcal L_{\mathrm{good}}}\frac12 d_i z_{i\ell}^2
 \ \le\ \frac12 d_i u_i+O_{d}(q^{-1/2})
$$
pointwise. For the quadratic term, on any line $\ell=(a,b)\in\mathcal L_{\mathrm{good}}$
and distinct fibers $i<j$:
* if $t_i(\ell)\in T_i^{\mathrm{det}}$ or $t_j(\ell)\in T_j^{\mathrm{det}}$
  (say $t_j(\ell)\in T_j^{\mathrm{det}}$ and $t_i(\ell)\in T_i^{\mathrm{gauss}}$),
  then $\mathbb E[z_{i\ell}]=0$ while $z_{j\ell}$ is deterministic, so
  $\mathbb E[z_{i\ell}z_{j\ell}]=0$; if both lie in deterministic sites,
  $\sum_{\ell\in\mathcal L_{\mathrm{good}}}|z_{i\ell}z_{j\ell}|
  \le(\sum_{t\in T_i^{\mathrm{det}}}\sum_{a\ne0}z_{i,(a,t-c_i a)}^2)^{1/2}
     (\sum_{t'\in T_j^{\mathrm{det}}}\sum_{a\ne0}z_{j,(a,t'-c_j a)}^2)^{1/2}
  \le 3q^{1/2}$, contributing $O_n(q^{-1/2})$ after division by $q$;
* if both $t_i(\ell)\in T_i^{\mathrm{gauss}}$ and
  $t_j(\ell)\in T_j^{\mathrm{gauss}}$, then $(i,t_i(\ell))$ and
  $(j,t_j(\ell))$ share **only** line $\ell$, so for every column pair
  $(u,v)\in\mathbb F_q^2$, $(Y_{i,t_i(\ell),u},Y_{j,t_j(\ell),v})$ is
  bivariate standard normal with covariance
  $\rho_{uv}=q^{-1}\Sigma_{ij}w^{i,t_i(\ell)}_{a,u}w^{j,t_j(\ell)}_{a,v}$.
  By Gaussian integration by parts,
  $g_\eta(\rho):=\mathbb E[\psi_\eta(Y_1)\psi_\eta(Y_2)]$ satisfies
  $g_\eta(0)=0$, $g_\eta'(0)=(\Pr(|G|\le\eta)/\eta)^2$ and
  $|g_\eta''(\rho)|\le C_\eta$ for $|\rho|\le1/2$, whence
  $$
   \mathbb E[z_{i\ell}z_{j\ell}]
   =\frac{1}{q^2}\sum_{u,v\in\mathbb F_q}
      w^{i,t_i(\ell)}_{a,u}w^{j,t_j(\ell)}_{a,v}\,g_\eta(\rho_{uv})
   =\frac{g_\eta'(0)\Sigma_{ij}}{q}+O_\eta(q^{-2}).
  $$
Since $c_i\ne c_j$, as $(a,b)$ ranges over $\mathbb F_q^2\setminus\{a=0\}$,
$(t_i(a,b),t_j(a,b))$ ranges uniformly over all $q(q-1)$ distinct pairs
in $\mathbb F_q^2$, hitting $T_i^{\mathrm{gauss}}\times T_j^{\mathrm{gauss}}$
on $u_i u_j q^2+O(q)$ lines, of which at most $o(q^2)$ lie outside
$\mathcal L_{\mathrm{good}}$. Thus
$$
 \liminf_{q\to\infty}\max_{x\in\{\pm1\}^{nq^2}}D_{q^{-\beta},s}(x)
 \ \ge\ g_\eta'(0)\sum_{1\le i<j\le n}sA_{ij}u_i u_j\Sigma_{ij}
        -\frac12\sum_{i=1}^n d_i u_i.
$$
Letting $\eta\downarrow0$ sends $g_\eta'(0)\to 2/\pi$ and proves (5).

*Part 2.* Take $u=\mathbf 1$ at $d=0$ in (5) to get
$D_s(0)\ge(2/\pi)V_s(A)\ge(2/\pi)P_s(A)$. Testing the correlation
matrices $\Sigma_s=\tfrac12(I_n+sA/\sqrt{n-1})^2\succeq0$ (which satisfy
$(\Sigma_s)_{ii}=\tfrac12(1+(A^2)_{ii}/(n-1))=1$ and
$\sum_{i<j}sA_{ij}(\Sigma_s)_{ij}=\tfrac12 n\sqrt{n-1}+\tfrac{s}{4(n-1)}\operatorname{tr}(A^3)$)
cancels the cubic trace on averaging over $s=\pm1$, giving
$\tfrac12(V_+(A)+V_-(A))\ge\tfrac12 n\sqrt{n-1}$ and
$\tfrac12(D_+(0)+D_-(0))\ge n\sqrt{n-1}/\pi$.

For any fiber fillings $D_1,\dots,D_n$ in $B\in\mathcal S_{nq^2}$,
[affine allocations (4)](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths)
already gives $\liminf_{q\to\infty}a(B)\ge W_*(A)/n^{3/2}$. Under the
$u=\mathbf 1$ spin law $X$ above, decompose
$Q_B(X)=Q_{B^\circ}(X)+\sum_{i=1}^n Q_{D_i}(X_{i,\cdot,\cdot})$; by
[affine allocations (2)](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#2-a-complete-signing-with-prescribed-cross-energies)
and the bivariate normal calculation in Part 1 (with the $q$ horizontal
lines contributing $O_n(q^{-1})$),
$(nq^2)^{-3/2}\mathbb E[sQ_{B^\circ}(X)]=g_\eta'(0)n^{-3/2}\sum_{i<j}sA_{ij}\Sigma_{ij}+O_{n,\eta}(q^{-1})$.
Inside each fiber $i$, distinct sites $(i,t)\ne(i,t')$ use disjoint line
sets and hence have $\mathbb E[X_{i,t,u}X_{i,t',v}]=0$. Within a single
site $(i,t)$, let $E=q^{-1}(w^{i,t})^T w^{i,t}-I_q$, and let
$\lambda_1,\dots,\lambda_q$ be the singular values of $w^{i,t}/\sqrt q$.
Since $\sum_{r=1}^q(\lambda_r^2-1)=0$ and
$-1\le\lambda_r^2-1\le 3q^{-1/2}$ ($q\ge1$),
$\sum_{r=1}^q|\lambda_r^2-1|=2\sum_{\lambda_r>1}(\lambda_r^2-1)\le 6q^{1/2}$
and $\sum_{u,v}E_{uv}^2=\operatorname{tr}(E^2)=\sum_{\lambda_r\le1}(1-\lambda_r^2)^2+\sum_{\lambda_r>1}(\lambda_r^2-1)^2\le 3q^{1/2}+9\le 12q^{1/2}$.
At most $48q^{1/2}$ pairs $(u,v)$ have $|E_{uv}|>1/2$, and on the rest
$|\mathbb E[X_{i,t,u}X_{i,t,v}]|=|g_\eta(E_{uv})|\le g_\eta'(0)|E_{uv}|+C_\eta E_{uv}^2$,
so Cauchy–Schwarz gives $\sum_{u<v}|\mathbb E[X_{i,t,u}X_{i,t,v}]|=O_\eta(q^{5/4})$
per site. Summing over all $nq$ sites bounds
$|\sum_{i=1}^n\mathbb E[sQ_{D_i}(X_{i,\cdot,\cdot})]|=O_{n,\eta}(q^{9/4})=o(q^3)$
uniformly over arbitrary fillings $D_1,\dots,D_n$; dividing by
$(nq^2)^{3/2}=n^{3/2}q^3$ and sending $q\to\infty$ then $\eta\downarrow0$
gives (6).

*Part 3.* Combine Theorem 1(1) with $D_s(d)\ge0$ ($u=0$ in (5)) for the
first branch of (7); combine $W_{*,s}(d)\ge P_s(A)-\tfrac12\sum_{i=1}^n d_i$
with $u=\mathbf 1_S$ in (5) for the second branch; and combine
$W_{*,s}(d)\ge W_{1,s}(d)\ge P_s(A[T])-\tfrac12\sum_{i\in T}d_i$ (profile
$r=\mathbf 1_T$) with $u=\mathbf 1_{T^c}$ in (5) for the third branch,
in which all prices cancel. $\square$

**Remark (Price obstruction on $C_6$ without multi-profile packing).**
Even comparing only the single-profile variance branch of (1) with
$u=\mathbf 1$ in (5) already forces a strict gap on $C_6$: by vertex
transitivity it suffices to test $d_i\equiv d_0\ge0$, where the orbit
$y=(1,\alpha,\dots,\alpha)$ ($\alpha=\min(1,1/d_0)$) gives
$\max_{y\in[-1,1]^6}(Q_{C_6}(y)+\tfrac12 d_0\sum_i(1-y_i^2))\ge 5$ for
$d_0\le1$ and $\ge\tfrac52(d_0+1/d_0)$ for $d_0>1$, while
$D_+(d)\ge 6\sqrt5/\pi-3d_0$. Minimizing their sum over $d_0\ge0$ attains
$\tfrac{5\sqrt5}{\pi}+\tfrac{5\pi}{4\sqrt5}\approx 5.31502>5=\Phi(C_6)$
at $d_0=2\sqrt5/\pi$ (and Theorem 1(1),(3) raises the floor further to
$W_*(C_6)\ge W_3(C_6)=6.3$).

---

## 3. Elementary $C_5$-triangle obstruction near $L$

Let $\mathcal M(A;d^{(+)},d^{(-)}):=\max_{s=\pm1}[\tfrac12\sum_{i=1}^n d_i^{(s)}+W_{*,s}(d^{(s)})+[D_s(d^{(s)})]_+]$
denote the unnormalized numerator in (8)–(9) of
[affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#6-the-open-comparison).

**Theorem 3 (Width-one triangle-packing obstruction at arbitrarily large orders).**
*For every $t>0$ there exist $K<\infty$ and arbitrarily large orders $n$
with complete signings $A\in\mathcal S_n$ satisfying*
$$
 \|A\|_{\rm op}\ \le\ K\sqrt n,\qquad a(A)\ \le\ L+0.99t,             \tag{8}
$$
*such that already at width $k=1$,*
$$
 \frac{W_1(A)}{n^{3/2}}\ \ge\ L+1.21t.                                \tag{9}
$$
*Consequently, on every such source $A$:*

1. *for every sequence of symmetric zero-diagonal fiber completions
   $D_1,\dots,D_n$, the order-$nq^2$ affine lift $B\in\mathcal S_{nq^2}$
   satisfies $\liminf_{q\to\infty}a(B)\ge L+1.21t$;*
2. *for every pair of nonnegative price vectors
   $d^{(+)},d^{(-)}\in[0,\infty)^n$,
   $n^{-3/2}\mathcal M(A;d^{(+)},d^{(-)})\ge L+1.21t$.*

*Furthermore, on the order-$n$ complete signings $A_n$ ($10\mid n$) of
[scalar replication Theorem 1](NOTE_2026-12-14_SCALAR_REPLICATION.md)
with $a(A_n)\to(1-\eta)/2$ ($0<\eta<\eta_0$), one has
$\liminf_{n\to\infty}W_1(A_n)/n^{3/2}\ge(1-\eta/5)/2>(1-\eta)/2$.*

**Proof.** Fix $t>0$ and choose $0<\rho<1$ small enough that
$$
 12\sqrt\rho<0.004t,\qquad L\bigl[1-(1-\rho)^{3/2}\bigr]+4\rho^{3/2}<0.004t,\qquad
 20\rho^{3/2}<0.01t.                                                  \tag{10}
$$
Take orders $m\to\infty$ with $\alpha_m\to L$ and, by
[same-order spectral regularization (1)–(2)](NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md),
complete signings $H\in\mathcal S_m$ with $a(H)\le L+0.002t$ and
$\|H\|_{\rm op}=O_t(\sqrt m)$. Adjoin $k=5r$ new vertices
$J=V_0\sqcup V_1\sqcup V_2\sqcup V_3\sqcup V_4$ in five equal classes of
size $r$ with $k/n\to\rho$ ($n=m+k$). Let $C\in\mathcal S_5$ be the
five-cycle signing ($C_{uv}=+1$ if $u-v\equiv\pm1\pmod5$, $-1$ if
$u-v\equiv\pm2\pmod5$), which satisfies $\Phi(C)=4$. On $J$, define the
block mean matrix $P_{ij}=\lambda C_{uv}$ for $i\in V_u,j\in V_v$
($u\ne v$) and $P_{ij}=0$ inside classes, where
$$
 \lambda:=\frac{0.98t\,n^{3/2}}{4r^2}=O_{t,\rho}(n^{-1/2}).
$$
For large $m$, $|\lambda|\le1$; keep $H$ on $[m]$ and sample all edges in
$J$ and $[m]\times J$ independently with mean $P$ (mean zero on
$[m]\times J$) to write $A=(H\oplus P)+E\in\mathcal S_n$ with
$\|E\|_{\rm op}\le 8\sqrt n$ and $\|E[J]\|_{\rm op}\le 8\sqrt k$ as in
(7) of [orthogonal lift gap](NOTE_2026-12-13_ORTHOGONAL_LIFT_GAP.md#3-the-source).
By multiaffinity, $\Phi(P)=\lambda r^2\Phi(C)=0.98t\,n^{3/2}$, while
$\Phi(E)\le 8\sqrt n\sqrt{mk}+4k^{3/2}$. Together with (10) this yields
(8).

To bound $W_1(A)$ from below, choose $s_*\in\{\pm1\}$ attaining
$P_{s_*}(H)=\Phi(H)\ge(L-o(1))m^{3/2}$. Because $-C$ is isomorphic to
$+C$ under the vertex permutation $u\mapsto 2u\bmod5$, for **either**
sign $s_*\in\{\pm1\}$ there are five $3$-element subsets
$U_0,\dots,U_4\subset\{0,1,2,3,4\}$ (the cyclic translates of $\{0,1,3\}$
for $s_*=+1$, and of $\{0,1,2\}$ for $s_*=-1$) such that each $u\in\{0,\dots,4\}$
belongs to exactly three $U_\alpha$ and each $s_* C[U_\alpha]$ is
switching-equivalent to $+K_3$ (attaining $P_{s_*}(C[U_\alpha])=3$). Let
$T_\alpha:=\bigcup_{u\in U_\alpha}V_u\subset J$ ($|T_\alpha|=3r$). In the
width-one program (2) for $W_{1,s_*}(A)$, set $p_{[m]}=1$ and
$p_{T_\alpha}=1/3$ ($\alpha=0,\dots,4$). Every vertex in $[m]$ has total
weight $1$ and every vertex in $J$ has total weight $3\cdot(1/3)=1$. On
$[m]$, $P_{s_*}(A[[m]])=\Phi(H)\ge((1-\rho)^{3/2}L-o(1))n^{3/2}$. On each
$T_\alpha$, testing the class-constant winning spin $\sigma^{(\alpha)}\in\{\pm1\}^{3r}$
of $s_* C[U_\alpha]$ gives
$$
 P_{s_*}(A[T_\alpha])\ \ge\ 3\lambda r^2-\frac12(3r)\|E[J]\|_{\rm op}
 \ \ge\ 3\lambda r^2-12k^{3/2}.
$$
Summing with weights $1$ and $1/3$ gives
$$
 \frac{W_1(A)}{n^{3/2}}
 \ \ge\ (1-\rho)^{3/2}L+\frac53\cdot\frac34(0.98t)-20\rho^{3/2}-o(1)
 \ =\ (1-\rho)^{3/2}L+1.225t-20\rho^{3/2}-o(1)
 \ >\ L+1.21t
$$
eventually by (10), proving (9). Claims 1 and 2 follow immediately from
(4) of [affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#4-exact-allocation-at-fixed-and-growing-widths)
and Theorem 1(1).

Finally, for the signings $A_n$ ($10\mid n$) of
[scalar replication §§3–4](NOTE_2026-12-14_SCALAR_REPLICATION.md#4-from-real-operators-to-complete-signings),
$M_{A_n}=A_n/\sqrt n$ satisfies $\|M_{A_n}-D_n\|_{\rm op}=o(1)$ where
$D_n=V_n H_* V_n^T+E_n$, $H_*=(1-21\eta/5)I_5+2\eta C$ on five equal
classes $V_0,\dots,V_4$ of size $n/5$, and $E_n=(I-P_5)R_n(I-P_5)$
vanishes on every vector constant on each of the five classes. For each
balanced triple $U_\alpha\subset\{0,\dots,4\}$ of $+C$, let
$T_\alpha=\bigcup_{u\in U_\alpha}V_u$ ($|T_\alpha|=3n/5$) and let
$x^{(\alpha)}\in\{\pm1\}^{T_\alpha}$ be the class-constant winning spin,
extended by zero on $J\setminus T_\alpha$. Because the zero-extended
vector is constant on all five classes, $E_n x^{(\alpha)}=0$ and its
five-class mean vector $y^{(\alpha)}\in\{-1,0,1\}^5$ satisfies
$\|y^{(\alpha)}\|_2^2=3$ and $(y^{(\alpha)})^T C y^{(\alpha)}=6$. Thus
$$
 \frac{2P_+(A_n[T_\alpha])}{n^{3/2}}
 \ \ge\ \frac15\Bigl[3\Bigl(1-\frac{21}{5}\eta\Bigr)+12\eta\Bigr]-o(1)
 \ =\ \frac35-\frac{3}{25}\eta-o(1);
$$
assigning weight $1/3$ to each $T_0,\dots,T_4$ yields
$2W_1(A_n)/n^{3/2}\ge\tfrac53(\tfrac35-\tfrac{3}{25}\eta)-o(1)=1-\eta/5-o(1)$,
whereas $2a(A_n)\to 1-\eta$. $\square$

---

## 4. Scope

* **What changes.** Theorem 1 shows that adding nonnegative diagonal
  prices in (8)–(9) of [affine allocations](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md)
  never lowers the main allocation term below $W_*(A)$, identifies
  $W_{1,s}(A)=P_s(A)$ with Bondareva–Shapley core nonemptiness, determines
  $W_1(C_6)=W_2(C_6)=6$ and $W_3(C_6)=63/10$, and certifies
  $W_1(A)>\Phi(A)$ on every exact Boolean minimizer for $5\le n\le10$ and
  $n=14,15$ (with $W_1(A)/n^{3/2}>1/2$ on all exact minimizers of orders
  $7,10,15$). Theorem 2 resolves negatively whether the unpriced
  small-coefficient residual $D_s(0)$ can vanish on any signing, giving
  $D_s(0)\ge(2/\pi)V_s(A)$ and explicit subset-price lower bounds
  required for (8)–(9). Theorem 3 gives an elementary width-one
  all-orders obstruction showing that neither the affine-line blow-up nor
  its priced bound (8)–(9) can preserve any threshold above $L$ across
  bounded-norm near-minimizers.
* **What remains open.** Theorem 3 plants a positive fixed excess
  $0.99t>0$ above $L$, and the exact-minimizer gaps $W_1(A)>\Phi(A)$
  certified in Theorem 1(3) cover finite orders up to $15$. Whether
  exact global minimizers along an infinite sequence $\alpha_{n_j}\to L$
  satisfy $\lim_{j\to\infty}(W_*(A_{n_j})-\Phi(A_{n_j}))/n_j^{3/2}=0$
  (and admit prices meeting Theorem 2(3) without inflating (1)), or
  whether a non-orthogonal multi-scale replication avoids the fractional
  packing gain on arbitrary minimizers, remains **OPEN**, as does $H=L$.
