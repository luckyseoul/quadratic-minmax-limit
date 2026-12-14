# Random restrictions at positive density and the cost of revealing a deletion

14 December 2026. Draft for independent review. The original limit is open.

Let $A$ be a symmetric complete signing of order $N$, with diagonal
zero. Use $Q_A=x^T A x/2$, $P_s(A)=\max_x s Q_A(x)$ for $s=\pm1$,
$\Phi(A)=\max_s P_s(A)$, $a(A)=\Phi(A)/N^{3/2}$ and
$\alpha_N=\min_A a(A)=m_N/N^{3/2}$. Put $L=\liminf\alpha_N$ and
$H=\limsup\alpha_N$.

The [September sampling result, §§4–6](NOTE_2026-09-05_INDUCED_OPTIMIZER_RESTRICTIONS.md)
transfers the independent-sign greedy bound to a uniform $t$-subset
when $t^2=o(\log N)$. Here we get a lower tail up through **a fixed
positive fraction of the host**. There is no independence assumption
on the edge signs. The new ingredient is to pay for the effect of the
current spin on the future scores of all remaining vertices.

The conclusions point in two different directions.

* For $t\to\infty$ and $t=o(N)$ we obtain
  $m_N-m_{N-t}\ge(2\sqrt{2/\pi}/3-o(1))t^{3/2}$.
  The coefficient is about $0.531923$. It is a gain for adding a
  small block to a large order. It is **not** a lower bound for $L$.
* Even arbitrarily close to $L$, averaging the one-vertex savings
  need not recover three quarters of the saving obtained before
  the spin sees the deletion. This holds for complete signings and
  for their actual Gibbs laws at a decreasing temperature. It leaves
  open the **best** deletion and the effect of **exact** optimization.

## 1. A finite bound for a deterministic host

Let $S$ be a uniform $t$-subset with $1\le t<N$. For a simple
symmetric walk $W_j$ started at zero and a cap $b>0$ put
$$
 B_t(b)=\sum_{j=0}^{t-1}\mathbb E\min(|W_j|,b),\qquad
 D_{N,t}=4\Phi(A)\sum_{j=0}^{t-1}
              \frac{t-j-1}{(N-j)(N-j-1)}.
$$
Then for $\lambda>0$,
$$
 \Pr\left\{\min_s P_s(A[S])\le B_t(b)-D_{N,t}-\lambda\right\}
 \le 2\exp\left(-\frac{2\lambda^2}{9 b^2 t}\right).                 \tag{1}
$$
Also, for each fixed $s$, without the cap,
$$
 \mathbb E P_s(A[S])\ge\sum_{j<t}\mathbb E|W_j|-D_{N,t}.            \tag{2}
$$
The factor 4 in $D$ can be replaced by using $\|A\|_{\infty\to1}$
in place of $4\Phi(A)$, by polarization as in the sampling result.

**Proof.** Draw vertices one by one uniformly without replacement
and assign a spin irrevocably on each arrival. Fix an orientation $s$.
After $j$ choices let $R$ be the remaining set, $r=N-j$, $l=t-j$,
and $H_i=\sum_{v\notin R} A_{iv}x_v$ for $i\in R$.
For $h\in\mathbb Z$ define
$$
 f_k(h)=\mathbb E\min(|h+W_k|,b),\quad
 F_l(h)=\sum_{k=0}^{l-1} f_k(h),\qquad F_0=0 .
$$
For $l\ge1$ use the symmetric difference
$G_l(h)=(F_{l-1}(h+1)-F_{l-1}(h-1))/2$.
It has absolute value at most $l-1$ by the Lipschitz bound on $f_k$.
The walk recursion is exactly
$$
 F_{l-1}(h+u)=F_l(h)-f_0(h)+uG_l(h),\quad u=\pm1.                    \tag{3}
$$

Take as potential the oriented score on the chosen vertices plus
$r^{-1}\sum_{i\in R}F_l(H_i)$. Its initial value is $B_t(b)$ and the
terminal value is the actual oriented score. Overbars below denote
averages over $R$ before the choice. Write $f_i=f_0(H_i)$,
$P_i=F_l(H_i)-f_i$ and
$$
 d_v=\frac1{r-1}\sum_{i\in R\setminus\{v\}} A_{iv}G_l(H_i).
$$
If $v$ arrives, choose $x_v$ to agree with $sH_v+d_v$ (either
choice at zero). By (3) the change of potential is exactly
$$
       |sH_v+d_v|-\bar f+\frac{\bar P-P_v}{r-1}.                    \tag{4}
$$
In particular it is bounded below by
$$
       Z_v=f_v-\bar f+\frac{\bar P-P_v}{r-1}
                             -\min(|d_v|,b).
$$
Indeed the absolute value in (4) is at least both zero and
$f_v-|d_v|$. For the uniform next vertex,
$$
 \mathbb E[Z_v\mid\text{past}]
       \ge-\frac{\sum_{v\in R}|d_v|}{r}
       \ge-\frac{4\Phi(A)(l-1)}{r(r-1)} .                          \tag{5}
$$
For the last step extend the vector of differences by zero outside
$R$, use $A_{vv}=0$, and apply the bilinear bound. This step is
uniform in all previous choices, including their dependence on $A$.

The conditional range of $Z_v$ has length at most
$b+(l-1)b/(r-1)+b\le3b$. Subtract its conditional mean and apply
the bounded-range exponential estimate at each step. Explicitly a
centered variable of range length $d$ has log moment generating
function at most $\theta^2d^2/8$ by the variance bound under each
exponential tilt and two integrations. Iterate at negative $\theta$
and optimize to bound a downward deviation of $\lambda$ by
$\exp(-2\lambda^2/(9b^2t))$. Sum (4)–(5) and use a union bound for
the two orientations. The terminal set is uniform regardless of
the choices of spins, proving (1). Taking expectations and then
$b\to\infty$ proves (2).

## 2. Consequences for actual minima and random sampling

By [the walk calculation, (21)–(22)](NOTE_2026-09-05_INDUCED_OPTIMIZER_RESTRICTIONS.md),
$\sum_{j<t}\mathbb E|W_j|=g_*t^{3/2}+O(\sqrt t)$, where
$g_*=2\sqrt{2/\pi}/3$. For $b=M\sqrt t$ Hoeffding's bound and a
tail integral give
$$
 0\le \sum_{j<t}\mathbb E|W_j|-B_t(b)
 \le t\int_b^\infty 2e^{-u^2/(2t)}\,du
 \le (2/M)e^{-M^2/2}t^{3/2}.
$$
For $a(A)\le C$ and $u=t/N$,
$$
                 D_{N,t}/t^{3/2}\le\frac{2C\sqrt u}{(1-u)^2}.        \tag{6}
$$
In fact the denominators are at least $(N-t)^2$ and the numerators
sum to $t(t-1)/2$. Hence for any fixed $\epsilon>0$ and all large
$t$ the probability of either oriented maximum divided by $t^{3/2}$
falling below $g_*-2C\sqrt u/(1-u)^2-\epsilon$ is at most
$2e^{-c_\epsilon t}$. First choose $M$ large depending on $\epsilon$,
then use $\lambda=\epsilon t^{3/2}/3$. This applies also to the
minimum of the two scores.

In particular if $a(A)\le1$, $t\le N/10000$ and $t$ is sufficiently
large, we have
$$
 \Pr\{\min_s P_s(A[S])\le0.505\,t^{3/2}\}\le2e^{-10^{-7}t}.           \tag{7}
$$
Indeed use $M=4$, $\lambda=0.003 t^{3/2}$, $g_*>0.531$ and
$2e^{-8}/4<0.0002$. The normalized drift is below $0.02001$.
The walk error is eventually below $0.001$.
A union bound excludes success by $\exp(o(t))$ candidate sets of
uniform marginals even with arbitrary dependence. This does not
exclude selection of atypical sets after examining the host.

Take an exact minimizing host of order $N$, so $a(A)\le1$ by
[CORE §3](../CORE.md#3-an-elementary-all-orders-upper-bound).
For any subset choose a best spin on the complement, and use the
orientation it determines on the subset. Reversing the entire
subset spin makes the cross term favorable. Hence
$$
 m_N\ \ge\ m_{N-t}+\max_{|S|=t}\min_s P_s(A[S]).
$$
This is the [same assembly as in the centered field comparison](NOTE_2026-12-14_CENTERED_FIELDS.md#4-consequences-across-orders).
Here a set attaining the probabilistic lower bound exists. We obtain
$$
 \frac{m_N-m_{N-t}}{t^{3/2}}
       \ \ge\ g_*-\frac{2\alpha_N\sqrt{t/N}}{(1-t/N)^2}-o(1)        \tag{8}
$$
uniformly for $t\to\infty$, $t<N$. In particular the coefficient
is at least $g_*-o(1)$ for $t=o(N)$. For large $t/N$ one should
use the earlier estimates instead. The proof of (8) does not use
the Gaussian expansion or either new numerical endpoint draft.

## 3. What this rules out for deleting one vertex

The [price test, (10)](NOTE_2026-12-14_VERTEX_PRICES.md#5-the-deletion-threshold-as-a-fraction-of-the-hidden-saving)
uses the best deletion of a minimizing signing. A tempting shortcut
is to show that even the **average** deletion saves enough for every
signing near $L$. This shortcut is false at a quantitative scale.

Let $T(A)$ be either $\Phi(A)$ or the symmetric pressure in energy
units
$$
 T_\beta(A)=\beta^{-1}\log\mathbb E_{\sigma,x}
                 \exp(\beta\sigma Q_A(x)),\qquad \beta>0,
$$
where $\sigma,x$ are independent fair signs. Write $a_T(A)=T(A)/n^{3/2}$
at order $n$. If the pressure is used the **same raw** $\beta$ is
used on a restriction. Put $A^{-i}=A[[n]\setminus\{i\}]$ and
$$
 \bar\rho_T(A)=
     \frac{n^{-1}\sum_i(T(A)-T(A^{-i}))}{2T(A)/n}.
$$
For $T=\Phi$ the denominator is exactly the one-vertex hidden
saving. The denominator for pressure is just a normalization.

**Counterexample to the average bound.** For each $0<\delta<0.004$
there are arbitrarily large $n$ with complete signings satisfying
$$
 a(A)\le L+\delta,\qquad
               \bar\rho_T(A)\le3/4-\delta/100000.                  \tag{9}
$$
For pressure one may choose a sequence with $\beta\to0$ and
$\beta\sqrt n\to\infty$. The examples need not be the same for
the two objectives. One can even take $\delta\to0$ with the loss
in (9) much larger than $1/\log^2 n$.

**Proof.** Start with exact minimizers of orders $N$ tending to infinity
along $\alpha_N\to L$. Delete a uniformly chosen remaining vertex at
each step, stopping no later than $k=\lfloor N/10000\rfloor$.
For the pressure objective take $\beta=N^{-1/4}$ throughout this run.
At every order $n\ge k$ and on every signing,
$$
 0\le a(A)-a_T(A)\le \frac{(n+1)\log2}{\beta n^{3/2}}=O(N^{-1/4})   \tag{10}
$$
in this case, by a single maximizing term in the average. For the
other objective the difference vanishes.

Stop on first reaching $a_T\ge L+\delta/2$ or at $k$. The expected
stopped value is at least $L+\delta/2-o(1)$ by (7), (10),
nonnegativity, and $L\le1/2$ from [CORE](../CORE.md). Indeed generate
the whole random order in advance. Failure to reach the level
requires the last, unconditionally uniform $k$-set also to be below
it. No assertion of uniformity conditional on survival is needed.
The starting value tends to $L$.

For sufficiently large $N$ some pre-stop state of positive probability
has expected one-step increase at least $\delta/(3N)$. Otherwise
summing the expected increments of the stopped process gives a
total increase at most $\delta/3$. Call this state $A$ of order $n$.
Then $a_T(A)<L+\delta/2$, $n>N/10000$, and (10) gives $a(A)<L+\delta$.
For the actual next uniform deletion at this state,
$$
 \begin{aligned}
 \bar\rho_T(A)
 &=\frac n2\left[1-(1-1/n)^{3/2}
       \left(1+\frac{\mathbb E[a_T(A^{-i})]-a_T(A)}{a_T(A)}\right)\right]\\
 &\le \frac34-\frac{n\delta(1-1/n)^{3/2}}{6N a_T(A)}
 \ \le\ \frac34-\frac{\delta}{100000}.
 \end{aligned}
$$
Here $a_T(A)>0$ at these orders, $a_T(A)<1$, and the first inequality
uses convexity of $(1-x)^{3/2}$. This proves (9). For the last
claim choose $\delta_j\downarrow0$ and take $N$ sufficiently large
at each stage that $\delta_j\log^2 k\to\infty$. In particular the
signings in these sequences have $a(A)-\alpha_n\to0$.

## 4. The remaining pressure test on exact minimizers

Let $\mu$ be the actual Gibbs law of $(\sigma,x)$ proportional to
$\exp(\beta\sigma Q_A(x))$, let $x^i$ flip spin $i$, and let
$\nu_i$ be the Gibbs law on $A^{-i}$ with a fresh fair spin at $i$.
Use $h_i=\beta\sum_{j\ne i}A_{ij}x_j$, $e_i=\mathbb E_\mu h_i\tanh h_i$
and $p_i=\beta(T_\beta(A)-T_\beta(A^{-i}))$. Then
$$
 \begin{aligned}
 e^{-p_i}
   &=\sum_{\sigma,x}\sqrt{\mu(\sigma,x)\mu(\sigma,x^i)}
     =\mathbb E_\mu\operatorname{sech}(h_i),\\
 D(\mu\Vert\nu_i)&= e_i-p_i,\qquad
 \bar e:=\frac1n\sum_i e_i
       =\frac{2\beta}{n}\mathbb E_\mu[\sigma Q_A(x)]
       \ge\frac{2\beta}{n}T_\beta(A).                              \tag{11}
 \end{aligned}
$$
The geometric mean eliminates exactly the edges at $i$. Conditioning
on $\sigma,x_{-i}$ gives both the hyperbolic secant and the signed
field expectation. The entropy identity is
[the September row-reset identity (8)](NOTE_2026-09-05_QUARTIC_PROFILE_ROW_RESET.md)
and also follows by taking the log density ratio. The inequality is
nonnegativity of relative entropy from uniform measure.
Equation (9) consequently rules out the bound
$\frac1n\sum_i D(\mu\Vert\nu_i)\le(1/4+O(1/\log^2 n))\bar e$
on all asymptotically optimal inputs in this temperature range.

**Exact quantifiers under oscillation.** If $L<H$, for every fixed
$D>0$ there exist $n\to\infty$, $\beta\to0$ with $\beta\sqrt n\to\infty$
and $1/(\beta\sqrt n)=o(1/\log^2 n)$, such that every exact minimizer
of $T_\beta$ at these parameters has $a(A)\to L$ and
$$
       p_i\ \le\ (3/4-D/\log^2 n)\,\bar e
                       \quad\text{for every vertex }i.               \tag{12}
$$
Thus it would suffice to beat (12) at **one vertex** for one exact
minimum at every such pair of parameters near $L$ and a fixed $D$.
This is open. Equation (9) alone neither establishes (12) nor rules it out.

**Proof.** Take triples $u<v<w$ with $u\to\infty$,
$\alpha_u,\alpha_w\ge a_0>L$ fixed and $\alpha_v\to L$.
Fix $\beta=u^{-1/4}$ on the whole window $[u,w]$. Let
$f(k)=\min_{|A|=k} a_{T_\beta}(A)$, using $|A|$ here for the order.
By the first inequality and the explicit upper error in (10),
$f(k)=\alpha_k+O(u^{-1/4})$ uniformly there.
Choose $n$ minimizing $f(k)-c/\log k$ on the window for $c=4(D+1)$.
As in the [vertex-price argument, §2](NOTE_2026-12-14_VERTEX_PRICES.md#2-what-a-gap-forces-even-under-arbitrarily-slow-drift),
$f(n)\to L$ and $n$ is interior for all large windows. Every
minimizer of this pressure at $n$ has $a(A)\to L$. We also have
$\beta\sqrt n\ge n^{1/4}$. The use of the same raw temperature
throughout avoids differentiating an optimizing signing.

For every vertex $i$ the pressure of the remaining signing is at
least $(n-1)^{3/2}f(n-1)$, with
$f(n-1)\ge f(n)+c(1/\log(n-1)-1/\log n)$. Thus
$$
 \frac{p_i}{\bar e}
 \le\frac n2(1-(1-1/n)^{3/2})
 -\frac{cn}{2f(n)}(1-1/n)^{3/2}
                \left(\frac1{\log(n-1)}-\frac1{\log n}\right).
$$
The first term is at most $3/4$ and the subtracted part is
$(c/(2L)+o(1))/\log^2 n$, proving (12). This use of a slowly
cooled pressure minimum is distinct from assuming a norm minimizer
is a pressure minimizer.

**Scope.** The [finite checks](walk_restrictions_20261214/result.json)
test the recurrence and drift, both signs, the probability constants,
and the partition-function identities. No sampling experiment is
used to prove a limit. The new estimate improves the small-block
coefficient, but the target gain of order $t\sqrt N$ remains larger
than $t^{3/2}$ when $t=o(N)$. The counterexample concerns an
average over vertices of near-minima. A worst-case statement on
exact minimizing signings would require another argument.
