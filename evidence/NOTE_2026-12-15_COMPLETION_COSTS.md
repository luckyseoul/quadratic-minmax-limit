# Common temperatures for the spins and the missing edges

15 December 2026. Analytic draft for independent review.

[The entropy prices](NOTE_2026-12-15_SIGNING_PRICES.md) permit an
adaptive edit. We now integrate out the deleted edges completely.
If the normalized minimum oscillates, then with high probability
the **same** low-score signing passes both tests below at common
temperatures, for every size $t$ up to half its order.

* Restoring $t$ deleted vertices to the surviving graph costs at
  most the selected linear price minus a quadratic term.
* Adding $t$ fresh vertices to the full graph costs at least that
  linear price plus a quadratic term.

The cost includes the relative entropy of the new signs. Section 4
expresses the difference using two independent extensions of the same
graph and their joining edges. Only the separate tests retain the
sign of the bias. See §5 for a way to use the comparison and for
its limitation.

## 1. Keeping two raw temperatures fixed

Use complete signings $A$ on $n$ vertices, $d_n=\binom n2$,
$Y_A=s\sum_{i\lt j} A_{ij}x_i x_j$, $\Phi(A)=\max_{s,x}Y_A$,
$\alpha_n=\min_A\Phi(A)/n^{3/2}$ and $L,H$ the lower and upper
limits of $\alpha_n$. The reference laws $u$ on $(s,x)$ and $U_n$
on $A$ use independent fair signs. Use natural logarithms. For
spin temperature $T$ and edge temperature $S$, put
$$
 \begin{aligned}
 W_A(T)&=T\log\mathbb E_u e^{Y_A/T},&
 V_n(T,S)&=-S\log\mathbb E_{U_n} e^{-W_A(T)/S},\\
 M(n)&=\inf_{T\ge0,\,S\gt0}
 \left(V_n(T,S)+\frac{K^2T^3}3+\frac1{3K^4 S^3}\right),&
 f(n)&=M(n)/n^{3/2}.
 \end{aligned}                                                       \tag{1}
$$
Use $W_A(0)=\Phi(A)$, $K\ge1000$ fixed, $M(0)=M(1)=0$, and
$f(n)$ only for $n\ge2$. The two penalties are independent of the
order. At any fixed temperatures $W$ is nondecreasing under
extension by averaging the new spins, so $V_n$ and $M(n)$ are
nondecreasing in $n$. The elementary bounds are
$$
      \alpha_n-1/K\le f(n)\le\alpha_n+1/K .                           \tag{2}
$$
Indeed $W_A\ge\Phi(A)-Tn\log2$ by an antipodal pair and
$V_n\ge\min W_A$. Minimize the resulting cubic as in
[the one-temperature argument (3)](NOTE_2026-12-15_CUBIC_TEMPERATURE.md).
For the upper bound take $T=0$, $S=1/(K\sqrt n)$ and use one
minimizing signing, paying $S d_n\log2$ in $V_n$.

For each $(T,S)$ let $P_n$ be the law with density
$e^{(V_n-W_A)/S}$ relative to $U_n$. For $T\gt0$ write $\mu_A$
for the law of the spins of density $e^{(Y_A-W_A)/T}$ relative
to $u$. For all sufficiently large $n$ there is an interior
minimizer of (1), and **every** minimizer satisfies
$$
 \begin{aligned}
 K^2T^2&=\mathbb E_{P_n}D(\mu_A\Vert u)=:D_x,
 &\frac1{K^4S^4}&=D(P_n\Vert U_n)=:D_e,\\
 \frac{\sqrt n}{30K}&\le T\le\frac{\sqrt n}K,
 &\frac1{K\sqrt n}&\le S\le\frac{C}{K\sqrt n}.
 \end{aligned}                                                       \tag{3}
$$
Here $C$ is an absolute finite constant. Consequently
$$
        M(n)=\mathbb E_{P_n}\mathbb E_{\mu_A}Y_A
                   -\tfrac23 TD_x+\tfrac43 SD_e .                   \tag{4}
$$

**Proof.** Since $0\le D(\mu_A\Vert u)\le n\log2$ by the same
antipodal pair, differentiation in $T$ gives
$\partial_T V_n=-\mathbb E_{P_n}D(\mu_A\Vert u)$. The right
derivative at zero is strictly negative for $n\ge2$ because the
uniform spin mass at the maximum is less than one for every $A$.
The infimum can be restricted to $T\le\sqrt n/K$. Differentiation
in $S$ gives $\partial_S V_n=D(P_n\Vert U_n)$.
The penalty excludes $S\downarrow0$. As $S\to\infty$, $V_n$
tends to $\mathbb E_{U_n} W_A$ uniformly over this compact
$T$-interval for fixed $n$, by the exponential expansion for bounded
$W_A$. For large $n$ this endpoint cannot attain the infimum.
The [quadratic lower tail (7)](NOTE_2026-12-15_QUADRATIC_LOWER_TAIL.md)
at $z=0.58\lt 2/\pi$ gives
$\mathbb E_{U_n}\Phi(A)\ge(0.58-o(1))n^{3/2}$. Subtract at most
$n^{3/2}(\log2)/K$ and compare to (2) and [CORE](../CORE.md).
Continuity proves attainment and the first line of (3).
Substituting the entropy identities for $V_n$ and $W_A$ gives (4).

The bound $D_e\le d_n\log2$ gives the lower bound for $S$.
Also $\mathbb E_{P_n}\Phi(A)\le M(n)+T n\log2\le0.51 n^{3/2}$
eventually. Markov's inequality gives $P_n$-mass at least $1/10$
to $\Phi(A)\le0.58 n^{3/2}$. Its $U_n$-mass is at most
$e^{-c_0n^2}$ for some absolute $c_0\gt0$ by the same lower tail.
Coarsen the relative entropy to this event to get
$D_e\ge c_0 n^2/10-\log 2$. This proves the upper bound for $S$.

To bound $T$ from below, use the sharper tail
$$
       P_n\{W_A\gt V_n+z S\}\le e^{-z}.
$$
At $z=n$, the upper bound on $S$, (2) and
$\Phi(A)\le W_A+T n\log2$ show that
$\Phi(A)\le(3/5)n^{3/2}$ with probability at least $1-e^{-n}$
eventually. On this event
$\Phi(A)-\mathbb E_{\mu_A}Y_A\le T n\log2\lt n^{3/2}/100$.
The [entropy estimate in §2](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#2-a-dimension-independent-temperature-range)
then gives $D(\mu_A\Vert u)\gt n/400$. Thus $D_x\ge(1-e^{-n})n/400$, which proves (3).

## 2. A price common to deletion and extension

Suppose $L\lt H$. Fix $K\ge1000$ with $2/K\lt H-L$.
For either $\sigma=\pm1$ and every fixed $b\gt0$ one may choose
orders $n\to\infty$ with $f(n)\to\liminf f$ and, at **any**
minimizing temperatures from (3), simultaneously for all $k\ge0$,
$$
 \begin{aligned}
 V_k(T,S)&\ge V_n(T,S)+p(k-n)+g(k,n),\\
 p&=\frac{3M(n)}{2n}+\frac{\sigma b\sqrt n}{\log^2 n},\qquad
 g(k,n)=\frac1{10}\frac{(k-n)^2}{\sqrt{n+k}}.
 \end{aligned}                                                       \tag{5}
$$
Indeed (2) gives a gap and $\liminf f\gt0.31$. Apply the
[selection proof of (7)](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#3-comparing-every-order-without-rescaling)
to $M$. It uses nonnegativity, monotonicity of $M$, the gap
and the lower bound on $\liminf f$. The same two penalties
at $T,S$ cancel. For clarity, no joint convexity or uniqueness
of the minimizing temperatures is needed.

Fix these temperatures in **every** subsequent expression, even
on different orders. For a base $B$ on $k$ vertices let $a$ be
the set of new signs needed to add $t$ vertices, including their
internal edges. Write $Ba$ for the complete extension and set
$$
 \begin{aligned}
 X_B(a)&=W_{Ba}-W_B\ge0,\qquad
 C_t(B)=-S\log\mathbb E_{a\ {\rm fair}} e^{-X_B(a)/S},\\
 \pi_B(a)&=U(a)e^{(C_t(B)-X_B(a))/S}.
 \end{aligned}                                                       \tag{6}
$$
The dependence of $\pi_B$ on $t$ is implicit. The law is the
conditional distribution of the new signs under $P_{k+t}$. The
cost is the minimum of $\mathbb E X_B+S D(\cdot\Vert U)$ over
all laws on the new signs, attained by $\pi_B$.
Let $R_{k,t}$ be the marginal of $P_{k+t}$ on $B$.
Summing over the new signs gives
$$
  \frac{R_{k,t}(B)}{P_k(B)}
  =\exp\left(\frac{V_{k+t}-V_k-C_t(B)}{S}\right).                     \tag{7}
$$

For $A\sim P_n$ put $B=A[[n]\setminus I]$ with $|I|=t$, and
$u_t=\log\binom nt+5\log n$. With probability at least $1-2n^{-4}$,
for **all** $1\le t\le n/2$ and all such $I$,
$$
 \begin{aligned}
  C_t(B)&\le pt-g(n-t,n)+S u_t,\\
  C_t(A)&\ge pt+g(n+t,n)-S u_t .
 \end{aligned}                                                       \tag{8}
$$
In fact apply Markov to $P_{n-t}(B)/R_{n-t,t}(B)$ for the first
and $R_{n,t}(A)/P_n(A)$ for the second. Each has expectation one.
Use (5), (7) and a union bound. The error
$S u_t=O_K(t\log n/\sqrt n)$ is $o(t\sqrt n/\log^2 n)$ uniformly.
The quadratic terms dominate it for $t/\log n\to\infty$.

For instance one can strengthen the first inequality to
$$
 C_t(B)+W_B-W_D\le pt-g(n-t,n)+S(u_t+\log m_t)                         \tag{9}
$$
simultaneously over an allowed relation $B\mapsto D$ with at most
$m_t$ preimages for each $D$ as in
[the adaptive comparison (4)](NOTE_2026-12-15_SIGNING_PRICES.md#3-a-simultaneous-comparison-for-adaptive-choices).
Include the identity if both versions are needed, with $m_t$
increased by one. In the same Markov argument replace
$P_{n-t}(B)$ by the sum of $P_{n-t}(D)$ over the relation.
For the second inequality use the same idea with
$R_{n,t}(D)$ in the numerator. This gives
$W_D-W_A+C_t(D)\ge pt+g(n+t,n)-S(u_t+\log m_t)$ with the
preimage count now at order $n$. Either relation can be specified
separately for each set. No temperature on an output is reoptimized.

## 3. A comparison on one base

There is also an exact mean version of (8). For $k=n-t$,
$R=R_{k,t}$ and $B\sim R$, draw $a$ from $\pi_B$. Then $Ba\sim P_n$,
and (7) gives
$$
 \begin{aligned}
 \mathbb E C_t(B)&=V_n-V_k-S D(R\Vert P_k),\\
 \mathbb E C_t(Ba)&=V_{n+t}-V_n+S D(P_n\Vert R_{n,t}).
 \end{aligned}                                                       \tag{10}
$$
Both divergences increase the required mean difference under (5).
The law for the comparison is essential. Sampling $B$ from $P_k$
instead gives the other sign for the correction to the first mean.

Let $a'$ be a second, conditionally independent draw from $\pi_B$.
Write $J$ for $t^2$ new fair joining signs independent of both
blocks, and $Baa'J$ for the complete signing of order $n+t$. Define
$$
        D_B(a,a',J)=W_{Baa'J}+W_B-W_{Ba}-W_{Ba'} .                   \tag{11}
$$
Conditioning on $B,a$,
$$
 \mathbb E_{a',J}e^{-D_B(a,a',J)/S}
       =e^{(C_t(B)-C_t(Ba))/S}.
$$
Multiplication by $e^{(V_n-V_k-C_t(B))/S}$ and integration in
$B\sim R,a\sim\pi_B$ gives the identity
$$
 e^{-(V_{n+t}+V_k-2V_n)/S}
     =\mathbb E_{B\sim R,\,a,a'\sim\pi_B,\,J}
        \left[\frac{R(B)}{P_k(B)} e^{-D_B(a,a',J)/S}\right].          \tag{12}
$$
The expectation on the right is at most
$e^{-(g(n+t,n)+g(k,n))/S}$ under (5). With $g(n+t,n)+g(k,n)$
abbreviated by $G_t$, it follows in particular that for every $w\ge0$
$$
      \Pr\{D_B(a,a',J)\le G_t-w S\}\le e^{-w/2}.                      \tag{13}
$$
Use Cauchy–Schwarz on the event with reciprocal weights $R/P_k$
and $P_k/R$, the latter of mean one. This bound is under the
two conditional draws with a common base, with **no** weight
$R/P_k$ left inside the probability. By (3), $G_t/S\ge c_K t^2$
for $1\le t\le n/2$ and some $c_K\gt0$. In particular a deficit
by half the quadratic term is exponentially unlikely in $t^2$.
More generally any change of the conditional law on $a',J$ given
$B,a$ with average relative entropy $h$ costs at most $S h$ in
the lower bound on the mean of (11), by the variational inequality
and (10). In particular one may design the joining signs after
seeing both blocks, at cost at most $S t^2\log2$.

## 4. Separating spin overlap from the joining edges

For a fixed base $B$ and extension $a$, define
$$
   L_a(s,x)=\mathbb E_y e^{(Y_{Ba}(s,x,y)-Y_B(s,x))/T},\qquad
   l_a=L_a/\mathbb E_{\mu_B}L_a .
$$
The new spins $y$ here are uniform and independent. Write
$Z_{a,a'}=\mathbb E_{\mu_B}l_a l_{a'}\gt0$. Before any joining
edges, the expression in (11) is $T\log Z_{a,a'}$. Let $\nu$ be
the spin law of this graph without the joining edges. It has
base marginal proportional to $l_a l_{a'}$ relative to $\mu_B$.
Conditionally on the base spin and orientation the two new spin
blocks are independent with their respective tilted laws. Thus
$$
 D_B(a,a',J)=T\log Z_{a,a'}+
               T\log\mathbb E_\nu e^{s y^T J y'/T}.                  \tag{14}
$$
There is a single orientation $s$. Jensen, first in the fair joining
edges and then in $a,a'$, gives
$$
 \begin{aligned}
 \mathbb E_{a,a',J}[D_B\mid B]
 &\le T\log\left(1+\mathrm{Var}_{\mu_B}
        \left(\mathbb E_{a\sim\pi_B} l_a\right)\right)
                  +t^2T\log\cosh(1/T).
 \end{aligned}                                                       \tag{15}
$$
This upper bound alone is too large. The second coefficient is
asymptotic to $1/(2T)$, which can far exceed $G_t/t^2$.

For $t=1$ view $a,a'$ as rows of length $n-1$. Put
$\beta=1/T$, $v=\tanh\beta$, $h_a=\beta a\cdot x$ and
$$
    H_{a,a'}=\mathbb E_{\mu_B}
          s\, l_a l_{a'}\tanh h_a\tanh h_{a'},\qquad
    l_a=\frac{\cosh h_a}{\mathbb E_{\mu_B}\cosh h_a}.
$$
Then (14) gives the exact best choice of the joining sign,
$$
  \min_J D_B=T\log\left(\cosh\beta\,(Z_{a,a'}-v|H_{a,a'}|)\right).
$$
Taking that choice costs at most $S\log2$ in (10)–(12), so
$$
 \begin{aligned}
  v\,\mathbb E|H_{a,a'}|
   &\le 1+\mathbb E_B\mathrm{Var}_{\mu_B}(\mathbb E_{a\sim\pi_B}l_a)
       -\frac{\exp((G_1-S\log2)/T)}{\cosh\beta}.                      \tag{16}
 \end{aligned}
$$
Here $\mathbb E_B$ uses $R$ and the inner expectation keeps
$B$ fixed. To see (16), the lower bound on $\mathbb E\min_J D_B$
is $G_1-S\log 2$ by the conditional variational inequality after
(13). Apply Jensen to its exact formula. The two divergences in
(10) could also be added to $G_1/S$ in this argument. In contrast
to a product assumption on two row costs, $Z_{a,a'}$ may be
below one, as in
[the two-vertex example](NOTE_2026-12-15_WEIGHTED_CUT_CODE.md#3-two-restored-vertices).

## 5. Scope of the comparison

A useful target on the negative bias is to find, with probability
bounded below, one base and edited output in (9) with
$$
 C_t(B)+W_B-W_D+g(n-t,n)
 \ \ge\
 t\left(\frac{3M(n)}{2n}-\frac{C_K\sqrt n}{\log^2 n}\right)
$$
at every sufficiently large $n$, for arbitrarily large fixed $K$,
with $1\le t\le n/2$ and $\log m_t=o(tn/\log^2 n)$ uniformly.
It suffices to have this for one minimizing pair of temperatures
at each order, with $C_K$ independent of $n$. Take $b\gt C_K$
in (5). There is a corresponding upper target for the positive
bias in (8). The same signing passes both tests at one bias,
but the sequences for opposite biases need not coincide.

The curvature in (12)–(16) follows even on some sequences without
assuming oscillation. Indeed use the
[unbiased selection](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#4-a-criterion-and-why-its-precision-matters)
with $f$ from (1). That proof gives (5) with an uncontrolled $o(1)$
in place of $\sigma b/\log^2 n$, which cancels in the second
difference. Thus proving that (16) always fails would contradict
the unbiased comparison too. A comparison precise enough to
distinguish the two slopes in (8) is still missing.
The [finite checks](completion_costs_20261215/result.json) on
[the recorded inputs](completion_costs_20261215/inputs.json)
address identities including (7), (10), (12), and (14). No
finite calculation proves a bias estimate.
