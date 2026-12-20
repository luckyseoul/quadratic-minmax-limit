# A fourth spectral moment count by revealing one star at a time

20 December 2026. Analytic draft. This is a consequence of
[the quadratic prediction bound](NOTE_2026-12-20_TERMINAL_EDITS.md)
used to price a deleted row. We give an explicit lower bound on
the exponential cost throughout the range and the sharp leading
term on *shrinking* scales. No limit theorem at a fixed tilt or
convergence of the original minimax objective is assumed.

Let $U_n$ be independent fair signs above the diagonal, with
$A$ symmetric and zero on the diagonal. Put
$$
 X_n=\mathrm{tr}(A^4)/n^3,\qquad
 \mu_n=2-5/n+3/n^2,\qquad \delta_n=\mu_n-X_n .
$$
Write $J_n(d)=-n^{-2}\log U_n\{\delta_n\ge d\}$,
allowing infinity.

**Theorem.** For $0<d<1$,
$$
 \liminf_{n\to\infty}J_n(d)
 \ \ge\ \frac14-\frac{1-(1-d^2)^{3/2}}{6d^2}.                      \tag{1}
$$
For every positive sequence $d_n\to0$ with $n d_n\to\infty$,
$$
                      J_n(d_n)\sim d_n^2/16.                        \tag{2}
$$
The same estimates hold with $\|A\|_{\rm op}\le24\sqrt n$
added to the event. At small fixed $d$, the proof gives
$\limsup J_n(d)\le d^2/16+O(d^3)$. We use natural logarithms.

## 1. Decomposition over nested submatrices

Write $(v)_k=v(v-1)\cdots(v-k+1)$, let $A_j$ be the first $j$
vertices, and put $D_j=j^3\mu_j-\mathrm{tr}(A_j^4)$ with $D_0=0$.
Then $D_j$ is minus the sum of the products around all *ordered*
cycles on four distinct vertices. Indeed there are $j(j-1)^2$
closed walks with opposite vertices in the first and third
positions equal, and as many for the second and fourth.
The intersection has $j(j-1)$ walks. All contribute one.
Consequently $\mu_j=\mathbb E_{U_j} X_j$.

At step $j=2,\ldots,n$ write $B=A_{j-1}$ and $y$ for the new row
of $j-1$ signs. Define
$$
 h_j=(j-2)/n,\quad N_j=B^2/n-h_j I,\quad
 q_j=y^TN_j y,\quad R_j=\mathrm{tr}(N_j^2).
$$
The normalization uses the final $n$ throughout. Block
multiplication or the ordered cycle identity gives
$$
          D_j-D_{j-1}=-4n q_j,\qquad
          R_j=\big((j-1)_3-D_{j-1}\big)/n^2 .                       \tag{3}
$$
For $\lambda\ge0$ with $2\lambda h_j<1$, conditional on any $B$,
$$
     \log\mathbb E_{y\ {\rm fair}} e^{-\lambda q_j}
         \le \frac{\lambda^2}{1-2\lambda h_j} R_j .                 \tag{4}
$$
Indeed (7) in the prediction bound uses $N_j\succeq-h_jI$,
so one can retain $h_j$ in the term $2 h_j D$ in its proof.

## 2. A global bound

Condition $U_n$ on $\{\delta_n\ge d\}$, assuming positive
probability. The resulting $P$ is exchangeable. Thus for $n\ge4$,
$$
 \mathbb E_P D_j=\frac{(j)_4}{(n)_4}n^3\mathbb E_P\delta_n .
$$
Use the entropy chain rule, testing each conditional row by
$-\lambda_j q_j$ with (4). With $v=d n^4/(n)_4$ and any
$\lambda_j\ge0$ with $2h_j\lambda_j<1$ this gives
$$
 \begin{aligned}
 n^2 J_n(d)
  &=D(P\Vert U_n)\\
  &\ge\sum_{j=4}^n\frac{(j-1)_3}{n^2}\left[
       v\lambda_j-\frac{\lambda_j^2}{1-2h_j\lambda_j}
                          \left(1-\frac{j-4}{n}v\right)\right].
 \end{aligned}                                                       \tag{5}
$$
Here (3) gives the two means, and both contributions to the
bound increase with $\mathbb E_P\delta_n$.

For fixed $0<d<1$, set $\lambda_j=\lambda(j/n)$ with
$$
 \lambda(u)=\frac1{2u}\left(1-\sqrt{\frac{1-ud}{1+ud}}\right),
 \qquad \lambda(0)=d/2.
$$
This maximizes the limiting expression in brackets at each $u$,
and denominators stay uniformly positive. The Riemann sum after
division by $n^2$ converges to
$$
  \int_0^1 \frac u2(1-\sqrt{1-d^2u^2})\,du
       =\frac14-\frac{1-(1-d^2)^{3/2}}{6d^2}.
$$
For $d=d_n\to0$ take $\lambda_j=d_n/2$. The bracket is uniformly
$(1+o(1))d_n^2/4$ and $\sum_{j=4}^n (j-1)_3=(n)_4/4$.
This proves the required lower bounds on $J_n$.

## 3. A sequential change of law

For the reverse bound stop the density change if a prefix exceeds
$24\sqrt n$ in spectral norm. Up to that stop, take the conditional
law of the next row proportional to $\exp(-\lambda q_j)$ relative
to the fair law, with constant $0<\lambda\le\lambda_0$. Afterwards
take the fair law. Denote the resulting law by $P^\lambda$.

Before the stop we have $\|N_j\|_{\rm op}\le577$.
The row has zero-field spin coupling $J=-2\lambda N_j$, of spectral
norm at most $1/8$ for a sufficiently small absolute $\lambda_0$.
Use [the linear response estimates (4)–(6)](NOTE_2026-12-16_SMALL_C_ORIENTATION.md#2-smoothness-and-linear-response-on-a-small-operator-ball).
They hold also for all $0\le z\le\lambda$ in place of $\lambda$.
First, the conditional moment bound
$\mathbb E\exp(w^Ty)\le\exp(\|w\|^2)$ holds for every deterministic
$w$, also after the stop. For any fixed unit $v$ iterate the
conditional bound with $w=2t v_j v_{[j-1]}$ to get
$$
 \log\mathbb E_{P^\lambda}\exp(t v^T A v)\le 2t^2 .
$$
On a $1/4$-net of size at most $9^n$ some absolute quadratic
form reaches at least half the spectral norm. Since restriction
cannot increase that norm, the probability of ever stopping is
at most $2\cdot9^n e^{-18n}$ by the two exponential tail bounds.

Second, with $\mathbb E_z$ conditional on a prefix before the stop
and using parameter $z$ in this row, the response estimates imply
$$
 \mathbb E_z q_j=-2zR_j+O(z^2 n),\qquad
 \operatorname{Var}_z q_j\le16 R_j=O(n).                            \tag{6}
$$
Indeed the covariance equals $I-2zN_j+O_{\rm op}(z^2)$ and
$\|N_j\|_{\rm op}\le577$. Apply the quadratic variance estimate
to $2N_j$. Integrating the first equality gives log normalizer
$\lambda^2 R_j+O(\lambda^3 n)$. Conditional relative entropy
is therefore $\lambda^2 R_j+O(\lambda^3 n)$ before the stop and
zero afterwards. For every prefix the conditional mean of $q_j$
is nonpositive, by differentiating in $z$ from zero and using
the variance. In particular $\mathbb E D_j\ge0$ at every step.
Using (3) and the entropy chain rule, we obtain
$$
 D(P^\lambda\Vert U_n)
       \le\lambda^2\frac{(n)_4}{4n^2}+O(\lambda^3 n^2).              \tag{7}
$$

For clarity, let $L_j$ be the partial sum through $j$ of $q_i$
minus its conditional mean, omitting all rows after stopping.
By (6), $\mathbb E L_n^2=O(n^2)$ from orthogonality. Thus
$\max_j |L_j|=O_{\mathbb P}(n)$, by the maximal inequality or by
stopping at the first crossing of a threshold and using the same
second moment estimate. On paths without a stop, (3) and (6)
now give
$$
 \begin{aligned}
 \max_j |D_j|&=O(\lambda n^3)+O_{\mathbb P}(n^2),\\
 \sum_j R_j &= n^2/4 + O(\lambda n^2)+O_{\mathbb P}(n),\\
 \delta_n &=\frac{8\lambda}{n^2}\sum_j R_j
          +O(\lambda^2)+O_{\mathbb P}(1/n)
          = 2\lambda+O(\lambda^2)+O_{\mathbb P}(1/n).
 \end{aligned}                                                       \tag{8}
$$
Here and in (6)–(8) all deterministic constants are absolute,
and the random remainders are bounded in probability uniformly
over the indicated $\lambda$ range. More precisely each random
remainder divided by its scale is bounded by
$C(1+\max_j|L_j|/n)$ on paths without a stop.

Choose $\lambda=(d_n/2)(1+\epsilon_n)$ where $\epsilon_n\to0$
but $\epsilon_n/(d_n+(n d_n)^{-1})\to\infty$. Then the event
$E=\{\delta_n\ge d_n,\ \|A\|_{\rm op}\le24\sqrt n\}$ has
$P^\lambda$ probability $1-o(1)$ by (8). The elementary entropy
bound
$$
       -P^\lambda(E)\log U_n(E)\le D(P^\lambda\Vert U_n)+\log2
$$
and (7) give (2), since $n^2d_n^2\to\infty$.
For small fixed $d$, taking $\lambda=d/2+C d^2$ with $C$ large
enough instead yields the stated upper bound on the limiting
upper cost.

### Scope

The bound (1) uses only a finite conditional inequality and
permutation symmetry. The reverse bound near the fair mean
uses a *different* biased row law from the minimax pressure.
The construction gives no estimate of the Boolean maximum
at that biased law. In particular a fourth moment test alone
does not evaluate the full comparison between orders.
