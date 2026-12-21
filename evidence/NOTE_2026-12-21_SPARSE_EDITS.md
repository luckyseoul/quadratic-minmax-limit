# A typical small restriction needs a quadratic number of edge changes

21 December 2026. Analytic draft for independent review.

Let $A$ be a symmetric complete signing of order $N$ with zero diagonal.
Write $Q_A(x)=x^TAx/2$, $P_s(A)=\max_{x_i=\pm1}sQ_A(x)$ for
$s=\pm1$ and $\Phi(A)=\max_s P_s(A)$. Use $d_E$ for the number of
unordered edges that differ on the same vertex set.

**Theorem.** For any $C<\infty$ and $z<2/\pi$ there exist
$\delta,c,\eta>0$ and $k_0$ such that if $\Phi(A)\le C N^{3/2}$
and $k_0\le k\le\delta N$, a uniform $k$-subset $S$ satisfies
$$
 \Pr\left\{\exists B:\ d_E(B,A[S])\le\eta k^2,\quad
               \min_{s=\pm1}P_s(B)\le z k^{3/2}\right\}
             \le e^{-ck}.                                          \tag{1}
$$
The existential quantifier ranges over all complete signings on
the sample. In particular the edits can use the whole sample.
The threshold exceeds $1/2$, the upper bound on the limsup of the
original minima. This makes a difference for proposed transfers that
preserve most of the edges, even if the edits are coordinated.

The [unmodified sample theorem](NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md)
gives the independent-sign optimum and tolerates $o(k^{3/2})$ edge
changes by the triangle inequality. Here we give up some of its
threshold to allow **order $k^2$** changes. We prove a quadratic
form estimate on sampled columns in §1. We then use the
[diagonal resolvent argument](NOTE_2026-12-20_TERMINAL_RESOLVENT.md#1-a-finite-list-of-tests)
and a spin law with small pair correlations. There is no independence
assumption on the entries of $A$.

## 1. A quadratic test chosen after sampling the columns

Start with $\|A\|_{\rm op}\le D\sqrt N$ for a fixed $D$.
Let $k\to\infty$, $k/N\to0$. Draw $k-1$ columns $J$ uniformly
without replacement, then a further uniform index $i$ off $J$.
Put $a_i=(A_{ij})_{j\in J}$. For every real or complex matrix
$T=T(J)$ of operator norm at most one, with the host known,
$$
 \mathbb E_{J,i}\left|\frac{a_i^T T a_i-\operatorname{tr}T}k\right|^2
       \le O_D(k^{-1/4}+k/N).                                      \tag{2}
$$
The test can depend arbitrarily on all the chosen columns before $i$
is revealed. It may include auxiliary randomness independent of $i$
given $J$.

For $j\ne l$ define the unit-bounded columns of products
$v_{jl}=N^{-1/2}(A_{hj}A_{hl})_{h=1}^N$ and the positive matrix
$$
 H_J=\sum_{j,l\in J,\ j\ne l}v_{jl} v_{jl}^T .
$$
The diagonal terms of the quadratic test cancel exactly for $i$
off $J$. Summing the squared off-diagonal term over **all** $N$ rows
bounds the conditional mean square in (2) by
$$
 \frac{N\|H_J\|_{\rm op}\|T\|_F^2}{(N-|J|)k^2}
             \le 2\|H_J\|_{\rm op}/k.
$$

To bound the expectation of the norm, independently color each
member of $J$ left or right with equal probability. Write $L,R$
for the two sets. Each ordered pair contributes to $L\times R$
with probability $1/4$. By convexity it suffices to bound the mean
operator norm of $\sum_{j\in L,l\in R}v_{jl}v_{jl}^T$ and multiply by
four. Conditional on the sizes, expose $L$ first, then the indices
of $R$ uniformly without replacement from the remaining population.
For one possible new column $l$, write
$$
 B_l=\sum_{j\in L} v_{jl}v_{jl}^T
   =\operatorname{diag}(A_{:l})\frac{A_{:L}A_{:L}^T}{N}
                          \operatorname{diag}(A_{:l}).
$$
Thus $0\preceq B_l\preceq D^2 I$ and $\operatorname{tr}B_l\le k$.
The identical bound with the roles reversed gives
$\sum_{l=1}^N B_l\preceq |L| D^2 I$, defining the same products
even for equal indices in this sum. At every draw $t$ the conditional
mean $E_t$ given previous draws thus satisfies
$0\preceq E_t\preceq kD^2 I/(N-k)$. Their sum costs $O_D(k^2/N)$
in operator norm.

For completeness let $Y_t=B_{l_t}-E_t$ and $Z_t=\sum_{r\le t}Y_r$.
Then $\|Y_t\|_{\rm op}\le 2D^2$ and $\operatorname{tr}Y_t^2=O_D(k)$
deterministically by the trace and norm bounds on the two terms.
Hence $\mathbb E\operatorname{tr} Z_t^2=O_D(tk)$ by conditional
centering. With $Z=Z_{t-1}$ and $Y=Y_t$, expand
$\operatorname{tr}(Z+Y)^4$. The term linear in $Y$ vanishes in
conditional expectation. The remaining mixed terms obey
$$
 |\operatorname{tr} ZYZY|\le\operatorname{tr} Z^2Y^2
           \le 4D^4\operatorname{tr}Z^2,\qquad
 2|\operatorname{tr} ZY^3|\le\operatorname{tr} Z^2Y^2+
                                      \operatorname{tr}Y^4
$$
by matrix Cauchy–Schwarz. Since $\operatorname{tr}Y^4=O_D(k)$,
summing the increments gives
$\mathbb E\operatorname{tr} Z_{|R|}^4=O_D(k^3)$.
The expected operator norm of the centered sum is $O_D(k^{3/4})$.
This proves (2), uniformly even when $k$ grows very slowly relative
to $N$.

## 2. Diagonal spectral measures

Set $M=A[S]/\sqrt k$ for a uniform $k$-set, and
$G(w)=(wI-M)^{-1}$, $m(w)=\operatorname{tr}G(w)/k$,
$\operatorname{Im}w>0$. Take a uniform $i\in S$ and $J=S\setminus\{i\}$.
The resolvent $G^{(i)}$ on $J$ keeps the denominator $\sqrt k$.
It is a permissible test in (2) after multiplying by $\operatorname{Im}w$.
The Schur complement and (2) yield
$$
 G_{ii}(w)=\big(w-a_i^TG^{(i)}a_i/k\big)^{-1},\qquad
 \mathbb E\frac1k\sum_{i\in S}
       |G_{ii}(w)-(w-m(w))^{-1}|=o(1).                              \tag{3}
$$
Indeed decoupling $i$ is a rank-two perturbation. The resolvent
difference has rank at most two and norm at most $2/\operatorname{Im}w$,
so the normalized traces of the full and minor resolvents differ by
$O_w(1/k)$. Both denominators in the comparison have imaginary part
at least $\operatorname{Im}w$.

Averaging (3), $m-(w-m)^{-1}$ tends to zero in mean absolute value.
On the compact half disk $|m|\le1/\operatorname{Im}w$,
$\operatorname{Im}m\le0$, the only zero is the transform of the
semicircle law $\rho(dx)=\sqrt{4-x^2}\,\mathbf1_{|x|\le2}\,dx/(2\pi)$,
as in [the diagonal argument](NOTE_2026-12-20_TERMINAL_RESOLVENT.md#1-a-finite-list-of-tests).
Thus $m$ converges in probability and in mean to that transform.
For every continuous real $f$ vanishing at infinity, this gives
$$
 \mathbb E\frac1k\sum_{i\in S}
       \left| f(M)_{ii}-\int f\,d\rho\right|\longrightarrow0.        \tag{4}
$$
Indeed (3) gives the result for each resolvent and its conjugate.
Their complex linear span is uniformly dense in $C_0(\mathbb R)$
by partial fractions, limits at repeated poles and Stone–Weierstrass.
The approximation error on the two probability measures at each
diagonal entry is at most twice the uniform error.

## 3. One spin law against every small edit

Fix $s\in\{-1,1\}$ and $0<t<1$. Take a nonnegative continuous
function $f$ supported on $[2-t,2]$ with $\int f\,d\rho=1$.
Put $H=f(sM)$ and $D_{ii}=\max(1,H_{ii})^{-1/2}$, with $D$ diagonal.
Then $K=DHD+\operatorname{diag}(1-D_{ii}^2H_{ii})$ is positive
semidefinite with diagonal one and operator norm at most
$1+\|f\|_\infty$. By (4) and symmetry of $\rho$,
$\mathbb E\|K-H\|_F=o(\sqrt k)$ since $\|D-I\|_F^2$ and the
squared norm of the diagonal correction are each at most
$\sum_i|H_{ii}-1|$. As $\|M\|_F\le\sqrt k$, (4) for $x f(x)$
gives, with probability tending to one,
$$
 \operatorname{tr}(sMK)/k\ge 2-t-o(1).
$$
Here and below a term tending to zero in probability can be bounded
by a deterministic tolerance tending to zero outside an event of
vanishing probability.

Take signs of a centered Gaussian vector with covariance $K$. The
spin correlation matrix $U$ has entries $2\arcsin(K_{ij})/\pi$ by
the planar angle formula. In particular $\|U\|_F\le\|K\|_F=O_t(\sqrt k)$.
As $|\arcsin y-y|\le C_0 y^2$ on $[-1,1]$ and $|M_{ij}|\le k^{-1/2}$,
$$
 \frac{\mathbb E_X sQ_{A[S]}(X)}{k^{3/2}}
   =\frac{\operatorname{tr}(sMU)}{2k}
   \ge\frac{2-t}{\pi}-o(1).                                       \tag{5}
$$
The Gaussian law depends on the sample and orientation only.
For **every** replacement signing $B$ on these vertices,
$$
 \frac{\mathbb E_X sQ_B(X)}{k^{3/2}}\ge
     \frac{2-t}{\pi}-o(1)-O_t\!\left(\frac{\sqrt{d_E(B,A[S])}}k\right)
                                                                    \tag{6}
$$
by Frobenius Cauchy–Schwarz since
$\|B-A[S]\|_F^2=8d_E(B,A[S])$. A union bound covers both signs.

## 4. Exponential probability and the host assumption

At fixed $D$ and $z<2/\pi$, take $t$ small and then a fixed
$\eta>0$ small enough to leave a strictly positive margin in (6)
for $d_E\le2\eta k^2$. We have shown that the event in (1) with
$2\eta$ has probability tending to zero if $k\to\infty$, $k/N\to0$.
In fact (1) holds for some $c,\delta,k_0$. Otherwise choose failures
with $c=\delta=1/j$ and $k_0=j$ as $j\to\infty$. Conditional on the
event with $\eta$, the sample $S'$ has relative entropy $o(k)$ from
the uniform $k$-set. By the
[subset coupling](NOTE_2026-12-16_SPARSE_SAMPLE_UNIVERSALITY.md#5-exponential-lower-tail)
it can be joined to a uniform $S$ with
$\mathbb E|S\triangle S'|=o(k)$. To recall the proof, the binomial
count at density $k/N$ has mass $\gtrsim1/\sqrt k$ at its mode $k$,
by Chebyshev. Thus the entropy $I$ of $S'$ relative to independent
inclusions is still $o(k)$. Couple conditional inclusion probabilities
$u_j$ and $v=k/N$ with the same fresh uniforms. The binary bound
$\operatorname{kl}(u\Vert v)\ge(u-v)^2/(2(u+v))$ and the chain rule
give $\sum_j\mathbb E|u_j-v|\le2\sqrt{kI}$. Correct the independent
sample to size $k$ by uniform additions or removals, costing at most
$\sqrt k$ in expectation.

Relabel a successful $B$ on $S'$ onto $S$ fixing the intersection.
The score stays the same, and at most $k|S'\setminus S|$ further
edges differ from the host. With probability tending to one the
budget $2\eta k^2$ suffices, contradicting (6). This proves the
claim for bounded normalized operator norm.

Now assume only the score cap in (1). We can take $z>0$ by raising
the threshold slightly. Choose $0<\xi<1/4$ small enough that
$z'=z/(1-2\xi)^{3/2}<2/\pi$. By the
[diagonal bound](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost)
discard at most $\xi N$ vertices to leave $G$ with
$\|A[G]\|_{\rm op}\le 8(C+1)\sqrt N/\xi$. Indeed remove indices whose
diagonal price exceeds this bound. With probability $1-e^{-\Omega_\xi(k)}$
the sample has $l=|S\cap G|\ge(1-2\xi)k$. For example if $U$ counts
discarded vertices in the sample, $\mathbb E 2^U\le(1+\xi)^k$ by
expansion over subsets of draws. Markov at $2^{2\xi k}$ suffices.
Given $l$, $S\cap G$ is uniform in $G$. Use the preceding result with
threshold $z'$ on this host, decreasing $\delta$ and increasing
$k_0$ to allow $l/|G|\le\delta/(1-\xi)$ and $l\ge(1-2\xi)k$.
A successful edit on the full sample would restrict to an edit
of at most $\eta l^2/(1-2\xi)^2$ edges and score in the same
orientation at most $z'l^{3/2}$ by independent fair extension.
Decrease $\eta$ accordingly. This proves (1) with the stated cap.
