# Predicting the old spins and bounding the cost of new vertices

14 December 2026. Draft for independent review. The original convergence
problem is open. All entropies use natural logarithms.

Write $Q_A(x)=x^TAx/2$, $F=\max_x|Q_A(x)|$, $f=F/n^{3/2}$,
$m_n=\min_A F$, and $\alpha_n=m_n/n^{3/2}$ for symmetric
zero-diagonal complete signings of order $n$. The maxima are over spins
in $\{-1,1\}^n$ unless a different domain is specified.

## 1. Results

For any sequence with $f\le1/2+o(1)$ and any $\eta_n\to0$ with
$\eta_n\ge0$, the number of spins near the absolute maximum satisfies
$$
 \log|\{x: |Q_A(x)|\ge F-\eta_n n^{3/2}\}|
       \le(\log2-0.052+o(1))n .                                      \tag{1}
$$
In particular, eventually
$$
 m_{n+1}-m_n\le 0.9818 n .                                          \tag{2}
$$
For $t\to\infty$, $t=o(n)$, eventually
$$
 m_{n+t}-m_n\le(\sqrt{2/\pi}-0.00205)n\sqrt t .                       \tag{3}
$$
The constructions append vertices to **any** such source and keep
all its edges. The [earlier entropy argument](NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md)
gave the constants $1/135$, $549/550$, and $1/30000$, respectively.
We reuse its rectangular block step. The new part is a bound on the
energy at prescribed means, followed by a sequential prediction argument.
This improves the constants while leaving a gap to the neutral growth
of order $t\sqrt n$.

## 2. A lower bound on the cost of prescribed means

For $m\in[-1,1]^n$ put $q=\|m\|^2/n$. For a standard normal $G$ write
$m_i=\mathbb E\operatorname{sgn}(G+\theta_i)$ with the endpoints
interpreted by limits, $R_i=\exp(-\theta_i^2/2)$, $R=n^{-1}\sum_i R_i$.
For $s=\pm1$ and fixed $b,d\in(0,1)$ put $a=\sqrt{1-b^2}$,
$c=\sqrt{1-d^2}$ and
$$
 K=\frac1\pi\int_0^1(1-t^2)^{-1/4}\,dt .
$$
We prove, uniformly for $f\le C$ and all $m$,
$$
 \frac{F-sQ_A(m)}{n^{3/2}}
 \ge 2K b R\left[aR+\frac b d (1-(1-c)R)\right]
                  -\frac{b^2}{d^2}f-o_C(1).                          \tag{4}
$$
Also $R\ge1-q$. Indeed $m_i^2$ is the probability that two
independent standard normals both have absolute value at most
$|\theta_i|$. The square contains the disk of radius $|\theta_i|$,
which has Gaussian mass $1-R_i$.

The proof compares two different roundings. One has the requested
means. The other is unbiased and has the opposite orientation.
We choose their coefficients so the contributions from length-two
paths in the matrix cancel for every pair of vertices.

### 2.1. Correlations with vertex-dependent rules

We give details because the [adaptive expansion, §2](NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md)
uses common even weights. Our shifted thresholds generally require
weights that are neither common nor even. No numerical floor from that
draft is used.

Put $M=A/\sqrt n$, $T=M^2$. The [spectral bounds, §2](NOTE_2026-12-13_COST_OF_LOCAL_COMPARISON.md)
give
$$
 \|M\|_{\rm op}=O_C(n^{1/4}),\qquad
 \operatorname{tr}|M|^3=O_C(n),\qquad
 \|T\|_F^2=O_C(n^{5/4}).                                           \tag{5}
$$
For clarity, polarization gives $\|A\|_{\infty\to1}\le4F$, so
an extremal eigenvector $v$ at absolute eigenvalue $L$ satisfies
$L\|v\|_\infty\le\|v\|_1$ and $L\|v\|_1\le4F\|v\|_\infty$.
The [diagonal bound (5)](NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md)
supplies diagonal $D\succeq\pm M$ with $\operatorname{tr}D=O_C(n)$.
In the eigenbasis the diagonal dominates the absolute eigenvalues,
so $\operatorname{tr}|M|^3\le\operatorname{tr}(DM^2)\le\operatorname{tr}D$.
The last estimate of (5) follows by multiplication.

Fix a finite number of rounds. At vertex $i$ and round $r$, choose
constants $a_{ir},b_{ir}\ge0$ with $a_{ir}^2+b_{ir}^2=1$ and a
bounded smooth function $w_{ir}$ of the earlier history with bounded
derivatives, $w_{ir}\ge\epsilon>0$, $\mathbb E w_{ir}^2=1$ under
independent standard normal inputs. All bounds are uniform in the
vertices for the fixed rounds. Starting from empty histories $H_i$,
at each round draw fresh independent standard normals $G_i$. Suppress
the round index within this display, evaluate $w_i$ on $H_i$, and append
$$
 Z_i=a_i G_i+s b_i\sum_j M_{ij}w_j G_j/\lambda_i,\qquad
 \lambda_i^2=\sum_j M_{ij}^2 w_j^2 .
$$
Conditionally each coordinate is standard normal, since $M_{ii}=0$.
Each individual history therefore has the product law. The conditional
correlation at distinct $i,j$ is
$$
 C_{ij}=s M_{ij}(a_i w_i b_j/\lambda_j+a_j w_j b_i/\lambda_i)
   + b_i b_j(M\operatorname{diag}(w^2)M)_{ij}/(\lambda_i\lambda_j).    \tag{6}
$$

For a smooth bounded terminal test $Y_i$ of a single history, with
all derivatives uniformly bounded, let
$$
 \mu_i=\mathbb E Y_i,\quad U_{ir}=\mathbb E[Y_i Z_r a_{ir} w_{ir}],
 \quad V_{ir}=\mathbb E[Y_i Z_r b_{ir}]
$$
under that product law. For fixed $p$ and an ordered tuple $I$ of
$p$ distinct indices we claim
$$
 \mathbb E\prod_{i\in I}Y_i(H_i)
 =\prod_{i\in I}\mu_i+
 \sum_{\{i,j\}\subset I}
 \left[sM_{ij}\sum_r(U_{ir}V_{jr}+U_{jr}V_{ir})
           +T_{ij}\sum_r V_{ir}V_{jr}\right]
               \prod_{\ell\in I\setminus\{i,j\}}\mu_\ell + e_I,       \tag{7}
$$
where $\operatorname{avg}_I|e_I|=O(n^{-5/8})$. The implicit constant
may depend on the rounds, $C,p,\epsilon$ and the smooth bounds.
For each slot one may use its own uniformly bounded array of tests.

**Proof.** Induct on the rounds for every fixed $p$ at once.
The empty history is immediate. In the next round write
$S=n^{-1}\sum_i w_i^2$. Apply the previous (7) to the two tests
$w_i^2,w_j^2$. The first order terms are a fixed number of sums
$n^{-2}\sum_{i\ne j} h_i M_{ij}k_j$ or the same with $T$, with
bounded deterministic factors. By (5) each is $O(n^{-1/2})$,
including removal of the diagonal. Repeated indices cost $O(1/n)$.
Hence $\mathbb E(S-1)^2=O(n^{-1/2})$ even without parity.
Since $\lambda_i^2=S-w_i^2/n$ and $\lambda_i\ge\epsilon/\sqrt2$,
the maximum inverse-factor error is $O(n^{-1/4})$ in $L^2$.

For bounded $w$ the matrix $M\operatorname{diag}(w^2)M$ lies
between zero and a fixed multiple of $T$ in positive semidefinite
order. Its root mean square entry is $O(n^{-3/8})$ by (5).
Thus the off-diagonal mean square of (6) is $O(n^{-3/4})$ in
every realization. Dropping the denominators costs
$O(n^{-1/4}n^{-3/8})=O(n^{-5/8})$ in mean absolute error.

Condition on all previous histories. For a test $Y$ let
$\bar Y(h)=\mathbb E_G Y(h,G)$ and
$\dot Y(h)=\mathbb E_G[G Y(h,G)]$. Expand the joint conditional
Gaussian expectation by interpolating its covariance linearly from
the identity. The constant term is the product of the $\bar Y$.
For each pair the linear term is (6) times the product with those
two factors changed to $\dot Y$. This follows by differentiating the
Gaussian density and integrating by parts. The second derivative is
bounded by a constant times the sum of squared off-diagonal correlations
by the bounded fourth derivatives and fixed $p$. A singular endpoint
follows by continuity. Thus the averaged remainder is $O(n^{-3/4})$.

Apply the induction hypothesis to the constant term to retain the
earlier coefficients. In the part multiplied by $M_{ij}$ the previous
product of means suffices, as the old pair terms average in absolute
value to $O(n^{-3/8})$ and $|M_{ij}|=n^{-1/2}$. This gives the new
$U,V$ terms. For the other part we need
$$
 \sum_z M_{iz} M_{jz}\,\mathbb E\left[w_z^2\prod_{\ell\in I}
                                  D_\ell(H_\ell)\right],
$$
where $D_\ell$ are single-history tests including the indicated factors.
Collisions with $I$ cost $O(1/n)$. Apply (7) at $p+1$ to the rest.
Since $|M_{iz}M_{jz}|\le1/n$, the previous error still averages to
$O(n^{-5/8})$. Terms not pairing $z$ use $\mathbb E w_z^2=1$.
Restore all indices at cost $O(1/n)$ and sum to $T_{ij}$.
Old pair terms multiplied by $T_{ij}$ average to $O(n^{-3/4})$ by
Cauchy–Schwarz, including a repeated pair. The product of means gives
the new $V,V$ term.

For an old pair involving $z$ there is an additional sum, up to
bounded factors outside it, of the form
$$
             \sum_z M_{iz}M_{jz} h_z B_{\ell z},
       \qquad B=M\ \text{or}\ T,\quad\ell\in I,                      \tag{8}
$$
with $h_z$ bounded and deterministic. Restoring the collisions again
costs $O(1/n)$. Interchange $i,j$ if necessary so $\ell\ne j$.
Hold the other indices fixed and take root mean square over $j$.
By the operator bound the result is at most
$O(n^{-1}\|M\|_{\rm op}\|B_{\ell,*}\|_2)$. Averaging over the remaining
indices costs at most the root mean square row norm
$\|B\|_F/\sqrt n=O(n^{1/8})$. Thus (8) contributes $O(n^{-5/8})$.
This proves (7). $\square$

Use $|Y_i|\le1$ as conditional spin means and round independently
given all histories. At $p=2$, multiplication by $sM_{ij}/n$ and
summation over unordered pairs has error $O(n^{-1/8})$. Consequently
$$
 \frac{F-sQ_A(\mu)}{n^{3/2}}\ge
 \sum_r\bar U_r\bar V_r+
 \frac{s}{2n}\sum_r\sum_{i\ne j} M_{ij}T_{ij}V_{ir}V_{jr}-o_C(1),    \tag{9}
$$
where bars denote vertex averages. The omitted diagonal in the first
term costs $O(1/n)$. In fact the right hand side without the error is
the expected oriented gain up to the stated error.

At fixed rounds we may use the threshold tests below and bounded
nonnegative weights that touch zero. To justify this uniformly, smooth
the threshold by convolution in its scalar argument, choosing the shift
so the mean remains **exactly** $\mu_i$ (use constant tests at the
endpoints). Equivalently, for $B_1$ standard normal use the conditional
mean given $B_1$ of the sign of
$\sqrt{1-\delta^2}B_1+\delta G+\theta_i$, with independent $G$.
This converges in $L^2$ uniformly in the shift by the bounded normal
density and the vanishing noise. The weights used below are uniformly
smooth and bounded at fixed rounds and truncation. Add a positive
constant and renormalize in $L^2$ if needed. All coefficients converge
uniformly, by Cauchy–Schwarz or bounded approximation. The matrix
coefficient sum $n^{-1}\sum_{ij}|M_{ij}T_{ij}|$ need not be bounded.
For bounded single-index factors $h_i,k_j$ we instead have
$$
 \left|\sum_{ij}M_{ij}T_{ij}h_i k_j\right|
 =|\operatorname{tr}(\operatorname{diag}(h)M\operatorname{diag}(k)M^2)|
 \le \|h\|_\infty\|k\|_\infty\operatorname{tr}|M|^3
$$
by Schatten Hölder. Thus the coefficient limits in (9) cost $o(1)$
after first taking $n$ large at fixed smooth rules. We will specify a
bounded modification of the shifted weights for extreme shifts.

### 2.2. Matching the two path terms

On a grid of $J$ rounds put $\Delta=1/J$,
$B_t=\sqrt\Delta\sum_{\ell<r}Z_\ell$ at $t=(r-1)\Delta$,
and $B_1=\sqrt\Delta\sum_{\ell\le J}Z_\ell$ in a single standard
normal history. Take $Y_i=\operatorname{sgn}(B_1+\theta_i)$ and
$$
 D_{ir}=\mathbb E[Y_i Z_r\mid Z_{<r}]
  =\frac{2\sqrt\Delta}{\sqrt{1-t}}
                 \varphi\left(\frac{B_t+\theta_i}{\sqrt{1-t}}\right),
$$
where $\varphi$ is the standard normal density. This is normal
regression on the remaining sum. By completing the square,
$$
 \mathbb E D_{ir}=v_r R_i,\qquad
 \|D_{ir}\|_2=u_r\exp(-\theta_i^2/(2(1+t)))\ge u_r R_i,\qquad
 v_r=\sqrt{2\Delta/\pi},\quad u_r=v_r(1-t^2)^{-1/4}.
$$
Indeed the integral in the second moment uses
$\mathbb E\exp(-(B_t+\theta_i)^2/(1-t))=
\sqrt{(1-t)/(1+t)}\exp(-\theta_i^2/(1+t))$.

Use constants $a,b$ for the first experiment with sign $s$. Where
$|\theta_i|\le H$, use $w_{ir}=D_{ir}/\|D_{ir}\|_2$. Else take
$w_{ir}=1$. These weights and their derivatives are bounded uniformly
in $i,n$ for fixed $J,H$ and their second moments are one. In particular
the limiting threshold coefficients in (9) satisfy
$$
 V_{ir}=b v_r R_i,\qquad
 \bar U_r\ge a u_r(R-e^{-H^2/2}).
$$
At a fixed coordinate $m_i=\pm1$ the terminal test is constant.

Use sign $-s$ in the second experiment, threshold zero at every site
and the corresponding normalized weight at zero. Choose
$b_{ir}'=d R_i$ and $a_{ir}'=\sqrt{1-d^2 R_i^2}$. Then
$$
 V_{ir}'=d v_r R_i,\qquad
 \bar U'_r=u_r\,n^{-1}\sum_i\sqrt{1-d^2 R_i^2}
              \ge u_r(1-(1-c)R)
$$
by the chord bound for a concave function on $[0,1]$.
Add (9) for the first experiment to $b^2/d^2$ times (9) for the
second. The entire term with $M_{ij}T_{ij}$ cancels because
$bV_{ir}'=dV_{ir}$, including where $R_i=0$. The left hand side
is $(F-sQ_A(m))/n^{3/2}+(b^2/d^2)f$. Take $n$ large at fixed smooth
parameters, remove smoothing, then send $H$ and finally $J$ to
infinity. The increasing integrable function defining $K$ has
left sums $\sum_r u_r v_r\to2K$. This proves (4) with the indicated
uniformity, since all the errors at each fixed choice were uniform in
$n,A,m$. The power rate for fixed tests in (9) does not carry over
to (4).

### 2.3. Entropy and the Gaussian threshold

Let $I(x)=((1+x)\log(1+x)+(1-x)\log(1-x))/2$ on $[-1,1]$,
with $0\log0=0$. Two useful inequalities are
$$
 I(x)\ge x^2/2+x^4/12,\qquad
 1-\exp(-\theta^2/2)\le(\pi/2) I(2\Phi_{\rm G}(\theta)-1),              \tag{10}
$$
where $\Phi_{\rm G}$ is the standard normal distribution function.
The first follows by integrating the series for $\operatorname{arctanh}$.
For the second take $\theta\ge0$, $x=2\Phi_{\rm G}(\theta)-1$ and
$R_*=\exp(-\theta^2/2)$. The disk inequality gives $1-x^2\le R_*$,
so
$$
 \frac{d}{d\theta}\operatorname{arctanh} x
 =\sqrt{2/\pi}\,R_* /(1-x^2)\ge\sqrt{2/\pi}.
$$
Consequently $(\pi/2) I(x)$ has derivative at least
$\theta R_*$, the derivative of $1-R_*$. The values at zero
agree. Symmetry and continuity finish the proof.

## 3. Prediction in any order

Fix $s$ and any random spin $X$ with
$\mathbb E sQ_A(X)\ge F-\eta_n n^{3/2}$. Reveal it in any fixed order,
relabelling the vertices. Use
$$
 m_i=\mathbb E[X_i\mid X_1,\ldots,X_{i-1}],\quad e_i=X_i-m_i,\quad
 Q=\frac1n\sum_i\mathbb E m_i^2,\qquad
 D=\log 2-H(X)/n=\frac1n\sum_i\mathbb E I(m_i).
$$
Here $H(X)$ is Shannon entropy and the final identity is the chain
rule. These means use different histories. For $i<j$ we have
$\mathbb E X_i e_j=0$ and $\mathbb E e_i e_j=0$. Hence
$$
 \mathbb E[Q_A(X)-Q_A(m)]
     =\sum_j \mathbb E\left[m_j\sum_{i<j} A_{ij}e_i\right].
$$
Apply Cauchy–Schwarz, orthogonality of the $e_i$, and $A_{ij}^2=1$
off the diagonal to obtain
$$
 \frac{\mathbb E[F-sQ_A(m)]}{n^{3/2}}
 \le\eta_n+\sqrt{Q\ n^{-2}\sum_{i=1}^n(n-i)(1-\mathbb E m_i^2)}
 \le\eta_n+\sqrt{Q/2}.                                               \tag{11}
$$
This is where retaining all previous spins in the prediction matters.

Suppose $D\le0.052$ along a subsequence. By (10) and Jensen,
$Q/2+Q^2/12\le D$, so $Q<0.1024$. In particular the right side of
(11) is below $0.2263+o(1)$. On the other hand
$\mathbb E R\ge1-(\pi/2)D\ge1-(11/7)0.052$.
Use (4) pointwise at the random $m$ with $b=4/7$, $d=5/6$.
Its quadratic in $R$ is increasing and convex on $[0,1]$, since
$a>(b/d)(1-c)$. Jensen now bounds the left side of (11) below by
$$
 2(0.381)b r\left[0.8206r+(b/d)(1-(1-0.5527)r)\right]
        -(b/d)^2/2-o(1)>0.2277-o(1),\qquad r=1-(11/7)0.052 .
$$
Here $f\le1/2+o(1)$, $a>0.8206$, $c>0.5527$ and $K>0.381$.
For the last constant expand $(1-t^2)^{-1/4}$ with positive
coefficients $p_j$, $p_0=1$, $p_j=p_{j-1}(4j-3)/(4j)$. Use
$K\ge(7/22)\sum_{j=0}^{2000}p_j/(2j+1)>0.381$.
A check using just integers starts at $P_0=10^{16}$ and puts
$P_j=\lfloor P_{j-1}(4j-3)/(4j)\rfloor$, then sums
$\lfloor P_j/(2j+1)\rfloor$ before scaling by $(7/22)10^{-16}$.
The [exact checks](../tests/test_predictable_spins.py) include these
inequalities.

This contradiction proves $D>0.052$ eventually for every such law.
Take $X$ uniform on each nonempty oriented near-maximum set and add the
two counts. The additional $\log 2$ in the logarithm is $o(n)$, proving
(1). The argument uses only expected deficit until this final step.

## 4. Crossing orders

Here are the details of the application of the
[rectangular comparison, §5](NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md).
Write $S_t$ for a sum of $t$ independent fair signs, $a_t=\mathbb E|S_t|/\sqrt t$
and $L_t(\lambda)=\mathbb E\log(1+\exp(-2\lambda |S_t|/\sqrt t))$.
For every fixed $\lambda>0$ and $1\le t=o(n)$ there is a complete
extension $A'$ with
$$
 \frac{\Phi(A')-F}{n\sqrt t}\le
 a_t-\frac{0.052-L_t(\lambda)}{\lambda}+o(1),\qquad
 \Phi(B)=\max_x|Q_B(x)| .                                           \tag{12}
$$
In fact choose independent signs in the $n$ by $t$ cross block $B$.
For each fixed new spin $y$, $g=By/\sqrt t$ has independent
$S_t/\sqrt t$ coordinates. With probability tending to one, uniformly
over all $2^t$ choices of $y$,
$$
 \sum_i |g_i|\le n a_t+o(n),\qquad
 \sum_i\log\cosh(\lambda g_i)\le
 n(\lambda a_t+L_t(\lambda)-\log2)+o(n).
$$
Each entry change costs at most $2/\sqrt t$ and $2\lambda/\sqrt t$
respectively. The bounded difference tails at any fixed positive
relative error are exponentially small in $n$, which gives the
simultaneous $o(n)$ by a diagonal choice. Conditional on the magnitudes
for this fixed $y$, the nonzero signs are independent fair signs.
For any fixed old $x$, the exponential moment of $\lambda g\cdot x$
is $\prod_i\cosh(\lambda g_i)$. Markov and a union bound over the
old spins $|Q_A(x)|\ge F-3n\sqrt t$ give, using (1),
$$
 \lambda g\cdot x\le \sum_i\log\cosh(\lambda g_i)
                      +n(\log2-0.052)+o(n)
$$
simultaneously. The error can absorb $(t+1)\log2+\sqrt n$ in addition
to the error from (1), so after removing the conditioning we can union
over $y$ as well. The absolute value follows by $x\mapsto -x$.
All other old spins lose more than $3n\sqrt t$ and the first bound
on $\sum_i|g_i|$ suffices. The coefficient in (12) is positive by
$\lambda a_t+L_t(\lambda)\ge\log2$. Fill the $t$ new vertices with a
signing of norm $O(t^{3/2})=o(n\sqrt t)$ by [CORE](../CORE.md),
using zero internal edges for $t=1$. This proves (12).

At $t=1$ take $\lambda=12/5$ and use $L_1(\lambda)\le e^{-24/5}$
to save more than $0.0182$. For $t\to\infty$ the central limit theorem
and bounded second moments give $a_t\to\sqrt{2/\pi}$. The limit of
$L_t(13)$ is the corresponding expectation for a standard normal.
Bounding its absolute-value density by $4/5$ gives the upper bound
$$
 \frac{4/5}{26}\int_0^\infty\log(1+e^{-u})\,du
   =\frac{4/5}{26}\frac{\pi^2}{12}
$$
by the alternating series, so the saving exceeds $0.00205$.
Apply the result to an exact minimizer at $n$ using
$\alpha_n\le1/2+o(1)$ from [CORE, §6](../CORE.md). This proves
(2) and (3). There is no claim of a positive saving at each fixed
even $t$, where the zero atom matters.

## 5. Scope

For one vertex a sufficient comparison for convergence would have
leading term $m_n((1+1/n)^{3/2}-1)$ with an error summable after
division by $(n+1)^{3/2}$. That leading term is of order $\sqrt n$.
Equation (2) still has linear order. The prescribed-mean inequality
is also a bound on the loss of the old energy at cell averages in a
replication. It gives no control of the residual maximum conditioned
on those averages. No conclusion on equality of the two endpoints
is drawn here.
