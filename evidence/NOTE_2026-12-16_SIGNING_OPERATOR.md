# Spectral control under an exponential law on complete signings

16 December 2026. Draft for independent review.

The [two-spin estimate](NOTE_2026-12-15_FLIP_SCORES.md#1-a-one-sided-matrix-estimate-from-two-spins)
gives an operator bound at exact minima if each phase receives enough
weight. The [signing law](NOTE_2026-12-15_SIGNING_PRICES.md#1-a-soft-minimum-over-signings)
also uses signings far from edge-local minima. The same type of
operator bound holds for this law with exponentially high probability
when both phase derivatives are positive on bounded sets. This includes
a power mean of order $d/n$ for each fixed $d\ge0$. The proof uses
random edits of a whole star. No hypothesis about balance between the
positive and negative spin pressures is required.

## 1. Statement

Let $n\ge2$, let $A$ range over complete symmetric signings with
zero diagonal, and set $J_{ij}=A_{ij}u_{ij}$ with given symmetric
magnitudes $u_{ij}\ge0$, $u_{ii}=0$ and $\max_i\sum_j u_{ij}^2\le D$.
Write
$$
 Q_J(x)=\sum_{i<j}J_{ij}x_i x_j,\quad
 L_s(J)=\log\mathbb E_x e^{sQ_J(x)},\qquad s=\pm1,
$$
where the spins are uniform. Both $L_s$ are nonnegative by Jensen.
Take a continuously differentiable $f$ on the nonnegative quadrant
with **both** partial derivatives strictly positive there, including
at the boundary. Require $f(v,0),f(0,v)\to\infty$ as $v\to\infty$.
Put
$$
 H(J)=n f(L_+(J)/n,L_-(J)/n),\qquad
 \frac{dP}{dU}(A)=\frac{e^{-\lambda n H(J)}}{\mathbb E_U e^{-\lambda n H(J)}},
$$
for $\lambda>0$ and $U$ the independent fair signing law. For example
$$
 f_d(x,y)=
 \begin{cases}
 d^{-1}\log[(e^{dx}+e^{dy})/2] & d>0,\\
 (x+y)/2 & d=0 .
 \end{cases}
$$
This gives the log of the power mean of $e^{L_+},e^{L_-}$ of order
$d/n$, with their geometric mean at zero.

**Theorem.** There are $K<\infty$ and $\eta>0$ depending only on $D,f$
such that
$$
 \boxed{\quad
 P\{\|J\|_{\rm op}>K\}
 \le 2e^{-\lambda n^2}+2n e^{-\lambda n\eta}.
 \quad}                                                           \tag{1}
$$
Every global minimizer of $H$ satisfies $\|J\|_{\rm op}\le K$.
In particular with $u_{ij}=c/\sqrt n$ off the diagonal, $c>0$ fixed,
the resulting bound is $\|A\|_{\rm op}\le (K/c)\sqrt n$.
The constants are independent of the individual magnitudes and
the ordering of vertices. One can restrict the exponential average
to $\|J\|_{\rm op}\le K$ at an exponentially small cost in its log
for fixed $\lambda>0$. The theorem does not extend by simply sending
$d\to\infty$ with $n$.

## 2. A simultaneous edit bound for both signs

Write $J^{(i,\delta)}$ for $J$ with all edges at $i$ multiplied by
$1-\delta$, $0<\delta\le1$. Both losses
$$
 p_i^s(\delta)=L_s(J)-L_s(J^{(i,\delta)})
$$
are nonnegative, by summing the spin at $i$ to get a hyperbolic
cosine. Starting from $A$, independently reverse the edges at $i$
to form $A'$, using probability
$$
 q_{ij}=\frac12\left(1-\frac{\tanh((1-\delta)u_{ij})}{\tanh u_{ij}}\right)
$$
on a positive magnitude, and zero otherwise. Concavity of $\tanh$
on the positive axis gives $0\le q_{ij}\le\delta/2$. This kernel
is symmetric and preserves $U$. In particular
$$
 \mathbb E_{A\sim P,A'\mid A}
          e^{\lambda n(H(J)-H(J'))}=1 .                              \tag{2}
$$
Here $J'$ uses the same magnitudes.

For any fixed $A,s,x$ take the ratio of $e^{sQ_{J'}(x)}$ to
$e^{sQ_{J^{(i,\delta)}}(x)}$. Averaging over the flips gives the
exponential of
$$
 b_i=\sum_{j\ne i}
 [\log\cosh u_{ij}-\log\cosh((1-\delta)u_{ij})]
 \le\delta D .
$$
This is the [independent flip identity](NOTE_2026-12-15_SIGNING_PRICES.md#2-every-set-of-deleted-edges-has-many-completions)
applied before taking either logarithm. We will use concentration
of the ratio when $\delta$ is small. For an edge factor $Y$ with
values $e^{u},e^{-u}$ and one flip probability $q$ as above,
$$
 \frac{\operatorname{Var}(Y)}{(\mathbb E Y)^2}
 \le q(e^{2u}-1)^2\le 2\delta e^{4\sqrt D}u^2.
$$
Indeed the mean is at least $e^{-u}$ and the variance is
$q(1-q)(e^u-e^{-u})^2$. By independence, the second moment of the
ratio divided by the square of its mean is at most $1+V_\delta$,
where
$$
 V_\delta=\exp(2\delta e^{4\sqrt D}D)-1 .
$$
The ratio of the two spin averages is a convex combination of the
fixed-spin ratios with weights from $J^{(i,\delta)}$. Thus Jensen
gives the same second moment estimate, and the same mean $e^{b_i}$.
Chebyshev and a union bound over the two signs now give, with
conditional probability at least $1/2$ on every input $A$,
$$
 L_s(J')\le L_s(J^{(i,\delta)})+\rho_\delta\quad(s=\pm1),
 \qquad
 \rho_\delta=\delta D+\log(1+2\sqrt{V_\delta}).                     \tag{3}
$$
For $D=0$ this holds directly. The bound $\rho_\delta\to0$ is
uniform in $n$.

## 3. From a profitable edit to a field tail

Under $U$ we have $\mathbb E_U e^{L_s}=\prod_{i<j}\cosh u_{ij}
\le e^{nD/4}$. With $r=D/4+1$, at least half of $U$ satisfies both
$L_s\le nr$, by Markov and $2e^{-n}\le1/2$. Consequently
$$
 P\{H(J)>n[f(r,r)+1]\}\le 2e^{-\lambda n^2}.                        \tag{4}
$$
Outside this event the normalized inputs to $f$ belong to $[0,B]^2$
for a fixed $B$ by the growth assumption. Every global minimizer
also satisfies this bound. Let $0<m\le M<\infty$ bound both partial
derivatives from below and above on $[0,B+1]^2$.

Choose $\delta\in(0,1]$ with $\rho_\delta\le\min(1,m/(128M))$.
If some $p_i^s(\delta)>1/32$ and the bound from (4) holds, then on
the event in (3),
$$
 H(J)-H(J')\ \ge\ m\sum_{s=\pm1}p_i^s(\delta)-2M\rho_\delta
 \ \ge\ m/64 .
$$
Indeed one first decreases each input of $f$ by its loss divided
by $n$, then adds $\rho_\delta/n$ to both, using monotonicity for
the final comparison. A global minimum cannot permit this edit.
By (2) the probability of such an input for a specified $i$ is at
most $2e^{-\lambda n m/64}$. Union over $i$ gives both probability
terms of (1) with $\eta=m/64$.

On every remaining input and every global minimum, use the spin
law $\mu_s$ with density $e^{sQ_J(x)-L_s}$ relative to uniform.
Writing $h_i=(Jx)_i$, summing out $x_i$ gives
$$
 e^{-p_i^s(\delta)}
      =\mathbb E_{\mu_s}\frac{\cosh((1-\delta)h_i)}{\cosh h_i}.
$$
The ratio is at most one everywhere and at most $2e^{-\delta|h_i|}$.
For $R=(\log 4)/\delta$ this proves
$$
 \max_{i,s}\Pr_{\mu_s}\{|h_i|>R\}
    \le2(1-e^{-1/32})\le1/16.                                      \tag{5}
$$

## 4. The operator estimate

For clarity, the [proof of the two-spin bound (1)](NOTE_2026-12-15_FLIP_SCORES.md#1-a-one-sided-matrix-estimate-from-two-spins)
before its last Markov inequality uses only the probabilities in
(5). With
$$
 P_x=\operatorname{diag}\left(
       \min(1,\cosh R/\cosh h_i)\right)
$$
that proof gives
$\lambda_{\max}(\mathbb E_{\mu_s}P_x(sJ)P_x)\le
\cosh^2 R+12e^{4\sqrt D}D$ for both signs. Here the conditional
field of $sJ$ is $s h_i$, giving the same clipping factors.
For every unit vector $v$ one has
$\mathbb E_{\mu_s}\|(I-P_x)v\|^2\le1/16$ by (5). By Cauchy–Schwarz
and $\|P_x\|_{\rm op}\le1$ the error in replacing the quadratic form
of $sJ$ at $v$ by its mean clipped version is at most
$\|J\|_{\rm op}/2$. Choose the sign and unit vector attaining
$\|J\|_{\rm op}$ to obtain (1) with
$$
 K=2\cosh^2 R+24e^{4\sqrt D}D .
$$

**Limitation.** The proof controls both phases on the same signing.
It gives no sublinear bound on $|L_+-L_-|$, and it does not exchange
the geometric and arithmetic means in the optimized pressure.

## 5. A lower bound on the edge-product covariance

The same event gives more than a bound on the spectrum of $J$.
Take $K,R$ as above and put
$$
 B_*=R+K+1+4\sqrt{K+1},\qquad \kappa_*=\tfrac12\operatorname{sech}^4 B_* .
$$
For either sign, on every input satisfying (5) and $\|J\|_{\rm op}\le K$,
and every global minimizer, one has
$$
 \operatorname{Cov}_{\mu_s}\big((x_i x_j)_{i<j}\big)
                       \succeq \kappa_* I .                         \tag{6}
$$
This concerns the covariance in the spin law, conditional on a single
realized signing. In particular it bounds the Hessian of $L_s$
in the raw upper triangular coefficients from below.

Use the [Gaussian augmentation of the spin law](NOTE_2026-09-05_ACTUAL_GIBBS_COVARIANCE_FLOOR.md)
with $C=(K+1)I+sJ\succeq I$. Take joint density proportional to
$e^{g^Tx}$ relative to uniform spins times the centered Gaussian of
covariance $C$. Integrating the Gaussian gives the density proportional
to $e^{x^TCx/2}$, exactly $\mu_s$ since the added diagonal contributes
a constant. Given $x$ the auxiliary variable has law $N(Cx,C)$ by
completing the square. Given $g$ the spins are independent with
means $\tanh g_i$.

For each distinct $i,j$, both $|h_i|,|h_j|$ are at most $R$ with
probability at least $7/8$ by (5). In $g-Cx$ each coordinate has
variance $K+1$, so by Chebyshev with a union bound both corresponding
magnitudes are at most $4\sqrt{K+1}$ with probability at least $7/8$.
Thus $\Pr\{\max(|g_i|,|g_j|)\le B_*\}\ge3/4$. Center each spin
conditionally on $g$. In a linear combination $\sum_{i<j}v_{ij} x_i x_j$
the quadratic terms in the centered spins are pairwise orthogonal
and orthogonal to the constant and linear terms. Hence
$$
 \begin{aligned}
 \operatorname{Var}_{\mu_s}\Big(\sum_{i<j}v_{ij}x_i x_j\Big)
 &\ge\sum_{i<j}v_{ij}^2\,
      \mathbb E\left[\operatorname{sech}^2 g_i\operatorname{sech}^2 g_j\right]\\
 &\ge\kappa_*\sum_{i<j}v_{ij}^2.
 \end{aligned}
$$
This proves (6) without any independence assumption on the edge
products. Differentiation of the finite log sum gives the Hessian
statement. The same conditional argument yields
$\operatorname{Cov}_{\mu_s}(x)\succeq\kappa_* I$.

## 6. What would suffice for the two orientations

Specialize to $f_0$ and $u_{ij}=\beta=c/\sqrt n$ on every edge.
Write $a=(L_++L_-)/2$, $b=(L_+-L_-)/2$, and $P$ for the law
with weight $e^{-\lambda n a}$. The [exact phase identity](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#7-endpoint-scope-and-provenance)
gives the symmetric log partition as $a+\log\cosh b$.
The two values of $-(\lambda n^2)^{-1}\log\mathbb E_U e^{-\lambda n H}$
at these two objectives differ by $o(1)$ if and only if
$$
       -\log P\{|b|\le\epsilon n\}=o(n^2)
                 \qquad\text{for every fixed }\epsilon>0 .         \tag{7}
$$
Indeed the ratio of the symmetric exponential average to that for
$a$ is $\mathbb E_P e^{-\lambda n\log\cosh b}$. It lies between
$e^{-\lambda\epsilon n^2}P\{|b|\le\epsilon n\}$ and
$P\{|b|\le\epsilon n\}+e^{-\lambda n(\epsilon n-\log 2)}$.

A sufficient condition uses the heat-bath chain that chooses one
uniform edge and resamples it conditionally under $P$. Write
$A\sim P$ and $A'$ for the signing after one update. For functions
$g$ invariant under $A_{ij}\mapsto z_i z_j A_{ij}$ for all sign
vectors $z$, let $\gamma_n$ be the infimum of
$$
 \frac{\mathbb E(g(A)-g(A'))^2}{2\operatorname{Var}_P(g(A))}
$$
over those of positive variance, taking $\gamma_n=1$ if none
exist. The chain is reversible and irreducible by positive
probabilities. The quotient is the average expected conditional
variance given all but one edge, divided by the variance, so
$0<\gamma_n\le1$.

One has
$$
                   P\{|b|\le2\beta\}\ \ge\ \gamma_n/3 .             \tag{8}
$$
Use $g(A)=\operatorname{sgn} b(A)$ with value zero at zero.
It is invariant by changing spin variables, and has mean zero
by $A\mapsto-A$. Its variance is $1-P\{b=0\}$. Changing one
edge changes each log partition by at most $2\beta$, hence also
$b$ by at most $2\beta$. Thus the numerator with its factor $1/2$
is at most $2P\{|b|\le2\beta\}$. This proves (8) since
$\gamma_n/(2+\gamma_n)\ge\gamma_n/3$, including the zero-variance
case directly. The same argument works if one further requires
invariance under vertex permutations.

Consequently $-\log\gamma_n=o(n^2)$ suffices for (7). A failure
of (7) would give an exponentially small gap along a subsequence
at the scale $n^2$, already in the invariant sector of the chain.
Neither (1) nor (6) proves the gap estimate. In (6) the random
variables are spins under a fixed signing, whereas (8) uses the
law of signings themselves. This leaves a separate comparison
across orders even if (7) holds.
