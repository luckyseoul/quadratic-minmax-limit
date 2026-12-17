# A resolvent equation for the smoothed spectral law

16 December 2026. Analytic draft for independent review.

Use the [spin cavity comparison](NOTE_2026-12-16_SPIN_CAVITY.md),
including its notation $J=\beta A$, $\beta=c/\sqrt n$, $p_*$,
$\pi_p$ and $E=\{\|A\|\le24\sqrt n\}$. In particular
$$
           0<c\le 2^{-16},\qquad
           0<\gamma=\lambda c^2\le 1/(128 e^4).
$$
This note uses only the four-corner estimate for $\pi_p$ and
the formula and row variation estimates for the action. The
conditional covariance argument will be applied twice, first
to the spins for $h$ in the comparison and now to a separate
spin law for a single row of the signing.

**Theorem.** From each sequence of orders tending to infinity we
can extract a subsequence on which the empirical eigenvalue law of
$J$ under $\pi_p$ converges weakly in probability to a deterministic
symmetric probability $\rho$ on $[-24c,24c]$. Every such limit obeys
the following equations. Put
$$
 \begin{aligned}
 m(z)&=\int\frac{d\rho(x)}{z-x},\qquad m(d)=1,\qquad
                     1\le d\le 1+24c,\\
 S(x)&=\frac d{d^2-x^2},\qquad T(x)=\frac1{u+\gamma S(x)},\qquad
                  \int T\,d\rho=1,\qquad 1-2\gamma\le u\le1.
 \end{aligned}
$$
Both scalar parameters are uniquely specified once $\rho$ is given.
Then for all real $z\ge1/2$,
$$
        m(z)=\left(z-c^2\int\frac{T(x)}{z-x}\,d\rho(x)\right)^{-1}.
                                                                    \tag{1}
$$
Exceptional events of probability tending to zero can be assigned
any fixed measure, such as $\delta_0$.

## 1. Diagonal concentration and subsequences

Let $B$ denote either the whole signing $A$ or any fixed principal
minor obtained by deleting one vertex, and put $N=\dim B$ and
$H=\beta B$. Write $E_B=\{\|B\|\le24\sqrt n\}$. Its complement
has probability at most $2e^{-15n}$ under $\pi_p$. The pinned
variance bound (3) of the spin cavity comparison also holds after
marginalizing any other coordinates. Indeed apply it on the pinned
cube to functions independent of those coordinates.

For either sign $s$ and fixed $z\ge1/2$, put $R=(zI-sH)^{-1}$ on
$E_B$. Each $R_{ii}$ concentrates, in the sense
$$
       \operatorname{Var}_{\pi_p}\!\left(\mathbf1_{E_B}R_{ii}\right)
                                                     =O(1/n).      \tag{2}
$$
Here and below the indicator sets the expression to zero outside
its domain. To see (2), first extend by the resolvent up to
$\|B\|\le25\sqrt n$ and zero outside. On $E_B$ each reversal
of an edge $jk$ remains inside this larger ball for large $n$.
The new resolvent $R'$ satisfies $\|R'-R\|\le C\beta$ by the
resolvent identity, and
$$
 |R'_{ii}-R_{ii}|\le
  2\beta\big(|R_{ij}R'_{ki}|+|R_{ik}R'_{ji}|\big).
$$
Thus the squared sum of differences is bounded by
$C\beta^2(\sum_j R_{ij}^2)(\sum_k R_{ki}^2+n\beta^2)=O(1/n)$.
Outside $E_B$ the bounded extension and exponential tail suffice.
Applying the variance bound and then restoring the indicator
proves (2).

Choose a subsequence along which the expected empirical law of
$J$ on $E$, replaced by $\delta_0$ elsewhere, converges weakly on
the compact support to some $\rho$. Symmetry follows from the
evenness of $p_*$. For $H$ as above the same expected limit holds
by interlacing, and each expected diagonal of a continuous spectral
function on $E_B$ is its expected normalized trace there by vertex
permutation invariance. Equation (2) now gives convergence in mean
square of each indicated resolvent diagonal, and of its normalized
trace, to $m(z)$ for both signs. These resolvents determine weak
convergence in probability of the empirical measures. For example,
on a countable dense set of $z\ge1/2$ any further subsequence has
a subsubsequence along which all their normalized traces converge
almost surely. Compactness and expansion at infinity identify all
moments of any limit, hence the measure by polynomial approximation.

On $E_B$ let $d_s(B)$ solve $N^{-1}\mathrm{tr}(d_s I-sH)^{-1}=1$
as in (1) of the comparison. This random scalar tends to the
indicated $d$ in probability, since the trace at $d$ tends to one
and its derivative in absolute value is bounded below by $1/4$
between these arguments. The endpoints for $d$ follow from the
same argument as in that comparison. For the scalar $u$, the
continuous strictly decreasing integral of $1/(u+\gamma S)$
straddles one on $[1-2\gamma,1]$ because $0<S\le2$ there on the
spectral support. We will use
$$
   \frac1N\mathbb E_{\pi_p}\mathbf1_{E_B}
       \sum_j |T(H)_{jj}-1|^2\longrightarrow0 .                    \tag{3}
$$
Indeed
$$
   T(x)=\frac1u-\frac{\gamma d}{u^2}\frac1{d^2+\gamma d/u-x^2}.
$$
This is a constant plus a linear combination of two resolvents
as in (2), evaluated at $z=\sqrt{d^2+\gamma d/u}$ with opposite
signs of $x$. Apply (2) and $\int T\,d\rho=1$.

## 2. The conditional law of a row

Fix $B=A_{-1,-1}$ and $H=\beta B$. On $E_B$ write
$d_s=d_s(B)$, $R_s=(d_s I-sH)^{-1}$. Let $y=A_{-1,1}$ be the
remaining signs and set
$$
             W_s(y)=\beta^2 y^T R_s y,\qquad 0\le W_s\le2c^2 .
$$
Up to a function of $B$ alone, uniformly over $y$ we have
$$
           p_*(A)=-\tfrac14\sum_{s=\pm1}\log(d_s-W_s(y))
                                                  +O(1/n).         \tag{4}
$$
To verify this first use (11) of the comparison to remove smoothing
up to the stated constant and error. The full matrix satisfies
$\|A\|\le25\sqrt n$. In the formula for $\phi(sJ)$ we may use
$d_s(B)$ in place of the full trace root $d_s(A)$ at cost $O(1/n)$.
Indeed the full trace at $d_s(B)$ differs from $n$ by $O(1)$ by
comparing to $0\oplus H$ using the resolvent identity and a
rank-two change of trace norm at most $2c$. Thus
$|d_s(A)-d_s(B)|=O(1/n)$. The first derivative of the scalar
objective vanishes at the full root and the second is $O(n)$.
The determinant formula by a Schur complement now gives (4).

There is an auxiliary zero-field Ising law $\nu$ on the row signs,
depending on $B$, with
$$
 \begin{aligned}
 \nu(y)&\ \propto\ \exp(y^T K y/2),\qquad
 K=-\frac\gamma2\sum_{s=\pm1}\frac{R_s}{d_s-q_s},\\
 q_s&=\mathbb E_\nu W_s,\qquad 0\le q_s\le 2c^2,\\
                   \pi_p(y\mid B)&\le C\nu(y).                   \tag{5}
 \end{aligned}
$$
The constant is uniform in $n,B,y$ and may depend on the two
fixed parameters. For any $q$ in the indicated square the matrix
has $\|K\|\le4\gamma$ and $\|\operatorname{off} K\|\le1/8$.
The mean map into the square is continuous, so Brouwer gives
the two equalities. Any choice of fixed point suffices. Tangency of
$-\tfrac14\log(d_s-W_s)$ at $W_s=q_s$ gives exactly the exponent
of $\nu$ after multiplying the linear terms by $-\lambda n$.
The remaining cost is between zero and $C'\sum_s(W_s-q_s)^2$
by convexity and the uniform lower bound on all denominators.
The variance of each $W_s$ is $O(1/n)$ under $\nu$ by the
quadratic variance estimate in §1 of the comparison, since
$\beta^4\|R_s\|_F^2=O(1/n)$. Thus the expectation under $\nu$
of the exponential of minus $\lambda n$ times the remaining cost
is bounded below by a positive constant by Jensen. Together with
the uniform error in (4) this proves the domination in (5).

For a deterministic symmetric $P=P(B)$ with bounded operator norm
on $E_B$, put $C_\nu=\mathbb E_\nu yy^T$. We have
$$
  \mathbb E_{\pi_p}\!\left[
    \big(\beta^2 y^T P y-\beta^2\mathrm{tr}(P C_\nu)\big)^2
                                     \mid B\right]=O(1/n)         \tag{6}
$$
on $E_B$, by the same quadratic variance estimate and domination.
In particular $W_s-q_s$ tends to zero in probability. Moreover
$$
                         d_s-q_s\longrightarrow1                 \tag{7}
$$
in probability over $B$ on $E_B$. In fact the full resolvent
diagonal at index $1$ and spectral argument $d_s(B)$ is exactly
$1/(d_s-W_s)$ by a Schur complement. It tends to $m(d)=1$ by
(2) for the full resolvent, the convergence $d_s(B)\to d$, and
the bounded derivative on $E_B$. This proves (7).

By (7) and the convergence of $d_s$,
$$
    K_0(B)=-\gamma S(H),\qquad
                \|K-K_0\|\longrightarrow0                        \tag{8}
$$
in probability on $E_B$. Let $C_0(B)$ be the spin second moment
at coupling $K_0(B)$. By the uniform edge covariance bound (5)
of the orientation argument applied along the segment and by
diagonal invariance,
$$
    \|C_\nu-C_0(B)\|_F\le8\|K-K_0\|_F=o_{\Pr}(\sqrt n).           \tag{9}
$$
The remaining task is to approximate $C_0(B)$ by $T(H)$. The rows
of $K_0(B)$ are dependent functions of the entire minor. We use
their special form next.

## 3. Two random projections of a high-temperature spin law

We give an auxiliary statement for deterministic spin matrices $L$
with $\|\operatorname{off} L\|\le1/8$. Let $x$ have the law
proportional to $e^{x^T L x/2}$ and put $C=\mathbb E xx^T$.
Let $y$ be a separate row of at most $n$ signs with the variance
bound (3) of the comparison and symmetry under $y\mapsto-y$.
For deterministic linear maps $V_1,V_2$ with
$\|V_j\|\le2c/\sqrt n$, define
$$
                   W=[V_1 y,V_2 y],\qquad Z=W^Tx .
$$
Given $y$, compare $x$ to a centered Gaussian $X$ of covariance
$C$, with $Z_G=W^TX$. All assertions below are uniform in these
data. In particular the estimates can be used conditionally on
any fixed data determining $L,V_1,V_2$.

For any fixed real $t\in\mathbb R^2$, write
$g(t)=\mathbb E_x e^{t^TZ}$ and
$g_G(t)=e^{t^TW^TCWt/2}$. Then
$$
 \mathbb E_y\left[
   |g(t)-g_G(t)|+
   |\mathbb E_x x e^{t^TZ}-\mathbb E_X X e^{t^TZ_G}|\right]=o(1). \tag{10}
$$
Indeed $\|W\|\le3c$ and $g,g_G\le e^{|t|^2}$ by (3) of the
comparison. Apply its row estimate (6) with $F_1$ and linear map
$y\mapsto Wt$. It gives
$\mathbb E_y |m(Wt)-CWt|^2=O_t(1/n)$, where $m(w)$ here denotes
the mean of $x$ at field $w$. The same holds uniformly on the
segment from zero to $t$. Integrating the log moment generating
functions on this segment bounds the mean absolute log difference
by $O_t(n^{-1/2})$. Their upper bounds and the identities
$\mathbb E_x x e^{t^TZ}=m(Wt)g(t)$ and
$\mathbb E_X X e^{t^TZ_G}=CWt g_G(t)$ prove (10).

The conclusion in (10) holds also with the exponential replaced
by any fixed polynomial in the two coordinates. For a monomial
use forward finite differences of the corresponding order at zero
with fixed step $h$. The resulting error is $O(h)$ uniformly in
dimension by the iterated integral formula for differences and
the next-order derivative bound near zero. For that bound, (3)
of the comparison gives uniform exponential moments of each
projection of $Z$, and similarly for $Z_G$ since $\|C\|\le2$.
A vector factor costs at most
$$
            |\mathbb E_x x f(Z)|\le\sqrt{2\mathbb E_x |f(Z)|^2}
$$
by duality, with the same estimate for $X$. Thus one can first
pass to the limit using (10) for finitely many fixed arguments,
then send $h$ to zero. Bounded $y$-dependent coefficients for
a finite number of monomials preserve these conclusions by the
triangle inequality.

In particular the conclusions hold for the two functions
$$
   f(z)=e^{b^Tz-z^TPz/2},\qquad (b^Tz) f(z),\qquad
   0\preceq P\preceq I/100,\qquad |b|\le1/100                     \tag{11}
$$
with $P,b$ allowed to depend on $y$. Indeed Taylor polynomials
of the exponential give uniform approximation in mean square for
both $Z,Z_G$. Each has
$\Pr\{|Z|>r\}\le4e^{-r^2/8}$ by the two coordinate bounds, also
for $Z_G$. The absolute values of the Taylor polynomials and
their limits, including the linear factor when present, are at most
$(1+|z|)\exp((|z|+|z|^2)/100)$. Its square has uniformly vanishing
tails by the displayed estimate, while on every bounded disk the
Taylor approximation is uniform. The vector factor is handled
by the same duality inequality.

For fixed $y$ tilt the spin law by $f(Z)$ and denote its mean and
covariance by $m_f,\Sigma_f$. Applying these comparisons to the
normalizer, mean, first moment of $b^TZ$ and mixed moment of $x$
with $b^TZ$ proves
$$
             \mathbb E_y|m_f-\Sigma_f Wb|^2=o(1).                 \tag{12}
$$
To spell this out, both normalizers are bounded below by a
positive constant by Jensen and the covariance bounds. The four
unnormalized quantities are uniformly bounded in absolute value
or Euclidean norm as appropriate. Their differences vanish in
mean by (10)–(11). The post-tilt quantity
$\Sigma_f Wb$ equals the mixed moment divided by the normalizer
minus $m_f$ times the normalized first moment of $b^TZ$.
For the Gaussian law tilted by $f(Z_G)$ the identity
$m_f^{G}=\Sigma_f^{G}Wb$ holds exactly by completing the square
with precision $C^{-1}+WPW^T$. The matrix $C$ is positive definite
by full support. Thus the mean absolute error tends to zero, and
boundedness gives the mean square assertion.

## 4. A second deleted row

Use $B,H,N$ from §2 and, on $E_B$, put $K_0=-\gamma S(H)$
and $C_0=\mathbb E_{K_0} xx^T$. Define a diagonal matrix
$$
                  D_{jj}=1+(K_0 C_0)_{jj}.
$$
We claim
$$
   \frac1N\mathbb E_{\pi_p}\mathbf1_{E_B}
                 \|(D-K_0)C_0-I\|_F^2\longrightarrow0 .           \tag{13}
$$
Fix $j$ and delete vertex $j$ of $B$. Write $B'$ for the remaining
minor, and $y=B_{-j,j}$ for this newly exposed row. Conditional on
$B'$, the law of $y$ is symmetric under global reversal by a
switch at $j$. It satisfies the variance estimate (3) of the spin
cavity comparison because pinning $B'$ preserves the four-corner
bound on the full set of unpinned edges, and marginalization
preserves the variance estimate for functions of $y$.

Suppose $\|B'\|\le24\sqrt n$ so $\|B\|\le25\sqrt n$ for all these
rows. In this step the scalar $d$ is the deterministic limit in
§1. For $s=\pm1$ put
$$
 R'_s=(dI-s\beta B')^{-1},\qquad
 w_s=s\beta R'_s y,\qquad
 a_s=(d-\beta^2 y^T R'_s y)^{-1}.
$$
Thus $0<a_s\le2$. Put $W=[w_+,w_-]$,
$P=\frac\gamma2\mathrm{diag}(a_+,a_-)$ and
$b=-\frac\gamma2(a_+,a_-)^T$.
By the block inverse formula,
$$
 \begin{aligned}
 L&=-\tfrac\gamma2(R'_++R'_-),\\
 (K_0)_{-j,-j}&=L-W P W^T,\qquad (K_0)_{-j,j}=Wb .
 \end{aligned}
$$
All hypotheses of §3 hold. Indeed $\|R'_s\|\le2$ and
$\|\operatorname{off}L\|\le4\gamma$, while $P,b$ satisfy (11).
Conditioning the spins at $K_0$ on $x_j=1$ therefore gives exactly
the law in §3 tilted by $f(Z)$. The identity (7) of the spin
cavity comparison identifies the squared norm of row $j$ of the
residual with $|m_f-\Sigma_f Wb|^2$. The bound (12) is uniform
over all such $B'$ and the event $E_B$ implies the assumed bound
on $B'$. Summing gives (13).

## 5. Identification of the covariance and proof of (1)

On $E_B$ both $D-K_0$ and $uI-K_0$ have spectra in $[1/2,2]$.
Indeed $\|K_0\|\le2\gamma$, $\|C_0\|\le2$ and
$|D_{jj}-1|\le4\gamma$. Thus (13) gives
$$
   \frac1{\sqrt N}\|C_0-(D-K_0)^{-1}\|_F\longrightarrow0
                                  \quad\text{in probability}.
$$
Write $P_D=(D-K_0)^{-1}$ and $P_u=(uI-K_0)^{-1}=T(H)$.
The diagonals of $C_0$ are one, and (3) holds for $P_u$.
Consequently
$\|\operatorname{diag}(P_D-P_u)\|_F=o_{\Pr}(\sqrt N)$.
The diagonal operator here keeps only diagonal entries. The
resolvent identity gives
$$
 \begin{aligned}
 -\mathrm{tr}\big((D-uI)(P_D-P_u)\big)
   &=\|P_D^{1/2}(D-uI)P_u^{1/2}\|_F^2\\
   &\ge \tfrac14\|D-uI\|_F^2.
 \end{aligned}
$$
The left hand side involves only the diagonal of the difference.
By Cauchy–Schwarz, $\|D-uI\|_F=o_{\Pr}(\sqrt N)$, and another
resolvent identity now gives
$$
     \frac1{\sqrt N}\|C_0-T(H)\|_F\longrightarrow0
                                   \quad\text{in probability}.   \tag{14}
$$
By (9) the same holds for $C_\nu$.

Return to $y=A_{-1,1}$ and $P=(zI-H)^{-1}$ at fixed $z\ge1/2$.
On $E_B$, $\|P\|\le3$. By (6), (14), Frobenius Cauchy–Schwarz
and the convergence of the minor spectral law,
$$
    \beta^2 y^T P y\longrightarrow
               c^2\int\frac{T(x)}{z-x}\,d\rho(x)
                                   \quad\text{in probability}.
$$
The first diagonal entry of $(zI-J)^{-1}$ is
$(z-\beta^2 y^T P y)^{-1}$ by the Schur complement. Its limit is
$m(z)$ by (2) and §1. This proves (1).

The argument identifies a necessary equation for every subsequential
limit at the specified small parameters. Uniqueness of its solution
and integration in $\lambda$ are separate steps.
