# Rounding prescribed means with the covariance of a tilted Gaussian

29 December 2026. Analytic draft for independent review. This proof
uses the [Gaussian mean constraint](NOTE_2026-12-29_DESIGN_BEFORE_NOISE.md#4-forcing-the-edge-means-to-stay-put).

## 1. The rounding statement

Fix any probability law on a finite list of vectors $T\in[-1,1]^m$
and put $L(x)=\log\mathbb E\exp(x\cdot T)$. A fixed spin potential
can be absorbed into the law, adding a constant to $L$. For
$a_i>0$, choose $|x_i|\le a_i$, put $v_i=a_i^2-x_i^2$, and
write $\gamma_v$ for a centered Gaussian with independent
coordinates of variances $v_i$. Define
$$
 B_p(x,v)=\inf_{\mathbb E_Q g=0}
       \{\mathbb E_Q L(x+g)+p^{-1}D(Q\Vert\gamma_v)\},\qquad p>0.
$$
Freezing a coordinate at $v_i=0$ means that $g_i=0$ almost surely.
The tilt can correlate **all** the changes as long as it preserves
the individual means. For a signing use $T_e=s x_i x_j$ with the
vertices and orientation independently fair, where here the spin
letters are distinct from the array of centers.

**Theorem.** Write $a_*=\max_{v_i>0} a_i$ with empty maximum zero.
There is an absolute $C$ such that
$$
 \min_{\epsilon_i=\pm1}L(a\epsilon)
 \le B_p(x,v)+C\min(1,\sqrt{1+p}\,a_*)\sum_i v_i.                  \tag{1}
$$
The products of vectors are entrywise. One can keep all originally
frozen coordinates unchanged. In particular on a complete signing
with amplitudes $b/\sqrt n$ and power $p=o(n)$ the total error is
$o(n)$ at fixed $b$. If only one row is free, the error is $o(1)$.
The bound holds for any choice of the fixed signs, any array of
means and any spin law, including one supported on just a few
plays. No independence, magnitude or rank condition on the spin
correlations enters.

The [ordinary Gaussian refill](NOTE_2026-09-05_QUENCHED_BIASED_COEFFICIENT_REFILL.md)
gives an estimate against the untilted mean. This theorem allows
a *decrease* of the objective by changing the Gaussian law for an
entropy fee. At each center the Hessian used in changing the mean
can be much larger than twice the derivative in the variance.
Instead of bounding the excess directly we choose the covariance
of the optimizing tilt for the second derivative test. This also
works at singular spin covariance and arbitrarily small positive
edge variances.

## 2. A bound on the variance derivatives

Suppress deterministic coordinates and write $V=\operatorname{diag}(v_i)$.
First let $x,v$ vary independently with $v>0$. Use
[the mean identities (14)–(15)](NOTE_2026-12-29_DESIGN_BEFORE_NOISE.md#4-forcing-the-edge-means-to-stay-put).
They hold for general $L$ above. Indeed $\nabla^2 L$ is the
conditional covariance of $T$, with diagonal at most one, and
higher derivatives of each fixed order are bounded. The proof
of log concavity and the differentiations there apply verbatim
with linear growth at infinity in place of nonnegativity.

Write $Q$ for the unique minimizing law,
$C=\operatorname{Cov}_Q(g)$, $\Gamma=\nabla L(x+g)$,
$r=\mathbb E_Q\Gamma$, and
$$
 K=\nabla_x^2 B_p,\qquad
 H=\mathbb E_Q\nabla^2 L-p\operatorname{Cov}_Q(\Gamma).
$$
By those identities
$$
 2\partial_{v_i} B_p=H_{ii},\qquad
 0\preceq H\preceq K\preceq\mathbb E_Q\nabla^2 L,\qquad
 \operatorname{Cov}_Q(g,\Gamma)=C K .
$$
Integration by parts against the density proportional to
$\exp(-pL(x+g)+p r\cdot g)$ times the Gaussian gives
$C=V-pV K C$ on testing against $g^T$.
Transposition gives $C=V-pC K V$.
Thus
$$
 C=V^{1/2}(I+pV^{1/2}K V^{1/2})^{-1}V^{1/2},\qquad
              C K=V H,\qquad C\preceq V .                         \tag{2}
$$
The middle equality follows also by integrating $g\Gamma^T$.
In particular $v_i-C_{ii}=p v_i^2 H_{ii}$, and $C_{ii}>0$.
For later use,
$$
             C_{ii}\ge v_i/(1+p v_i),                              \tag{3}
$$
by the diagonal inverse inequality and $K_{ii}\le1$.

Let $M=\nabla_{xv}^2 B_p$ and $N=\nabla_v^2 B_p$. We need
trace bounds on these matrices, without a loss of dimension.
For any real diagonal matrix $D$,
$$
 \begin{aligned}
 |\operatorname{tr}(C M D)|
      &\le c\sqrt{1+p}\,(\operatorname{tr}V)^{1/2}
                   (\operatorname{tr}VD^2)^{1/2},\\
 |\operatorname{tr}(C D N D)|
      &\le c(1+p)\operatorname{tr}VD^2 .                            \tag{4}
 \end{aligned}
$$
We use $0\preceq C\preceq V$ here.

### Mixed derivatives including the change of tilt

Here are details of (4). Work first with the objective before
maximization in (14), written
$$
 U=-p^{-1}\log\int\exp(-pL(x+g)+p z\cdot g)\,d\gamma_v(g).
$$
In the next formulas the tilt is evaluated at $z=r$ *after*
differentiation. Put $d_i=\Gamma_i-z_i$ and
$h_i=L_{ii}-p d_i^2$, using subscripts of $L$ for derivatives
at $x+g$. For fixed $z$ we have $U_{x_i}=\mathbb E\Gamma_i$,
$2U_{v_i}=\mathbb E h_i$. For a function $h(x+g)$ the variance
derivative of its expectation in this tilt, multiplied by two, is
$$
        \mathbb E[\partial_{jj} h-2p d_j\partial_j h]
                    -p\operatorname{Cov}(h,h_j)
$$
by the Gaussian heat equation. For the full Hessian after
maximization the Schur correction is
$U_{(x,v)z}(p C)^{-1} U_{z(x,v)}$. The two blocks on the left are
$p\operatorname{Cov}(\Gamma,g)$ and
$(p/2)\operatorname{Cov}(h,g)$, since $\mathbb E_Q d_i=0$
cancels the explicit $z$ derivative in the second block.
Thus writing $R(f)$ for each centered function after subtracting
its projection onto the coordinates of $g$, we have
$$
 \begin{aligned}
 2 M_{ij}
   &=\mathbb E_Q[L_{ijj}-2p d_j L_{ij}]
                     -p\mathbb E_Q R(\Gamma_i)R(h_j),\\
 4 N_{ij}
   &=\mathbb E_Q[L_{iijj}
          -2p(d_i L_{ijj}+d_j L_{iij}+ L_{ij}^2)
          +4p^2 d_i d_j L_{ij}]
                     -p\mathbb E_Q R(h_i)R(h_j).
 \end{aligned}                                                       \tag{5}
$$
These identities include $i=j$.

To bound these arrays, the entries of $\nabla^2 L$ are the
conditional inner products of $Y_i=T_i-\Gamma_i$ under the spin
law tilted by $x+g$. Use the same law for the identities
$$
 \begin{aligned}
 L_{ijj}&=\mathbb E_{\rm spin}Y_i Y_j^2,\\
 L_{iijj}&=\operatorname{Cov}_{\rm spin}(Y_i^2,Y_j^2)-2L_{ij}^2.
 \end{aligned}
$$
They follow by differentiating the conditional moments. The matrix
with entries $L_{ij}^2$ is a Gram matrix by taking two independent
spins. In each case $|Y_i|\le2$. By the scalar concentration in
[§1](NOTE_2026-12-29_DESIGN_BEFORE_NOISE.md#differentiation-with-respect-to-a-mean),
$$
 \mathbb E_Q d_i^2=O((1+p)^{-1}),\quad
 \mathbb E_Q d_i^4=O((1+p)^{-2}),\quad
 \mathbb E_Q R(h_i)^2=O(1).
$$
For the last bound use $0\le L_{ii}\le1$ and contraction of
projection residuals.

Consequently $M$ is a finite sum of arrays of the form
$\langle A_i,B_j\rangle$ with product of the two maximum norms
$O(\sqrt{1+p})$, and $N$ has the same property with $O(1+p)$.
For example the term $p^2 d_i d_j L_{ij}$ uses the vectors
$p d_i Y_i$ in the joint law. For the last term of $2M$ use
$\mathbb E_Q R(\Gamma_i)^2\le\mathbb E_Q d_i^2$.
For $0\preceq S\preceq V$ and real scalars $b_i,c_j$ we have
$$
 \left|\sum_{ij}S_{ij} b_i\langle A_i,B_j\rangle c_j\right|
 \le \max_i\|A_i\|\max_j\|B_j\|
           \left(\sum_i v_i b_i^2\sum_j v_j c_j^2\right)^{1/2}.
$$
Use Cauchy–Schwarz for the positive form $S$ on vector lists and
bound each quadratic form by its version for $V$. Diagonality
of $V$ matters. A bound in terms of $\operatorname{tr} S$ itself
at $b_i=c_j=1$ fails when $S$ is all ones and the vectors agree.
This proves (4).

## 3. Minimizing over a cube of centers

The objective $B_p$ is continuous including zero variances.
Indeed for fixed $x$ the effect of setting any list of variances
to zero is between zero and half their sum in the direction of
adding the variances. For positive variances this follows from
the derivative bound, but at the boundary there is a detail.
The other coordinates are allowed to depend on the new ones.
Use the dual representation (14). At a maximum $|z_i|\le1$
for each positive-variance coordinate. At a deterministic
coordinate choosing $z_i=0$ costs nothing. Thus (14) is a
maximum on a fixed compact cube of integrals continuous up to
the boundary by Gaussian domination. This proves continuity
directly and justifies the derivative bound there by integration.

For $\sqrt{1+p}\,a_*\ge1$ just round every coordinate independently
to a sign of the indicated mean. The expected pressure is at most
$L(x)+\sum v_i/2\le B_p(x,v)+\sum v_i/2$ by $\partial_{ii}L\le1$.
The same argument works on any subset, with the remaining
variables fixed. Suppose now $\sqrt{1+p}\,a_*<1$.
Minimize
$$
               B_p(x,v)+\eta\sum_i v_i,\qquad v_i=a_i^2-x_i^2,       \tag{6}
$$
on the cube, with originally fixed coordinates kept and
$\eta=C_1\sqrt{1+p}\,a_*$ for an absolute constant $C_1$.
In this formula $a_*$ is fixed before minimizing.

If a minimizer has fractional coordinates, work only on those
coordinates, where all variances are positive. The Hessian of (6)
on that face is positive semidefinite. With $D=\operatorname{diag}(x_i)$
it is
$$
         K-\operatorname{diag}(H_{ii})-2M D-2D M^T
                           +4D N D-2\eta I.                         \tag{7}
$$
Take its trace against $C$. The first two terms by (2) give
$$
  \operatorname{tr}(CK)-\sum_i C_{ii}H_{ii}
           =\sum_i (v_i-C_{ii})H_{ii}
           = p\sum_i v_i^2 H_{ii}^2\le p a_*^2\sum_i v_i .         \tag{8}
$$
Thus even if the mean derivative has its trace concentrated on
a few eigenvectors, the cost of the excess in this trace test
is of lower order when $p a_*^2\to0$. The absolute contribution
of the next three terms is at most
$c'(\sqrt{1+p}\,a_*+(1+p)a_*^2)\sum v_i$ by (4).
Finally $\operatorname{tr} C\ge\sum_i v_i/2$ by (3).
Taking $C_1>1+2c'$ makes the total trace strictly negative,
a contradiction. Thus every minimizer is a corner. Comparing
to the prescribed center proves (1). $\square$

This uses the principle of the
[14 December finite rounding lemma](NOTE_2026-12-14_CONSTRAINED_EDGE_ROUNDING.md#1-a-finite-rounding-lemma)
that a minimizer cannot have too many free directions with small
curvature. Here the covariance handles every direction, and the
posterior changes with both the center and the variance. No final
independent rounding of a small set is needed in the small
amplitude case.

## 4. What is still lost

For fixed weights, (1) is a lower bound on the Gaussian objective
by the signing minimum up to the indicated error. It does not
say that every optimizer is almost a sign or that the Gaussian
value at arbitrary means can be achieved in both directions.
Varying all the means **together** with the same fraction of
variance on every edge was the earlier calculation (16). The
present proof does not give a derivative sign for that curve.

On a complete signing the fee in (1) ceases to be negligible
when $p$ is proportional to $n$. Even a perfect identification
of the two independent-input benchmarks below that scale would
not suffice for the [comparison with the actual minimum](NOTE_2026-12-29_RANDOM_PRESSURE.md#6-implications-and-boundaries).
The rounding statement permits arbitrary correlated changes of
law with specified means and a fee. In applications the new
question is how cheaply one can prescribe a law with *smaller*
pressure than independent rounding. This is particularly relevant
when the law is built from a signing at another order.
