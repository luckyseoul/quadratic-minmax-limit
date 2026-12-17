# Balancing the two spin pressures at small coupling

16 December 2026. Analytic draft for independent review.

Let $A$ be a complete symmetric signing of order $n$ with zero
diagonal, $U$ the independent fair law on its $m=\binom n2$ edges
and $\beta=c/\sqrt n$. With $x$ uniform on the spin cube put
$$
 \begin{aligned}
 h(J)&=\log\mathbb E_x\exp\Big(\sum_{i<j}J_{ij}x_i x_j\Big),\\
 L_\pm&=h(\pm\beta A),\qquad a=(L_++L_-)/2,\qquad b=(L_+-L_-)/2,\\
 \frac{dP}{dU}(A)&=\frac{e^{-\lambda n a(A)}}{\mathbb E_U e^{-\lambda n a(A)}} .
 \end{aligned}
$$
We compare the two orientations **at the same order**, including
the exponential weighting of the complete signings. Following the
[phase identity](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#7-endpoint-scope-and-provenance)
the log of the arithmetic mean of the partition functions is
$a+\log\cosh b$, whereas the log of their geometric mean is $a$.

**Theorem.** For fixed positive $c,\lambda$ satisfying
$$
              c\le 2^{-16},\qquad 128e^4\lambda c^2\le1,
$$
and all sufficiently large $n$,
$$
        P\{|b|\le 2\beta\}
              \ \ge\ \frac1{2n^2}\exp(-\lambda c^2 n).             \tag{1}
$$
In particular if $a\le H\le a+|b|$ pointwise and
$G(H)=-(\lambda n^2)^{-1}\log\mathbb E_U e^{-\lambda n H}$, then
$$
 0\le G(H)-G(a)
 \le \frac{c^2}{n}+\frac{2c}{n^{3/2}}
                         +\frac{\log(2n^2)}{\lambda n^2}.           \tag{2}
$$
Apply (1) to the ratio of the two exponential averages.
This covers **all** power means of the two partition functions of
nonnegative order, taking their logs. The small coupling restriction
is essential to the proof. No convergence theorem for the original
minima is implied.

The proof constructs a second law on complete signings with a
spectral gap bound. Its log weights are compared directly with the
original weights on a set of sufficiently high probability. The
constants below are deliberately loose.

## 1. A four-corner inequality for a law on a sign cube

In this section the dimension $p$ is arbitrary. Let $\pi(z)>0$ be
a probability on $\{\pm1\}^p$. Write $z^i$ for reversal of bit $i$,
$\Delta_i f(z)=f(z^i)-f(z)$ and
$$
 r_i(z)=\sqrt{\pi(z^i)/\pi(z)},\qquad
 \mathcal L f=\sum_i r_i\Delta_i f .
$$
This generator is reversible because
$\pi(z)r_i(z)=\sqrt{\pi(z)\pi(z^i)}$. Define a symmetric matrix
$B(z)$ with zero diagonal and off-diagonal entries
$$
 B_{ij}(z)=\frac12\log\frac{\pi(z)\pi(z^{ij})}{\pi(z^i)\pi(z^j)} .
$$
If $\|B(z)\|_{\rm op}\le1/4$ at every $z$, then
$$
 \operatorname{Var}_\pi f\ \le\
     -\mathbb E_\pi f\mathcal L f
     =\frac12\mathbb E_\pi\sum_i r_i(\Delta_i f)^2 .                 \tag{3}
$$
The same holds under any linear tilt $\pi(z)e^{v\cdot z}$ after
normalization since all four-corner differences are unchanged.

**Proof.** In $\mathbb E_\pi(\mathcal L f)^2$, put $w_i=r_i\Delta_i f$.
For $i\ne j$ split the coefficient of $\Delta_i f\,\Delta_j f$
as the sum of
$$
 C_{ij}(z)=\big[\pi(z)\pi(z^i)\pi(z^j)\pi(z^{ij})\big]^{1/4}
$$
and the remainder. The coefficient before splitting was
$\pi(z)r_i r_j=\sqrt{\pi(z^i)\pi(z^j)}$, so the remainder is
$\pi(z)r_i r_j(1-e^{B_{ij}(z)/2})$. The portion using $C_{ij}$
is nonnegative after summing over each face, because this coefficient
is common to all four corners and the four products add to
$(\Delta_i\Delta_j f)^2$. By the power series for the exponential the
matrix with entries $e^{B_{ij}/2}-1$ has operator norm bounded by
$e^{\|B\|_{\rm op}/2}-1\le 1/2$. Indeed its entrywise powers come
from compressing tensor powers to the span of the vectors $e_i^{\otimes k}$.
This proves
$$
 \mathbb E_\pi(\mathcal L f)^2
       \ge \tfrac12\mathbb E_\pi\sum_i r_i^2(\Delta_i f)^2 .
$$
For each $i$, averaging the two corners gives
$\mathbb E_\pi r_i^2(\Delta_i f)^2
 =\mathbb E_\pi(\Delta_i f)^2\ge\mathbb E_\pi r_i(\Delta_i f)^2$
by arithmetic and geometric means. Every nonconstant eigenfunction
of $-\mathcal L$ therefore has eigenvalue at least one, since the
chain connects the whole cube. Expansion in an eigenbasis proves (3).

For the linear function $v\cdot z$, (3) gives variance at most
$2\|v\|_2^2$ using $\mathbb E_\pi r_i\le1$. Apply also to each
linear tilt and integrate the second derivative of the log moment
generating function to obtain
$$
 \log\mathbb E_\pi e^{v\cdot(z-\mathbb E_\pi z)}\le\|v\|_2^2 .       \tag{4}
$$

## 2. Smoothness and linear response on a small operator ball

For symmetric zero-diagonal matrices distinguish the spectral norm
$\|J\|_{\rm op}$ from the upper triangular Euclidean norm
$|J|^2=\sum_{i<j}J_{ij}^2$. Derivatives on the latter space are in
the upper triangular variables, extended symmetrically with zero
diagonal. In particular $\nabla h(J)$ is the off-diagonal part of
$C=\mathbb E_\mu xx^T$, with $\mu$ the spin law at $J$.

Put $r=\|J\|_{\rm op}\le1/8$. In (3) on the spin cube we have
$B(x)=2\operatorname{diag}(x)J\operatorname{diag}(x)$, so (3) applies
and $\|C\|_{\rm op}\le2$ by spin symmetry. Also, for all symmetric
zero-diagonal $V$,
$$
 \nabla^2 h(J)[V,V]=\operatorname{Var}_\mu Q_V(x)
        \le 2\mathbb E_\mu\sum_i ((Vx)_i)^2\le 8|V|^2,              \tag{5}
$$
where $Q_V(x)=x^TVx/2$. Indeed the difference on reversing $i$ is
$-2x_i(Vx)_i$, and its square is independent of $x_i$. Conditioning
on all other spins, the mean $r_i$ in (3) is at most one.

We will need
$$
                  \|\nabla h(J)-J\|_{\rm op}\le 60 r^2 .            \tag{6}
$$
Here is a derivation to control the operator norm in this estimate.
Put $t_i=(Jx)_i$ and $d_i=\tanh t_i-t_i$. For $v$ a unit vector
the difference of $v^T d$ on reversing spin $j$ is
$$
 2 x_j\sum_i J_{ij} v_i \tanh^2 t_i + E_j,\qquad
                 |E_j|\le 4\sum_i J_{ij}^2 |v_i|,
$$
by Taylor's theorem and $|(\tanh u)''|\le2$. Replacing $r_j$ in (3)
by one gives an upper bound for any squared difference by averaging
the two corners. Since the matrix of squared entries has operator
norm at most $r^2$ by its row sums, and
$\mathbb E_\mu\tanh^4 t_i\le\mathbb E_\mu t_i^2\le2r^2$, we obtain
$$
 \mathbb E_\mu(v^Td)^2
  \le4r^2\sum_i v_i^2\mathbb E_\mu\tanh^4 t_i+16r^4\le24r^4 .
$$
The mean vanishes by symmetry. Thus $\|\mathbb E_\mu d x^T\|_{\rm op}
\le\sqrt{48}r^2$. Conditional expectation of $x_i$ gives
$$
 C-I=\operatorname{off}\big(J C+\mathbb E_\mu d x^T\big),
$$
where $\operatorname{off}$ deletes the diagonal at operator cost
at most a factor two. It follows first that $\|C-I\|_{\rm op}\le
4r+14r^2\le6r$, and then, subtracting $J$, that the error is
at most $12r^2+14r^2$. This proves (6).

## 3. A convex minorant valid outside the ball

Put $r_0=1/256$. The gradient image of the closed spectral ball of
radius $r_0$ contains the ball $\mathcal B$ of radius $r_0/2$.
Indeed for $G\in\mathcal B$ the map $J\mapsto G+J-\nabla h(J)$
sends the first ball into itself by (6), so Brouwer gives a fixed
point. The preimage is unique because the Hessian of $h$ is positive
definite everywhere. This follows from full support and the linear
independence of the constant function and the edge products.

For $G\in\mathcal B$ write $h^*(G)=G\cdot J-h(J)$ at this preimage.
Here the dot uses the upper triangular variables. This equals the
convex conjugate there by convexity. The inverse function theorem
applies locally, so $\nabla h^*(G)=J$ and
$\nabla^2 h^*(G)=(\nabla^2 h(J))^{-1}\succeq I/8$ by (5).
Set
$$
          \widetilde h(Y)=\max_{G\in\mathcal B}
                                     \big(G\cdot Y-h^*(G)\big).
$$
Then $0\le\widetilde h\le h$ everywhere, with equality to $h$
when $\|Y\|_{\rm op}\le r_0/4=1/1024$ by (6). The maximizer
$G(Y)$ is unique and satisfies
$$
 (G(Y)-G(Z))\cdot(Y-Z)\ge |G(Y)-G(Z)|^2/8 .
$$
Indeed add the two first-order optimality inequalities on the
convex set $\mathcal B$ and use the Hessian bound on the segment.
Consequently $\widetilde h$ is differentiable with 8-Lipschitz
gradient $G(Y)$, by testing each maximizer at the other point.
It is also invariant under conjugation by diagonal sign matrices
because $h$ and both balls are invariant under these operations.

## 4. Smoothing the minorant in the sign variables

For $y\in\mathbb R^m$ identify its entries with those of a
symmetric zero-diagonal matrix. Let $g$ have independent standard
normal entries in the upper triangle, and define
$$
 \begin{aligned}
 q(y)&=\tfrac12\big(\widetilde h(\beta y)+\widetilde h(-\beta y)\big),\\
 q_*(y)&=\mathbb E_g q(y+g)-m\beta^2/2,\\
 \pi(A)&=\frac{U(A)e^{-\lambda n q_*(A)}}{\mathbb E_U e^{-\lambda n q_*}} .
 \end{aligned}
$$
The function $q$ is convex with $8\beta^2$-Lipschitz gradient.
The Gaussian smoothing lets us transfer that Hessian bound to the
four corners of **every pair of sign coordinates at once**.

In fact for fixed $A$ and $i\ne j$ the second difference of
$\mathbb E_g q(A+g)$ on reversing $i,j$ is
$$
 4 A_i A_j\int_0^1\!\int_0^1
 \mathbb E_g\left[
      D_i(t,g) \,\partial_{ij} q(A+g)\,D_j(s,g)
             \right]dt\,ds,\qquad
 D_i(t,g)=\exp(-2tA_i g_i-2t^2).
$$
In this section $i,j$ stand for sign coordinates, each an entire
edge. The formula follows by integrating mixed derivatives along
the two flips and changing Gaussian density back to the unshifted
law. For a justification with classical derivatives one can first
convolve $q$ with another Gaussian of variance $\epsilon$ in each
coordinate. The Hessian then has norm at most $8\beta^2$ everywhere,
and letting $\epsilon$ decrease to zero in the four values suffices
for the following inequality.

The matrix inside the integral, before deleting its diagonal,
has operator norm at most $8\beta^2 e^4$. To see this, apply
Cauchy–Schwarz to the two diagonally modified test vectors using
$\mathbb E D_i(t,g)^2=e^{4t^2}\le e^4$. Deleting the diagonal
costs at most a factor two. The matrix $B$ from §1 for this law
therefore has
$$
               \|B(A)\|_{\rm op}\le 32e^4\lambda n\beta^2
                                 \le1/4 .                            \tag{7}
$$
In particular both (3) and (4) hold for $\pi$. This argument uses
a common distribution of all the derivatives. A pointwise bound
on each mixed derivative separately would lose a dimension factor.

## 5. Comparison of the two laws

First, globally $q_*(A)\le a(A)$. Indeed $\widetilde h\le h$ and
Jensen gives
$$
 \mathbb E_g h(\pm\beta(A+g))\le
 \log \mathbb E_g e^{h(\pm\beta(A+g))}
 =h(\pm\beta A)+m\beta^2/2 .
$$
The corresponding lower estimate is only needed on the event
$E=\{\|A\|_{\rm op}\le 24\sqrt n\}$. We give all constants.

Under $\pi$, $A$ is centered by symmetry under $A\mapsto-A$.
For a fixed unit vector $v$ the linear functional
$v^T A v$ uses coefficients $2v_i v_j$ of squared sum at most
two. Thus (4) and the exponential Markov inequality give
$\pi\{|v^T A v|>u\}\le2e^{-u^2/8}$. The same bound holds for $g$
by its Gaussian moment generating function. A $1/4$-net of the
unit sphere of size at most $9^n$ exists by packing disjoint balls
of radius $1/8$. The maximum absolute quadratic form on this net
is at least half the operator norm by approximation. Therefore
$$
       \pi(E^c)\le 2e^{-15n},\qquad
       \Pr\{\|g\|_{\rm op}>24\sqrt n\}\le2e^{-15n}.                 \tag{8}
$$

If $A\in E$ and $\|g\|_{\rm op}\le24\sqrt n$, then for every
$0\le t\le1$ the matrices $\pm\beta(A+\sqrt t\,g)$ have norm
at most $48 c\le1/1024$. On this ball $\widetilde h=h$. Write
$\Delta$ for the Euclidean Laplacian in the upper triangle.
For any $J$ in the ball,
$$
                 \Delta h(J)=m-|\nabla h(J)|^2\ge m-n .
$$
The equality follows by differentiating the log average twice
and using $(x_i x_j)^2=1$. For the inequality use (6), which
gives $\|\nabla h(J)\|_{\rm op}\le1$ and hence
$|\nabla h(J)|^2\le n/2$. Outside the ball convexity gives
$\Delta\widetilde h\ge0$ in the distributional sense.

For fixed $A\in E$ integrating the Gaussian heat equation yields
$$
 \mathbb E_g q(A+g)-q(A)
  =\frac12\int_0^1\mathbb E_g\Delta q(A+\sqrt t\,g)\,dt
  \ge\frac{\beta^2}2(m-n)(1-2e^{-15n})                               \tag{9}
$$
for $n\ge3$. To justify the formula directly, first convolve $q$
with a Gaussian of variance $\epsilon$ as in §4 and use Gaussian
integration by parts. Its Laplacian is between zero and
$8m\beta^2$. On the event in (8) of small Gaussian norm the
argument in (9) is in the interior of the equality region since
$48 c<1/1024$. There the Laplacian of the convolution tends to the
ordinary one. Elsewhere retain zero as a lower bound and apply
Fatou's lemma, taking limits on the left by the Lipschitz gradient.
Thus on $E$ we have
$$
                     a(A)-c^2\le q_*(A)\le a(A) .                    \tag{10}
$$
Here $m e^{-15n}\le n/2$ and $\beta^2=c^2/n$.

## 6. Balance in the original signing law

Under $\pi$ put $f(A)=\operatorname{sgn} b(A)$ with value zero
at zero. Its mean vanishes since $q_*$ is even and $b$ is odd.
Changing an edge changes each $L_s$, hence also $b$, by at most
$2\beta$. A nonzero difference of $f$ has both endpoints in
$S=\{|b|\le2\beta\}$. Let $p=\pi(S)$.
Apply (3) and use the arithmetic and geometric means on each
pair of endpoints to get
$$
 1-p\le\operatorname{Var}_\pi f
 \le\tfrac12\sum_{i=1}^m\mathbb E_\pi(\Delta_i f)^2
 \le 2m p .
$$
Hence $p\ge1/(2m+1)\ge n^{-2}$. By (8),
$\pi(S\cap E)\ge1/(2n^2)$ eventually. Since $q_*\le a$ everywhere
and (10) holds on $E$, we obtain (1),
$$
 P(S)=\frac{\mathbb E_\pi \mathbf 1_S e^{-\lambda n(a-q_*)}}
            {\mathbb E_\pi e^{-\lambda n(a-q_*)}}
      \ge \frac{e^{-\lambda n c^2}}{2n^2}.
$$
No spectral gap of the original law was assumed or proved.

**Scope.** The argument relies on the small operator ball in §2
for a uniform response bound and on $\lambda c^2$ being small
for (7). For a general fixed $c$ the marginal spin correlations
need not have the operator bound required by (5). The change of
coupling or the limit of large $c$ still requires an argument.

## 7. Exponential concentration of the orientation difference

In the same parameter range and for any $u>0$, we have
$$
 P\{|b|\ge u n\}
 \le 4\exp\left(\lambda n c^2-
      n^2\min\left\{\frac{u^2}{6c^2},\frac{\lambda u}{2}\right\}\right).
                                                                     \tag{11}
$$
The proof only uses the comparison at zero tilt to lower bound
the normalizing constant. It retains the negative exponential term
at order $n^2$ for every fixed $u>0$.

Define
$$
 B_*(y)=\tfrac12\mathbb E_g
    \big[\widetilde h(\beta(y+g))-\widetilde h(-\beta(y+g))\big].
$$
For $-1\le\theta\le1$ replace $q_*$ by
$q_{*,\theta}=q_*+\theta B_*$ and call its exponential law
$\pi_\theta$. The two weights in the convex combination before
smoothing are now $(1+\theta)/2$ and $(1-\theta)/2$. Thus (7)
holds unchanged, and $q_{*,\theta}\le a+\theta b$ everywhere by
the same use of Jensen as in §5.

The gradient of $B_*$ is $8\beta^2$-Lipschitz and satisfies
$|\nabla B_*|^2\le n\beta^2/2$ globally by the spectral constraint
on $\nabla\widetilde h$ in §3. Hence on the sign cube,
$$
 \sum_i(\Delta_i B_*)^2
 \le\sum_i(2|\partial_i B_*|+16\beta^2)^2
 \le4c^2+256c^4\le5c^2.
$$
Apply (3) with the arithmetic and geometric means of the endpoint
weights. This gives $\operatorname{Var}_{\pi_\theta} B_*\le 3c^2$.
Consequently
$$
 \psi(\theta)=\log\mathbb E_\pi e^{-\theta\lambda n B_*},
 \qquad
 \psi''(\theta)=\lambda^2 n^2\operatorname{Var}_{\pi_\theta} B_*
 \le3\lambda^2 n^2c^2 .
$$
Since $\psi(0)=\psi'(0)=0$ by symmetry, comparison of normalizers
gives
$$
 \mathbb E_P e^{-\theta\lambda n b}
 \le\frac{e^{\lambda n c^2}}{\pi(E)}e^{\psi(\theta)}
 \le 2\exp\big(\lambda n c^2+
              \tfrac32\lambda^2 n^2 c^2\theta^2\big)
$$
for large $n$. Here the numerator uses $q_{*,\theta}\le a+\theta b$
and the denominator uses (10) at $\theta=0$. Markov's inequality
with $\theta=\pm\min\{1,u/(3\lambda c^2)\}$ proves (11).
