# An obstruction to preserving any threshold above the liminf by orthogonal lifts

13 December 2026. Proof for independent review. The original MO limit is open.

Write $Q_A(x)=x^TAx/2$, $\Phi(A)=\max_{x\in\{\pm1\}^n}|Q_A(x)|$,
$a(A)=\Phi(A)/n^{3/2}$, $\alpha_n=\min_A a(A)$ and
$L=\liminf_n\alpha_n$. Minima run over symmetric zero-diagonal complete
signings. We use the same norms on real symmetric zero-diagonal matrices.

## 1. Statement

Replace each vertex $i$ by $d\ge2$ vertices. Choose isometries
$U_i:\mathbb R^d\to\mathcal H$ into any common real Hilbert space.
The proposed real matrix has off-diagonal blocks
$$
             F_{ij}=\sqrt d\, A_{ij} U_i^* U_j\qquad(i\ne j).            \tag{1}
$$
Use arbitrary symmetric zero-diagonal blocks on the diagonal. The square
case rotates the copies of $\sqrt d(A\otimes I_d)$ independently at
each vertex. Contractions are also covered. Complete each to an isometry
in its own extra orthogonal space, preserving all cross products.
This includes convex combinations of (1) with fixed $A,d$ by weighted
direct sum.

**Theorem.** For every $t>0$ there are $K<\infty$, $\eta>0$ and
arbitrarily large orders $n$ with a complete signing $A$ such that
$$
 \|A\|_{\rm op}\le K\sqrt n,\qquad a(A)\le L+0.99t,                    \tag{2}
$$
yet for **every** $d\ge2$, every choice in (1), and every complete
signing $B$ of order $N=nd$,
$$
           a(B-F)\le\eta\quad\Longrightarrow\quad
           a(B)\ge L+1.02t .                                         \tag{3}
$$
In particular no threshold $c>L$ can be preserved on all its sources
by these lifts, even allowing vanishing error in the Boolean objective
uniformly over spins. Take $t=c-L$. The choice of lift may depend on
the entire source. The error concerns the norm of the **difference**.

* If $L<1/2$, some sources strictly below $1/2$ give only outputs
  strictly above $1/2$. If $L=1/2$, convergence follows already from
  [CORE, §6](../CORE.md). The theorem needs no unreviewed numerical bound.
* The sources can have arbitrarily small **fixed** excess over optimum,
  since $\alpha_n\ge L-o(1)$. The gap in (3) shrinks with $t$.
  This leaves open a transfer restricted to exact minimizers or with
  loss tending to zero as the excess tends to zero.
* Exact sign lifts exist for every source for arbitrarily large $d$.
  For example take $q=2^j\ge n$, $d=q^2$, and distinct parameters
  $b_i\in\mathbb F_q$. With $\chi$ a nontrivial additive character,
  use the matrices $q^{-1}\chi(b_i xy+sx+ty)$, rows $(x,y)$ and
  columns $(s,t)$ over the field. Character orthogonality gives
  orthonormal columns. In a cross product the sum over $y$ fixes
  precisely one $x$, giving entries $\pm1/q$.

The proof inserts a finite bilinear form into a small fraction of the
vertices of a nearly optimal signing. An adversary can realize more
than its entire scalar value on the lifted block, in either orientation.
The other vertices still cost at least their own order's minimum.
This argument optimizes over the lifted cube itself. It requires no
decoder or bound on the information available to one.

## 2. A finite real matrix with a strict margin

We need a real $q\times q$ matrix $W$ and unit vectors $p_u,p'_v$
with
$$
 S=\max_{\epsilon,\epsilon'\in\{\pm1\}^q}
       \sum_{uv}W_{uv}\epsilon_u\epsilon'_v>0,\quad
 V=\sum_{uv} W_{uv}\langle p_u,p'_v\rangle,\qquad
                   (2/\pi)V>1.05 S .                               \tag{4}
$$
Here $q$ is just a fixed integer. This is a real Grothendieck gap.
We include a proof of the numerical margin to avoid dependence on
any quoted value of the Grothendieck constant.

Let $G$ be standard Gaussian in dimension $h=2048$, $b=1/6$,
$m_0=\sqrt{2/\pi}$. For sign functions $f,g$ of the same $G$ put
$p=\Pr(f\ne g)$. Writing the inner product as a difference of
squared norms gives
$$
 \langle\mathbb E Gf,\mathbb E Gg\rangle-b\mathbb E fg
 \le \|\mathbb E G(f+g)/2\|^2-b+2bp .
$$
In the direction of the last vector, its norm is at most the integral
of $|Z|$ over the largest $1-p$ fraction of a standard scalar normal
$Z$. Indeed $(f+g)/2$ is zero off the agreement set. Thus with
$\Pr(|Z|\le u)=p$ the displayed upper bound is at most
$$
 D(u)=m_0^2 e^{-u^2}-b+2b\Pr(|Z|\le u).
$$
For $0\le u\le1/2$, use $e^{-u^2}\le1-7u^2/8$ and
$\Pr(|Z|\le u)\le m_0 u$ to obtain $D(u)\le m_0^2-b+8b^2/7$.
On $[1/2,\infty)$ the derivative has the sign of
$b-m_0 u e^{-u^2/2}$. It starts negative and changes sign just
once, to positive. The limit at infinity is $b$. Hence the same
bound holds everywhere.

Choose a finite-valued approximation $Z_0=Z_0(G)$ with
$\mathbb E\|G-Z_0\|\le10^{-5}$ by truncation and a fine grid.
For atoms $z_u$ with probabilities $\rho_u$, put
$$
 W_{uv}=\rho_u\rho_v\langle z_u,z_v\rangle
             -b\rho_u\mathbf1_{\{u=v\}}.
$$
Sign choices on atoms give functions as above. Each Gaussian first
moment has norm at most $m_0$, so replacing $G$ in both moments
costs at most $2m_0\,10^{-5}+10^{-10}$. Consequently $S<0.503$.
Take $p_u=p'_u=z_u/\|z_u\|$ with any unit choice at zero. Then
$$
 V=\|\mathbb E[Z_0 p(Z_0)^T]\|_F^2-b
   \ge(\mathbb E\|Z_0\|)^2/h-b>0.831.
$$
Indeed $\mathbb E(\|G\|-\sqrt h)^2\le
\mathbb E(\|G\|^2-h)^2/h=2$, so $\mathbb E\|G\|\ge\sqrt h-1/\sqrt h$.
These bounds give (4) using $3.14<\pi<22/7$. Positivity of $V$
implies $W\ne0$, hence $S>0$ by independent random signs.

## 3. The source

Take orders $m\to\infty$ with $\alpha_m\to L$. By
[same-order regularization, (1)–(2)](NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md)
choose complete signings $H$ on these orders with
$a(H)\le L+0.002t$ and $\|H\|_{\rm op}=O_t(\sqrt m)$ for large $m$.
This only uses the objective bound on the regularized matrix.

Fix a sufficiently small constant $0<\rho<1$ so that
$$
       12\sqrt\rho<0.004t,\qquad
       L[1-(1-\rho)^{3/2}]+4\rho^{3/2}<0.004t .                       \tag{5}
$$
Add $k=2qr$ vertices in two groups of $q$ classes of $r$ copies,
choosing integers $r$ so that $k/n\to\rho$, $n=m+k$. Call these
vertices $J$. On $J$ prescribe a symmetric mean matrix $P$, zero
except between the two groups, with entry
$$
            P_{ij}=\lambda W_{uv},\qquad
            \lambda=\frac{0.98t\,n^{3/2}}{r^2 S}                     \tag{6}
$$
from class $u$ on the left to class $v$ on the right.
These means are $O_{t,\rho,W}(n^{-1/2})$, hence feasible.
Their Boolean norm is exactly $0.98t\,n^{3/2}$ by taking class
averages in the cube and then maximizing at vertices.

Keep $H$ and fill all remaining edges independently by signs with
these means, using mean zero between $J$ and the old vertices.
Write $A=(H\oplus P)+E$. One can arrange
$$
                \|E\|_{\rm op}\le8\sqrt n,\qquad
                \|E[J]\|_{\rm op}\le8\sqrt k .                      \tag{7}
$$
Indeed, in dimension $s$ for a fixed unit vector $v$, Hoeffding gives
$\Pr(|v^TEv|>4\sqrt s)\le2e^{-4s}$ since the independent summands
have interval lengths at most $4|v_i v_j|$. A $1/4$-net of size
at most $9^s$ controls the operator norm within a factor two.
Use the union bound at both sizes. Now
$\Phi(E)\le8\sqrt n\sqrt{mk}+4k^{3/2}$ by splitting off $J$.
Equations (5)–(7) imply (2), since $\|P\|_{\rm op}=O_{t,\rho,W}(\sqrt n)$
by its entry bound.

## 4. What a small Boolean rounding error forces

Suppose (3) fails along a subsequence of the constructed sources with
$a(B-F)=o(1)$ and $a(B)<L+1.02t$. This suffices for contradiction
since failure of a uniform $\eta$ on every tail would give such a
subsequence. Allow $d$ and all isometries to vary. Put $C_{ij}=U_i^*U_j$.

Write $D=B-F$ and let $D_0$ be its off-block-diagonal part.
Averaging conjugation of $D$ by independent sign flips of whole
fibers isolates the block diagonal. Thus $\Phi(D_0)\le2\Phi(D)$.
The bilinear cube norm of $D_0$ is at most $4\Phi(D_0)$ by polarization.
Testing on random signs on one side and optimizing on the other shows
that the sum of Euclidean row norms is $o(N^{3/2})$. Here
$\mathbb E|\sum a_i\epsilon_i|\ge\|a\|_2/\sqrt3$ follows from the
second and fourth moments by Hölder. Each row of $D_0$ has norm at
most $2\sqrt N$ since the blocks $C_{ij}$ are contractions. Therefore
$\|D_0\|_F^2=o(N^2)$, or equivalently
$$
 \frac1{n^2}\sum_{i\ne j}\frac1d
 \|C_{ij}-A_{ij}B_{ij}/\sqrt d\|_F^2=o(1),                            \tag{8}
$$
where $B_{ij}$ denotes the $d$ by $d$ block.

Necessarily $d\to\infty$. Otherwise pass to fixed $d\ge2$.
For each fixed integer $\ell$ we can sample $\ell$ distinct indices
with every pair error in (8) tending to zero, by the mean bound.
Take a convergent subsequence of the Gram matrices of their $\ell d$
columns. In the limit each off-diagonal block has entries
$\pm1/\sqrt d$ and operator norm at most one. Its squared Frobenius
norm $d$ forces orthogonality, so all frames span the same $d$-space.
This gives arbitrarily many orthonormal bases in that space with all
cross inner products of magnitude $1/\sqrt d$. Even their first vectors
form a uniformly separated set on a fixed compact sphere, impossible.

It follows from (8) that, averaged over distinct pairs,
$$
       1-\|C_{ij}\|_F^2/d=o(1),\qquad
       d^{-1}\sum_{ab}|(C_{ij})_{ab}|^4=o(1).                       \tag{9}
$$
The first follows by the triangle inequality and Cauchy–Schwarz.
For the second use $|x|^4\le8(|x-y|^4+|y|^4)$ with
$|y|=1/\sqrt d$ and $|x-y|\le2$. Both quantities are nonnegative,
so (9) holds also on each pair of distinct planted classes, since
$r/n$ tends to a positive constant.

## 5. The adversary on the lifted cube

First fix a maximizer on the $md$ old vertices of $B$. Choose
$\sigma\in\{\pm1\}$ so that its oriented score is positive.
The contribution, divided by $N^{3/2}$, is at least
$(m/n)^{3/2}\alpha_{md}\ge(1-\rho)^{3/2}L-o(1)$.

For each planted vertex $i$ set $v_i=p_u$ on the left and
$v_i=\sigma p'_v$ on the right according to its class. With one
standard Gaussian $g$ on the finite span involved, take signs
$$
          Y_{ia}=\operatorname{sgn}\langle g,v_i\otimes U_i e_a\rangle .
$$
They are fair and independent **within** each fiber. Thus all
old-to-new terms and all within-fiber terms have mean zero.
Replace $B$ on the planted vertices by $F$ at cost at most
$\Phi(D)=o(N^{3/2})$ by restriction.

The expected contribution from lifting the centered error $E[J]$
has absolute value at most $4(kd)^{3/2}$. In fact for any realization
of the signs it is bounded by
$$
 \left|d^{3/2}\sum_{i<j\in J}E_{ij}\langle w_i,w_j\rangle\right|
      \le \tfrac12 d^{3/2} k\|E[J]\|_{\rm op},
 \qquad w_i=U_iY_i/\sqrt d .
$$
Here the $w_i$ are unit vectors. This estimate does not require
independence of the chosen rotations from the realized source.

For a left-right pair put $z=\langle v_i,v_j\rangle$. Gaussian sign
rounding gives
$$
 \frac1d\mathbb E[Y_i^T C_{ij}Y_j]
   =\frac{2}{\pi d}\sum_{ab}(C_{ij})_{ab}
                     \arcsin(z(C_{ij})_{ab})
   =\frac2\pi z+e_{ij}.                                               \tag{10}
$$
The first equality follows by measuring the angle between the two
Gaussian directions. The absolute error is bounded by a constant
times the sum of the two quantities in (9), using
$|\arcsin x-x|\le(\pi/2-1)|x|^3$ from the power series.
Thus the mean absolute error tends to zero on every class pair.
The factor $\sqrt d$ in (1) supplies the remaining normalization.
After multiplication by $\sigma$, the planted mean contributes
$$
 \frac{\lambda r^2 d^{3/2}}{N^{3/2}}\big((2/\pi)V+o(1)\big)
     \ge 0.98t\cdot1.05-o(1)
$$
to the normalized expected score by (4) and (6). Some Boolean
choice attains at least this combined expectation. Consequently
$$
 a(B)\ge (1-\rho)^{3/2}L+1.029t-4\rho^{3/2}-o(1)
             >L+1.02t
$$
for large $n$ by (5), the desired contradiction.

## 6. Iterating the lift

The obstruction also applies if a construction uses many stages of
(1) with total normalized Boolean error tending to zero. Isometries
compose. For multipliers $d,e$, if the second maps are $V_{ia}$,
the combined frame for vertex $i$ has columns
$U_i e_a\otimes V_{ia}e_b$. These are orthonormal within each original
fiber. Arbitrary inner blocks stay inside that fiber.

For clarity, propagate each rounding error separately, with zero
diagonal blocks in subsequent linear maps. For a real symmetric
zero-diagonal error $R$ of order $s$, any lift of it by (1) with
zero diagonal blocks has normalized norm at most
$\pi a(R)/\log(1+\sqrt2)$. Indeed the normalized quadratic test reduces
to $s^{-3/2}|\sum_{i<j}R_{ij}\langle w_i,w_j\rangle|$ for unit
vectors as above. Apply the [bilinear vector bound and polarization,
(6)–(7)](NOTE_2026-09-05_NORM_CAP_FIELD_RESPONSE.md).
Each error passes through **one** composite lift, so the constant
is paid once per error. The chosen diagonal blocks at all stages
contribute only to the final original fibers. Thus the final matrix
satisfies the hypothesis of (3) for sufficiently small total error.

This rules out a uniform threshold argument even through such
intermediate orders. No conclusion about oscillation follows.
