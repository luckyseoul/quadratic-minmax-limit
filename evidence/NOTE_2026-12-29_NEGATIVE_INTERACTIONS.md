# Prescribed spin entropy with larger negative interactions

29 December 2026. Analytic draft for independent review.

The [moment variations](NOTE_2026-12-29_MOMENT_VARIATIONS.md)
give an estimate on both sides of the pressure at small operator
norm. Here only the **entropy lower estimate** is needed. We extend
it to a directionally asymmetric range of eigenvalues. We use
notation and equation numbers from that note throughout.

## 1. Claim

For $|m_i|<1$ suppose $C=V+VBV$ is positive definite with
$\operatorname{diag}C=v$. Put $T=V^{-1}-C^{-1}$, $J=\operatorname{off}T$.
There exist universal $\rho>0$ and $A<\infty$ such that
$$
 \begin{gathered}
 -\tfrac{11}{20}I\preceq J\preceq\tfrac1{20}I,\qquad
 \max_i\|J e_i\|\le\rho\\
 \implies\quad (m,C)\text{ are realizable by signs},\qquad
                  H_*\ge H_0-A S .                               \tag{19}
 \end{gathered}
$$
Here $e_i$ is the $i$th standard basis vector.
We prove the assertion with *the same* $\rho,A$ in all dimensions.
There is no small-operator-norm restriction on a subsequent
objective evaluated at the resulting spin law.

## 2. Coordinates and boundaries

For fixed $J,m$ in this domain there is a unique $C$ as above.
For example maximize $\langle J,C\rangle+\log\det C$ on that
fixed diagonal. The maximum is interior relative to the diagonal
constraints by divergence at the singular boundary, and uniqueness
follows by strict concavity. Stationarity is exactly the equation
for the off-diagonal of $K=C^{-1}$. Inversion by blocks gives
$$
 T_{ii}=-J_{i,-i} (K_{-i,-i})^{-1} J_{-i,i}\le0 .
$$
In particular $K\succeq(19/20)I$ and $|T_{ii}|\le 2\rho^2$.
The diagonal formula remains regular at $v_i=0$ with submatrix
inverses written as
$V_{-i}(I-T_{-i,-i}V_{-i})^{-1}$, where $V_{-i}$ deletes row
and column $i$. This system on $-2\rho^2\le T_{ii}\le0$ has
Lipschitz constant $O(\rho^2)$ in maximum norm by the resolvent
identity and the row bound. Thus the solution is smooth up to
the boundary. In particular
$$
 B=(I-TV)^{-1}T,\quad
 \|T-J\|\le2\rho^2,\quad \|B\|=O(1),\quad
       \max_i\|B e_i\|=O(\rho).
$$
Here $B$ has zero diagonal. The formulas imply this also at the
boundary by continuity. The positive determinant in (2) stays
away from zero at fixed dimension by $I+VB=(I-VT)^{-1}$.
Restriction at a deterministic spin gives the principal $B,T,J$
on the other coordinates, by the series or the diagonal formula.
All bounds on $J$ survive restriction.

## 3. Inward variation

Use the zero raw drift variation of (5)–(7), now prescribing
$L_{ii}=\ell=3/2$. We give the estimates with this larger
diagonal. Write $O_{\rm op}(\cdot)$ for bounds in operator norm.
For a symmetric $B$ with maximum row norm $b_0$, we have
$\|B\circ H\|\le b_0\|H\|$ by absolute row and column sums.
Here $\|G\|,\|P\|=O(\rho^2)$, also for the absolute sums, and
$\|Z\|=O(1)$. Thus (7) still has a unique symmetric solution
by contraction. It satisfies
$$
 \begin{aligned}
 L &= \ell I+B+\ell(VB+BV)+O_{\rm op}(\rho),\\
 \|L\|&=O(1),\qquad \max_i\|\operatorname{off}(L)e_i\|=O(\rho).
 \end{aligned}
$$
For clarity the terms in (7) involving $L$ beyond the prescribed
diagonal have norm at most $O(\rho)\|L\|$. Once the row estimate
is available, $H\circ B$ and $L\circ B$ have absolute sums
$O(\rho^2)$ since the diagonal of $B$ vanishes. This improves
the displayed error to $O_{\rm op}(\rho^2)$.

With $W=VLV$, conjugating by $K$ gives
$$
 KWK=\ell I+T-T(V+\ell V^2)T+O_{\rm op}(\rho^2).                   \tag{20}
$$
Indeed $KV=I-TV=Z^{-1}$ and $KV B=T$. Multiplying out the
three terms $B,\ell VB,\ell BV$ cancels the linear mixed terms
from $(I-TV)\ell I(I-VT)$. The lower bound for the main part of
(20) is at least
$\ell-11/20-(1+\ell)(11/20)^2-O(\rho^2)>0$
for sufficiently small $\rho$. Thus $L$ is positive definite.

Equation (13) now gives
$$
       \dot J=-J+J(V+\ell V^2)J+O_{\rm op}(\rho^2),\qquad dJ=0.   \tag{21}
$$
Indeed $D'$ has bounded operator norm and off-diagonal row norms
$O(\rho)$ by the formula there. Hence $\|B\circ D'\|=O(\rho^2)$.
Removing the diagonal of the second term in (21) also costs
$O(\rho^2)$. On either spectral boundary (21) is strictly
inward in every extreme eigenvector. At the lower end the second
term is nonnegative. At the upper end it contributes at most
$(5/2)(1/20)^2$.

At a row boundary write $z=Je_i$, $D=V+\ell V^2$. Since
$0\preceq D\preceq(5/2)I$, split $D$ into $(5/4)I$ and an
error of norm at most $5/4$. This gives
$$
 z^\top JDz\le\tfrac54(1/20+11/20)\|z\|^2
                 =\tfrac34\|z\|^2 .
$$
It follows that $z^\top\dot Je_i\le-\rho^2/4+O(\rho^3)$ on
$\|z\|=\rho$. The inward inequalities hold also in neighborhoods
of the respective boundaries.

## 4. Cubic cost, feasibility and entropy

We detail the size estimates since a bound in terms of dimension
would defeat the application. In the proof of (8) replace $r$ in
the row bounds for $B$ by $O(\rho)$, and use $\|L\|=O(1)$.
Explicitly $(H\circ B)B$ costs $O(\rho^2)|B|_3$ by the absolute
sums above. In $((HP)\circ Z)Z^\top$ the first factor is a
diagonal of norm $O(\rho^2)$ plus an array of entrywise
$\ell^3$ norm $O(\rho^2)|B|_3$ and absolute row and column sums
$O(\rho^3)$. Multiplying by $I+VB$ and dropping the diagonal
also costs $O(\rho^2)|B|_3$. Thus
$|\operatorname{off}L|_3\le C|B|_3$ in (7).
We still have
$$
 \|G\|_F^2\le C\rho S,\quad |\langle W,E\rangle|\le C S,\qquad
                     \dot S=-3S+O(\rho^2 S)\le -2S .
$$
Indeed in (9)–(10) we use the row bounds for $B,G,P$ and the
last entrywise bound for $L$. In (11) use $\|\mathbb E ww^\top\|=O(1)$,
$|G^2|_{3/2}\le O(\rho^2)S^{2/3}$ and
$\max|B_{ij}|\,\|P\|_F^2=O(\rho^2 S)$, with $\|Z\|=O(1)$.

First prove realizability, by induction on dimension. Given any
linear functional $l$ of the raw moments, test the maximum of
$$
        l(m,R)-\max_x l(x,xx^\top)-\delta S,\qquad \delta>0 .
$$
At deterministic spins use the induction hypothesis, restricting
the functional (which may introduce a constant and linear terms).
At $S=0$ independent signs suffice. In the interior, a positive
maximum would have strictly positive drift by (11) with zero raw
drift, which is impossible. To exclude the other boundaries use
the barrier device of [§6](NOTE_2026-12-29_MOMENT_VARIATIONS.md#6-boundaries-and-the-maximum-argument),
now with
$$
 \Psi(J)=\operatorname{tr}((I/20-J)^{-1}+((11/20)I+J)^{-1})
                   +\sum_i(\rho^2-\|J e_i\|^2)^{-1}.
$$
Each term approaching a pole has nonpositive drift by (21) and
$dJ=0$. The others have an upper bound at fixed dimension and
radius, uniformly in $m$. The maximum argument followed by
continuity applies unchanged. Let $\delta\downarrow0$ and
separate by linear functionals. This proves feasibility for the
whole domain. Dimension one is immediate.

With all inequalities strict and means interior, the raw moment
point has an open neighborhood of feasible points. Indeed (1)
defines $J$ continuously from the raw moments, and $C\succ0$
is open. The argument for (4) therefore applies. Test
$H_0-H_*-A S$ as in §4 of the same note, using the bounds above.
The same barrier and deterministic-spin induction for this
difference now prove (19). $\square$
