# Exact minima of the spin pressure at weak coupling

29 December 2026. Analytic draft for independent review.

This is an order limit for the **minimum over all signings**.
It uses neither an exponential average over the signings nor an
outer temperature limit. It holds also along the full balanced
two-block interpolation. We use the new
[finite moment variations](NOTE_2026-12-29_MOMENT_VARIATIONS.md)
and their [extension to negative interactions](NOTE_2026-12-29_NEGATIVE_INTERACTIONS.md).
All estimates below are for natural logs.

## 1. Result and scope

Write $Q_M(x)=x^\top Mx/2$, and for a real symmetric matrix with
zero diagonal let
$$
 L_s(M,b)=\log\mathbb E_x e^{s b Q_M(x)},\quad
 a(M,b)=\tfrac12(L_++L_-)
$$
where $x$ is uniform on the spin cube and $s=\pm1$. Use **any**
$F$ satisfying $a\le F\le\max_s L_s$, including
$\log\mathbb E_x\cosh(bQ_M(x))$. Put
$$
 d=(1+\sqrt{1+4b^2})/2,\quad t=b/d,\qquad
 r(b)=bt/2+\tfrac14\log(1-t^2).
$$

**Theorem 1.** For a universal $b_0>0$ and $0\le b\le b_0$,
$$
 \lim_{n\to\infty}\frac1n\min_A F(A/\sqrt{n-1},b)=r(b),             \tag{1}
$$
where $A$ runs over the complete symmetric signings. The convergence
is uniform in this range of $b$ and in $F$. The same limit holds
with $\sqrt n$ in the denominator. For the latter normalization,
at even size $n$ split the vertices into two equal parts. Multiply
the entries within parts by $\sqrt{2-u}$ and those across by
$\sqrt u$. Then (1) holds **uniformly for $0\le u\le1$**.

In particular, for each such $b>0$, dividing (19) of the
[September interpolation](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#6-exact-optimized-path-identity-not-a-cross-order-bound)
by the full order, the imbalance integral goes to zero. This
remains true for the integral over any subinterval, uniformly.
The proof there bounds the integral of the absolute value of the
other error terms by $O_b(\sqrt n+1)$.

This goes beyond the [real small-coupling limit](NOTE_2026-12-16_SMALL_C_LIMIT.md)
in a different direction. Its parameter bound does not allow the
outer inverse temperature to diverge at fixed $b$. The value here
is the [unit-variance Gaussian minimum](NOTE_2026-12-15_UNIT_VARIANCE.md).
There is no claim that the same formula continues to large $b$.
Indeed $r(b)/b\to1/2$ whereas the [first split draft](NOTE_2026-12-15_FIRST_SPLIT.md)
would force a strictly smaller upper bound there. To prove
convergence by pressure one needs the order dependence divided by
$b$ to vanish for unbounded $b$.

### Reduction for the lower bound

We minimize $a$ on either profile, scaling first to make every
row of $M$ have squared norm one. The diagonal is zero. For the
two-block normalization above the rescaling factor tends uniformly
to one since the squared norm is $1-(2-u)/n$. In particular
$\max |M_{ij}|=O(n^{-1/2})$.

At an edge-local minimizer with $J=bM$, the two estimates
[(1) and (5) of the two-spin calculation](NOTE_2026-12-15_FLIP_SCORES.md)
give
$$
                 \|J\|\le 1+o_{b\downarrow0}(1) .                   \tag{2}
$$
Indeed in either phase the expectation of $h_i\tanh h_i$ is
at most $2b^2$ for the field $h_i$ including the factor $b$.
Thus $\max_i\mathbb E|h_i|\le b+2b^2/\tanh b=O(b)$. Take
$R=\sqrt b$ in the two-spin estimate for both signs and absorb
the term $O(b^{1/4})\|J\|$. This is the only use of optimality
in the lower estimate. Work with $\|J\|\le 11/10$.

## 2. A lower estimate for one phase

Use $J$ for either $bM$ or $-bM$. Let
$\delta=1/100$ and $c_-=1/2$. Define scalar functions for
$|x|\le11/10$ by
$$
 u(x)=\min(\delta,\max(-c_-,x)),\qquad
 w(x)=\frac1{d-u(x)},\qquad
 z(x)=\frac1{d-\min(3/4,\max(-c_-,x))}.                           \tag{3}
$$
Write $W=w(J)$, $Z=z(J)$ by spectral calculus, $P=Z-W\succeq0$,
and
$$
        D=\operatorname{tr}((J^2-b^2 I)^2),\qquad
        E_3(J)=\sum_{ij}|J_{ij}|^3 .
$$
Throughout $b$ is sufficiently small and positive. Constants
in big-O bounds may depend on the displayed fixed cutoffs.
We claim
$$
 \boxed{\quad L_+(J,1)\ge\tfrac12
     \{dn+\operatorname{tr}((J-dI)Z)+\log\det Z\}
                 -O(bD+E_3(J)).\quad}                              \tag{4}
$$
Here the normalization uses $d$ as a multiplier for the unit
diagonal. The test matrix $Z$ need not itself have unit diagonal.

### Elementary bounds

In this proof $W$ has eigenvalues in $[0.65,1.02]$ and $Z$ in
$[0.65,4]$. Write $k$ for the number of eigenvalues of magnitude
above $\delta$. By $b<\delta/2$, $k=O(D)$, and the corresponding
spectral projection has each diagonal at most $b^2/\delta^2$
since $(J^2)_{ii}=b^2$. Thus
$$
 \|P\|_*\le O(D),\qquad 0\le P_{ii}\le O(b^2),\qquad
                  \max_i\|(W-I)e_i\|\le O(b).
$$
The last follows from $|w(x)-1|\le O(|x|+b^2)$. The nuclear
norm is denoted by $\|\cdot\|_*$. We shall also use
$$
 \|\operatorname{diag}(W-I)\|_2^2\le O(b^2D),\quad
 \|\operatorname{off} W-J/d\|_F^2\le O(D),\quad
 E_3(\operatorname{off} W)\le O(E_3(J)+bD).                         \tag{5}
$$
Indeed
$w(x)-1-x/d=(u(x)^2-b^2)/(d(d-u(x)))+(u(x)-x)/d$
since $d^2-d=b^2$. It is bounded by $O(|x^2-b^2|)$.
For its diagonal subtract $(x^2-b^2)/d^2$, which has zero
diagonal as a matrix. The remainder is at most
$O(|x||x^2-b^2|)$ even for $|x|>\delta$ by increasing the
constant. Cauchy–Schwarz in the spectral measure at each vertex
gives the first estimate in (5). The zero diagonal of $J$ matters
here. For the last estimate cube the main term and error separately,
bounding the maximum entry of the error by $O(b)$.

### A latent Gaussian and feasible sign laws

Draw $g\sim N(0,P)$, and let $m$ be obtained by clipping its
coordinates at $\pm1/20$. Put $v_i=1-m_i^2$, $V=[v]$ and take
$$
          C=W+[v-\operatorname{diag} W],\qquad C_{ii}=v_i .        \tag{6}
$$
Writing $[y]$ for the diagonal matrix of $y$, we have
$$
 \mathbb E\|m-g\|^2+\mathbb E\sum_i m_i^4+
 \mathbb E\|C-W\|_F^2\le O(b^2D),\qquad
           \|\mathbb E mm^\top-P\|_*\le O(bD).                    \tag{7}
$$
Use $\sum_i \mathbb E g_i^4=3\sum_i P_{ii}^2=O(b^2 D)$,
(5), and $\|xy^\top\|_*=\|x\|\|y\|$ followed by Cauchy–Schwarz.
The last argument gives also
$\|\mathbb E gm^\top-P\|_*\le O(bD)$.

For (19) in the [entropy extension](NOTE_2026-12-29_NEGATIVE_INTERACTIONS.md)
we need a bound on $\operatorname{off}(-C^{-1})$ for **every**
retained $m$. By (5) and the row bound, for all sufficiently
small $b$ we have $\|C-W\|\le0.003$, so $C\succeq0.64 I$,
$\|C^{-1}-W^{-1}\|<0.008$ and the off-diagonal difference
has norm below $0.016$. Here $W^{-1}=dI-u(J)$,
$-I/2\preceq u(J)\preceq0.01 I$ and the diagonal of $u(J)$
is $O(b)$ since $\|u(J)e_i\|\le b$.
Thus the two spectral bounds hold strictly. Moreover
$C^{-1}e_i-v_i^{-1} e_i=-v_i^{-1} C^{-1}(\operatorname{off}W)e_i$
has norm $O(b)$ uniformly. This proves the needed row bound.

Conditional on $g$ draw signs $X$ with these moments and maximum
entropy. This law is measurable by the interior moment argument
in the variations note. The entropy estimate and (5) give
$$
 H(X\mid g)\ge n\log 2+\tfrac12 \mathbb E\log\det C
                           -O(E_3(J)+bD) .                         \tag{8}
$$
Indeed the off-diagonal entries of $B$ in (1) of that note are
$W_{ij}/(v_i v_j)$ with denominators uniformly away from zero, and
$H_{\rm bin}(m_i)-\log v_i/2=\log 2+O(m_i^4)$.
Taylor expand $\log\det C$ about $W$. The error after the linear
term is $O(\|C-W\|_F^2)$ by the common lower bound on the segment.
In that linear term replace $W^{-1}$ by $dI-J$. The difference
$J-u(J)$ has Frobenius norm $O(\sqrt D)$, so (7) gives
$$
 \mathbb E\log\det C
       \ge\log\det W+d(n-\operatorname{tr} Z)-O(bD).              \tag{9}
$$
Here $C-W$ is diagonal and $\mathbb E\|m\|^2=\operatorname{tr}P+O(bD)$.
Also $\mathbb E X^\top J X=\operatorname{tr}(JZ)+O(bD)$ since
$\|J\|\le11/10$ and its diagonal vanishes.

### Information recovered from the signs

Write $g=U y$ where $UU^\top=P$, $y$ is standard normal of
dimension $\operatorname{rank} P$, and set
$A=U^\top Z^{-1}$, $D_0=I-U^\top Z^{-1} U$.
We have $D_0=(I+U^\top W^{-1}U)^{-1}$ with bounded inverse.
The expected error matrix
$D_1=\mathbb E(y-AX)(y-AX)^\top$ satisfies
$$
                        \|D_1-D_0\|_*\le O(bD).                  \tag{10}
$$
To check this, the cross moment $\mathbb E y X^\top$ differs
from $U^\top$ in nuclear norm by at most
$(\operatorname{rank} P\cdot\mathbb E\|m-g\|^2)^{1/2}=O(bD)$.
In $\mathbb E XX^\top-Z$ the second-moment part involving $m$
has this bound by (7). For $\mathbb E(C-W)$ use
$\|A\mathbb E(C-W)A^\top\|_*\le\|A\|_F\|\mathbb E(C-W)\|_F\|A\|$
and $\|A\|_F=O(\sqrt D)$. Substitution gives (10).

Lower bound $I(y;X)$ by the expected log likelihood ratio of the
trial conditional Gaussian $N(AX,D_0)$ to the standard Gaussian at
$y$. This follows by nonnegativity of conditional relative entropy.
Thus
$$
 I(y;X)\ge-\tfrac12\log\det D_0+
                \tfrac12\operatorname{tr}(I-D_0^{-1}D_1)
       \ge \tfrac12(\log\det Z-\log\det W)-O(bD).                 \tag{11}
$$
In the rank-zero case take this term as zero. Since
$H(X)=H(X\mid g)+I(y;X)$, substituting (8)–(11) into
$\log\mathbb E_x e^{Q_J(x)}
\ge\mathbb E Q_J(X)+H(X)-n\log2$ proves (4).

## 3. Recovering the quadratic cost of both tails

Define $l_b(x)=(x-d)z(x)+\log z(x)$ and
$k_b(x)=(l_b(x)+l_b(-x))/2$. We show with an absolute
$\gamma>0$ for all sufficiently small $b$ and all $0\le x\le 11/10$
$$
 k_b(x)\ge k_b(b)+\frac{x^2-b^2}{2d}+\gamma(x^2-b^2)^2 .            \tag{12}
$$
For $0\le x\le1/2$ we have
$k_b(x)=-1-\tfrac12\log(d^2-x^2)$. As a function of $x^2$
it has derivative $1/(2d)$ at $b^2$ and second derivative
at least $1/(2d^4)$ on this interval, so (12) holds.

For $x\ge1/2$ check a strict gap at $b=0$ and use compactness.
In the range $1/2\le x\le3/4$ the derivative of $k_0(x)$
is $(1/(1-x)-2/3)/2$ and is greater than $x$, since at the
left endpoint it is $2/3$ and its derivative is at least two.
For $3/4\le x\le11/10$ it is $5/3>x$. At $1/2$ the value
already has a strict gap by the first case. Continuity in $(b,x)$
and boundedness of $(x^2-b^2)^2$ prove (12).

Average (4) over the two signs. The sum of $x^2-b^2$ over
the absolute eigenvalues of $J$ is zero. Furthermore
$(d+k_b(b))/2=(d-1)/2-\tfrac14\log d=r(b)$.
Absorbing $O(bD)$ into the positive last term of (12) yields
$$
       a(M,b)\ge n r(b)+\tfrac{\gamma}4 D-O(E_3(bM)).               \tag{13}
$$
The proof works for **every** hollow symmetric $M$ with all
row norms one and $\|bM\|\le11/10$. The edge comparison (2)
puts the exact half-product minimum in this range.
On the profiles in §1 the last cost is $O(b^3\sqrt n)$.
This proves the lower side of Theorem 1 since $F\ge a$.

## 4. Matching upper constructions

Take first a hollow symmetric $M$ with $M^2=I$ and
$\max |M_{ij}|=O(n^{-1/2})$. For either sign $s$ put
$C=I+s t M$. At zero means this corresponds to $B=s t M$
in [the moment comparison](NOTE_2026-12-29_MOMENT_VARIATIONS.md#1-statements),
and $C^{-1}=dI-s b M$. Thus $h=0$, $J=s b M$ exactly and
$F$ of the moment comparison minus $n\log2$ is $n r(b)$
by direct substitution. The eigenvalues of $M$ are equally
many $+1,-1$ by the trace. The two-sided bound there gives
$$
                L_s(M,b)=n r(b)+O(b^3\sqrt n).                     \tag{14}
$$
In particular this applies at conference orders in [CORE §6](../CORE.md).
For an arbitrary order $n$ use a conference order $k\ge n$
with $k/n\to1$, restrict and replace $b$ in (14) by
$b\sqrt{(k-1)/(n-1)}$. Restricting cannot increase either log
partition at the retained scale by Jensen over removed spins.
Choose $b_0$ with room for a factor of two in all smallness
conditions. Continuity of $r$ gives the uniform upper bound.

For the balanced profile at order $n=2l$ take a conference
order $k\ge l$ as before and write $C_k$ for the unnormalized
conference signing. Use the orthogonal matrix
$$
        \frac1{\sqrt2}
         \begin{pmatrix}\sqrt{2-u}&\sqrt u\\
                        \sqrt u&-\sqrt{2-u}\end{pmatrix}
                      \otimes\frac{C_k}{\sqrt{k-1}} .
$$
It satisfies the hypotheses of (14) uniformly. At
$b'=b\sqrt{2(k-1)/n}$ keep the same $l$ indices in each
part. The missing cross edges are a matching, to be filled
arbitrarily with the indicated magnitudes. Their total change
in either phase log is at most $lb/\sqrt n$. This proves (1)
on the whole profile after using the rescaling in §1 for the
lower bound. $\square$

**Further consequence.** At fixed $0<b\le b_0$ all exact
half-product minimizers on the profiles, in row norm one, have
$\|M^2-I\|_F^2=o(n)$ by (13). One cannot substitute a different
minimizer into (2) without checking its hypotheses. Neither
statement identifies minimizers of the hard spin maximum.
