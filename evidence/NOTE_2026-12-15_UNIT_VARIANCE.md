# The Gaussian pressure with unit variances and the exact cost of using spins

15 December 2026. Analytic draft for independent review. This is a
supporting comparison for the [pressure approach](NOTE_2026-09-02_THERMODYNAMIC_INTERPOLATION_GATE.md).
The Gaussian problem below has a sharp answer at every inverse
temperature. Section 4 isolates the term that can change that answer
on the Boolean cube.

Let $M$ be real symmetric, with zero diagonal and $(M^2)_{ii}=1$.
The signing normalization here is $M=A/\sqrt{n-1}$ for $n\ge2$.
For $s=\pm1$ and $b\ge0$ define
$$
 g_s(M,b)=\frac12\max_{C\succ0,\ C_{ii}=1}
           \{s b\,\mathrm{tr}(MC)+\log\det C\},\qquad
 \bar g=(g_++g_-)/2.
$$
The covariance $C$ can be chosen separately for the two signs.
The objective is the expected signed energy of a centered Gaussian
with that covariance, less its relative entropy from independent
standard normals. Each coordinate has variance one.

Write
$$
 d=\frac{1+\sqrt{1+4b^2}}2,\qquad t=b/d,\qquad
 r(b)=\frac{bt}{2}+\frac14\log(1-t^2).
$$
Then
$$
                       \bar g(M,b)\ge n r(b).                     \tag{1}
$$
For $b>0$, equality holds **if and only if** $M^2=I$.
There is an exact sum of nonnegative errors for its derivative.
The bound needs no spectral cap on $M$.
For complete signings,
$$
 \lim_{n\to\infty}\frac1n\min_A\bar g(A/\sqrt{n-1},b)
 =\lim_{n\to\infty}\frac1n\min_A\max_s g_s(A/\sqrt{n-1},b)=r(b).
                                                                    \tag{2}
$$

The [November vector product inequality](NOTE_2026-11-11_RANDOM_ORTHOGONAL_MODEL_LAW.md)
concerns the zero-temperature vector problem for signings.
Here the logarithmic determinant gives inverse matrices with specified
diagonals. We use that extra condition to compare the energies at each
finite temperature. The [September Gaussian comparison](NOTE_2026-09-05_CORRELATED_SIGN_GAUSSIAN_FREE_ENERGY.md)
instead replaces random coefficients. Here $M$ stays fixed throughout.

## 1. The diagonal equations

The feasible closure is compact, and the objective tends to minus
infinity at a singular boundary. Strict concavity gives a unique
maximizer $C_s$. Differentiating in the off-diagonal entries gives
$$
                K_s=C_s^{-1}=D_s-s b M
$$
with $D_s$ diagonal. Conversely, positivity and the unit diagonal
of the inverse suffice for optimality. Tracing $K_s C_s=I$ gives
$$
 g_s=\tfrac12(\mathrm{tr} D_s-n-\log\det K_s),\qquad
 g_s'=\tfrac{s}{2}\mathrm{tr}(MC_s)
     =\frac{\mathrm{tr} D_s-n}{2b}\quad(b>0).
$$
For the derivative, compare the two maximizing objectives at $b$
and $b+h$ using each other's maximizers. The maximizer is continuous
by compactness, uniqueness and divergence of the log determinant
at the boundary, uniformly on bounded $b$ intervals for fixed $M$.

## 2. Average the inverse matrices before taking the diagonal

Put $D=(D_++D_-)/2$, $H=(D_+-D_-)/2-bM$,
$d_i=D_{ii}$ and $h_i=H_{ii}$. Thus $K_\pm=D\pm H$.
Use the positive definite block matrix with $D$ in both diagonal
blocks and $H$ in both off-diagonal blocks. Its two orthogonal
modes are $K_+$ and $K_-$. Inverting by blocks gives
$$
 S=D-HD^{-1}H\succ0,\qquad
 S^{-1}=\frac{C_++C_-}{2},\qquad (S^{-1})_{ii}=1 .
$$
By Cauchy–Schwarz $S_{ii}(S^{-1})_{ii}\ge1$, hence
$d_i\ge S_{ii}\ge1$. Define
$$
 \mathcal E(M,b)=
 \mathrm{tr}\big((S-I)S^{-1}(S-I)\big)
 +\sum_i\frac{h_i^2}{d_i}
 +t^2\sum_i\frac{(d_i-d)^2}{d_i}.
$$
The first term is $\mathrm{tr} S-n$, since $\mathrm{tr}S^{-1}=n$.
The squared column norms of $H$ are exactly $h_i^2+b^2$.
Consequently
$$
 \sum_i d_i=\mathrm{tr} S+\sum_i\frac{h_i^2+b^2}{d_i}.
$$
Use $d=1+b^2/d$ and the exact expansion
$1/d_i=1/d-(d_i-d)/d^2+(d_i-d)^2/(d_i d^2)$. This gives
$$
 (1+t^2)(\mathrm{tr}D-nd)=\mathcal E(M,b),\qquad
 \bar g'(M,b)-n r'(b)=\frac{\mathcal E(M,b)}{2b(1+t^2)} .          \tag{3}
$$
Indeed $b=t/(1-t^2)$ and $r'(b)=t/2=(d-1)/(2b)$.
Integrating from zero proves (1), with the value at zero obtained
by continuity. For $b>0$ equality of derivatives forces $D=dI$,
$H=-bM$ and $S=I$, hence $M^2=I$.
Conversely in this case $C_s=I+s t M$, $K_s=dI-s b M$ solve
the diagonal equations. Each $g_s=n r(b)$ by the derivative formula.
This proves strictness of (1) for every other $M$ and $b>0$.

## 3. All orders in the Gaussian problem

For each $n$ take a conference order $N\ge n$ with $N/n\to1$
from [CORE §6](../CORE.md), a conference signing $B$ of that order
and an $n$-vertex principal signing $A$. Extend any admissible $C$
to $C\oplus I_{N-n}$. The determinant is unchanged and the trace
agrees after rescaling. Therefore for either sign
$$
 g_s(A/\sqrt{n-1},b)
 \le g_s(B/\sqrt{N-1},b\sqrt{(N-1)/(n-1)})
 =N r(b\sqrt{(N-1)/(n-1)}).
$$
This proves (2) using (1). No optimization or distributional
assumption on the eigenvectors is needed.

## 4. The exact remainder for Boolean spins

Use $Z_s=\mathbb E_x\exp(s b x^TMx/2)$ on uniform spins and
$F=\log((Z_++Z_-)/2)$ as in the [two-spin note](NOTE_2026-12-15_FLIP_SCORES.md).
Let $\varphi_C$ be the centered Gaussian density with covariance $C$.
Define
$$
 R_s=\mathbb E_{x\in\{\pm1\}^n}\frac{\varphi_{C_s}(x)}{\varphi_I(x)},
 \qquad P=\bar g-nr(b).
$$
On a cube vertex $x^TD_s x=\mathrm{tr} D_s$. The density ratio
therefore gives $Z_s=e^{g_s}R_s$ exactly, and
$$
 F=nr(b)+P+\tfrac12\log(R_+R_-)
       +\log\cosh\left(\frac{g_+-g_-+\log R_+-\log R_-}{2}\right).
                                                                    \tag{4}
$$
Integrating (3) gives $P$ exactly. The last term is nonnegative,
but the density term can have either sign even when $P=0$.

**Near zero at fixed order.** The diagonal equations are analytic
near zero. The derivative of the map taking the diagonal of
$(D_s-s bM)^{-1}$ with respect to the diagonal variables at $I,0$
is minus the identity. Thus $C_s=I+s b M+O_M(b^2)$, using the zero
diagonal of $M$. For a small symmetric zero-diagonal $B$, expand
$\varphi_{I+B}(x)$ about $B=0$ in the upper-triangular entries.
Differentiation in $B_{ij}$, $i<j$, acts as
$\partial_{x_i}\partial_{x_j}$ on the density, directly by
differentiating the inverse and determinant. A degree-$k$ monomial
corresponds to $k$ edges with repetitions. After division by
$\varphi_I$ and averaging on the cube, a vertex with an odd
derivative vanishes by symmetry. A vertex with two derivatives
vanishes because $x_i^2-1=0$. Every incident vertex must therefore
have degree at least four. At order four only a single edge used
four times survives. Its coefficient is $(-2)^2/4!=1/6$, since the
fourth derivative divided by the scalar density is $x^4-6x^2+3$.
Taking logs and averaging the two signs cancels odd powers. Hence
$$
 \tfrac12\log(R_+R_-)=\frac{b^4}{6}\sum_{i<j}M_{ij}^4+O_M(b^6)
          =\frac{n b^4}{12(n-1)}+O_M(b^6)                         \tag{5}
$$
where the last equality uses a complete signing. The remainder
has **no dimension-uniform estimate here**.

**Opposite sign at order six.** Take the conference signing from
[CORE §6](../CORE.md) at $q=5$. Its unscaled energy is an odd integer
of magnitude at most $3\sqrt5$, hence at most five. At $t=15/16$,
$b=240/31$,
$$
 \frac1n\log Z_s\le\frac{200}{31\sqrt5}<3
   <\frac{225}{62}-\frac14\log(256/31)=r(b)=g_s/n .
$$
Use $\sqrt5>11/5$ and $e^{5/2}>256/31$ by the first four
terms of the exponential series. Thus **both** $R_s<1$.
This precludes simply dropping the density correction at all
temperatures. A fixed-order example does not disprove an asymptotic
estimate.

**What is needed for the original problem.** Let $W_n(b)$ be
the minimum over complete signings of the sum of the last three
terms of (4), divided by $n$. The same signing must be used in
every term. Uniform averaging of an antipodal maximizing pair gives
$$
 \frac{r(b)+W_n(b)}{b}\le
 \sqrt{\frac n{n-1}}\,\alpha_n
 \le\frac{r(b)+W_n(b)+\log2}{b}.
$$
Thus only the order dependence of the correction is at issue.
It suffices that $\limsup_n W_n(b)-\liminf_n W_n(b)=o(b)$ along
some unbounded sequence of $b$. This is the
[pressure criterion](NOTE_2026-09-02_THERMODYNAMIC_INTERPOLATION_GATE.md)
in the new variables, with no improvement in its quantifiers.
In fact $r(b)/b\to1/2$. If the [draft upper bound](NOTE_2026-12-15_FIRST_SPLIT.md)
$H<0.49978$ holds, then $\limsup_n W_n(b)/b<-0.00022$ for all
sufficiently large $b$. A dimension-uniform small correction at all
temperatures would then have the wrong scale. The useful target is
to compare the density term between orders while keeping the
nonnegative costs in (4) on the same matrices.
