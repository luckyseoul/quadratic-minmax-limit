# A finite Boolean witness and an upper bound on all centered tests

29 December 2026. Draft for independent review.

Write $G_\infty$ for the supremum of the triangle-independent
coefficient of the [centered Gaussian tests](NOTE_2026-12-29_CENTERED_PATH.md#1-which-value-is-being-computed).
The lower check constructs a single test. The upper check allows
every number of rounds and every rule. Both use integer arithmetic
in [the checker](../scripts/centered_prices.py). Run
`python3 -B -m scripts.centered_prices` from the repository root.

## 1. Two independent Gaussian sums

Take two consecutive blocks of $M=32768$ independent standard normals,
with standardized sums $X,Y$. Take $U$ uniform on $[-1,1]$ independent
of both. On a symmetric partition into $56$ bins use the
[table](centered_prices_20261229/table.txt) of odd conditional means
$m_{ij}$, with rows for $X$ and columns for $Y$. Discard the first
line of the file, which gives the centers used in scouting. Take all
other decimals exactly. Use $R=\operatorname{sgn}(m(X,Y)-U)$.

For two arguments $s,t$ the covariance of their threshold signs
over $U$ is
$$
 C(s,t)=1-st-|s-t|,\qquad |C(s,t)|\le 1 .
$$
Write $p_i$ for bin probabilities, $u_{di}$ for integrals over
the bins of $g_d=\operatorname{He}_d/\sqrt{d!}$ against the normal
law (probabilists' Hermites), $u_0=p$. Set
$$
 A_{ii'}=\sum_{j,k}p_jp_k C(m_{ij},m_{i'k}),\qquad
 B_{jj'}=\sum_i p_i C(m_{ij},m_{ij'}).
$$
The two squared norms of the prefix projections within either
block, after a fraction $r$ of that block, are respectively
$$
 K_A(r)=\sum_{d\ge0}r^d u_d^\top A u_d,\qquad
 K_B(r)=\sum_{d\ge0}r^d u_d^\top B u_d .                         \tag{1}
$$
Indeed two copies agreeing up to that time have sums of correlation
$r$ in the current block, independent future sums, and identical
past sums. Subtract the conditional mean over $U$ and use the same
$U$ in the copies. Averaging the product leaves the displayed
matrices. Both are positive semidefinite by conditioning, or by
viewing them as Gram matrices of centered signs averaged over the
future first and with the past included in the inner product.
For the bivariate normal expectation use the $L^2$ expansion of
the bin indicators. Equal Hermite degrees pair to $r^d$ and
different degrees pair to zero, by multiplying their exponential
generating functions and taking expectations. This proves (1),
including the sign of every omitted term.

The correlations with individual normals are $q_1/\sqrt M$ in the
first block and $q_2/\sqrt M$ in the second, with
$q_1=u_1^\top m p$ and $q_2=p^\top m u_1$. Set
$h=(q_1^2+q_2^2)/2$. Use the positive lower values of $q_i$ from
the calculation. For step $j+1$ of either block, $0\le j<M$, use
a lower estimate of (1) at **$j/M$**, the time before that step.
The checker forms a lower convex hull with horizontal increments
$q_i^2/M$ using these lower correlations and vertical coordinates
given by the lower estimates, starting at the origin. The estimates
increase weakly within each block and at the join. The
[prefix construction](NOTE_2026-12-14_CENTERED_FIELDS.md#3-optimizing-the-tests-exactly-at-fixed-mean)
therefore supplies centered orthonormal predictors whose total
score is at least the sum of $\sqrt{\Delta x\Delta y}$ over this hull.
In detail each predictor correlation is the square root of the
vertical increment on the piecewise linear hull above its horizontal
step. Their cumulative squares fit below (1) and all are nonnegative.
The actual correlations with the normals can only raise the score.

## 2. Lower arithmetic

For the normal table we reuse the [December 14 enclosures, §§5–6](NOTE_2026-12-14_TERMINAL_REGION.md#6-arithmetic-and-scope)
at mesh $1/1000$ and scale $S=10^{22}$. The bin edges are defined
by the checker. For $i=29,\ldots,55$ take the first mesh index
whose tabulated midpoint (integer midpoint rounded down) for the
CDF reaches $i/56$, or its predecessor if strictly closer. Multiply
the index by $31/20$, round to nearest integer with ties up, divide
by 1000, include zero and reflect. No accuracy of this choice as a
quantile is needed. Use the *actual* enclosed masses at these edges.

By differentiation, for $d\ge1$ the bin integral is the increase of
$-\phi g_{d-1}/\sqrt d$ over the bin, with $\phi$ the normal density.
The recurrence
$$
 g_{d}=(xg_{d-1}-\sqrt{d-1}g_{d-2})/\sqrt d
$$
starts at $g_0=1$ with previous value zero. Enclose the $g$ values
and square roots at scale $10^{165}$ before converting the ratios
to scale $S$. Use a lower and an upper integer for each square root,
taking the extrema over products with signed intervals, and round
outwards on division. At each degree through 4096 check the errors
of the midpoint bin integrals against their intervals, including
$d=0$. Each coordinate error is at most $10^9/S$. Each exact vector
has $\ell^1$ norm at most one by Cauchy–Schwarz. Put
$\delta=56\cdot10^9/S$. Replacing up to four of these vectors in
a multilinear expectation of a bounded integrand of magnitude at
most one costs at most $4\delta(1+\delta)^3\le5\delta$ by telescoping.
This includes the lower estimates of $q_i$. Keep all matrix sums and
products exact before rounding down and subtracting this error.
Take positive parts of the resulting degree bounds by (1).

At each mesh point evaluate just the degrees through
$\min(4096,1+\lfloor40M/(M-j)\rfloor)$ by Horner's rule rounded down
at each multiplication. The hull has horizontal units $1/(MS^2)$
and vertical units $1/S$. Compare slopes by cross multiplication
and round each square root down in units $1/S$.

## 3. Two prices on the predictor clock

For the other direction use [the path representation (3)](NOTE_2026-12-29_CENTERED_PATH.md#2-the-path-problem).
In that representation $m$ may depend on the whole path with $|m|\le1$,
$q=\mathbb E[m B_1]$, $T_1=1-\mathbb E m^2$. Fix
$r=0.79$, $\lambda=0.29$, $\beta=0.30$ and put
$X=B_r/\sqrt r$, $Y=(B_1-B_r)/\sqrt{1-r}$. These are independent
standard normals. For a second continuation from the same prefix
use primed letters. Then
$$
 \mathbb E|m-m'|\ge\mathbb E[(m-m')\operatorname{sgn}(Y-Y')]
       =2\mathbb E[m(2\Phi_0(Y)-1)]
$$
where $\Phi_0$ is the normal CDF. This inequality requires no
monotonicity of $m$. Price the square of the prefix mean of $m$
by its tangent at an arbitrary $h(X)$, $|h|\le1$. The path
constraints $T_r\ge r c^2,T_1\ge c^2$ give
$$
\begin{aligned}
 v&=\sqrt r X+\sqrt{1-r}Y-2\lambda(2\Phi_0(Y)-1)-2\lambda h(X),\\
 \chi_\beta(v)&=\max_{|s|\le1}(sv-\beta s^2),\\
 q+(\lambda r+\beta)c^2
   &\le q+\lambda T_r+\beta T_1\\
   &\le \lambda+\beta+\lambda\mathbb E h^2+\mathbb E \chi_\beta(v)=D .
\end{aligned}
$$
Maximize the resulting cubic in $c\ge0$ to get
$$
 G_\infty\le \tfrac23 D\sqrt{D/(3(\lambda r+\beta))}.              \tag{2}
$$

## 4. Upper arithmetic

Use odd $h$, constant on mesh cells of width $w=0.005$ within
$[-6,6]$ and zero outside. The finite iteration in the checker
defines its rational cell values. Its only required property is
the checked range enforced by clipping. It approximates
$\mathbb E_Y\operatorname{clip}(v/(2\beta),-1,1)$ on each cell.
Compute $\mathbb E h^2$ over $X$ alone. To integrate $\chi_\beta$,
outside the square use
$\chi_\beta(v)\le |X|+|Y|+4\lambda$ and the union bound, costing
at most $4[\phi(6)+(1+4\lambda)(1-\Phi_0(6))]$.

Inside a cell pair compute the mean of $v$ conditionally. Use
the normal first moment divided by mass and, on $[l,u]$, the
conditional mean $\Phi_0(l)+\Phi_0(u)-1$ of the rank $2\Phi_0(Y)-1$.
The suffix term has derivative bounded in magnitude by
$\sqrt{1-r}$ since $2\lambda\phi(0)\le\sqrt{1-r}$.
By independence and the variance bound by a quarter of the squared
range, the conditional variance of $v$ is at most $w^2/4$.
The function $\chi_\beta$ is $v^2/(4\beta)$ for $|v|\le2\beta$
and $|v|-\beta$ otherwise. Its derivative is $1/(2\beta)$-Lipschitz.
Thus the cost above the function of the conditional mean is at most
$w^2/(16\beta)$, also after summing over cell pairs. Round all costs
upwards, use oddness to keep just positive $X$ and substitute the
result in (2).
