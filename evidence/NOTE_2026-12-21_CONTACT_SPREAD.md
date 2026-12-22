# Where two sequences of minima would have to separate

21 December 2026. Proof draft for independent review. The comparison
in §5 is a conjectural sufficient condition. No limiting value is assumed.

**Plan.** Change the exponent of the [moment game](NOTE_2026-12-21_MOMENT_PRICES.md)
at fixed board size. At the quadratic endpoint every sequence of
normalized minima starts at $1/2$ in the limit. The rate of decrease
of the log minimum is the entropy of a single coordinate's use of
its budget. A failure of convergence forces a *reverse ordering* of
one bounded scalar statistic between the two sequences on a positive measure set of exponents.
This holds even when all signings are included with positive weights.
It gives a comparison to attack without requiring any common edges,
any correspondence of winners or a rate in the order.

## 1. The two endpoints

Allow either orientation with any probability. Use $0\le t<1$, $p=2/(1-t)$ and
$$
 F_t(A)=\sup \mathbb E\,s Q_A(X),\qquad
 \mathbb E|X_i|^p\le1,\qquad s\in\{-1,1\}
$$
with $Q_A(x)=x^TAx/2$. Set
$f_n(t)=\log(\min_A F_t(A)/n^{3/2})$ for $n\ge2$. The score is positive.
All logarithms are natural. The functions decrease weakly by nesting
of the moment constraints.

**At zero**, write $A=A_+-A_-$ for the positive and negative parts,
and $|A|=A_++A_-$. Take a fair sign and, given $s$, a centered
Gaussian of covariance $2A_s/\sqrt{n-1}$. Both conditional variances
at $i$ equal $|A|_{ii}/\sqrt{n-1}\le1$ since $A_{ii}=0$ and
$(A^2)_{ii}=n-1$. The expected signed score is
$\operatorname{tr}(A^2)/(2\sqrt{n-1})=n\sqrt{n-1}/2$.
This is a lower bound for every signing. Conversely, compress a
conference matrix of order $r\ge n$ with $r/n\to1$
([CORE, §6](../CORE.md)).
Its operator norm is at most $\sqrt{r-1}$, so its score is at most
$n\sqrt{r-1}/2$. Therefore $f_n(0)\to\log(1/2)$.
Right continuity for each fixed board follows by truncating a
near-optimal second-moment law to bounded coordinates and rescaling
by a common factor tending to one as $p\downarrow2$.
More explicitly, after truncation divide by the maximum of one
and the largest coordinate $L^p$ norm. The quadratic scores of the
truncations converge by Cauchy–Schwarz.

**At one**, let $F_1(A)$ use the hard constraint $|X_i|\le1$.
Given $X$, round the spins independently to signs with means $X_i$.
The off-diagonal products retain their expectations, so
$F_1(A)=\Phi(A)$. Thus
$$
 f_n(0)\longrightarrow\log(1/2),\qquad f_n(1)=\log\alpha_n.          \tag{1}
$$
Clipping as in [moment prices §1](NOTE_2026-12-21_MOMENT_PRICES.md#1-the-approximation)
gives continuity. For a direct fixed-order check, write $X=Y+Z$
with $Y$ clipped at one. Then $\|Z_i\|_2\le2/(p-2)$, and the
error in each edge tends to zero by Cauchy–Schwarz.

## 2. The derivative is a one-coordinate expectation

At $0<t<1$ fix any signing and an optimal law. Use the positive
prices $d_i$ from [moment prices §2](NOTE_2026-12-21_MOMENT_PRICES.md#2-one-set-of-prices-and-two-signs).
Here the sign is unrestricted. In the supporting-plane proof one
can test a point mass of either sign, so both signs have the **same**
constant $b$ on the right of the dual bound. The maximum of the two
penalized suprema is $b$. There is equality on the support of every
optimal law. The same one-edge test forces all prices positive.
Write $F=F_t(A)$,
$R_i=|X_i|^p$. The facts needed are
$$
 \mathbb E R_i=1,\quad \sum_i d_i=2F,\quad
 s(AX)_i=d_i |X_i|^{p-2}X_i.
$$
Independently of the play, sample $i$ with probability $d_i/(2F)$
and set $R=R_i$. Its mean is one. Then almost everywhere
$$
 -\frac{d}{dt}\log F_t(A)=\mathbb E R\log R=:I_A(t).                 \tag{2}
$$
In particular this entropy is nonnegative. It is the relative entropy
of the law with density $R$ against the original sampling law.
In fact it is mutual information. The field equation and equality in
$s Q_A(X)\le b+\sum_i d_i R_i/p$ force $\sum_i d_i R_i$ constant
on contacts, hence equal to $2F$. Under the tilted law the play
retains its old distribution, the vertex retains its old marginal,
and given the play its probability is $d_iR_i/(2F)$.

To see this, parametrize every feasible play at once by a joint
law of $s$, coordinate signs $\sigma_i$ and nonnegative $R_i$ with
$\mathbb E R_i\le1$. Use $X_i=\sigma_i R_i^{(1-t)/2}$.
On each closed interior interval the functions of $t$ for these
laws have a common Lipschitz bound at fixed $n$. For each edge,
$z=R_i R_j$ has $\mathbb E\sqrt z\le1$. The derivative in absolute
value is at most $C(1+\sqrt z)$ by bounding
$z^{(1-t)/2}|\log z|/2$, with value zero at $z=0$. The supremum
is locally Lipschitz. At a differentiability point every optimal
law touches it from below, so the two derivatives agree. Differentiating
the score of that fixed law gives $-\sum_i d_i\mathbb E R_i\log R_i/2$.
This proves (2) for **every** optimal law at such a point.

The finite minimum defining $f_n$ is locally Lipschitz too. Wherever
it and the individual log scores are differentiable, every minimizing
signing has the same derivative by contact from above. Thus
$-f'_n=I_n$ with any minimizing signing and any of its optimal laws.
The exceptional sets for all finite orders together have measure
zero. One may use finite atomic optimal laws measurably. At fixed
$t$ the two contact sets are compact by the positive power penalties.
Apply Carathéodory to the $n$ budgets, one sign probability and the
score to use at most $n+3$ atoms. For measurability, bound the atoms
by successive integers and choose the first bound admitting an
optimizer. On each compact interior parameter interval the feasible
optimal tuples for each bound form a compact graph by continuity.
Successively bisect their enclosing box, always taking the first
closed subbox meeting the fiber. Each test is a projection of a
compact set, hence Borel. This gives a measurable selection.

## 3. A dimension-free tail estimate on every signing

The Hessian argument with a positive probability floor for each
orientation need not apply here. Instead use a diagonal
$W=\operatorname{diag}(w_i)\succeq\pm A$ of least trace. Then
$\operatorname{tr} W=2F_0(A)$. Indeed the semidefinite dual maximizes
$\operatorname{tr}A(U-V)$ for $U,V\succeq0$ with
$\operatorname{diag}(U+V)=\mathbf1$
([diagonal prices §1](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost)).
Realize an optimal pair by a fair sign and conditional centered
Gaussians of covariance $2U,2V$. Conversely any second-moment law
is bounded by the diagonal. All $w_i>0$ by the two-by-two minors.

From $AW^{-1}A\preceq W$ and the field equation,
$$
 \sum_i \frac{d_i^2}{w_i}\mathbb E R_i^{1+t}
 =\mathbb E X^T AW^{-1}AX\le 2F_0(A).
$$
Cauchy–Schwarz against $\sum_i w_i\mathbb E R_i=2F_0(A)$ now yields
$$
 \boxed{\mathbb E R^{1+t/2}\le F_0(A)/F_t(A)\le C(t).}             \tag{3}
$$
Here $C(t)=2^t\|G\|_p^2$ for a standard real Gaussian $G$. To see
the last inequality, in the optimal Gaussian pair the two conditional
variances at a site are nonnegative with sum two. Its $p$th moment is
at most $2^{p/2-1}\mathbb E|G|^p$. Scale all spins by $C(t)^{-1/2}$.

Jensen under the law with density $R$ gives
$$
 0\le I_A(t)\le \frac{2}{t}\log\frac{F_0(A)}{F_t(A)}
 \le B(t):=\frac{2}{t}\log C(t).                                   \tag{4}
$$
This bound is integrable independently of the order. For $2\le p\le4$,
Hölder interpolation gives $\|G\|_p\le3^{t/2}$, so $B(t)\le2\log 6$.
For $p\ge4$, round $p$ up to the next even integer $k$ and use
$\mathbb E G^k=(k-1)!!\le k^{k/2}$. This leaves at most a logarithmic
singularity at one. With endpoint continuity this proves absolute
continuity on the closed interval and
$f_n(1)=f_n(0)-\int_0^1 I_n(t)\,dt$.

## 4. One bounded test must distinguish the two sequences

Write $S_n(t,h)=\mathbb E\min(R,h)$ under the independent sampling
in §2 for a minimizer. This is a one-Lipschitz function of $h$, between
zero and $\min(1,h)$. The test has a sampling interpretation even
when $h$ is large. Given the play, compare the vertex probabilities
$d_iR_i/(2F)$ to $h$ times their unconditional probabilities $d_i/(2F)$.
The expected sum of the smaller masses is $S_n(t,h)$.

The identity
$$
 I_n(t)=\int_0^\infty [\min(1,h)-S_n(t,h)]\,\frac{dh}{h}             \tag{5}
$$
follows by integrating $(h-R)_+$ below one and $(R-h)_+$ above
one against $dh/h$ for fixed $R$. Their sum of integrals is
$R\log R-R+1$. Take expectations, using $\mathbb E R=1$.
The truncation to $[l,U]$, $0<l<1<U$, loses at most
$$
 l+\frac{2 C(t)}{t}U^{-t/2}.                                        \tag{6}
$$
Indeed $\mathbb E(R-h)_+\le C(t)h^{-t/2}$ by (3).

Here is an explicit consequence of $H>L$. Let $n_j,m_j\to\infty$
satisfy $\alpha_{n_j}\to H$, $\alpha_{m_j}\to L$.
Write $\Delta=\log(H/L)>0$ and $g_j=f_{n_j}-f_{m_j}$.
For all sufficiently large $j$, $|g_j(0)|<\Delta/8$ and
$g_j(1)>7\Delta/8$. While $g_j$ runs from $\Delta/4$ to
$3\Delta/4$ it must accumulate a net increase $\Delta/2$.
Precisely, integrate $g'_j$ on $\{\Delta/4<g_j<3\Delta/4\}$,
using the chain rule for the clipped function.

Choose $0<a<b<1$ with $\int_{[0,1]\setminus[a,b]}B<\Delta/8$.
Choose $l,U$ so (6) is at most $\Delta/8$ on $[a,b]$.
Since $g'_j=I_{m_j}-I_{n_j}$, (5) gives
$$
 \int_{E_j}\int_l^U [S_{n_j}(t,h)-S_{m_j}(t,h)]\,\frac{dh}{h}\,dt
 \ \ge\ \Delta/4,\qquad
 E_j=\{a\le t\le b:\Delta/4<g_j(t)<3\Delta/4\}.                     \tag{7}
$$
Each lost difference is bounded by the larger of two nonnegative
tails. This accounts for the constants. In particular for some
$h_j\in[l,U]$ the integral over $E_j$ is at least
$c=\Delta/(4\log(U/l))$. Along a subsequence $h_j$ converges.
The Lipschitz bound permits one **fixed rational** $h>0$ within
$c/4$ of $h_j$ eventually. The integral at this $h$ is at least
$c/2$, so on a set in $E_j$ of measure at least $c/4$ we have
$S_{n_j}(t,h)-S_{m_j}(t,h)\ge c/4$. The limsup of these sets has
measure at least $c/4$. In particular a **fixed** $t$ works for
infinitely many pairs. This argument works for any measurable
choices in §2. The threshold and subsequence can depend on the
choices. A single crossing does not prove nonconvergence.

## 5. A one-sided estimate that would finish the proof

Here is a sufficient target allowing some reversed comparisons.
Let $k\ge0$ be an integrable function of $t$, independent of order.
For $n,m\ge N$ put $g=f_n-f_m$. On $\{g>0\}$ seek
$$
 \int_0^\infty [S_n(t,h)-S_m(t,h)]_+\,\frac{dh}{h}
 \le k(t) g(t)+e_{nm}(t),\qquad
 \lim_{N\to\infty}\sup_{n,m\ge N}\int_0^1 |e_{nm}|=0.              \tag{8}
$$
Only one choice of optimal laws is needed for each pair.
By (5) the left side dominates $g'$ on this set, so the positive
part satisfies
$$
 g_+(1)\le \exp\big(\|k\|_1\big)
                 \big(g_+(0)+\|e_{nm}\|_1\big).
$$
Multiply by the integrating factor $\exp(-\int_0^t k)$ and integrate.
Apply this in both orders and use (1). No summability in $n$ is
needed. The positive part in (8) lies **inside** the threshold
integral. Removing it and substituting (5) would just compare
derivatives. Condition (8) is stronger than necessary.

One may prove (8) first on fixed interior rectangles
$[a,b]\times[l,U]$ with an error tending to zero there. The same
integrable $k$ must work as the rectangles expand. For the omitted
parts use (4) and (6), taking the orders to infinity first, the
cutoffs out second and the time endpoints last. This suffices even
if no single sequence of minimizing signings works for all cutoffs.
The functions $g$ and $g'$ do not depend on the selections.

**First test.** On the set where $g>0$, couple just the two
independent-sampling marginals $R_n,R_m$. If
$\mathbb E[R_n\mid R_m]=R_m$, concavity gives $S_n\le S_m$
at every cutoff. More generally, write $Y=\mathbb E[R_n\mid R_m]$.
For $0<l<U$,
$$
 \int_l^U [S_n-S_m]_+\,\frac{dh}{h}
 \le \mathbb E\!\int_{R_m}^{\max(Y,R_m)}
          \left[\log\frac{U}{\max(l,v)}\right]_+\,dv.                \tag{9}
$$
Indeed $\mathbb E\min(R_n,h)\le\mathbb E\min(Y,h)$ by conditioning.
Use the positive part before expectation for the difference of
the two minima, then integrate the indicator $v<h$. Thus it would
suffice to bound the cost on the right using the two sets of
contact equations, with the uniformity just specified.
One can also work directly with the capped masses in (8).

**Missing implication.** Neither the common mean of one nor the
tail estimate orders the two marginals. The needed input concerns
which marginal laws can arise at *minimizing signings of two different
orders*. Do not assume that stationarity identifies an optimizer.
Equations (7)–(9) locate what to compare and give an error budget.
They supply no bound on that comparison yet.

## 6. Option to use the entire population of signings

For $\lambda>0$, $d=\binom n2$, use the uniform average over every
labeled signing to define
$$
 f_n^\lambda(t)=-\frac{1}{\lambda d}\log
     \mathbb E_A\exp\{-\lambda d\log(F_t(A)/n^{3/2})\}.
$$
Then $0\le f_n^\lambda-f_n\le(\log2)/\lambda$ by retaining a
minimizer. Weight the boards proportionally to the exponential
and conditionally sample $R$ as before. Differentiating the finite
sum gives (2) for the mixture, with the log score replaced by
$f_n^\lambda$. Bounds (3)–(6) hold with the same $C(t),B(t)$.
Thus (7) still holds if $(\log2)/\lambda<\Delta/16$ and the
endpoint errors of the hard sequences are below $\Delta/16$ each
in the differences. Use $g_j=f_{n_j}^\lambda-f_{m_j}^\lambda$
in the definition of $E_j$.

For a proof through (8) at fixed $\lambda$ the starting error also
matters. The resulting bound is
$$
 \log(H/L)\le(1+\exp\|k_\lambda\|_1)\,(\log 2)/\lambda.
$$
Thus a sequence with $\exp\|k_\lambda\|_1=o(\lambda)$ would do.
Alternatively take any deterministic $\lambda_n\to\infty$ in this
definition and seek (8) with one common $k$. The endpoint errors
then vanish. The weights depend only on the normalized score at
the current exponent. No row is inherited between the two orders.
