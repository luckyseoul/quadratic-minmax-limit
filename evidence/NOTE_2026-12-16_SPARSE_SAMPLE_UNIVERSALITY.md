# The optimized score of a sparse random sample

16 December 2026. Research proof for independent review.

Take **any** sequence of symmetric complete signings $A$ of
order $N$ with zero diagonal and $\Phi(A)=O(N^{3/2})$, including
any sequence of exact minimizers. Choose a uniform set $S$ of
$k\to\infty$ vertices with $k=o(N)$. Let
$$
 Q_A(x)=\sum_{i<j} A_{ij}x_ix_j,\qquad
 P_s(A)=\max_{x_i=\pm1}s Q_A(x),\qquad
 \Phi(A)=\max_{s=\pm1}P_s(A).
$$
Let $J_k$ have independent fair signs above its diagonal.
There is a common constant
$$
           g=\lim_{k\to\infty} k^{-3/2}\mathbb E P_+(J_k).
$$
No numerical evaluation of $g$ is used.

**Theorem.** For $s=\pm1$, as $k\to\infty$ and $k/N\to0$,
$$
 \boxed{\qquad k^{-3/2}P_s(A[S])\ \longrightarrow\ g
               \quad\text{in mean absolute deviation}.\qquad}       \tag{1}
$$
This holds also for $\Phi$. Moreover for every $\epsilon>0$
and $C<\infty$ there are $c,\delta>0$ and $k_0$ such that for
$k_0\le k\le\delta N$ and $\Phi(A)\le C N^{3/2}$,
$$
    \Pr\{\min_s P_s(A[S])\le(g-\epsilon)k^{3/2}\}
                           \ \le\ \exp(-ck).                         \tag{2}
$$
The normalized log partition functions also have the same limiting
expectations as on independent signs at each fixed inverse
temperature on the $1/\sqrt k$ scale, in the sense of (10) below.

The [September induced law estimate](NOTE_2026-09-05_INDUCED_OPTIMIZER_RESTRICTIONS.md)
gave approximation of the **entire signing law** for
$k^2=o(\log N)$. That approximation is impossible here in general.
For example the labelled sample takes at most $N^k$ values while
the independent law is uniform on $2^{\binom k2}$ possibilities.
The [masked field test](NOTE_2026-12-16_MASKED_FIELDS.md) gave
a one-sided score estimate at every vanishing density by using
a fixed strategy. Here we compare the **unrestricted optimization**.

In particular, with $m_N=\min_A\Phi(A)$,
$$
    m_N-m_{N-k}\ \ge\ (g-o(1))k^{3/2}\quad(k\to\infty,\ k=o(N)).     \tag{3}
$$
This is the exact limiting contribution available by optimizing
a typical small block in either orientation and ignoring its
interaction with the rest. It is still smaller in order than
$k\sqrt N$.

## 1. How to compare one row uniformly

The key sampling observation concerns a possibly adversarial
spin chosen **after** seeing sampled columns.
First assume $\|A\|_{\rm op}\le D\sqrt N$ with $D$ fixed.
Draw $J_1,\ldots,J_l$ uniformly without replacement from
$[N]$, where $0\le l\le k=o(N)$. For fixed $B<\infty$ we claim
$$
 \mathbb E\sup_{|b_j|\le B}
 \left|\frac1{N-l}\sum_{i\notin\{J_1,\ldots,J_l\}}
  \exp\!\left(\frac{\mathrm i}{\sqrt k}\sum_{j=1}^l b_j A_{iJ_j}\right)
       -\prod_{j=1}^l\cos(b_j/\sqrt k)\right|=o(1).                  \tag{4}
$$
The product is exactly the characteristic function for a new
row of independent fair signs. The estimate is uniform in $l$.

**Proof.** We can average over all $N$ rows instead, at cost
$2l/N$. First hold the coefficients $b_j$ fixed. Before the
$j$th draw let $u_i$ be the complex exponential using the previous
draws. The new average is the previous one times
$\cos(b_j/\sqrt k)$ plus
$$
   \mathrm i\sin(b_j/\sqrt k)\,Z_j+O_B(1/(kN)),
     \qquad Z_j=N^{-1}\sum_i u_i A_{iJ_j}.
$$
The error is for the single zero on the diagonal. The conditional
second moment of $Z_j$ is at most $D^2/(N-j+1)$ by
$\|A^T u\|_2^2\le D^2 N^2$. Thus the expected absolute error
for a fixed list is $O_{B,D}(\sqrt{k/N}+1/N)$. We need a
much stronger tail to take a supremum.

Fix $\epsilon>0$ and declare a draw bad if
$|Z_j|>L/\sqrt k$, with $L$ fixed sufficiently small in terms
of $\epsilon,B$. At every step the conditional bad probability
is at most $2D^2 k/(NL^2)=o(1)$. For any fixed $\eta>0$,
the chance of at least $\eta k$ bad draws is at most
$$
          2^k(2D^2 k/(NL^2))^{\lceil\eta k\rceil}
                     =\exp(-\omega(k)).                             \tag{5}
$$
Here $\exp(-\omega(k))$ means smaller than $e^{-Mk}$ eventually
for any fixed $M$. The bound follows by multiplying conditional
bounds at prescribed times and summing over time sets.

There is a subtlety. Controlling only the number of bad draws
in the original path would not control the sum of their errors.
Instead, **skip** each bad column, computing every $Z_j$ using
only earlier accepted columns. The same proof of (5) applies.
The final average on the accepted columns differs from the
product on those columns by at most $BL+O_B(1/N)$ since each
accepted error is at most $BL/k+O_B(1/(kN))$. On the complement
of (5) restoring the skipped columns changes the average by
at most
$$
 \frac{\|A v\|_2}{\sqrt{Nk}}\le D B\sqrt{\eta}
$$
where $v_{J_j}=b_j$ for skipped columns and $v=0$ elsewhere.
Use $|e^{\mathrm i a}-e^{\mathrm i b}|\le|a-b|$ and
Cauchy–Schwarz. Restoring the factors in the product costs at
most $\eta B^2/2$. Choose $L$ and then $\eta$ to make the total
less than $\epsilon/2$ eventually.

For arbitrary lists take a fixed finite mesh of $[-B,B]$ and
apply (5) to all lists from the mesh. Their number is at most
exponential in $k$. Rounding a list by at most $\zeta$ in each
coordinate changes the average by at most $D\zeta$ by the same
operator argument. It changes the product by at most $\zeta$
by taking the mean square of a sum of independent signs.
Use a sufficiently fine fixed mesh and the uniform bound two
to obtain (4).

**Several fields.** Let $x^1,\ldots,x^d$ be any list of spins on
the $l$ columns. Evaluate their fields
$H_a=k^{-1/2}\sum_{j=1}^l x^a_j A_{iJ_j}$ on a uniform remaining
row $i$. For any fixed bounded continuous $f$ on $\mathbb R^d$,
the conditional mean of $f(H)$ can be replaced by the mean
using an independent fair row, with expected absolute error
$o(1)$ even after maximizing that error over all such lists.
Indeed both vector laws have second moment bounded by
$2d(D^2+1)$, conditionally on any distinct columns, using
the operator bound. For frequency vector $\theta$ use
$b_j=\sum_a\theta_a x^a_j$ in (4). For completeness restrict
to a large box with small tail probability by the moment bound.
Multiply $f$ by a continuous cutoff equal to one on the box and
zero near the boundary of a larger box. Approximate its periodic
extension uniformly by trigonometric polynomials on the larger
box. These polynomials stay bounded on all of $\mathbb R^d$ by
periodicity. Each of the finitely many frequencies is covered
by (4). Let the approximation error and the tail tolerance
decrease to zero. Extra independent additive fields can also
be included if both laws use the same additions, independent
of the tested row, with uniformly bounded second moment. Their
characteristic function simply multiplies the difference by a
factor of modulus at most one.

## 2. Sparse rows inside the sample

Continue to assume $\|A\|_{\rm op}\le D\sqrt N$. For a matrix $M$
of order $l$ and integer $d\ge0$ write
$$
 B_d(M)=\max_{\substack{u\in\{0,\pm1\}^l,\ |\mathrm{supp}(u)|\le d\\
                        x\in\{\pm1\}^l}} u^TMx.
$$
This is the maximum sum of absolute fields on any $d$ rows
at one spin, allowing fewer if $d>l$. Write $\beta(M)$ for
the unrestricted bilinear sign norm, also on rectangular
matrices. By polarization $\beta(A)\le4\Phi(A)$.

For a uniform $l$-sample $S_l$, $1\le l\le k=o(N)$, and
$1\le d\le l$ we have with a constant depending only on $D$
$$
 \mathbb E B_d(A[S_l])\ \ll\
       l\sqrt d+
                         d\sqrt{l\log(el/d)} .                      \tag{6}
$$
In particular a fraction tending to zero of the sampled rows
cannot contribute on the scale $l^{3/2}$ when $l=o(N)$.
The statement includes choices depending on the sample.

**Proof.** Randomly split the sampled indices by independent
fair coins into rows and columns. The expected contribution
of the restriction of a winning pair to this rectangle is
one quarter of its score since the diagonal vanishes. We can
therefore bound the expected rectangular optimum with at most
$d$ active rows, and multiply by four. Generate an equivalent
split by first independently coloring the $N$ indices and
then sampling. Given the colors and sample counts on each side,
the two sets are independent uniform samples of those sizes.

Except with probability $O(e^{-cN})$ the two side sizes $a,b$
in the host are at least $N/3$. On the exception charge $l^2$.
On the other event replace the two fixed-size samples by
independent Bernoulli samples of density $p=6l/N<1$, at an
absolute constant factor. Indeed each count has mean at least
$2l$ and probability bounded below of being at least $l$ by
the second moment bound. One may use
$\Pr(X>\mathbb EX/2)\ge(\mathbb EX)^2/(4\mathbb E X^2)$ by
Cauchy–Schwarz. Restricting both sets cannot raise the optimum.
Use uniform subsamples given success. The exponentially small
exception fits the claimed bound.

Let $M$ be the deterministic $a$ by $b$ rectangle. First fix
its sampled row set $I$ and sample its columns with independent
indicators $\xi_j$. Its objective is
$$
       \max_{u}\sum_j \xi_j |(M^Tu)_j|
$$
with $u$ supported on at most $d$ elements of $I$.
The mean-weight part costs at most
$p\sqrt b\,\|M\|_{\rm op}\sqrt d\le6Dl\sqrt d$ by Cauchy–Schwarz.
For the fluctuation, symmetrize by subtracting an independent
copy of the indicators inside the maximum. Given the set of
differences $J$ their signs are independent fair. Contraction
removes the absolute values, as proved in
[the sampling bound (17)](NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md#6-a-uniform-comparison-across-orders).
It works for any fixed choice set of $u$ using the two-maxima
argument. The resulting optimum is the sum of the largest $d$
absolute values among
$$
       \left|\sum_{j\in J}\epsilon_j M_{ij}\right|,\quad i\in I .
$$
Each has tail at $z\sqrt{|J|}$ at most $2e^{-z^2/2}$ for $z>0$
when $J$ is nonempty. Bound the sum by $d$ times the threshold
plus all excesses and integrate the tails at
$z=\sqrt{2\log(el/d)}$. Since $\mathbb E|I|\le6l$ and
$\mathbb E|J|\le12l$ and the sets are independent, this costs
$O(d\sqrt{l\log(el/d)})$. This proves (6).

A useful consequence is uniform control of the large fields.
With $M=A[S_l]$, for $R\ge2$ and $l\le k$, set
$$
 \mathcal T_R(M)=\max_x\sum_{i\le l}(|(Mx)_i|/\sqrt k-R)_+ .
$$
Then
$$
       \lim_{R\to\infty}\limsup_{k\to\infty}
       \max_{1\le l\le k}\frac{\mathbb E\mathcal T_R(A[S_l])}{l}=0.
                                                                    \tag{7}
$$
To justify using (6) when the number of large fields is random
we give a direct proof with a penalty per active row instead.

Repeat the random split for
$\sqrt k\,\mathcal T_R=\max_{u,x}\{u^TMx-R\sqrt k\,|\mathrm{supp}(u)|\}$
over unrestricted ternary $u$. Use penalty $R\sqrt k/2$ on
the rectangle, since an active row survives the split with
probability $1/2$. The expected test value is again one quarter
of the original, and the penalized optimum remains monotone
under enlargement. On the Bernoulli rectangle give half the
new penalty to each of the mean and fluctuation terms.
With $j=|\mathrm{supp}(u)|$ the mean part is bounded by
$$
      \max_{j\ge0}\{6Dl\sqrt j-R\sqrt k\,j/4\}
                           \le 36D^2 l^2/(R\sqrt k).
$$
Contraction preserves the penalty in the other maximum.
The resulting bound on the fluctuation is the sum over $i\in I$
of the excess of $|\sum_{j\in J}\epsilon_j M_{ij}|$ above
$R\sqrt k/4$. Each conditional expected excess is at most
$4|J|/(R\sqrt k)$ by the second moment. Their expected sum
is $O(l^2/(R\sqrt k))$. Dividing by $l\sqrt k$, including the
exceptional split, proves (7).

For a rectangular matrix of independent fair signs with both
dimensions at most $k$, the same expected excess summed over
the rows and maximized over spins is $O(k/R)$ in normalized
field units. Here is a direct bound. For fixed column spin $x$,
a normalized row sum $H_i$ has $\Pr(|H_i|>z)\le2e^{-z^2/2}$.
Thus $\mathbb E e^{H_i^2/4}\le3$ by integrating the tail.
By independence and summing over $x$ we have
$\mathbb E\max_x\sum_i H_i^2\le 4k\log6$. Charge the excess by
$H_i^2/R$. For a symmetric fair signing split into rows and
columns by independent colors as above and apply the rectangular
bound with penalty halved, at cost of a factor four.

## 3. Replace rows in the actual partition function

Fix $\theta>0$ and $s=\pm1$. For a symmetric order-$k$ matrix
$M$ of zero diagonal use the normalized spin average
$$
          L(M)=\log\mathbb E_x\exp(\theta s Q_M(x)/\sqrt k).
$$
Let $M_l$ have an induced uniform ordered sample on the first
$l$ vertices and independent fair signs on all other edges.
Thus $M_0$ has the independent law and $M_k$ the desired one.
Continue with the operator bound of §1. In passing from $l-1$
to $l$ change only the row at vertex $l$. Conditional on the
first $l-1$ labels, all the remaining edges away from this
row have the same law in both games, independent of the new
sampled label. The edges from $l$ to later vertices remain
independent fair signs.

Fix those other edges away from $l$. Write $\mu$ for the spin
law on the other $k-1$ vertices with weights proportional to
the same exponential without edges meeting $l$. Use the
**same denominator** $\sqrt k$ on this smaller set. For the
actual row $p$ put $H(x)=p\cdot x/\sqrt k$ on these spins.
Summing the two possible signs at $l$ gives its contribution
to $L$ exactly as
$$
              \log\mathbb E_{\mu}\cosh(\theta H).                    \tag{8}
$$
First replace the absolute field in (8) by its minimum with $R$
for a fixed $R>0$. For this bounded expression the expectations
for the old and new row differ by $o(1)$ uniformly in $1\le l\le k$.
Indeed approximate $\log y$ uniformly on $[1,\cosh(\theta R)]$
by polynomials. A power $d$ of the spin average is an average
over $d$ independent spins from $\mu$ of the product of the
truncated hyperbolic cosines. Apply the several-field conclusion
of §1 to these spins restricted to the first $l-1$ columns,
adding the independent fields from the remaining columns.
The latter have second moment at most one per spin. The estimate
is uniform over the spin lists, so dependence of $\mu$ on all the
previous labels and all the other edges is allowed. The polynomial
degree is fixed before letting $k$ grow.

**Removing the cutoff.** Jensen under the untruncated tilted
law gives the following bound for the difference between the
original and truncated expressions:
$$
      0\le\text{difference}
       \le\theta\,\mathbb E_{\mu_{\rm full}}(|H(x)|-R)_+ .           \tag{9}
$$
Here $\mu_{\rm full}$ uses every edge of the actual matrix
including the tested row. Indeed its marginal on the other spins
is proportional to $\cosh(\theta H)$ times $\mu$. The change in
$\log\cosh$ is at most $\theta(|H|-R)_+$.

For the new row in $M_l$ average (9) over the first $l$
vertices by exchangeability. The internal fields are bounded
by (7) with cutoff $R/2$. The fields from later vertices form
a fair rectangle. To see directly that this part costs $o(1)$
per tested row even when $l$ is small, treat the fair entries
of **one** tested row before tilting. The prior $\mu$ is independent
of them but the other part of $H$ need not vanish. For fixed
spins write $H=H_0+H_1$, separating the induced and fair parts.
Then
$$
 e^{-\theta|H_1|}\cosh(\theta H_0)
  \le\cosh(\theta H)\le e^{\theta|H_1|}\cosh(\theta H_0).
$$
Tilt $\mu$ first by $\cosh(\theta H_0)$, obtaining $\nu$
independent of the fair entries. The mean excess of $|H_1|$
under the full tilt at cutoff $R/2$ is at most
$$
    \left(\mathbb E_\nu e^{\theta|H_1|}\right)
    \left(\mathbb E_\nu e^{\theta|H_1|}(|H_1|-R/2)_+\right),
$$
using $(\mathbb E_\nu e^{-\theta|H_1|})^{-1}\le
\mathbb E_\nu e^{\theta|H_1|}$. Average over the fair entries,
use Cauchy–Schwarz and Jensen on both factors, and apply the
uniform tail $2e^{-z^2/2}$ of $|H_1|$ for each fixed spin.
The result tends to zero uniformly as $R\to\infty$.
This also proves (9) costs $o_R(1)$ for the entirely fair row
in $M_{l-1}$, taking $H_0=0$. No independence of spins drawn
from the final law and their fields was used.

Sum the $k$ replacements. Taking $k\to\infty$ first and then
$R\to\infty$ gives
$$
       \boxed{\displaystyle
       \frac{|\mathbb E L(A[S])-\mathbb E L(J_k)|}{k}\to0.}          \tag{10}
$$
Since $sQ_M$ has largest value $P_s(M)$, the error of replacing
$P_s(M)/k^{3/2}$ by $L(M)/(k\theta)$ is at most $\log(2)/\theta$.
Letting $\theta$ grow last proves the comparison of expected
oriented maxima.

**The independent limit.** For independent standard normal edges
the expected maximum of $Q/\sqrt k$ is superadditive in $k$.
Indeed for two spins of overlap $R=k^{-1}\sum_j x_jx_j'$
the variance of their score difference is $k(1-R^2)$, at
least the sum of the corresponding variances on two disjoint
blocks with their own normalizations by convexity of the square.
Apply [Gaussian comparison](NOTE_2026-12-16_CUT_COMPARISON.md#1-exactly-which-placements-increase-an-expected-maximum)
to compare the full process with the two independent blocks.
The maximum on the latter is additive. The same comparison
holds for $L$, with its uniform average factoring across blocks.
Thus the expected normalized Gaussian log partition has a limit
at fixed $\theta$, as does the normalized expected maximum, by
superadditivity and the exponential upper bound. See also the
[earlier proof for the maximum](NOTE_2026-10-11_FRAME_OBSTRUCTION_SINGLE_ROW_EXTENSION.md#8-gaussian-superadditivity-and-fekete-counterexamples).

For fair signs in place of normals, replace one edge at a time in
$L$. The first two moments match. The absolute third derivative
in a raw edge is bounded by $8\theta^3/k^{3/2}$ by differentiating
the log sum, since the centered signed product has absolute value
at most two. Taylor expansion and finite third absolute moments
give a total error $O_\theta(\sqrt k)$, as in
[the coefficient replacement proof](NOTE_2026-09-05_QUENCHED_BIASED_COEFFICIENT_REFILL.md#2-uniform-quenched-pressure-replacement).
This proves existence of the independent limits by the same
approximation with $\theta$ sent to infinity last. They coincide
for the two orientations by symmetry.

## 4. Removing the operator bound

Now assume just $\Phi(A)\le C N^{3/2}$. By
[the diagonal estimate (1)](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost)
there exists a diagonal $D_*$ dominating $\pm A$ in the
semidefinite order with $\operatorname{tr}D_*\le8C N^{3/2}$.
For $0<\eta<1/2$ remove the set $E$ where its diagonal entries
exceed $8(C+1)\sqrt N/\eta$. Then $|E|\le\eta N$ and the remaining
host has operator norm $O_{C,\eta}(\sqrt N)$ by the same diagonal
bound.

**Cost of exceptional rows.** For $S$ uniform of size $k$,
$$
 \mathbb E\beta(A[S\cap E,S])\ \ll\ (k/N)^2\beta(A)
                                +\sqrt\eta\,k^{3/2}.                \tag{11}
$$
Indeed for $p=2k/N$ dominate by the Bernoulli sample of density
$p$ at constant cost as in §2. Split the sampled indices by
independent colors, keeping exceptional rows on the first side
and all columns on the second. As before the expected rectangular
optimum bounds a quarter of the original because the diagonal
vanishes. Now condition on the colors. We have independent
Bernoulli restrictions of a rectangle $M$ with $a\le\eta N$
rows and $b\le N$ columns. Apply [the unrestricted estimate
(17)](NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md#6-a-uniform-comparison-across-orders)
to rows conditional on the columns and then to columns. This gives
$$
 p^2\beta(M)+pa\sqrt{2pb}+pb\sqrt{2pa},
$$
which proves (11). The same proof with $E=[N]$ yields
$\mathbb E\beta(A[S])=O_C(k^{3/2})$.

Setting sampled vertices in $E$ to zero changes any quadratic
score by at most $2\beta(A[S\cap E,S])$. In fact if $u$ is the
spin supported on those vertices and $x$ the original spin,
the change is $u^TA[S]x-Q_{A[S]}(u)$. The same estimate times
$\theta/\sqrt k$ controls the change of $L$, because the
uniform average over the unused coordinates cancels. Let
$l=|S\setminus E|$. Conditional on $l$ the remaining sample is
uniform in the smaller host and
$\mathbb E(k-l)\le\eta k$. Its expected absolute score is
$O_C(l^{3/2})$, by the preceding estimate on that host and
restriction monotonicity of $\Phi$. Thus replacing $1/\sqrt k$
by $1/\sqrt l$ there costs $O_C(\theta\eta k)$ in the expected
log partition, using $1-\sqrt{l/k}\le1-l/k$. Use zero values
for empty sets.

For fixed $\eta$, $l\to\infty$ in probability since its mean
is at least $k/2$ and its variance at most $k$ by sampling
without replacement. Apply §3 conditionally on $l$, using
uniformity at fixed operator bound. In detail, its expected
log partition divided by $l$ at scale $1/\sqrt l$ converges
to the independent limit uniformly over $k/4\le l\le k$.
The smaller $l$ contribute $o(k)$ by the preceding score bounds
and Chebyshev. Multiplying the limit by $\mathbb E l/k$ instead
of one costs $O_\theta(\eta)$ in the normalized expression.
After (11) the total limiting error is $O_{C,\theta}(\sqrt\eta)$.
Let $\eta\downarrow0$ to prove (10) and hence
$\mathbb E P_s(A[S])/k^{3/2}\to g$.

**Small changes of a sample.** The estimates also show that for
any random $D\subseteq S$ with $\mathbb E|D|=o(k)$,
$$
           \mathbb E\beta(A[D,S])=o(k^{3/2}).                       \tag{12}
$$
The choice of $D$ may use the entire sample and extra randomness.
Discard rows and columns in $E$ at cost at most twice (11) by
symmetry. On the remaining part, given $l$, the sum of absolute
fields on the chosen rows is at most
$$
        \sqrt k\,\big(R|D|+\mathcal T_R(A[S\setminus E])\big).
$$
Apply (7) on the smaller host, with the same $k$ and a fixed
operator constant for each $\eta$. It is uniform for $l\le k$.
Take $k\to\infty$, then $R\to\infty$ and finally $\eta\downarrow0$.
This proves (12). In particular, comparisons after conditioning
on a rare event need no separate bound on a spin chosen on that
event.

## 5. Exponential lower tail

Suppose (2) fails. Then, for some fixed $C,\epsilon$, there
is a sequence with $k\to\infty$, $k/N\to0$ and failure of
one orientation with probability $\exp(-o(k))$. Pass to a
subsequence with this orientation $s$ fixed. Let $S'$ be the
uniform $k$-set conditioned on
$P_s(A[S'])\le(g-\epsilon)k^{3/2}$.

We can couple $S'$ to an ordinary uniform $k$-set $S$ with
$\mathbb E|S\triangle S'|=o(k)$. For clarity, let $p=k/N$
and use first an independent-inclusion sample $T$ of density
$p$. The count $k$ is a mode of the binomial law and has mass
at least $c_0/\sqrt k$ by applying Chebyshev within $2\sqrt k$
of the mean. This matters even for $k\ll\log N$.
Thus the relative entropy $I$ of the law of $S'$ from that of
$T$ is $o(k)$.

Generate the bits of $S'$ in order using independent uniforms
and the successive conditional probabilities $p_i$. Use the
same uniforms at threshold $p$ for $T$. By the entropy chain
rule and the binary entropy inequality
$\mathrm{kl}(a\Vert p)\ge(a-p)^2/(2(a+p))$,
$$
 \mathbb E|S'\triangle T|
  =\sum_i\mathbb E|p_i-p|
  \le\sqrt{2I\sum_i\mathbb E(p_i+p)}=2\sqrt{kI}.
$$
The binary bound follows by integrating the second derivative
$1/(u(1-u))$ on the segment between $a$ and $p$, where it is
at least $1/(a+p)$. Add or remove uniformly chosen vertices
from $T$ to give count $k$, at further expected cost at most
$\sqrt k$ by the binomial variance. The new set $S$ is uniform
by symmetry, as desired.

Test the restriction of a winner on $S$ to $S\cap S'$ and extend
by independent fair spins on the rest of $S'$. Equation (12) with
$D=S\setminus S'$ gives
$$
 \mathbb E P_s(A[S'])\ge\mathbb E P_s(A[S])-2\mathbb E\beta(A[D,S])
                                 =(g-o(1))k^{3/2}.
$$
This contradicts the conditional score cap. The exponential
estimate (2) follows for both orientations by a union bound.
For each orientation the expected deficit below $g$ after
normalization tends to zero, since $P_s\ge0$ and (2) holds
for every fixed tolerance. Convergence of the expectations
then gives (1). The maximum of the two scores has the same
conclusion by the triangle inequality. Finally take a minimizing
host at order $N$, fix a successful $S$ for both signs and use
the orientation optimal on the complement. Flip the entire
spin on $S$ if necessary to make the interaction nonnegative.
This proves (3).

## 6. Consequences and boundaries

* The constant $g$ is at least
  $(2/\pi)\int_0^1(1-u^2)^{-1/4}\,du>0.76275$
  by [the independent-sign test (2)](NOTE_2026-12-15_ITERATED_LOWER_TAIL.md#1-the-general-statement-and-the-spin-test)
  on the complete graph. Equality with this integral is not
  assumed. The independent limit is used here as an exactly
  defined quantity, with no appeal to a numerical formula.
* For any fixed $C$ the lower tail (2) applies to a list of
  $\exp(o(k))$ samples with uniform marginals by a union bound.
  This allows dependence between the samples. It gives no
  restriction on a deliberately chosen exceptional sample.
  The [earlier bound for arbitrary hosts](NOTE_2026-12-16_MASKED_FIELDS.md#3-an-exponential-lower-tail)
  remains useful for absolute scores without a cap or at a
  specified positive sampling fraction.
* The direction of (2) matters. For $N=k^2$ start from an exact
  minimizer and set all edges of a fixed $r=\lceil a k^{3/4}\rceil$
  vertex clique to $+1$, where $a^2/2>g$. This changes the host
  maximum by at most $2\binom r2=o(N^{3/2})$. With probability
  at least $((k-r)/N)^r=\exp(-o(k))$ the sample includes the
  entire clique. On that event $P_+\ge\binom r2$ by extending
  the constant spin on the clique with independent fair signs.
  Thus even asymptotically minimizing hosts can have a slower
  upper tail for a fixed positive excess.
* The sample may be coupled to a modified sample differing on
  $o(k)$ vertices in expectation. Inequality (12) bounds the
  possible saving uniformly in the modification. For a change
  of $o(k^{3/2})$ **edges** the same conclusion follows from
  the triangle inequality. More substantial changes and the
  regime of deleting few vertices from the full host are
  different problems.
* A typical small sample is forced up to the independent value
  even if its host attains the low endpoint of the minimax
  sequence. In particular the result does not identify that
  endpoint with $g$. The leading interaction in a comparison
  of nearby orders remains to be controlled.

[Finite checks](../tests/test_sparse_sample_universality.py)
cover the skipped draws, the penalized split, row interpolation,
exceptional sets and the sparse entropy estimate.
