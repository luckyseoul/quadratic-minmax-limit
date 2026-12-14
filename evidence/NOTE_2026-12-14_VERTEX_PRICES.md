# Comparing orders by putting a price on a vertex

14 December 2026. Draft for independent review. The original limit is **open**.

Suppose the normalized minimum oscillates. Then one can find orders
with scores approaching the lower endpoint where a single linear
inequality compares the minimum to every larger and smaller order.
This holds even if the high and low orders become arbitrarily far apart.
We can choose the slope exactly, or bias it in either direction by more
than the error of a small block comparison. The two biases can select
different orders.

Section 3 considers a local modification of an actual minimizer.
Delete $t$ vertices, keep the induced signing and
add $s$ sign rows with **no edges among the new vertices**. At the selected
orders, for at least half the deletion sets, the old rows are within
$O(t^{3/2})$ of optimal at the chosen price, even allowing all new
sign rows and all $0\le s\le 2t$.
This estimate compares the two maxima for every replacement. The missing
implication is a bound on how well one can do with a different number of
whole rows. Neither a partial row nor a row depending on the spin is allowed.

## 1. Choosing the order

Write $Q_A(x)=x^TAx/2$, $\Phi(A)=\max_{x_i=\pm1}|Q_A(x)|$ and let $m_n$
be its minimum over symmetric zero-diagonal complete signings of order
$n$. Use $m_0=m_1=0$, $\alpha_n=m_n/n^{3/2}$ for $n\ge2$,
$L=\liminf\alpha_n$, $H=\limsup\alpha_n$. We use only the restriction
monotonicity and the explicit bounds of [CORE](../CORE.md).
For $p\gt 0$ put
$$
 F(p)=\max_{k\ge0}(pk-m_k),\qquad J(p)=F(p)/p^3 .
$$
Call $n$ supported at $p$ if it attains the maximum. This means
$$
               m_k\ge m_n+p(k-n)\quad\text{for every }k.             \tag{1}
$$
In particular this compares *all* smaller and larger orders with the
same price. There is no requirement that a restriction minimize its own
norm or that an extension realize the new minimum.

**Exact change of variables.** $J$ converges at infinity if and only if
$\alpha_n$ converges, and then $J\to4/(27L^2)$. One can test $J$
on any increasing unbounded list of positive prices whose consecutive
ratios tend to one. This does not give an efficient way to compute $F$.

Indeed $m_k$ lies between positive multiples of $k^{3/2}$ for $k\ge2$.
For large $p$ the maximum exists, is of order $p^3$, and every maximizing
$k$ is of order $p^2$. To see this, try $k=\lfloor c p^2\rfloor$ for a
sufficiently small constant $c\gt 0$, then use $pk\ge F(p)$ and $pk\ge m_k$.
The continuous maximum of $pu-au^{3/2}$ on $u\ge0$ is $4p^3/(27a^2)$
at $u=(2p/(3a))^2$. Rounding this $u$ and taking $a=L\pm\epsilon$
proves the forward implication when $L=H$. In fact even without convergence
$$
                    \limsup_{p\to\infty} J(p)=4/(27L^2).               \tag{2}
$$
The upper bound uses the eventual floor $L-\epsilon$ and the reverse
bound uses $p=3m_n/(2n)$ along orders approaching $L$.

Conversely, if $J(p)\to C$ then $0\lt C\lt\infty$. For $0\lt h\lt1$ and
every supported $n$,
$$
 \frac{F(p)-F((1-h)p)}{hp^3}
 \le\frac n{p^2}\le
 \frac{F((1+h)p)-F(p)}{hp^3}.
$$
Let $p\to\infty$, then $h\downarrow0$. We get $n/p^2\to3C$,
$m_n/p^3\to2C$. For any large $N$, the supported orders at
$(1\pm h)\sqrt{N/(3C)}$ bracket $N$ for fixed $h$ and have ratios to
$N$ tending to $(1\pm h)^2$. Monotonicity of $m$ and then $h\downarrow0$
give $\alpha_N\to 2/(3\sqrt{3C})$. The sparse-price statement follows
by bracketing $F$ itself, which is nondecreasing.

## 2. What a gap forces, even under arbitrarily slow drift

**Theorem.** If $L\lt H$, then for every choice of sign
$\sigma\in\{-1,0,1\}$ and **every** constant $c\gt 0$ there exist
$n\to\infty$ with $\alpha_n\to L$ supported at
$$
        p_\sigma(n)=\frac{3m_n}{2n}
                    +\sigma\,\frac{c\sqrt n}{(\log n)^2}.             \tag{3}
$$
In each case we can require the unique maximizing order at this price.
Indeed on this same sequence, for some absolute $\gamma\gt 0$ and all
sufficiently large $n$,
$$
 m_k\ge m_n+p_\sigma(n)(k-n)
            +\gamma\,\frac{(k-n)^2}{\sqrt{n+k}}\quad(k\ge0).          \tag{4}
$$

**Proof.** Fix a height $a$ strictly between $L$ and $H$.
Choose increasing triples $u_j\lt v_j\lt w_j$ tending to infinity with
$\alpha_{u_j},\alpha_{w_j}\ge a$ and $\alpha_{v_j}\to L$.
Minimize
$$
                 \alpha_k+\sigma c/\log k
$$
over the integers in $[u_j,w_j]$. The minimizing $n$ always
has $\alpha_n\to L$ since the perturbation tends to zero uniformly.
For $k$ in the window,
$$
 m_k\ge k^{3/2}\left(\alpha_n+
                   \sigma c(1/\log n-1/\log k)\right)=:b_n(k).
$$
Here $b_n(n)=m_n$ and $b_n'(n)=p_\sigma(n)$.
On a fixed compact range $0\lt d\le k/n\le D\lt\infty$ the second derivative
of the real function $b_n$ is at least $(1/5)k^{-1/2}$ for large $n$.
In fact multiplying by $\sqrt k$ leaves
$3\alpha_n/4+O_{d,D,c}((\log n)^{-2})$, and $L\ge1/\pi$.
Taylor's formula therefore proves (4) with $\gamma=1/10$ for
comparable $k$ in the window.

It remains to treat competitors outside this range or window. Suppose
(4) fails along a subsequence and pass further so $k/n\to r$ in
$[0,\infty]$. If $r=\infty$, dividing by $k^{3/2}$ would give $L\le1/10$.
If $r$ is finite and $r\ne1$, divide by $n^{3/2}$ and use the eventual
lower bound, or just $m_k\ge0$ at $r=0$. This gives
$$
 L\left[r^{3/2}-1-\tfrac32(r-1)\right]
          \le \tfrac1{10}(r-1)^2/\sqrt{1+r}.
$$
Taylor's integral formula at 1 bounds the bracket below by
$3(r-1)^2/(8\sqrt{1+r})$, also at zero by continuity. This is
impossible since $3L/8\gt1/10$. Finally, when $r=1$, $k\lt u_j$ would force
$m_n\ge a u_j^{3/2}$ and $u_j/n\to1$, contradicting $\alpha_n\to L$.
If $k\gt w_j$ then $m_k\ge a w_j^{3/2}$ and $w_j/n\to1$, also impossible
for a violating $k$. The remaining case was covered by Taylor's formula.
This proves (4).

The proof works without any restriction on $w_j/u_j$. The perturbation
in (3) can be replaced by $\sigma\sqrt n\,g(\log n)$ with $g$ positive,
continuously differentiable and integrable at infinity and $g,g'\to0$.
Use $\sigma\int_{\log k}^\infty g(v)\,dv$ in the minimization. The
second derivative estimate then has $o(1)$ in place of the displayed
error. Pointwise control with an arbitrary vanishing error is insufficient.
For example rounding $n^{3/2}(0.45+0.01\sin(\log\log n))$ to the nearest
integer gives an eventually increasing sequence with oscillating normalized
values, even though the one-step slope divided by $\sqrt n$ differs from
$3\alpha_n/2$ by $o(1)$. The derivative and mean value theorem give this
directly. See also [the scalar examples](NOTE_2026-10-20_SCALAR_AXIOM_FULL_GAP.md).
Theorem (4) is a necessary condition under oscillation. Supporting lines
alone do not exclude any such scalar example.

## 3. Comparing variable numbers of whole rows

Let $A$ be any minimizing signing of a supported order $n$.
Choose a set $T$ of $1\le t\le n$ vertices. Write $B=A[T^c]$, $C=A[T]$ and
$R=A[T,T^c]$. Denote by $U$ an arbitrary $s$ by $(n-t)$ sign matrix.
Define
$$
 V(B,U)=\max_x\left[|Q_B(x)|+\sum_{i=1}^s|U_i\cdot x|\right],
 \qquad V_s(B)=\min_U V(B,U).                                   \tag{5}
$$
Here $x$ runs over the $(n-t)$-cube. This extends the
[one-row identity](NOTE_2026-09-23_STABLE_STATE_EXTENSION_REDUCTION.md)
to independent new sites. Rows can repeat. Each entire row
can be negated. The case $s=0$ gives $\Phi(B)$. The maximum is exactly
the norm when the new vertices have no edges between them. With any
signing $D$ of those missing edges the norm changes by at most $\Phi(D)$
by the triangle inequality in both directions. Thus
$$
 |V(B,R)-m_n|\le\Phi(C),
$$

$$
 V_s(B)-p(s-t)\ge m_n-m_s+
                   \gamma\frac{(s-t)^2}{\sqrt{2n+s-t}}.             \tag{6}
$$
The second line uses (4), filling with an order-$s$ minimizer and applying
the lower bound at order $n+s-t$. It holds at any supported order with
$\gamma=0$. The original order appears only through $m_n$, $p$ and $n$.
If the order is selected by §2, take $\gamma=1/10$.

**Sampling bound.** For a uniform $t$-set, $\mathbb E\Phi(C)\le Kt^{3/2}$
with an absolute constant $K$ independent of the minimizing signing.
This is [the principal sampling estimate, §6](NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md).
Here is a short verification with explicit constants. For a matrix $M$
write $\beta(M)=\max_{x,y}x^TMy$ over Boolean vectors. Polarization gives
$2\Phi(A)\le\beta(A)\le4\Phi(A)$, since $Q_A$ has the same extreme
values on the solid cube by independent rounding. If $M$ is $a$ by $b$
with entries bounded by one and rows are retained independently with
probability $v$, then
$$
 \mathbb E\beta(M_{\rm retained})\le v\beta(M)+b\sqrt{2va}.
$$
Indeed write the norm as $\max_y\sum_i\xi_i|(My)_i|$. Center, introduce
an independent copy of the row indicators inside the maximum by Jensen
and condition on the set where they differ. Its signs are independent
and fair. Contraction removes the absolute values from the signed sum.
For one coordinate this follows by bounding $|u|-|w|$ by $|u-w|$ in the
two maxima for the two signs and interchanging the two candidates if
necessary. For $h$ active rows the resulting expected sum of column
absolute values is at most $b\sqrt h$ by Cauchy–Schwarz. Use $\mathbb E h\le2va$.

Sample vertices independently with probability $v=\min(1,2t/n)$ to
form $S$, then split all vertices by fair coins into two parts. The
rectangle from sampled rows of the first part to sampled columns of
the second has expected norm at least $\beta(A[S])/4$ conditional on $S$,
by testing the restricted maximizing pair and using $A_{ii}=0$.
Condition instead on the split. Apply the row estimate to the rows
given the sampled columns, then to the transpose with all rows retained.
We obtain
$$
             \mathbb E\beta(A[S])\le4(v^2\beta(A)+2vn\sqrt{2vn}).
$$
By [CORE §3](../CORE.md), $\Phi(A)\le n^{3/2}$. As $vn\le2t$,
$\mathbb E\Phi(A[S])\le48t^{3/2}$. For $t\ge4$ the probability that
$|S|\ge t$ is at least $1/2$ by the variance bound. Given this event
a uniform $t$-subset of $S$ is uniform in $[n]$. Use monotonicity under
restriction and the trivial bound at $t\le3$. We may take $K=96$.

At least half of the $t$-sets therefore have $\Phi(C)\le192t^{3/2}$.
For each of these, simultaneously for all $0\le s\le2t$ and every $U$,
$$
          V(B,U)-V(B,R)\ge p(s-t)-195t^{3/2}
                       +\gamma\frac{(s-t)^2}{\sqrt{2n+s-t}}.         \tag{7}
$$
In particular one can go in **either** direction in the number of rows,
with the same $B,R$. As $t=o(n)$ the explicit error is $o(t\sqrt n)$.
Avoiding an internal edge cost by using only the cross term would
discard the dependence on the same $x$ in (5).

## 4. A test at just one block size

Take $t=\lfloor\sqrt n\rfloor$, $p_0=3m_n/(2n)$,
$r_n=t\sqrt n/(\log n)^2$. For any $B,R$ as above and a row multiset $U$,
write
$$
 d(x)=V(B,R)-|Q_B(x)|-\|Rx\|_1\ge0,
$$

$$
 Z(U)=\max_x\big\{\|Ux\|_1-\|Rx\|_1-d(x)\big\}
             -p_0(s-t)=V(B,U)-V(B,R)-p_0(s-t).                    \tag{8}
$$
These quantities use only a single signing. The row count
can be required to change by a fixed fraction. For example if $L\lt H$,
then for **each** fixed $D\gt0$ the following two conclusions hold.

* There is a sequence $n\to\infty$ with $\alpha_n\to L$ on which, for
  every minimizing signing and every $T$ with $\Phi(C)\le192t^{3/2}$,
  all $3t/2\le s\le2t$ and all $U$ satisfy $Z(U)\gt D r_n$.
* There is a sequence $n\to\infty$ with $\alpha_n\to L$ with the same
  conclusion for all $0\le s\le t/2$ and all $U$.

Use (3) with $c=2(D+1)$, first with $\sigma=1$ and then with
$\sigma=-1$. In (7) the gain is at least $(D+1)r_n$, while
$195t^{3/2}/r_n=195\sqrt{t/n}(\log n)^2\to0$. The two conclusions
need not hold at the same orders. The same proof works for any specified
$t=t(n)\ge1$ with $t=o(n/(\log n)^4)$.

**Sufficient comparison, open.** Thus it suffices to prove *one*
direction consistently. For example, choose $s=2t$ and show that for
some fixed $D\gt0$ at each sufficiently large order supported at
$p_+(n)$ with $c=2(D+1)$, one can find one minimizing $A$, one such $T$
and $2t$ new rows satisfying
$$
       \|Ux\|_1\le\|Rx\|_1+d(x)+p_0t+D r_n
                           \quad\text{for every }x.                  \tag{9}
$$
Even restricting this assertion to $\alpha_n\lt L+\epsilon$ for
one fixed $\epsilon\gt0$ suffices. No comparison at arbitrary orders
or summation of the errors in (9) is required. In particular $t$ may be
chosen in advance to suit a construction. The quantifiers in the
second bullet give a separate sufficient comparison with $s\le t/2$.

To see the effect of fractional rows, take $B$ of order two and $s=1$.
Here $V_1(B)=3$ and the two rows $(1,1),(1,-1)$ with
weights $1/2,1/2$ give the fractional cost 2. Thus even for one row
the relaxed optimum can lie strictly below every legal choice.

## 5. The deletion threshold as a fraction of the hidden saving

One version of the second direction takes $s=0$. For any signing write
$F_A=\Phi(A)$. For $1\le t\le n-1$, deleting a uniform $t$-set
after a spin and orientation are fixed leaves each edge with probability
$q=(n-t)(n-t-1)/(n(n-1))$. The maximum **signed expected** score is
$qF_A$. If the spin sees the deletion first, the best score for the
designer is $\min_{|T|=t}\Phi(A[T^c])$. The latter is the actual
restriction problem. Neither order of play computes the other in general.
Define
$$
 \rho_t(A)=
 \frac{F_A-\min_{|T|=t}\Phi(A[T^c])}{(1-q)F_A}.
$$
The reference saving in the denominator uses a uniform deletion.
It need not be the optimum among random deletion laws. In particular
$\rho_t$ can exceed one.

If $L\lt H$, (4) with $\sigma=-1$ forces, for arbitrarily large
orders with $\alpha_n\to L$, simultaneously for *every* minimizer and every
$t$ in the above range,
$$
 \rho_t(A)\le
 \left(\frac32-\frac{c}{\alpha_n(\log n)^2}\right)
           \frac{n-1}{2n-t-1}.                                     \tag{10}
$$
This follows directly from $m_{n-t}\ge m_n-p_-(n)t$. At
$t=\lfloor\sqrt n\rfloor$ the right side is
$3/4-c/(2\alpha_n(\log n)^2)+O(n^{-1/2})$.
A lower bound $3/4-O(1/(\log n)^2)$ with uniform constant for
one minimizing signing at every sufficiently large order would
therefore imply convergence by choosing $c$ large enough.
For comparison, the [deletion and packing draft](NOTE_2026-12-13_DELETION_AND_PACKING.md)
derives necessary structure from a similar deletion constraint alone.
Here the same minimizer must satisfy the comparisons with arbitrary
new rows in (6)–(7).

**Finite illustration.** On the [stored order-15 signing](K15_exact_minimizer_20260911.json)
the hidden score for $t=1$ is $117/5$, the average of the revealed
maxima is $131/5$, and the smallest revealed maximum is 21.
The original score is 27, hence $\rho_1=5/3$. On the signed
five-cycle with score 4, every deletion leaves score 4, giving
$\rho_1=0$. These are checks on the two matrices. They do not presume
any external lower bound on $m_{15}$ or address (10) at large orders.
The [finite tests](../tests/test_vertex_prices.py) also check (4)
within the [truncated table](exact_m_table.json) at orders 6 and 14
and (6) on the six-vertex example. The table checks are relative
to the entries as stored, with their stated provenance.
[All 16 checks passed](vertex_prices_20261214/result.json) on
[these inputs](vertex_prices_20261214/inputs.json).
