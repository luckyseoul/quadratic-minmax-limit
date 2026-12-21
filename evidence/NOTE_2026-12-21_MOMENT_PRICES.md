# A separate moment constraint for each spin

21 December 2026. Analytic draft for independent review.

The question is whether $m_n/n^{3/2}$ converges, with
$m_n=\min_A\Phi(A)$, $\Phi(A)=\max_{x_i=\pm1}|Q_A(x)|$ and
$Q_A(x)=x^TAx/2$. All signings are symmetric and complete with zero diagonal.

**Results.** In an approximation with one moment bound per coordinate,
every exact minimizing signing has operator norm $O(\sqrt n)$.
For every vertex the cost of deleting it is between positive
multiples of $\sqrt n$. Every optimal law has a pointwise lower
bound on the absolute field at every site. All constants here may
depend on the approximation parameters. The proof compares the
most expensive vertex to the cheapest on the same board.

The issue for convergence is the **coefficient** of the deletion cost.
Section 5 gives a test in terms of moments of the missing fields.
It includes an extra nonnegative contribution for changing the
distribution of the other spins. The uniform lower bounds here do
not reach that test.

## 1. The approximation

Fix $p>2$, $q=p/(p-1)$ and $0<\epsilon<1/2$. Define
$$
 F(A)=\sup\mathbb E\,sQ_A(X),\qquad
 \mathbb E|X_i|^p\le1\quad(1\le i\le n),\qquad
 \Pr(s=1),\Pr(s=-1)\ge\epsilon.                                    \tag{1}
$$
The supremum is over joint laws, with $X$ real and $s\in\{-1,1\}$.
All coordinates may depend on each other and on $s$. Write
$M_n=\min_A F(A)$. For every signing,
$$
 (1-\epsilon)\Phi(A)\le F(A)\le
 [1+\Gamma(\eta_p+\eta_p^2/2)]\Phi(A),
 \qquad \eta_p=2/(p-2),\quad \Gamma<8.                              \tag{2}
$$

For the lower bound take a winning spin with probability $1-\epsilon$
and zero with the other orientation otherwise. For the upper bound
clip $X$ to $Y\in[-1,1]^n$ and write $Z=X-Y$. For $r\ge1$,
$(r-1)r^{-p/2}\le 2/(p-2)$ by maximizing at $p/(p-2)$. Thus
$\mathbb E Z_i^2\le\eta_p^2$ for every $i$. Use the
[diagonal majorizer](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost)
$D\succeq\pm A$ with $\operatorname{tr}D\le\Gamma\Phi(A)$.
Then $|Y^TAZ|\le\sqrt{(Y^TDY)(Z^TDZ)}$ by conjugating with
$D^{-1/2}$, adding a small positive scalar diagonal if needed.
Independent sign rounding at mean $Y$ gives $|Q_A(Y)|\le\Phi(A)$.
Take expectations, use Cauchy–Schwarz on the cross term, and bound
$|Q_A(Z)|\le Z^TDZ/2$. This proves (2).

Thus convergence of $M_n/n^{3/2}$ for a sequence of fixed pairs
with $p\to\infty$ and $\epsilon\to0$ would imply convergence of
$\alpha_n$. The order limit would be taken first. In particular
$M_n\asymp n^{3/2}$ by [the core bounds](../CORE.md).

## 2. One set of prices and two signs

For an order $n\ge2$ signing there are positive numbers $d_i$ and
constants $b_s$ such that
$$
 sQ_A(x)\le b_s+\frac1p\sum_j d_j|x_j|^p\quad(x\in\mathbb R^n),\qquad
 F(A)=\max_{\epsilon\le u\le 1-\epsilon}
       [u b_++(1-u)b_-]+\frac1p\sum_j d_j.                          \tag{3}
$$
Every optimal law attains equality almost surely and uses every
moment budget in full. Moreover, for either sign, every point of
equality in (3) satisfies
$$
 s(Ax)_i=d_i |x_i|^{p-2}x_i,\qquad
 (p-1)\operatorname{diag}(d_i|x_i|^{p-2})\succeq sA.                \tag{4}
$$
In particular $\sum_i d_i=2F(A)$ and the prices are unique.

Here are details of attainment and duality. The moment bounds give
tightness and uniform integrability of the quadratic score since $p>2$.
For instance the contribution of $\|X\|_2>R$ is bounded by a constant
depending on the fixed board times $R^{2-p}$. A weak limit of a
maximizing subsequence remains feasible by truncation and attains the
supremum. Replace the right sides of the moment constraints by positive
budgets $v_i$. The value is finite, nondecreasing and concave in $v$
by mixing joint laws, including the sign. A supporting plane at
$\mathbf1$ has nonnegative coefficients $d_i/p$. It bounds the
penalized expectation of every admissible orientation law even if some
moments vanish, by increasing budgets by an arbitrarily small amount.
Take the supremum separately for each sign to obtain (3), with $b_s$
the supremum of the left side less the power penalties. Neither
supremum can be infinite since both signs have positive probability.
If $d_i=0$, holding just one other coordinate nonzero and sending $x_i$
to the appropriate infinity contradicts finiteness. The suprema are
therefore attained, and an optimal law forces equality throughout the
supporting plane bound. Differentiation at a maximum gives (4).
Multiplying its first equality by $x_i$ and taking expectations gives
$d_i=\mathbb E sX_i(AX)_i$. This proves both uniqueness and the sum.

## 3. Removing one vertex and duplicating another

Let $B=A^{-i}$ denote deletion of vertex $i$ and write
$\Delta_i=F(A)-F(B)$. In the full law, (4) gives
$\|(AX)_i\|_{L^q}=d_i$. For any optimal law $(s,Y)$ of $B$, put
$h_i=\sum_{k\ne i} A_{ik}Y_k$ and $l_i=\|h_i\|_{L^q}$. Then
$$
 \max\{l_i,\ d_i/p+d_i^{1-q}l_i^q/q\}\le\Delta_i\le d_i.           \tag{5}
$$
The upper bound restricts the full optimal law. To see the first
lower bound restore a spin of unit $L^p$ norm attaining equality in
Hölder against $s h_i$, or zero when $l_i=0$. For the second, maximize
$s x_i h_i-d_i|x_i|^p/p$ in (3) before taking expectations.
This maximum is $d_i^{1-q}|h_i|^q/q$. The second bound dominates the
first by Young's inequality. It can be positive even at $l_i=0$.

Suppose $A$ minimizes $F$ at order $n$. Delete $i$ and duplicate
$j\ne i$ in its place. The copy has the same edges to everyone else
and either sign between it and $j$. For any law on that new signing,
test (3) on the original board with $x_i=0$ and $x_j$ the sum of the
two copies. The $L^p$ norm of the sum is at most two and the expected
contribution of the edge joining the copies is at most one by
Cauchy–Schwarz. By minimality,
$$
 d_i\le (2^p-1)d_j+p.                                               \tag{6}
$$
Taking $j$ cheapest proves $d_{\max}=O_p(\sqrt n)$ by (2) and the
sum in §2. Taking $i$ most expensive gives
$d_{\min}\ge(2F(A)/n-p)/(2^p-1)$, hence
$d_{\min}\gtrsim_{p,\epsilon}\sqrt n$ at large orders.
The case of equal prices follows directly from their sum.
In particular (5) gives the claimed two-sided bounds on every deletion.
The **actual increments** of the optimized game also satisfy
$$
 c_{p,\epsilon}\sqrt n\le M_n-M_{n-1}\le C_{p,\epsilon}\sqrt n          \tag{7}
$$
for all sufficiently large $n$. For the lower bound choose $i$ most
expensive, so $M_n-M_{n-1}\ge2M_n/(pn)$. For the upper bound duplicate
a cheapest vertex of an order $n-1$ minimizer, paying at most
$(2^p-1)2M_{n-1}/(p(n-1))+1$ by the same argument.

## 4. Consequences for the full matrix and every field

Average (4) conditionally on $s$. Since
$\mathbb E(|X_i|^{p-2}\mid s)\le\epsilon^{-(p-2)/p}$, both
orientations give
$$
 \|A\|_{\rm op}\le(p-1)\epsilon^{-(p-2)/p}d_{\max}.                 \tag{8}
$$
This holds before minimizing over signings. At a minimizing signing
(6) gives the order bound $O_{p,\epsilon}(\sqrt n)$.

In fact every contact point, meaning any $s,x$ attaining equality
in (3), satisfies
$$
 \min_i|x_i|\ge c'_{p,\epsilon}>0,\qquad
 \min_i|(Ax)_i|\ge c''_{p,\epsilon}\sqrt n                          \tag{9}
$$
at a minimizing signing of sufficiently large order. To see this
write $D_x=(p-1)\operatorname{diag}(d_i|x_i|^{p-2})$.
The first equation in (4) implies
$\sum d_i |x_i|^p=2p b_s/(p-2)$. Its conditional mean in an optimal
law is at most $2F(A)/\epsilon$, so this bound holds at **every**
contact of either orientation. Hölder therefore gives
$\operatorname{tr}D_x\le2(p-1)F(A)\epsilon^{-(p-2)/p}$.
Apply Cauchy–Schwarz for the positive semidefinite matrix
$D_x-sA$ to $e_i,Ae_i$. Their mixed product has absolute value
$n-1$, since $A_{ii}=0$. Hence
$$
 (n-1)^2\le (D_x)_{ii}
 \big[\operatorname{tr}D_x+(n-1)\|A\|_{\rm op}\big].
$$
The bracket is $O_{p,\epsilon}(n^{3/2})$. Now (6) and (4) give (9).
This is a statement about contacts of the moment problem. It gives no
positive uniform margin for Boolean maximizers as $p$ increases.

## 5. The comparison still needed

For a vertex $i$ use any optimal law of $A^{-i}$ in (5) and define
$$
 r_i=\Delta_i-d_i/p-d_i^{1-q} l_i^q/q\ge0.
$$
The residual is exactly the expectation of the slack in (3) after
maximizing the removed coordinate, plus the possible loss from the
orientation probabilities of the survivor in the maximum in (3).
Since the survivor uses unit budgets when $n\ge3$, there is no
additional budget term. In particular an estimate on $l_i$ alone
can miss some of the saving.

For the same minimizing signing and its prices, a sufficient bound is
$$
 \boxed{\quad
 \frac{\sum_i d_i(l_i/d_i)^q+q\sum_i r_i}{\sum_i d_i}
 \ \ge\ \frac{3p-4}{4(p-1)}-\frac{C_{p,\epsilon}}{(\log n)^2}.
 \quad}                                                            \tag{10}
$$
Indeed $M_n-M_{n-1}\ge\sum_i\Delta_i/n$ and $\sum_i d_i=2M_n$.
Equation (10) gives $M_n-M_{n-1}\ge3M_n/(2n)-
O_{p,\epsilon}(\sqrt n/\log^2 n)$. By
[summability](../docs/audit/benchmarks.md#the-error-that-can-be-summed)
this implies convergence of $M_n/n^{3/2}$ when it holds for one
minimizing signing at each sufficiently large order. Then use (2)
for arbitrarily accurate fixed pairs. For another sufficient condition
one can discard all $r_i$ in (10). Keeping them makes the test just
the average deletion condition written in field units.

The point of (4) is that on the **full** board these same normalized
moments are all one. On the survivor (4) controls fields of rows
still present. Applying (9) to the missing row would be invalid,
even if the survivor itself minimized $F$. Equations (5) and (7) alone
supply only $2/p$ in place of the required $3/2$ in the relative
increment. The gap in (10) is unresolved.

## 6. Restoring a row even when its field vanishes

There is an additional gain of order $\sqrt n$ beyond $d_i/p$,
uniformly in $i$ at large minimizing boards. It works even when
$l_i=0$. In fact the argument applies to any signing. Set
$$
 a=(A_{ik})_{k\ne i},\quad h=a^TY,\quad \mu=\mathbb E s,\qquad
 C_i=(p-1)F(B)-\mu Q_B(a),\qquad R_i=\frac{(n-1)^2}{4C_i}.
$$
For $n\ge3$, $(p-2)F(B)\le C_i\le p F(B)$ by (2) and
$|\mu|\le1-2\epsilon$. For $z\ge0$ put $b=(n-1)z/(2C_i)$.
Whenever $(p-1)b^2\le1$ put $r=\sqrt{1-(p-1)b^2}$. Then, for all
$u\ge0$,
$$
 \Delta_i\ge\frac{d_i}{p}+ru l_i+R_i z^2
          -\frac{d_i}{p}\big[u^2+(p-1)z^2\big]^{p/2}.                \tag{11}
$$
At $u=0$ the bracket raised to $p/2$ can be replaced by $z^p$.
At $z=0$ optimizing over $u$ gives (5). In particular when
$z=(2R_i/d_i)^{1/(p-2)}$ is allowed, the improved $u=0$ bound gives
$$
 \boxed{\qquad
 \Delta_i\ge d_i/p+(1-2/p)R_i(2R_i/d_i)^{2/(p-2)}.
 \qquad}                                                          \tag{12}
$$
At minimizing signings $F(B)\asymp n^{3/2}$ by restriction and the
lower bound on $M_{n-1}$. Thus $R_i\asymp\sqrt n$ and
$d_i\asymp\sqrt n$ by §3. The indicated $z$ is uniformly bounded
for fixed $p,\epsilon$, and $b=O(1/\sqrt n)$, so (12) holds for
all vertices at sufficiently large orders.

To prove (11), for any real $V$ of finite $p$th moment and an
independent fair sign $W$, use
$$
 \|V+bW\|_{L^p}^2\le\|V\|_{L^p}^2+(p-1)b^2.                         \tag{13}
$$
Indeed for $f(b)=\mathbb E|V+bW|^p$, differentiate $f^{2/p}$ twice.
The term involving $(f')^2$ is nonpositive, and Hölder gives
$f''\le p(p-1)f^{1-2/p}$. The first derivative at zero vanishes by
symmetry. The zero-norm case follows directly.

Take $U$ of $L^p$ norm $u$ with $\mathbb E sUh=u l_i$, using a
constant when $l_i=0$ and the Hölder optimizer otherwise. Draw a
fresh fair sign $W$. In (3) take
$$
 x_i=U+zW,\qquad x_{-i}=rY+b s a W.
$$
By (13) the coordinates off $i$ have $L^p$ norm at most one,
since $s a_k W$ is itself a fair sign independent of $Y_k$.
The expectation of the new energy is
$$
 r^2 F(B)+ru l_i+(n-1)bz+\mu b^2 Q_B(a)
       =F(B)+ru l_i+R_i z^2.
$$
Use (3), subtract $F(B)$, and use (13) on coordinate $i$, or the
exact moment when $u=0$. This gives (11) and (12). A simple explicit
consequence for $a_n=M_n/n^{3/2}$ at sufficiently large orders is
$$
 \frac{n(M_n-M_{n-1})}{M_n}\ge
 \frac2p+(1-2/p)\frac{(1-1/n)^2}{4p a_n^2}
       \left(\frac{(1-1/n)^2}{4p a_n^2}\right)^{2/(p-2)}.           \tag{14}
$$
Indeed average (12), use $R_i\ge(n-1)^2/(4pM_n)$ and Jensen for
$d\mapsto d^{-2/(p-2)}$. For large $p$ this guaranteed coefficient
is still $O(1/p)$, far below $3/2$.
