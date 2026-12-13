# Large sets of equal-score spins and the sharp cost of local comparisons

13 December 2026. Proof for independent review. The original limit is open.

## 1. Result and scope

Let $A,B$ be complete symmetric zero-diagonal signings of orders $n,N$.
Write
$$
 Q_A(x)=x^TAx/2,\qquad f_A(x)=|Q_A(x)|/n^{3/2},\qquad
 \tau(A)=\operatorname{tr}|A|/n^{3/2}\in[0,1].
$$
Here $|A|$ is the positive square root of $A^2$. A **local map** takes
$N$ signs to $n$ signs. Each output is any odd Boolean function of a
nonempty group of inputs, with disjoint groups for different outputs.
It can ignore inputs. Group sizes are unrestricted.

Consider a comparison valid for **every** target spin $x$,
$$
 f_B(x)\le e+\mathbb E_\omega\max_{1\le j\le M} f_A(T_{\omega j}x),
 \qquad e\ge0.                                                       \tag{1}
$$
The random list is drawn independently of $x$. Each map can have a
different grouping. Choosing the best index after seeing the whole
input permits $\lceil\log_2 M\rceil$ bits of global choice in addition
to free shared randomness. Such a comparison immediately transports
an upper bound from order $n$ to order $N$.

**Comparison theorem.** Fix $1<a\le b<\infty$ and $C<\infty$. There are
$\delta>0$ and $n_0$ depending only on these constants such that for
$n\ge n_0$, $a\le N/n\le b$ and $\max(\|f_A\|_\infty,\|f_B\|_\infty)\le C$,
every (1) satisfies at least one of
$$
 e\ge\delta,\qquad
 \log M\ge\delta\,\frac{n^{3/2}}{\|A\|_{\rm op}},\qquad
 \tau(B)\le\tau(A)-\delta .                                         \tag{2}
$$
The middle threshold is always at least $c_C\delta n^{3/4}$.
The exponent $3/4$ is sharp for the stated class (§6). With a uniform
bound on $\|A\|_{\rm op}/\sqrt n$ the threshold is linear.

**Stronger statement about the cubes.** Fix any $0<\eta<1$.
Under the same order and score bounds, there is a constant $d>0$
depending only on $a,b,C,\eta$ such that for all sufficiently large
$n$, either $\tau(B)\le\tau(A)-d$, or there is a set
$S\subseteq\{-1,1\}^N$ and a score $s$ with
$$
 |S|\ge 2^{(1-\eta)N},\qquad f_B(x)=s\quad(x\in S),\qquad
 \frac{|\{x\in S:f_A(Tx)\ge s-d\}|}{|S|}
       \le \exp(-d n^{3/2}/\|A\|_{\rm op})                          \tag{L}
$$
for **every** local map $T$. The same subset works simultaneously
for all maps. It need not exhaust the score level or contain a maximizer.

In fact, if a randomized rule seeing $x$ draws a local map $T$ such that
$\mathbb E[f_A(Tx)\mid x]\ge f_B(x)-d/2$, then for $X$ uniform on
this $S$, the mutual information $I(X;T)$ must be
$\Omega(n^{3/2}/\|A\|_{\rm op})$. This allows input-dependent
probabilities on all local maps, with no list restriction.

**Consequences for the original problem.**

* Choose any exact minimizers at orders $2^k$. On a positive lower
  density of the indices $k$, even taking the best of
  $\exp(o(2^{3k/4}))$ local maps with shared randomness cannot give
  a comparison with vanishing error to the next minimizer.
* More generally, along any increasing unbounded chain of bounded
  scores and bounded consecutive ratios, summable errors and $o(n^{3/4})$ **total** bits
  per doubling interval are impossible, even for steps adding one
  vertex and allowing the old signs to change. The precise grouping
  of steps is in §5.

This is a restriction on proofs using (1). A scalar inequality between
the maxima alone gives no guarantee of a short list. In particular, a
construction using global optimization on the old cube is outside this
conclusion unless it also supplies (1) with a short list.

## 2. Two spectral estimates

Write $\Phi(A)=\max|Q_A|$. For a unit eigenvector $v$ at absolute
eigenvalue $L=\|A\|_{\rm op}$, the entry bound and polarization give
$$
 L\|v\|_\infty\le\|v\|_1,\qquad L\|v\|_1\le4\Phi(A)\|v\|_\infty .
$$
Indeed $\|A\|_{\infty\to1}\le4\Phi(A)$ by evaluating $Q_A$ on the
half-sum and half-difference of two sign vectors. Thus
$L\le2\sqrt{\Phi(A)}=O_C(n^{3/4})$, and $L\ge\sqrt{n-1}$ by the row norms.
See also the [earlier interpolation estimate, §4](NOTE_2026-09-05_GAUSSIAN_SIGN_INFORMATION_SCALE.md).

We also use the [cubic bound](NOTE_2026-09-05_ORIGINAL_PHASE_MOMENT_BOOTSTRAP.md)
$\operatorname{tr}|A|^3=O_C(n^{5/2})$. For a short verification take
the [diagonal majorizer](NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md)
$D\succeq\pm A$, $\operatorname{tr}D=O(\Phi(A))$. In the eigenbasis
its diagonal dominates the absolute eigenvalues, so
$\operatorname{tr}|A|^3\le\operatorname{tr}(DA^2)=(n-1)\operatorname{tr}D$.
Both bounds apply to $B$ at its own order.

## 3. Testing local maps by correlated Gaussian signs

Fix a real symmetric $N$ by $N$ matrix $H$ of operator norm at most
one. Take $0<t<1/4$, $g\sim N(0,I+tH)$ and $X=\operatorname{sgn}g$.
For a fixed map $T$, let $V$ be the $n$ by $N$ matrix whose row $i$
is the vector of linear Boolean Fourier coefficients of output $i$,
extended by zero off its input group. Thus
$V_{ij}=\mathbb E[T_i(\varepsilon)\varepsilon_j]$ for uniform signs.
Rows have disjoint supports and norm at most one. Set $P_T=V^TAV$.

We will use two estimates uniform in the maps, groupings and test $H$.
First,
$$
 \mathbb E Q_A(TX)=\frac{t}{\pi}\operatorname{tr}(P_T H)
                       +O_b(t^2 n^{3/2}).                             \tag{3}
$$
Second, for $p\ge2$,
$$
 \|Q_A(TX)-\mathbb E Q_A(TX)\|_{L^p}
                  \le C_0(n\sqrt p+Lp)                              \tag{4}
$$
with an absolute constant. In (3) the identity map at order $N$
gives the corresponding estimate for $Q_B(X)$.

**Proof of (3).** For a group $i$ of size $k_i$, put
$R_i=I+t H_{ii}$ in block notation. Write $Y_i=T_i(X)$ and let
$c_i(t)=R_i^{-1}\mathbb E[g_iY_i]$ with $g_i$ the Gaussian subvector.
At zero $c_i(0)=\sqrt{2/\pi}\,V_i^T$ on that group.
All these vectors have bounded norm by Cauchy–Schwarz, and
$$
 \|c_i(t)-c_i(0)\|_2\le C_1 t\sqrt{k_i}.
$$
Indeed, differentiate the Gaussian density at parameter $u\in[0,t]$.
Its logarithmic derivative is a centered quadratic form of variance
$\operatorname{tr}((R_i^{-1}H_{ii})^2)/2\le 2k_i$, where $R_i$ is
evaluated at $u$. Pair it with $(v^Tg_i)Y_i$ for a unit vector $v$,
whose second moment is at most $5/4$. The derivative of $R_i^{-1}$
has bounded norm as well.

The outputs have zero mean by oddness. The linear Gaussian parts of
$Y_i,Y_j$ contribute $t c_i(t)^TH_{ij}c_j(t)$ to their covariance.
The remaining contribution has absolute value at most
$4t^2\|H_{ij}\|_F^2$. To see this, whiten the two groups. Their cross
covariance is $tR_i^{-1/2}H_{ij}R_j^{-1/2}$. Rotate to singular vector
bases. In normalized Hermite expansions the expectation between two
basis functions vanishes unless their multi-indices match on paired
coordinates and are zero on unpaired coordinates. For matching indices
it is the product of the singular values to the indicated powers,
by the Gaussian exponential generating function. On degrees at least
two this is bounded by the squared operator norm of the cross covariance.
Apply Cauchy–Schwarz to the coefficients, whose squared sums are at most
one. The Frobenius norm bound follows.

The error replacing the two $c$'s by their values at zero sums to at most
a constant times
$$
 t^2\sum_{i,j}\|H_{ij}\|_F(\sqrt{k_i}+\sqrt{k_j})
       \le 2t^2\sqrt{N}\sqrt{nN},
$$
since $\sum k_i\le N$ and $\|H\|_F^2\le N$. Summing the pair formula
with the signing coefficients proves (3).

**Proof of (4).** Write $g=\sqrt{1-t}\,u+\sqrt t\,(I+H)^{1/2}w$
for independent standard Gaussians. Conditional on $w$, the outputs
are independent signs with means $m_i(w)$. The map $w\mapsto m$
has Jacobian of bounded operator norm. Before composing with
$\sqrt t\,(I+H)^{1/2}$, the derivative of each Gaussian-smoothed
output in a unit shift direction is bounded by $1/\sqrt{1-t}$ by
differentiating the density. These gradients have disjoint supports.
Also $\mathbb E m=0$.

For a smooth scalar function $h$ of $w$ we use
$\|h-\mathbb E h\|_p\le C_2\sqrt p\,\|\|\nabla h\|_2\|_p$.
For completeness, subtract an independent copy by Jensen and integrate
the derivative on the path $w\cos v+w'\sin v$ from $0$ to $\pi/2$.
The velocity is an independent standard Gaussian at each point, so
Minkowski's inequality and the one-dimensional Gaussian moment bound
give the estimate. It extends to the norms used below by smoothing at zero.

Apply this first at $p=2$ to linear functionals of $m$ to get
$\mathbb E mm^T\preceq C_3 I$. Consequently
$\mathbb E\|Am\|_2\le C_4\|A\|_F\le C_4 n$. The same gradient bound,
applied to $\|Am\|_2$ and then $Q_A(m)$, gives
$$
 \|\|Am\|_2\|_p\le C_5(n+L\sqrt p),\qquad
 \|Q_A(m)-\mathbb E Q_A(m)\|_p\le C_6(n\sqrt p+Lp).
$$
Set $z=Y-m$. Conditional on $w$ it has independent centered bounded
entries. The linear term $z^TAm$ obeys the same bound by conditional
Hoeffding. For $Q_A(z)$ split the indices by independent fair coins into
$S,R$. Twice the mean over splits of $z_S^T A[S,R]z_R$ is $Q_A(z)$.
Given a split, condition first on $z_R$ and use the linear bound
$C_7\sqrt p\,\|A[S,R]z_R\|_2$ in conditional $L^p$.

For any fixed matrix $K$, $\|\|Kz_R\|_2\|_p\le
C_8(\|K\|_F+\sqrt p\|K\|_{\rm op})$ conditionally on $w$.
Indeed introduce an independent standard Gaussian $h$. The $L^p$ norm
of $h^TKz_R$ is at least $c\sqrt p$ times that of $\|Kz_R\|_2$ by
conditioning on $z_R$. Conditioning on $h$ instead and using Hoeffding
bounds it by $C_9\sqrt p$ times the $L^p$ norm of $\|K^Th\|_2$.
The preceding Gaussian gradient estimate finishes this bound.
Averaging over splits proves (4).

## 4. A common set of spins for all maps

### 4.1. Separating the linear responses

Set $R=(n/N)^{3/2}B$. There exists $\gamma>0$ depending only on
$a,b,C$ such that for large $n$, either $\tau(B)\le\tau(A)-\gamma$
or some symmetric $H$ with operator norm at most one satisfies
$$
 \operatorname{tr}(RH)\ge
 \max_T|\operatorname{tr}(P_T H)|+\gamma n^{3/2}.                      \tag{5}
$$
Indeed, otherwise take a sequence with $n\to\infty$,
$\tau(A)-\tau(B)\le o(1)$ and supremal gap $o(n^{3/2})$.
The maximum on the right without the gap is the support function
of the convex hull of all $\pm P_T$. By separation and duality
of operator and trace norms, $R$ belongs to the sum of this convex
hull and a trace-norm ball of radius $o(n^{3/2})$. Thus there is
a mixture $P=\mathbb E[\lambda V^T A V]$ over maps and
$\lambda\in\{-1,1\}$ with $\|R-P\|_*=o(n^{3/2})$.

For every such $V$, decomposing $A$ into its two spectral parts gives
$$
 \|V^T A V\|_*\le\operatorname{tr}(V^T |A| V)
                  =\sum_i |A|_{ii}\|V_i\|_2^2 .
$$
As $\|R\|_*=n^{3/2}\tau(B)$, the assumed absence of a drop now gives
$\mathbb E\sum_i |A|_{ii}(1-\|V_i\|_2^2)=o(n^{3/2})$.
Spectral Cauchy–Schwarz at each coordinate yields
$(n-1)^2\le |A|_{ii}(|A|^3)_{ii}$.
By §2, $\sum_i 1/|A|_{ii}=O_C(\sqrt n)$. A second Cauchy–Schwarz
therefore gives
$$
             \mathbb E\sum_i(1-\|V_i\|_2^2)=o(n).                      \tag{6}
$$

For fixed group size, a Boolean function with all its squared mass
on the linear level is a signed coordinate. Indeed, square the linear
form and compare the coefficients on distinct pairs. At every bounded
group size all other functions thus have a strictly positive minimum
loss in (6), by finiteness. Hence the expected number of outputs that
are not signed coordinates is $o(n)$. First restrict to sizes at most
$K$ and then bound the remaining number by $N/K$ and let $K\to\infty$.
If there are $q$ exceptional outputs then
$\sum_i\|V_i\|_1\le n+\sqrt{qN}$. Consequently
$$
 |\operatorname{tr}(BP)|\le
 \mathbb E\left(\sum_i\|V_i\|_1\right)^2\le n^2+o(n^2).                 \tag{7}
$$

On the other hand $\operatorname{tr}(BR)=n^2\sqrt{N/n}+o(n^2)$.
To pass from $R$ to $P$, clip the eigenvalues of $B$ to
$[-K\sqrt N,K\sqrt N]$. The clipped part pairs with $R-P$ by at
most $K\sqrt N\|R-P\|_*=o_K(n^2)$. The remainder has squared
Frobenius norm at most $\operatorname{tr}|B|^3/(K\sqrt N)=O_C(N^2/K)$.
Also $\|R-P\|_F=O(n)$ since $\|V\|_{\rm op}\le1$.
Let $K\to\infty$ after $n\to\infty$. This contradicts (7) because
$N/n\ge a>1$, proving (5) in the absence of a drop.

### 4.2. Extracting one score level

Use the test $H$ in (5) and the law $\mu$ of $X$ from §3. By (3),
for a sufficiently small **fixed** $t>0$ there is $h>0$ such that
$$
 u:=\frac{\mathbb E Q_B(X)}{N^{3/2}}
 \ \ge\ 4h+\max_T\frac{|\mathbb E Q_A(TX)|}{n^{3/2}} .
$$
Indeed the first-order gap is $t\gamma/\pi$ and the error is
$O_b(t^2)$. We can also require
$\frac12\log_2((1+t)/(1-t))<\eta/2$.
Writing $D=n^{3/2}/L$, (4) gives, for some $c>0$,
$$
 \Pr_\mu(f_A(TX)\ge u-2h)\le \exp(-cD) \quad\text{for every fixed }T.
$$
Take $p=c_0D$ with $c_0$ sufficiently small. Since $D\le 2n$ and
$LD=n^{3/2}$, (4) is at most $h n^{3/2}$, and Markov gives
$2^{-p}$, so take $c=c_0\log 2$.
Meanwhile $\Pr_\mu(f_B(X)\ge u-h)=1-o(1)$ by (4) at order $N$ with
$p=2$ and §2.

The atom probabilities satisfy
$$
 2^{-N}\left(\frac{1-t}{1+t}\right)^{N/2}
 \le\mu(x)\le
 2^{-N}\left(\frac{1+t}{1-t}\right)^{N/2}
 < 2^{-(1-\eta/2)N}.
$$
For the upper bound, dominate the Gaussian density by that of
$N(0,(1+t)I)$ times the displayed ratio to power $N/2$, and integrate
over the orthant. Use $(1-t)I$ for the lower bound.

Partition the event $f_B(X)\ge u-h$ by exact score and by
$\lfloor-\log_2\mu(X)\rfloor$. There are $O(N^2)$ scores by
integrality and $O(N)$ probability classes. Some cell $S$ therefore
has mass at least a constant times $N^{-3}$, giving the desired size.
Write $s$ for its score. On this cell uniform probabilities are at most
twice the conditional probabilities under $\mu$. Thus for every $T$
the uniform fraction attaining $f_A(Tx)\ge s-h$ is at most
$O(N^3)\exp(-cD)$. Since $D\gtrsim_C n^{3/4}$, (L) follows by
choosing $d$ at most $\min(\gamma,h,c/2)$.

### 4.3. Information and list size

Take $X$ uniform on $S$ and let the rule select $T$ given $X$.
For the event $f_A(TX)\ge s-d$, its probability $r$ under the joint
law is at least $d/(2C)$ by the expected score bound and the cap $C$.
Under the product of its marginals the probability $q$ is at most
$\exp(-dD)$ by (L). Grouping relative entropy by the event and its
complement gives, in nats,
$$
 I(X;T)\ge r\log(r/q)+(1-r)\log((1-r)/(1-q))
          \ge \frac{d^2}{2C}D-\log 2 .
$$
For (1) take the first maximizing index $J$. The selected map is
determined by the independent list and $J$, so the chain rule gives
$I(X;T)\le I(X;\text{list},J)\le\log M$. Taking $\eta=1/2$ and
decreasing the constant to cover the error threshold, information
bound and trace drop proves (2).

## 5. Composition and consequences at the actual minima

Two comparisons compose. Use independent lists, take all pairwise
compositions, and bound the maximum of expectations by the expectation
of the maximum. Errors add and list sizes multiply. The groups remain
disjoint by taking unions and the functions remain odd. More generally, charge a rule its channel
capacity $\sup_\nu I_\nu(X;T)$ over input laws. These costs are
subadditive under composition with fresh randomness. Given the first
chosen map $T_1$, the second rule only sees $T_1X$, so
$I(X;T_2\mid T_1)\le\sup_\nu I_\nu(Y;T_2)$ for its input $Y$.
Apply the chain rule to $(T_1,T_2)$ and then take their composition.
Thus the argument below works also with capacities in place of log
list sizes, by §4.3.

Consider a chain of increasing orders with consecutive ratios at most
$K$, and bounded normalized scores. Group the steps starting at order
$n$ up to the first subsequent order at least $2n$, then start again
there. Each grouped ratio lies in $[2,2K]$. Apply (2) with these
constants. Among the first $J$ groups, if $b_J$ have either error at
least $\delta$ or total log list size at least $c n^{3/4}$ for their
starting order $n$, then
$$
                   0\le1+b_J-(J-b_J)\delta
$$
by telescoping $\tau\in[0,1]$, after discarding a finite initial
segment. Here one can take $c=\delta/(2\sqrt C)$.
Thus $\liminf b_J/J\ge\delta/(1+\delta)$.
The same count applies before choosing any
comparisons. At least this lower density of groups lack the
trace drop (take $\delta\le d$), hence have (L) at the fixed $\eta$
used in §4.3. For any other fixed $\eta$ the same argument uses its own
$d$. Summable errors can reach the threshold in only finitely many groups.
In particular the argument
applies to any choice of exact minimizers at dyadic orders by
[CORE, §3](../CORE.md). It also rules out an unbounded chain of
single-map comparisons with summable errors, including randomized
ones and arbitrary intermediate groupings.

There is a stronger conclusion for near-minimizers. Fix any nonnegative
budget $b(n)=o(n)$ for log list size. There exists a choice of signings
$A_n$ with $\|f_{A_n}\|_\infty=\alpha_n+o(1)$ such that, on a positive
lower density of dyadic indices, **every** comparison to the next
chosen signing using budget $b(n)$ incurs a fixed positive error.
Indeed choose $K_n\to\infty$ with $(K_n+8)b(n)/n\to0$.
[Same-order regularization, (1)–(2)](NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md)
applied to minimizers gives the asserted approximation with
$\|A_n\|_{\rm op}\le(K_n+8)\sqrt n$. The budget is now
$o(n^{3/2}/\|A_n\|_{\rm op})$, so the telescoping proof applies.
This statement selects near-minimizers. It does not assert this stronger
budget for every exact optimizer.

## 6. Sharpness and the distinction from scalar convergence

For each order $n$ choose a signing $C_n$ with $\|f_{C_n}\|_\infty\le1/2+o(1)$
and $\tau(C_n)\to1$. For example use a principal submatrix of an
order $q+1=(1+o(1))n$ conference matrix with $q+1\ge n$ as in
[CORE, §6](../CORE.md). The operator bound $\sqrt q$ gives the score
bound and $\operatorname{tr}|C_n|\ge n(n-1)/\sqrt q$.

Take $N=2n$. With $A=C_n$, $B=C_N$ we have $\tau(A)-\tau(B)=o(1)$.
Thus (2) requires $\log M=\Omega(n)$ for vanishing error.
To see that the scalar comparison can hold, choose the source $C_n$
to be the exact conference matrix at orders $n=p^2+1$ in
[CORE, §8](../CORE.md), retaining the same $B$. Its Boolean eigenvector
gives $\|f_A\|_\infty=\sqrt{1-1/n}/2$, sufficient up to $o(1)$.
For **any** scalar comparison with error $e$, all $2^n$ switches of
the first $n$ inputs realize (1) with that same error, by ranging over
the old cube. This proves the linear order is sharp and illustrates
why a short list is an extra restriction.

For sharpness under just bounded scores, retain $B=C_{2n}$ and
overwrite all internal edges of a set of $k=\lceil2n^{3/4}\rceil$
vertices of $C_n$ by positive signs to obtain $A$ for large $n$.
This changes $\tau$ by at most $2k^{3/2}/n^{3/2}=o(1)$, by rank and
Frobenius norm. The score remains bounded after normalization, and
$\|A\|_{\rm op}=\Theta(n^{3/4})$ by the clique and §2.
Use all $2^k$ switches of just those $k$ inputs, leaving the other
$n-k$ copied signs unchanged. Make the clique constant and choose
its common sign to make the cross term nonnegative. The old oriented
score is at least
$$
        \binom k2-\Phi(C_n)\ge(3/2-o(1))n^{3/2}
$$
by restriction and the upper bound. This covers $f_B$ with zero error.
Together with (2) this gives a sharp $\Theta(n^{3/4})$ cost in log list size
for these pairs. The modified source is not claimed to minimize.

The argument excludes a broad way of proving an all-future comparison.
It does not exclude shared inputs between outputs, arbitrary nonlocal
choices, or direct constructions controlled without (1). It proves
neither convergence nor oscillation of $\alpha_n$.
