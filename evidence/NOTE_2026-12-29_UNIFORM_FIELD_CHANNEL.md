# Uniform approximation at the Boolean end of the moment game

29 December 2026. Analytic draft for independent review.

At large exponent $p$, a Boolean play can pay for a small deficit
by using the moment budget differently on different coordinates.
The exchange rate is $p/2$. This gives a first-order formula with
a **dimension-free remainder**, including when the minimizing
signing changes with the exponent. Taking only exact winners can
give the wrong first-order answer even on complete signings whose
normalized score stays strictly below $1/2$.

The separate working draft on endpoint capacities
($\texttt{NOTE\_2026-12-29\_ENDPOINT\_CAPACITIES.md}$, §§3–4)
suggested the fixed-board information radius and the two-vertex
selection argument. We give the proofs used here. We use the
[diagonal price bound](NOTE_2026-12-15_DIAGONAL_PRICES.md#1-the-diagonal-cost)
and, for the example only, the
[five-class construction](NOTE_2026-12-14_SCALAR_REPLICATION.md#4-from-real-operators-to-complete-signings).

## 1. A finite variational problem

Let $A$ be any nonzero real symmetric matrix of zero diagonal. Put
$Q_A(x)=x^TAx/2$ and $\Phi=\max_{x_i=\pm1}|Q_A(x)|$.
Use $h=2/p$ and the notation of
[contact spread](NOTE_2026-12-21_CONTACT_SPREAD.md#1-the-two-endpoints),
$$
 F_{1-h}(A)=\sup\{\mathbb E\,s Q_A(X):
 s\in\{-1,1\},\ \mathbb E |X_i|^p\le1\text{ for every }i\}.
$$
The law on orientations and real vectors is arbitrary.
At $h=0$ set $F_1=\Phi$.

For an oriented Boolean play $a=(s,x)$ define
$$
 d_a=1-s Q_A(x)/\Phi,\qquad
 f_{ai}=\frac{s x_i(Ax)_i}{2\Phi},\qquad g_{ai}=(f_{ai})_+.
$$
Thus $\sum_i f_{ai}=1-d_a$. We keep the mass of $g_a$ as it is,
including on losing plays. Given probabilities $w_a$ let
$\bar g=\mathbb E_w g_a$ and use natural logarithms with zero terms omitted.
Set
$$
 J(w)=\mathbb E_w\sum_i g_{ai}\log(g_{ai}/\bar g_i),\qquad
 C_h(A)=\max_w\left[J(w)-\frac{\mathbb E_w d_a}{h}\right].       \tag{1}
$$
This is a finite concave maximization since $J$ is linear in $w$
minus $\sum_i\bar g_i\log\bar g_i$. In particular a maximum exists.

**Theorem 1.** Uniformly over all orders and matrices as above,
$0\le C_h\le17$ and as $h\downarrow0$,
$$
 \log\frac{F_{1-h}(A)}{\Phi}
  =h C_h(A)+O\big(h^2\log^2(1/h)\big).                          \tag{2}
$$
The same estimate holds for $F_{1-h}/\Phi-1$.
Only the absolute constants in the proof enter the error.

**Proof.** Ignore isolated zero rows. Choose a positive diagonal
$D\succeq\pm A$ with $\tau=\operatorname{tr}D\le8\Phi$ and put
$\nu_i=D_{ii}/\tau$. The operator norm of $D^{-1/2}AD^{-1/2}$
is at most one, whence $AD^{-1}A\preceq D$ and
$$
 |u^TAv|\le\tau\|u\|_{2,\nu}\|v\|_{2,\nu},\quad
 \sum_i f_{ai}^2/\nu_i\le16,\quad \sum_i |f_{ai}|\le4.           \tag{3}
$$
Here $\|u\|_{2,\nu}^2=\sum_i\nu_i u_i^2$.
Writing $J=\mathbb E_w\sum g_{ai}\log(g_{ai}/\nu_i)
-\sum\bar g_i\log(\bar g_i/\nu_i)$ gives $0\le J\le16+1/e$ by
convexity, $\log y\le y$ and $y\log y\ge-1/e$.
A single winner gives $C_h\ge0$.

For the upper estimate, take any feasible law. Clip the magnitude of
each $X_i$ from above at $U=p^{12/p}$ to get $Y$. The expected squared
$\nu$-norm of the tail is at most $U^{2-p}$, and the expected squared
norm of $X+Y$ is at most four. By (3) clipping costs
$O(\Phi U^{1-p/2})=O(\Phi p^{-4})$ for large $p$. Increase all
magnitudes smaller than $1/U$ to $1/U$, obtaining magnitudes $b_i$.
Choose signs $x$ maximizing $sQ_A(b\odot x)$ at these magnitudes.
Independent signs with means $Y_i/b_i$ would recover $sQ_A(Y)$ in
expectation by the zero diagonal, so this operation cannot decrease
the score. For $R_i=b_i^p$ we have $\mathbb E R_i\le1+p^{-12}$.

For any $a=(s,x)$ and any $R_i>0$ with $|\log R_i|\le13\log p$,
the Taylor estimate from (3) is
$$
 \frac{sQ_A(R^{1/p}\odot x)}{\Phi}
   =1-d_a+h\sum_i f_{ai}\log R_i+O(p^{-2}\log^2 p).             \tag{4}
$$
Indeed the quadratic remainder uses
$\|R^{1/p}-1\|_\infty^2=O(p^{-2}\log^2p)$, and the first-order
coefficient error uses $\sum |f_{ai}|\le4$.
For the chosen signs, one flip shows
$s x_i(A(b\odot x))_i\ge0$ at every coordinate. Hence
$$
 \sum_i (f_{ai})_-\le
 \frac{\|A((b-1)\odot x)\|_1}{2\Phi}=O(p^{-1}\log p)
$$
by testing the first inequality of (3) against signs. We can replace
$f$ by $g$ in (4) within the same error. For $w$ the resulting law
on $a$, Jensen under the probability tilt $g_{ai}/\bar g_i$ gives
$$
 \mathbb E\,g_{ai}\log R_i
 \le\mathbb E\,g_{ai}\log(g_{ai}/\bar g_i)
       +\bar g_i\log(1+p^{-12}).
$$
For $\bar g_i>0$ apply Jensen to $R_i\bar g_i/g_{ai}$ on $g_{ai}>0$.
This allows extra randomness conditional on $a$. Summing and using
(1) proves the upper bound.

Conversely take any $w$. Write $r_{ai}=g_{ai}/\bar g_i$ with ratio
zero if $\bar g_i=0$, and choose
$$
 R_i(a)=\frac{\min(p^{12},r_{ai})+p^{-12}}{1+p^{-12}}.
$$
Then $\mathbb E_w R_i\le1$, so $X=R^{1/p}\odot x$ is feasible.
When $f_{ai}<0$ its term in (4) helps the lower bound, as $R_i<1$.
On positive terms the loss relative to $J$ from the denominator
is at most $4p^{-12}$. The other loss is at most
$$
 \mathbb E_w\sum_i g_{ai}\log_+(r_{ai}/p^{12})
 \le 2p^{-6}\mathbb E_w\sum_i g_{ai}\sqrt{r_{ai}}\le8p^{-6}.
$$
For the last inequality use Cauchy–Schwarz on the joint sum with
$\mathbb E_w\sum_i g_{ai}^2/\nu_i\le16$ and
$\mathbb E_w\sum_i\nu_i r_{ai}\le1$. Here $\log_+0=0$.
Equation (4) and maximization in $w$ give the other inequality.
The boundedness of $C_h$ also gives the logarithmic version. $\square$

## 2. Which Boolean plays matter?

For nonnegative vectors put
$D(g\Vert u)=\sum_i[g_i\log(g_i/u_i)-g_i+u_i]$, with infinite
cost when $g_i>0=u_i$. The finite problem has the dual form
$$
 C_h(A)=\min_{u\ge0}\max_a\big[D(g_a\Vert u)-d_a/h\big].          \tag{5}
$$
Indeed $\mathbb E_w D(g_a\Vert u)=J(w)+D(\bar g\Vert u)$.
At an optimizing law $w$, $\bar g_i$ is positive wherever some
$g_{ai}$ is positive, since introducing such a play at mass
$\epsilon$ would give a gain of order $\epsilon\log(1/\epsilon)$
against finite linear losses. Differentiating (1) towards each
point mass now gives $D(g_a\Vert\bar g)-d_a/h\le C_h$.
This proves equality. On restricting to $d_a=0$ the vectors $g_a$
are probabilities by single-flip optimality, and (5) reduces to
the usual minimum relative-entropy radius with a probability center.

Define a nondecreasing function of $\eta\ge0$ by
$$
 B_A(\eta)=\max\{J(w):w(d_a\le\eta)=1\}.
$$
Then for every $h>0$,
$$
 B_A(\eta)-\eta/h\ \le\ C_h(A)\
 \le B_A(\eta)+4\log\left(1+\exp((17-\eta/h)/4)\right).          \tag{6}
$$
For the upper bound condition $w$ on the two sides of the cutoff
and let the far side have mass $\rho$. The excess of the joint $J$
over the weighted conditional values is at most
$4[-\rho\log\rho-(1-\rho)\log(1-\rho)]$. Indeed, if a group has
mass $b$, its conditional mean divided by the overall mean is at
most $1/b$ on its support, and its total field mass is at most four.
Use $J\le17$ on the far side, pay $\rho\eta/h$ and optimize in
$\rho$. The lower bound follows by taking a law on the near side.

Thus on a **fixed** board the slope in (2) tends to $B_A(0)$,
by taking $\eta$ strictly below the smallest positive deficit.
On a **sequence** of boards $A_j$, for either $\mathcal L=\limsup$
or $\mathcal L=\liminf$,
$$
 \lim_{h\downarrow0}\ \mathcal L_{j\to\infty}
 \frac{\log F_{1-h}(A_j)-\log\Phi(A_j)}h
 =
 \lim_{\eta\downarrow0}\ \mathcal L_{j\to\infty} B_{A_j}(\eta).    \tag{7}
$$
Indeed $C_h$ is nondecreasing in $h$. For the lower bound in (6)
send $\eta$ to zero at fixed $h$ after taking $\mathcal L$. For the
upper bound first send $h$ to zero at fixed positive $\eta$ after
taking $\mathcal L$. Then (2) gives (7).

## 3. Minimizing over complete signings

Let $m_n=\min_A\Phi(A)$, $\alpha_n=m_n/n^{3/2}$ and
$f_n(t)=\log(\min_A F_t(A)/n^{3/2})$ over complete signings at order
$n\ge2$. Write $\ell_A=\log(\Phi(A)/m_n)$. Directly from (2),
$$
 \frac{f_n(1-h)-\log\alpha_n}{h}
   = \min_{\ell_A\le17h}\left(\ell_A/h+C_h(A)\right)
        +O(h\log^2(1/h)).                                      \tag{8}
$$
The **finite proxy** can be restricted to this band since an exact
minimizer of $\Phi$ costs at most 17. The true optimizer need not
belong to precisely the stated band. For fixed $n$, the right
derivative in $h$ at zero is therefore
$\min_{\ell_A=0} B_A(0)$.

Here is a way to apply the formula to order envelopes without
assuming fixed-order derivatives are uniform. Put
$$
 B_n(\delta,\eta)=\min_{\ell_A\le\delta} B_A(\eta),\qquad
 R_n(h)=\frac{f_n(1-h)-\log\alpha_n}{h}.
$$
For either $\mathcal L$ as in (7), also on any subsequence of orders,
$$
 \begin{aligned}
 \lim_{\delta\downarrow0}\lim_{\eta\downarrow0}\mathcal L_n
 B_n(\delta,\eta)
 &\le \liminf_{h\downarrow0}\mathcal L_n R_n(h)\\
 &\le \limsup_{h\downarrow0}\mathcal L_n R_n(h)\\
 &\le \lim_{\eta\downarrow0}\lim_{\delta\downarrow0}\mathcal L_n
 B_n(\delta,\eta).                                               \tag{9}
 \end{aligned}
$$
All outside iterated limits exist by monotonicity. For the lower
bound, fix $\delta>0$ and use $17h\le\delta$. The minimum in (8)
is at least $B_n(\delta,\eta)-\eta/h$. Take $\mathcal L_n$, send
$\eta$ to zero, then $h$, then $\delta$. For the upper bound,
evaluate the unrestricted proxy at a minimizer for $B_n(\delta,\eta)$,
pay $\delta/h$ and use the upper error in (6). Take $\mathcal L_n$,
then send $\delta$ to zero, then $h$, then $\eta$.

For example, along any sequence with $\log\alpha_n\to b$ the middle
quantity before sending $h$ to zero is
$(\mathcal L_n f_n(1-h)-b)/h$. Agreement of the outside terms for
that $\mathcal L$ gives a terminal derivative of the corresponding
envelope. The two cutoffs in (9) measure different choices, of board
and of play on that board. We have no exchange of these cutoffs in
general. Even derivative agreement at a single endpoint of the path
would leave the [interior comparison](NOTE_2026-12-21_CONTACT_SPREAD.md)
to be proved.

## 4. A strict failure of interchange below one half

There are complete signings $A_N$ along growing orders, with
$\Phi(A_N)/N^{3/2}\to(1-\lambda)/2$ for a fixed $\lambda>0$, for
which $B_{A_N}(0)=0$ at every order but both values in (7) are
equal to the same **strictly positive** explicit number.

First take the coarse order $n$ in the
[scalar replication construction, §§3–4](NOTE_2026-12-14_SCALAR_REPLICATION.md).
We need only its one-board output. It supplies signings $T_n$ with
$$
 T_n/\sqrt n=V H V^T+E_n+o_{\rm op}(1),\qquad
 H=(1-21\lambda/5)I+2\lambda C, \qquad E_n V=0,
$$
where $V$ is normalized replication on five equal classes, $C$ the
five-cycle signing (positive on the cycle), and $\|E_n\|_{\rm op}=O(1)$.
For all Boolean $x$, writing $z\in[-1,1]^5$ for the class means
and $r=1-\|z\|^2/5$,
$$
 |x^TE_nx|/n\le(1-\xi)r,\qquad 0<21\lambda/5<\min(1,\xi).
$$
Take $\lambda$ small enough that $H$ is positive definite as well.
Since $\max_{[-1,1]^5}|z^TCz|=8$ we have
$$
 |x^TT_nx|/n^{3/2}
   \le 1-\lambda-(\xi-21\lambda/5)r+o(1).
$$
The leading bound is attained up to $o(1)$ by the five rotations
of $(-1,-1,1,1,1)$, replicated on classes. Consequently every
sequence with $d_a\to0$ has $r\to0$, positive orientation eventually
and class means tending in distance to those five patterns up to
global negation. Indeed limit points are Boolean, and the equality
$z^TCz=8$ there is equivalent to flipping an adjacent pair up to
global negation.

At the displayed pattern $z_i(Cz)_i$ has entries $(2,2,0,4,0)$.
Define five strictly positive numbers and their entropy by
$$
 u_i=\frac{1-21\lambda/5+2\lambda(2,2,0,4,0)_i}{1-\lambda},
 \qquad I_\lambda=\frac15\sum_{i=1}^5 u_i\log u_i>0.             \tag{10}
$$
Their mean is one and they are nonconstant. For any sequence of
plays with $d_a\to0$, the vector $n g_a$ approaches a replicated
rotation of $u$ in root mean square. In fact the spins approach
the corresponding replicated signs in that norm. Multiplication by
$T_n/\sqrt n$ has bounded norm and maps the replicated signs to the
replication of $Hz$ up to a vanishing error. The ideal image is
uniformly bounded entrywise, so multiplying by the spins preserves
the approximation, as does taking positive parts.

For clarity, if nonnegative profiles $v_a=n g_a$ have uniformly
bounded mean square and are approximated uniformly in mean absolute
error by profiles $v'_a$ with the same bound, then their $J$ values
differ by $o(1)$ **uniformly in the mixing law**. Indeed $J$ is the
difference between the mean of $\varphi(v_a)$ and the corresponding
mean for $\varphi(\mathbb E_w v_a)$, for $\varphi(y)=y\log y$ with
$\varphi(0)=0$. On bounded intervals use uniform continuity after
clipping, and above $K>e$ use $\log K/K$ times the second moment to
bound the discarded integral. Jensen gives the same second moment
bound for the average profile.

Thus the right side of (7) is $I_\lambda$ for $T_n$. For the upper
bound, a violation would select $\eta_j\to0$ and growing $n_j$ where
the violating mixtures are supported entirely on near-winners.
The uniform approximation just proved applies to their supports by
the sequential criterion. Every rotation has first entropy term
$I_\lambda$ and the mean profile has nonnegative entropy term by
Jensen. For the lower bound take the five class plays with equal
weights. Their deficits vanish and the mean ideal profile is constant.

Finally orient and switch $T_n$ so an exact winner is the all-plus
play with positive orientation. These operations merely relabel
plays and preserve $d,f$. Adjoin two vertices joined positively to
each other and to all old vertices, giving $A_N$, $N=n+2$.
The maximum is precisely $\Phi(T_n)+2n+1$. Equality requires the
new edge terms all have the same sign. The triangles with two new
vertices force that sign to be positive and all spins equal. Hence
there is only one oriented field profile on the exact winners.

These extra edges change any score by $O(n)$, so vanishing deficits
restrict to vanishing deficits and extend in either choice of new
spins. On old vertices the fields before normalization change by at
most two, and the two new absolute fields are at most $n+1$.
Consequently the profiles $N g_a$ on old vertices retain the same
approximation in mean absolute error. The two extra entries are
$O(\sqrt n)$, contributing $O(n^{-1/2})$ in mean absolute error and
$O(1)$ in mean square. Extend the ideal profiles by two entries equal
to one, so their information maximum tends to $I_\lambda$.
The entropy argument therefore still applies. We have proved
$$
 \lim_{N\to\infty}\lim_{h\downarrow0}
 \frac{\log(F_{1-h}(A_N)/\Phi(A_N))}{h}
 =0
 < I_\lambda
 =\lim_{h\downarrow0}\mathcal L_{N\to\infty}
 \frac{\log(F_{1-h}(A_N)/\Phi(A_N))}{h}.
$$
Here $N$ ranges only over the constructed orders. This example
does not assert that these boards minimize $\Phi$ or $F_t$.
It rules out replacing (1) by exact-winner information uniformly
even inside a strict sub-half band.
