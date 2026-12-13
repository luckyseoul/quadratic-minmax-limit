# Conditional spin correlations and the cost of adding vertices

13 December 2026. Proof for independent review. The original limit is open.

## 1. Upward comparison

For a complete symmetric signing $A$ of order $n$ with zero diagonal, use
$Q_A(x)=x^TAx/2$, $P_s(A)=\max_x sQ_A(x)$ for $s=\pm1$,
$F=\Phi(A)=\max_s P_s(A)$, $m_n=\min_A\Phi(A)$, and $\alpha_n=m_n/n^{3/2}$.
Maxima over spins use the Boolean cube. All logarithms are natural.
Let $S_t$ be a sum of $t$ independent fair signs and put
$$
 a_t=\mathbb E |S_t|/\sqrt t,\qquad
 L_t(\lambda)=\mathbb E\log(1+\exp(-2\lambda |S_t|/\sqrt t)).
$$

**Theorem.** For any sequence of signings with $F\le(1/2+o(1))n^{3/2}$,
and any $1\le t=o(n)$, there are order-$(n+t)$ signings $A'$ containing
$A$ as a principal block, with
$$
 \frac{\Phi(A')-F}{n\sqrt t}\le
 a_t-\sup_{\lambda>0}\frac{1/135-L_t(\lambda)}{\lambda}+o(1).           \tag{1}
$$
In particular, for all sufficiently large $n$,
$$
 m_{n+1}\le m_n+\frac{549}{550}n.                                      \tag{2}
$$
Along every sequence $t\to\infty,\ t=o(n)$, eventually
$$
 m_{n+t}\le m_n+\left(\sqrt{2/\pi}-\frac1{30000}\right)n\sqrt t.        \tag{3}
$$
These applications use the [reviewed upper bound](../CORE.md)
for minimizers. The saving in (1) is positive for every fixed odd $t$.
For small even $t$ the zero atom can make the displayed saving zero.

The usual random rectangular block has maximum $a_t n\sqrt t+o(n\sqrt t)$
in this regime. We save even against that benchmark by controlling the
old and new terms **jointly**. The mechanism is a bound on the number of
old spins that can take part. For every sequence $\epsilon_n\downarrow0$
we prove
$$
 \log|\{x:|Q_A(x)|\ge F-\epsilon_n n^{3/2}\}|
       \le(\log2-1/135+o(1))n.                                        \tag{4}
$$
The proof allows arbitrary $\epsilon_n\ge0$ tending to zero. It uses no
hypothesis on the number of exact maximizers or on the operator norm.
The [deletion result](NOTE_2026-12-13_DELETION_AND_PACKING.md) gives a
lower packing bound at many orders. Here we need an upper count at
**every** order. Section 6 also bounds how many fields can be small
in a single near-maximizer.

## 2. An input on principal blocks

For $U\subseteq[n]$, $k=|U|$, we use, uniformly in $U$ and $s$,
$$
 P_s(A[U])\ge \frac{2}{\pi^2}\frac{k^3}{n^{3/2}}-o(n^{3/2}).            \tag{5}
$$
Empty blocks have score zero. A stronger product estimate appears in
[the adaptive Gaussian draft, §7](NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.md).
For independence from it, here is a proof of the weaker input using
just the reviewed diagonal bound and one Gaussian rounding.

It is enough to take $k\ge c n$ for each fixed $c>0$, since the desired
right side without the error is $o(n^{3/2})$ when $k=o(n)$.
Write $B=A[U]$ and $M=B/\sqrt{k-1}$. By restriction
$\Phi(B)\le F=O_c(k^{3/2})$. The [diagonal majorizer, (5)](NOTE_2026-09-05_SAME_ORDER_SPECTRAL_REGULARIZATION.md)
gives a diagonal $D\succeq\pm M$ with $\operatorname{tr}D=O_c(k)$.
In an eigenbasis of $M$ the diagonal entries of this majorizer dominate
the absolute eigenvalues. Therefore
$$
 \operatorname{tr}|M|^3\le\operatorname{tr}(DM^2)=\operatorname{tr}D,
 \qquad \operatorname{tr}M^4=O_c(k^{4/3}),
$$
since $(M^2)_{ii}=1$. This is the [cubic moment estimate](NOTE_2026-09-05_ORIGINAL_PHASE_MOMENT_BOOTSTRAP.md).

For $a^2+b^2=1$, $a,b\ge0$, round the signs of $(aI+s b M)g$ for
standard Gaussian $g$. The coordinate variances are one. The off-diagonal
correlations are $r_{ij}=2sab M_{ij}+b^2(M^2)_{ij}$. In the Gaussian
sign formula $(2/\pi)\arcsin r_{ij}$ the error from replacing arcsine
by its argument sums in absolute value to $O_c(k^{4/3})$. Indeed
$|\arcsin r-r|\le(\pi/2-1)|r|^3$ by the positive power series, and
$\sum_{i\ne j}r_{ij}^2=O_c(k^{4/3})$. With $\tau=\operatorname{tr}M^3/k$,
this gives
$$
 P_s(B)/k^{3/2}\ge (2ab+s b^2\tau)/\pi-o_c(1).
$$
The largest eigenvalue of the matrix with rows $(0,1),(1,s\tau)$ is
$(\sqrt{\tau^2+4}+s\tau)/2$ and has a nonnegative unit eigenvector.
The two largest eigenvalues for the two signs multiply to one. Since
$\tau=O_c(1)$, multiplication gives
$P_+(B)P_-(B)\ge(1/\pi^2-o_c(1))k^3$.
Bounding the opposite factor by $F$ proves (5).

## 3. Uncertainty forces conditional covariance

Fix one orientation $s$. Let $X$ have **any** law supported on
$sQ_A(X)\ge F-\epsilon_n n^{3/2}$.
Reveal the spins on a set $S$ and condition on their values. Write
$R=S^c$, $m_i=\mathbb E[X_i\mid X_S]$, and
$C_{ij}=\operatorname{Cov}(X_i,X_j\mid X_S)$.
Define the signed contribution of the residual covariances by
$$
 C=\sum_{i<j\in R}sA_{ij}C_{ij}
    =\mathbb E[sQ_A(X)\mid X_S]-sQ_A(m).
$$

**Replacement.** Independently activate each coordinate with probability
$1-|m_i|$ to form $U\subseteq R$. On inactive sites use
$\operatorname{sgn}(m_i)$, with any convention at zero. On $U$ use a
maximizer of $sQ_{A[U]}$ times one common fair sign. The cross terms
average to zero conditional on $U$. Each inactive pair contributes its
product of means after averaging over $U$, by independent activation.
Thus the expected oriented energy is exactly
$sQ_A(m)+\mathbb E[P_s(A[U])\mid X_S]$. It is at most $F$.
By (5) and convexity,
$$
 C/n^{3/2}\ge\frac{2}{\pi^2}
    \left(\frac1n\sum_{i\in R}(1-|m_i|)\right)^3-o(1).                \tag{6}
$$
The error includes $\epsilon_n$ and is uniform over all conditioning
events of positive probability. No independence of the original spins
has been used.

## 4. Entropy lost as spins are revealed

Take $S$ uniform of size $j$ independently of $X$ and $i$ uniform
outside $S$. Let $h_j$ be the average conditional entropy of $X_i$
given $X_S$, with the indices known, and $d_j=\log2-h_j$. By the
chain rule in a random permutation,
$$
 n\log2-H(X)=\sum_{j=0}^{n-1}d_j .
$$
If $i,l$ are distinct uniform remaining indices, the increment
$d_{j+1}-d_j$ is their mean conditional mutual information given $X_S$.
For each observed value of $X_S$ this information is at least
$C_{il}^2/2$. Indeed the four joint probabilities differ from the
products of their marginals by $\pm C_{il}/4$, so Pinsker's inequality
applies. Likewise $\mathbb E m_i^2\le2d_j$ by comparison of a single
conditional spin with a fair one.

Write $r=n-j$ and $u=r/n$. By (6), Jensen and Cauchy–Schwarz,
$$
 \mathbb E C/n^{3/2}\ge (2/\pi^2) u^3(1-\sqrt{2d_j})_+^3-o(1).
$$
For $r\ge2$, average the pair bound and apply Cauchy–Schwarz to the
$\binom r2$ signed terms defining $C$, including the random conditioning.
This gives
$$
 d_{j+1}-d_j\ge \frac{(\mathbb E C)^2}{2\binom r2^2}.
$$
Consequently for every fixed $\theta>0$, uniformly on $u\ge\theta$,
$$
 n(d_{j+1}-d_j)\ge (8/\pi^4) u^4(1-\sqrt{2d_j})_+^6-o_\theta(1).       \tag{7}
$$
In squaring the lower bound on $\mathbb E C$ use its positive part.

To sum this inequality put
$$
 G(z)=\int_0^z(1-\sqrt{2v})^{-6}\,dv
     =\frac1{20}+\frac{5w-1}{20(1-w)^5},\qquad w=\sqrt{2z},\quad z<1/2.
$$
For $z_*=2/225$ we have $G(z_*)<8/(5\pi^4)$, already using $\pi<22/7$.
Until $d_j$ reaches $z_*$, convexity gives a lower bound on each
increment of $G(d_j)$ by multiplying (7) by $G'(d_j)/n$, where the
derivative stays bounded. Summing, at any $j$ still below the threshold
with $j/n\le 1-\theta$,
$$
 G(d_j)\ge\frac8{5\pi^4}(1-(1-j/n)^5)-o_\theta(1).
$$
By convexity $G(z)\le zG(z_*)/z_*$ on $[0,z_*]$. Thus
$d_j\ge z_*(1-(1-j/n)^5)-o_\theta(1)$, also after crossing since
$d_j$ is nondecreasing. Average over $j$, then let $\theta\downarrow0$.
The limiting lower bound on the mean deficit is $5z_*/6=1/135$.
Apply this to the uniform law on each nonempty oriented set. Taking
their union costs at most $\log2$ in the logarithm and proves (4).

## 5. Add a rectangular block while retaining the old matrix

Here is a finite form that also accepts any sharper count. For $D\ge0$
let $H=\{x:|Q_A(x)|\ge F-D\}$ and $d=\log2-(\log|H|)/n$. Put
$R=\sqrt{2n(t\log2+\log 4)}$.
For each $\lambda>0$ one can append $t$ vertices with
$$
 \Phi(A')\le F+\Phi(C_t)+
 \max\left\{n\sqrt t\,a_t+\sqrt t\,R-D,\
 n\sqrt t\left(a_t-\frac{d-L_t(\lambda)}{\lambda}\right)
              +\sqrt t\,R+\frac{\sqrt t}{\lambda}(t\log2+\log4)\right\}, \tag{8}
$$
where $C_t$ may be any fixed signing on the new vertices.

To see this, draw an independent fair $n$ by $t$ sign block $B$.
For each fixed new spin $y$, $g=By/\sqrt t$ has independent entries
distributed as $S_t/\sqrt t$. With probability at least $3/4$,
simultaneously for all $y$,
$$
 \sum_i |g_i|\le n a_t+R.
$$
Indeed changing one sign of $B$ changes this sum by at most $2/\sqrt t$.
The bounded differences bound is $\exp(-R^2/(2n))$ for each $y$.
The same estimate applies to
$\lambda^{-1}\sum_i\log\cosh(\lambda g_i)$ by the derivative bound.
Its mean is
$n(a_t-(\log2-L_t(\lambda))/\lambda)$. Thus with probability at least
$3/4$ that second bound also holds simultaneously, with error $R$.

For each fixed $y$, condition on the magnitudes $|g_i|$. Nonzero signs
are independent and fair. For every fixed $x$,
$$
 \mathbb E[\exp(\lambda g\cdot x)\mid (|g_i|)_i]
     =\prod_i\cosh(\lambda g_i).
$$
Markov and a union bound over $x\in H$ give, except with probability
at most $2^{-t}/4$ for that $y$,
$$
 \max_{x\in H}g\cdot x\le
 \lambda^{-1}\left(\sum_i\log\cosh(\lambda g_i)+\log |H|+t\log2+\log4\right).
$$
Average out the magnitudes **before** taking the union over $y$.
All three bounds therefore hold together with probability at least $1/4$.
The third bound controls the absolute value since $H=-H$. Use the first
bound on $x\notin H$ and the last two on $H$. The block energy is
$Q_A(x)+\sqrt t\,g\cdot x+Q_{C_t}(y)$, proving (8).

Take $D=3n\sqrt t$ and $\Phi(C_t)\le t^{3/2}$ by the elementary random
sign bound (or zero at $t=1$). For $t=o(n)$ the first entry of the maximum
in (8) is negative for large $n$, and (4) gives $d\ge1/135-o(1)$.
Both entries of (8) may be compared with a common nonnegative leading
coefficient since $\lambda a_t+L_t(\lambda)\ge\log2$. In taking the
supremum in (1) it suffices to use $\lambda\ge1/2$, as
$L_t(\lambda)\ge\log2-\lambda a_t$ and $a_t\le1$.
The error bounds are then uniform in $\lambda$, proving (1).

For a single vertex take $\lambda=7/2$. Since
$\log(1+e^{-7})<1/1000$, the saving exceeds
$(1/135-1/1000)/(7/2)>1/550$. For $t\to\infty$ the central limit
theorem and uniform integrability give $a_t\to\sqrt{2/\pi}$.
At fixed $\lambda$, $L_t(\lambda)$ converges to the corresponding
standard normal integral. The half-normal density is at most
$\sqrt{2/\pi}<4/5$ and $\log(1+e^{-2\lambda x})\le e^{-2\lambda x}$
for $x\ge0$. Thus the limit is at most $2/(5\lambda)$.
Take $\lambda=108$ to get a limiting saving at least
$1/29160>1/30000$. This proves (2) and (3).

For comparison, the unrestricted maximum of the random cross block
is $\max_y\sqrt t\sum_i|g_i|$. The first concentration estimate and
its lower-tail version for just one $y$ give the stated typical size
in probability. Conditioning on magnitudes in (8) avoids paying for
the upper tail of that unrestricted maximum separately at every old
spin. The [earlier random padding lemma, §4](NOTE_2026-09-02_SHARP_INFLUENCE_TENSORIZATION_AUDIT.md)
instead uses a union over all joint spin assignments.

## 6. Local fields of individual witnesses

The entropy estimate concerns ensembles. The following independent
bound works for a single spin, including spins which are unstable at
some sites. Use $s=\pm1$, $\Delta=F-sQ_A(x)$ and $w_i=s x_i(Ax)_i$.
For $T$ of size $k$ write $W=\sum_{i\in T}w_i$ and
$q=sQ_{A[T]}(x_T)$.

**Claim.** For $F\le(1/2+o(1))n^{3/2}$ and $\Delta=o(n^{3/2})$,
uniformly in $T$,
$$
 W/n^{3/2}\ge \frac9{200}(k/n)^3-o(1).                                \tag{9}
$$
In particular the upper limiting fraction of sites with
$w_i\le v\sqrt n$ is at most $\sqrt{200v/9}$ for every fixed $v\ge0$.
There is no positive limiting fraction of fields of size $o(\sqrt n)$.

Here is the finite inequality. Fix $0<r<1$, $p=2r-r^2$, and let
$\mu_{k-1,r}$ be the expected absolute sum of $k-1$ independent
variables taking values $1,-1,0$ with probabilities $r/2,r/2,1-r$.
For $k\ge1$,
$$
 (p-p^2/2) W \ge
 k r(1-r)\mu_{k-1,r}-(r^2+p^2/2)F-(1-p^2/4)\Delta .                    \tag{10}
$$

Switch to the matrix $B_{ij}=s x_i A_{ij}x_j$. Flipping any $J$
changes the oriented energy by
$-2\sum_{i\in J} w_i+4Q_{B[J]}(\mathbf1)$.
Taking $J=T$ and using the lower limit $-F$ gives
$q\ge W/2-F/2+\Delta/4$. For any $U\subseteq T$ and any signs $y$
on $U$, flip the two parts of $U$ defined by $y$ in separate trials.
Adding their upper bounds on gain gives
$$
 \sum_{i\in U}w_i\ge Q_{B[U]}(\mathbf1)+Q_{B[U]}(y)-\Delta .
$$
This uses both complementary parts even if one is empty.

Independently mark sites of $T$ as seeds with probability $r$ and give
them independent fair signs. Each nonseed is included independently
with probability $r$ and receives the sign of its field from the seeds.
Resolve ties by $+1$. The union $U$ of seeds and included nonseeds
has independent inclusion probability $p$. The all-ones term averages
to $p^2q$. In the other term the seed contribution has mean zero,
the expected cross contribution is $kr(1-r)\mu_{k-1,r}$, and the
remaining contribution is at least $-r^2 F$ in expectation. For the
last assertion fix seeds and their signs first. The responses on
**all** nonseeds are then fixed before their independent thinning.
Taking expectations and inserting the lower bound on $q$ proves (10).

For $k/n\to a>0$ take $r=a^3/16$. By the central limit theorem and
bounded second moments $\mu_{k-1,r}/\sqrt{kr}\to\sqrt{2/\pi}>79/100$.
Since $p\le2r$, $1-r\ge15/16$, the right side of (10) divided by
$n^{3/2}$ has lower limit at least
$$
 r a^3\left(\frac{15}{16}\frac{79}{100}\frac14-\frac3{32}\right)
 >2r a^3 \frac9{200}.
$$
For $k/n\to0$ take any fixed small $r$ in (10), discard the nonnegative
term and then let $r\downarrow0$. This proves uniformity by subsequences.
Apply (9) to the set of sites below the threshold to get the claim.

For exact maximizers the finite inequality also gives
$\#\{i:w_i\le h\}=O(\sqrt{h+1}\,n^{3/4})$ for $h\ge0$. Indeed for
$k\ge4 n^{3/4}$ take $r=k^3/(100n^3)$. Then $(k-1)r\ge1$,
and $\mu_{k-1,r}\ge\sqrt{(k-1)r}/2$ by interpolation of first,
second and fourth moments (the fourth moment is at most four times
the squared variance). For large $n$ use $F\le0.51 n^{3/2}$.
After division by $r$, the positive term in (10) is at least
$0.99 k^{3/2}\sqrt r/(2\sqrt2)$ and the cost is at most
$1.53 r n^{3/2}$. Their difference exceeds $k^3/(100n^{3/2})$.
Since the left side divided by $r$ is at most $2kh$, the bound follows.
The [stable skeleton estimate](NOTE_2026-09-23_STABLE_SKELETON_GEOMETRY.md)
locates nearby stable states on light sites. Equation (10) controls
how many such sites can occur without assuming a field distribution.

## 7. What is still missing

The estimate compares actual minima across orders without assumptions
on optimal signings. Its error scale $n\sqrt t$ still exceeds the
neutral growth $m_n((1+t/n)^{3/2}-1)=\Theta(t\sqrt n)$ when $t=o(n)$.
The entropy loss in (4) is a fixed fraction of $n$. It does not show
subexponential shell size or a summable normalized excess. The proof
does not establish convergence.
