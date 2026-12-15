# Square-root growth for complete signings after independent edge noise

15 December 2026. Analytic draft for independent review.

**Result.** Start with any order-$n$ signing of bounded normalized
score. Flip each of its edge signs independently with probability
$q\in(0,1/2]$ to obtain $B$. Now add $t$ vertices using independent
fair signs on all new edges. For fixed $q$, the expected increase
of the **Boolean maximum** over its value on $B$ is $O_q(t\sqrt n)$
for $1\le t\le n$. All old entries of $B$ stay fixed in this step.
The same bound holds if the old edges are independent with arbitrary
probabilities in $[q,1-q]$ and their mean matrix has bounded normalized
score.

This leads to a sequence of minima approximating the original
normalized minima uniformly to $O(\sqrt q)$, with individual raw
increments $O_q(\sqrt n)$. It also forces a subexponential number of
near-maximizing spins with high probability at fixed $q$. The
[unperturbed extension result](NOTE_2026-12-14_PREDICTABLE_SPINS.md)
works for every original minimizer but gives order $n\sqrt t$.
The price of adding the noise cannot be charged anew at each step.

## 1. A comparison using a subset of the old vertices

For a symmetric zero-diagonal real matrix $B$ of order $n$, put
$$
 Q_B(x)=\sum_{i\lt j}B_{ij}x_i x_j,\qquad
 \Phi(B)=\max_{x\in\{\pm1\}^n}|Q_B(x)| .
$$
Let $B$ have independent sign entries above the diagonal, both
probabilities at least $q$. Write $B^{+t}$ for its complete extension
by $t$ vertices with independent fair signs, independent of $B$.
Let $m=\lceil1/q\rceil$. For every $t\ge1$ with $r=mt\le n-2$,
$$
 1\ \le\ \frac{\mathbb E\Phi(B^{+t})}{\mathbb E\Phi(B)}
 \ \le\ \frac{n(n-1)}{(n-r)(n-r-1)}.                                \tag{1}
$$
The expectations here include the old edges. In fact the proof gives
a stronger comparison **conditional on the untouched submatrix**
in (3).

### A scalar sign made from old edges

Write each old sign as a fresh fair sign with probability $p=2q$,
and otherwise a residual sign whose bias gives the required marginal.
All decisions, residual signs and fresh signs are independent across
edges and of each other. If $p=1$, ignore the residual signs.
Let $Z$ be a sum of $l\ge m$ independent variables, each equal
to zero with probability $1-p$ and otherwise a fair sign.
We need $\mathbb E|Z|\ge1$. A direct lower bound follows from the
Fourier integral for integers $a$,
$$
      |a|=\frac1\pi\int_0^\pi\frac{1-\cos(a u)}{1-\cos u}\,du .
$$
Indeed the quotient is the squared modulus of the sum of $|a|$
consecutive complex exponentials. Integrate by orthogonality.
The characteristic function of $Z$ is $(1-p(1-\cos u))^l$.
The expectation is nondecreasing in $l$ and $p$, by conditioning
on all other summands and convexity of the absolute value. Reduce
to $l=m$, $p=2/m$. At $m=2,3$ the answers are $1,10/9$ respectively.
For $m\ge4$ the characteristic function is nonnegative and at most
$\exp(-2(1-\cos u))$. The latter is the characteristic function
of a fair walk with independent Poisson number of steps of mean two,
by the exponential series. By the integral and nonnegativity of
its integrand, $\mathbb E|Z|$ is at least that walk's mean absolute
value. Keeping just one through five steps gives
$e^{-2}(2+2+2+1+1/2)\gt1$, since $e^2\lt7.5$ by the exponential
series.

Draw $\xi=\operatorname{sgn}(Z)$ with an independent fair tie
breaker and multiply it by an independent sign of mean
$1/\mathbb E|Z|$ to get $w$. Then
$$
           \mathbb E[Z\mid w]=w .                                   \tag{2}
$$
Indeed $w$ is fair, $Z$ is centered and $\mathbb E[Zw]=1$.
Crucially $w$ stays fair conditional on the entire pattern of
which summands were active. Equation (2) itself uses the average
over that pattern.

### A whole block of signs at once

Take any fixed $r$ old vertices, divided into $t$ groups of size
$m$. Call the untouched principal submatrix $D$. Then
$$
            \mathbb E[\Phi(B)\mid D]\ge\mathbb E[\Phi(D^{+t})\mid D].
                                                                         \tag{3}
$$
To prove this, take independent auxiliary fair signs $\sigma_i$ at
the grouped vertices and restrict the old spin at such a vertex
to $\sigma_i y_j$, with $y_j$ the common variable of its group.
This gives a quadratic form in the untouched spins and the $y_j$,
plus a constant from edges inside groups.

Each edge from a group to an untouched vertex in the compressed
matrix has $m$ original coefficients. Each edge between two
groups has $m^2$. These sets of coefficients are disjoint. For
each target edge use only the fresh signs in its set, multiplied
by their spin factors $\sigma_i$ or $\sigma_i\sigma_{i'}$, in
the sum $Z$ of (2). Conditional on all the auxiliary signs, these
sums are independent with exactly the preceding lazy walk laws.
Generate the $w$'s separately by (2).

The $w$'s are jointly independent fair signs even conditional on
the masks, the residual signs, all $\sigma_i$ and $D$. Once
the $w$'s and $D$ are fixed, the unused residual terms therefore
average to zero by their auxiliary signs. The within-group
constant also has mean zero, since none of those edges were used.
By (2) the fresh contributions have conditional means $w$.
Thus the conditional expected restricted polynomial is precisely
the polynomial on $D$ extended by the $t$ vertices with signs $w$.
Take the maximum of absolute values after averaging and use
convexity, proving (3). This argument preserves the distribution
of the old entries and needs no independence of an optimal spin
from them.

### The cost of losing the grouped vertices

In any complete signing with $h$ old and $t$ new vertices, take
an orientation $s$ and a spin attaining $\Phi$. The signed local
fields $s x_i\sum_{j\ne i}B_{ij}x_j$ are all nonnegative by
single-spin optimality and sum to $2\Phi$. Deleting a uniform
**old** vertex leaves an expected maximum at least
$(1-2/h)\Phi$, by testing the restricted spin. Repeat $r$ times
on $B^{+t}$, reoptimizing at every step. This gives
$$
 \mathbb E\Phi(D^{+t})\ge
    \prod_{h=n-r+1}^n(1-2/h)\,\mathbb E\Phi(B^{+t})
     =\frac{(n-r)(n-r-1)}{n(n-1)}\mathbb E\Phi(B^{+t}) .
$$
The retained set here is uniform, independent of the full matrix.
Average (3) over the same sets. Restriction monotonicity gives
the lower bound of (1). The proof also shows that one may take
**any** $m$ for which the lazy walk has mean absolute value at
least one. In particular use $m=1$ for $q=1/2$.

## 2. The smoothed minima and the original orders

Fix a template $A$ with sign entries. Let
$B_q(A)$ independently flip each sign with probability $q$, and put
$$
 P_q(A)=\mathbb E\Phi(B_q(A)),\qquad
 M_q(n)=\min_A P_q(A),\qquad m_n=\min_A\Phi(A),\qquad
 \alpha_n=m_n/n^{3/2}.
$$
For $0\lt q\le1/2$ and $n\ge2$,
$$
          m_n\le M_q(n)\le (1-2q)m_n+4\sqrt q\,n^{3/2}.              \tag{4}
$$
To see the upper bound, subtract the mean by comparing $B=B_q(A)$
with an independent copy $B'$. Jensen gives
$\mathbb E\Phi(B-\mathbb E B)\le\mathbb E\Phi(B-B')$.
Conditional on the set of disagreements, the $a$ nonzero edges
of $B-B'$ are independent fair signs times two. For each fixed
orientation and spin the log moment generating function is at most
$2a\lambda^2$ by $\log\cosh z\le z^2/2$. Summing the exponentials
over at most $2^{n+1}$ choices and optimizing $\lambda$ bounds the
conditional expected maximum by $\sqrt{8a(n+1)\log2}$. Average
and use $\mathbb E a=2q(1-q)\binom n2\le qn^2$. This proves (4)
by taking a minimizing template. The same argument works for
general independent signs with $a$ replaced in expectation by
the sum of their disagreement probabilities.

For $r=mt\le n-2$ the finite comparison is
$$
   M_q(n)\le M_q(n+t)
       \le\frac{n(n-1)}{(n-r)(n-r-1)}\,M_q(n).                       \tag{5}
$$
The lower bound follows by restriction. For the upper bound,
keep a template minimizing $P_q$ and fill the new template edges
by independent fair signs before applying noise everywhere. They
are still independent and fair after the flips. By (1), some
fixed extension of this template achieves the upper bound.

More generally, if $\mathbb E\Phi(B)\le C n^{3/2}$, then for all
$n\ge4$ and $1\le t\le n$,
$$
        \mathbb E[\Phi(B^{+t})-\Phi(B)]\le 16(C+1)mt\sqrt n.         \tag{6}
$$
For $mt\le n/2$ use (1) and
$(n-mt)(n-mt-1)\ge n^2/8$. Otherwise keep only the new edges in a
matrix with zeros elsewhere. It has at most $2n^2$ fair signs so
the same exponential argument bounds its expected maximum by
$\sqrt{4n^2(2n+1)\log2}\le4n^{3/2}$. Use subadditivity.
For fixed $q$, the coefficient in (5) gives in particular
$$
       0\le M_q(n+1)-M_q(n)
       \le (2m+O_q(1/n))\,M_q(n)/n .
$$
Consequently convergence of $M_q(n)/n^{3/2}$ for a sequence of
fixed $q\downarrow0$ would imply convergence of $\alpha_n$ by (4).
The coefficient $2m$ is larger than the needed $3/2$. Even
the fair-row test of a fixed old maximizing spin has expected
increase $\mathbb E|S_n|\sim\sqrt{2n/\pi}$, where $S_n$ is a sum
of $n$ fair signs. This exceeds the neutral coefficient $3/4$
at normalized score $1/2$. A sharp upper argument using (5)
would have to choose the template extension more carefully or
otherwise compensate for this cost.

At a fixed $q$, (6) gives a large population with complete
extensions. For example, take an exact minimizer $A$, and let
$B=B_q(A)$. With probability at least $1/2$ over $B$, both
$$
 \Phi(B)\le m_n+16\sqrt q\,n^{3/2},
 \qquad
 \mathbb E[\Phi(B^{+t})-\Phi(B)\mid B]
             \le 64(C+1)mt\sqrt n                                   \tag{7}
$$
hold for any **specified** $1\le t\le n$. Here $C$ can be an
absolute constant by (4) and the same estimate on this template.
Use Markov on both nonnegative costs. For each such $B$ at least
half of all completions cost at most twice the second bound.
Each atom of $B$ has mass at most $(1-q)^{\binom n2}$. This
counts labeled signings. It gives no lower bound on the
probability of the unchanged starting template itself.

## 3. How many spins remain near the maximum?

For $B$ as in (6), consider
$$
      \mathcal X_D(B)=\{x:|Q_B(x)|\ge\Phi(B)-D\},\quad D\ge0 .
$$
Let $v_D$ be the largest size of a set of coordinates on which
these spins realize all patterns. For every $1\le t\le n$,
$$
          \mathbb E v_D\le
             \frac{16(C+1)mt\sqrt n+D}{\mathbb E|S_t|}.              \tag{8}
$$
Indeed, given $B$, fix a set of $v_D$ such coordinates and one
representative for each pattern. On these coordinates choose the
signs of the sums of the $t$ new entries at their respective
vertices. Use that representative $x$ and an orientation $s$
giving $|Q_B(x)|$. Give every new vertex spin $s$. The oriented
cross term on the chosen coordinates is the sum of the absolute
values. The other new entries, including all new internal edges,
have conditional mean zero given these choices. This proves (8)
from (6).

Write $\mathcal N_D=|\mathcal X_D(B)|$. Then for a constant $C'$
depending only on $C$,
$$
       \frac{\mathbb E v_D}n
       \le C'\left(\frac{m}{\sqrt n}
             +\sqrt{\frac{mD}{n^{3/2}}}\right),\qquad
       \frac{\mathbb E\log\mathcal N_D}n
       \le h\left(\min\left(\frac12,\frac{\mathbb E v_D}{n}\right)\right),
                                                                         \tag{9}
$$
where $h(p)=-p\log p-(1-p)\log(1-p)$ with endpoint values zero.
Use $\mathbb E|S_t|\ge\sqrt{t/2}$ from
[the walk formulas](NOTE_2026-12-15_PREPRINT_DELTA.md#3-how-much-can-the-missing-alignment-cost)
and $t=\max(1,\lceil D/(m\sqrt n)\rceil)$ in (8). If this exceeds
$n$, the trivial bound $v_D\le n$ suffices.
For the second bound a family of dimension $v$ has size at most
$\sum_{i=0}^v\binom ni$. Induct on $n$ by splitting at the last
bit. The union of the two projections has dimension at most $v$,
and the intersection has dimension at most $v-1$ since each pattern
there extends both ways. An empty family contributes zero. For
$v\le n/2$ the binomial sum is at most $e^{nh(v/n)}$ by weighting
with Bernoulli parameter $v/n$, including $v=0$ by continuity.
Use $2^n$ otherwise and apply concavity of the capped function.

It follows that $\log\mathcal N_D=o(n)$ in mean and in probability
for fixed $q$ and **any** $D=o(n^{3/2})$. More generally it suffices
that $q\sqrt n\to\infty$ and $D=o(qn^{3/2})$. For example,
perturb any exact minimizer with $q=n^{-1/4}$. With probability
tending to one the normalized score differs from $\alpha_n$ by
$o(1)$ and $\log\mathcal N_n=o(n)$. Every spin that can affect
a one-row extension belongs to this last set since the new row
contributes at most $n$. This does not give the same count for
the unperturbed minimizer. The score error in (4) is of order
$\sqrt q\,n^{3/2}$, larger than the range in (9) as $q\downarrow0$.

## 4. A sharper test on separated contenders

Here $q$ is fixed. The size bound (9) still allows many widely
separated spins near the optimum. We show that the random-row
cost controls the separation as well. For a deterministic set
$\mathcal X$ of $M\ge2$ spins, assume
$\|x-x'\|_2^2\ge d$ for distinct members. Take $t$ independent
fair rows $\epsilon_{ji}$. With $Z_x=\sum_{ji}\epsilon_{ji}x_i$
and $W=\mathbb E\max_{\mathcal X}Z_x$ we have
$$
       W\ge\frac{td}{64}
            \min\left(1,\frac{\log M}{4W}\right).
       \quad\text{Thus if }W\lt td/64,\quad
             \log M\le\frac{256W^2}{td}.                             \tag{10}
$$

**Proof.** The expected maximum is positive by comparing any two
members. Let $h$ be the minimum on the right of (10) and weight
the spins by $p_x$ proportional to $\exp(hZ_x)$. Let $\bar Z$ be
the unweighted average. Since
$\log\max_x p_x\le h(\max_x Z_x-\bar Z)-\log M$, Markov shows
$\max_x p_x\le M^{-1/2}$ with probability at least a half.
Consequently $\mathbb E(1-\sum p_x^2)\ge(1-1/\sqrt2)/2\ge1/8$.

Use brackets for this weighted spin average. Remove a single
entry $\epsilon_{ji}$ from the exponent and call the resulting
mean of $x_i$ by $z$. With $u=\tanh h$, the two possible new
means are $(z\pm u)/(1\pm uz)$. Hence, conditional on the other
entries,
$$
 \mathbb E_{\epsilon_{ji}}\epsilon_{ji}\langle x_i\rangle
  =\frac{u(1-u^2 z^2)}{(1-u^2)(1+u^2z^2)}
     \mathbb E_{\epsilon_{ji}}(1-\langle x_i\rangle^2)
  \ \ge\ \frac h4\mathbb E_{\epsilon_{ji}}(1-\langle x_i\rangle^2).
$$
Use $u/(1+u^2)\ge h/4$ on $[0,1]$ by concavity of $\tanh$ there.
Sum all entries and use the identity
$\sum_i(1-\langle x_i\rangle^2)=\tfrac12\sum_{x,x'}p_xp_{x'}\|x-x'\|^2$.
The bound $W\ge\mathbb E\langle Z_x\rangle$ proves (10).

For any $\mathcal X\subseteq\mathcal X_D(B)$, choosing all new spins
equal to the old orientation as in §3 gives
$$
 W\le D+U_t(B),\qquad U_t(B)=
          \mathbb E[\Phi(B^{+t})-\Phi(B)\mid B].                       \tag{11}
$$
Indeed choose the representative attaining $\max Z_x$ before
looking at the new internal edges. Thus for $D=O(\sqrt n)$ and
$d\ge c n$ for fixed $c\gt0$, the maximum size of a separated
family is bounded in probability. For any fixed failure probability,
Markov and (6) give $U_1(B)\le C_1\sqrt n$ outside a set of at most
that probability. Use (10)–(11) with $t=1$.

### Consequence for the one-row obstruction

Fix $\eta\gt0$ and $r=\eta\sqrt n$. The following holds with
probability tending to one under the hypotheses of (6) for fixed
$q,C$. If no row can be appended at cost strictly below $r$,
the [stable packing test](NOTE_2026-12-13_STABLE_PACKING_AND_ROUNDING.md)
can be localized as follows. With $L_n=\log(en)$, there exist
integers $s\ge0$, $\ell\ge1$ such that
$$
 \begin{aligned}
  u_s&=2^s r,\qquad d_\ell=n4^{-\ell},\qquad
       b_{s\ell}=\frac{d_\ell}{64(s+1)^2(\ell+1)^2},\\
  2^s&=O_{q,C,\eta}(L_n^9),\qquad d_\ell\gt u_s/32 .
 \end{aligned}                                                       \tag{12}
$$
There are more than
$$
   b_{s\ell}\exp\left(\frac{u_s^2}{2048 d_\ell(\ell+1)^5}\right)       \tag{13}
$$
stable classes at deficits $D_x=\Phi(B)-|Q_B(x)|$ with
$u_s\le D_x+r\lt 2u_s$, $D_x+r\le n$, separated **up to sign**
by squared distance greater than $d_\ell$. Stability means that
no single spin flip improves the score in the chosen orientation.
Here we use ordinary Hamming distance times four, without the
extra projection in the earlier test. For any fixed bound on
$s+\ell$, the probability of witnesses satisfying (13) within
that bound tends to zero, by (10)–(11) with $t=1$ as above.

**Proof of the cutoff.** In each nonempty group of classes indexed
by $s$ as above, take the first level $j_s\ge1$ with
$d_{j_s}\le u_s/8$. Then $d_{j_s}\gt u_s/32$ since $u_s\le n$.
At each level $\ell\le j_s$ take a maximal separated family of
centers as in (13), using the full unprojected metric. Suppose
none exceeds (13). Use the partial-coloring argument in
[§§3–4 of that test](NOTE_2026-12-13_STABLE_PACKING_AND_ROUNDING.md#3-partial-rounding-with-exact-linear-constraints)
with all auxiliary subspaces zero, **only on centers through level
$j_s$**. Here are the details of the finite truncation.

Begin with a zero row. While $a$ coordinates are fractional, start
with the first $h\ge1$ for which $d_h\le a$. For groups with
$h\le j_s$, use each center at level $h$ as its own link and each
subsequent center through $j_s$ minus a signed parent at the
previous level as a link. On the fractional coordinates their
norms are at most $2\sqrt{d_\ell}$ by $a\le4d_h$ and maximality
of the parent families. For $P_{s\ell}$ centers use threshold
$\sqrt{8\log_+(P_{s\ell}/b_{s\ell})}$ in units of link norm,
where $\log_+ z=\max(0,\log z)$. The total charge in the partial
coloring lemma is at most $2\sum_{s,\ell}^{*}b_{s\ell}\le a/8$,
where the star means $s\ge0$ and $h\le\ell\le j_s$.
Indeed $d_\ell\le a$ and both sums of inverse squares are at most
two. The lemma halves the number of fractional coordinates.
A level occurs at most $2\ell+1$ times. Summing along the chains,
the displacement on every terminal center through these phases
is at most
$$
     \frac{u_s}{8}\sum_{\ell\ge1}\frac{2\ell+1}{(\ell+1)^{5/2}}
            \le u_s/2 .
$$
If the group ceases to be tested because $h\gt j_s$, there are
fewer than $d_{j_s}$ remaining coordinates. Hence later displacement on a
terminal center is at most $2d_{j_s}\le u_s/4$.
Each original class differs up to sign from a terminal center
in at most $d_{j_s}/4$ positions. Its final inner product is
therefore bounded in absolute value by
$u_s/2+u_s/4+u_s/16\lt u_s$. All omitted classes with
$D_x+r\gt n$ already pass. By the
[stable-state identity](NOTE_2026-09-23_STABLE_STATE_EXTENSION_REDUCTION.md)
the completed row costs strictly less than $r$, a contradiction.

**Bounding the deficit level.** By (6) and Markov, with probability
tending to one $U_t(B)\le16(C+1)mt\sqrt n L_n^2$ simultaneously
for every power of two $t\le n$. Fix any witnesses from the cutoff
and use $t=2^s\le n$ in (11), taking $D=2u_s$. Thus
$W\le C_2 t\sqrt n L_n^2$ for a fixed $C_2=C_2(q,C,\eta)$.
If $d_\ell\le64 C_2\sqrt n L_n^2$, the cutoff already gives
$t=O_{q,C,\eta}(L_n^2)$. Otherwise (10) implies
$\log M\le256 C_2^2 t n L_n^4/d_\ell$ for the witness size $M$.
The cutoff also gives $s,\ell=O_\eta(L_n)$ and
$b_{s\ell}\ge1$ eventually since $d_\ell\gt\eta\sqrt n/32$.
Comparing to the logarithm in (13) yields $t=O_{q,C,\eta}(L_n^9)$.
This proves (12). The surviving possibility includes many contenders
at sublinear separation. No contradiction to that possibility is
claimed.

## 5. What is still needed

Using (5) to bound $m_{n+t}$ incurs the original cost $M_q(n)-m_n$.
Even the displayed upper error $4\sqrt q\,n^{3/2}$ in (4) exceeds
$t\sqrt n$ when $q\gg(t/n)^2$, whereas the useful range in (1)
requires $q\gtrsim t/n$. The benefit comes from working at a fixed
noise level across orders. An upper bound
$M_q(n+1)-M_q(n)\le3M_q(n)/(2n)+O_q(\sqrt n/\log^2 n)$
for arbitrarily small fixed $q$ would suffice. Divide by
$(n+1)^{3/2}$, use $(1+1/n)^{3/2}\ge1+3/(2n)$ and sum the
positive increments. Then use (4). A corresponding lower estimate
would also suffice. The [finite checks](noisy_extension_20261215/result.json)
on [these inputs](noisy_extension_20261215/inputs.json) cover the
compression and deletion identities, noise averaging, and the
estimates on the families of spins. The asymptotic conclusions
use the proofs.
