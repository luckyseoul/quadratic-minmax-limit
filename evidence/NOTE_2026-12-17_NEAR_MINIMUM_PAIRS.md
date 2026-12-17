# Pair edits at the deletion scale arbitrarily close to the minimum

17 December 2026. Research draft for independent review.

The [common-law comparison](NOTE_2026-12-17_COORDINATED_EDITS.md)
permits testing pairs and single edges under one law. Here
the restricted single-edge test is zero whereas the pair test
gains order $\sqrt n$. The example uses a complete signing
and can approach the minimum to vanishing normalized error.
It preserves **every edge** of a prescribed smaller board.

For a signing $A$ write $Q_A(x)=\sum_{i<j}A_{ij}x_ix_j$,
$\Phi(A)=\max_x |Q_A(x)|$, and let
$$
 U_A=T\log\mathbb E_{\mathrm{fair}} e^{s Q_A(x)/T}
$$
with independent uniform signs $s,x_i$. Fix $\alpha>0$, take
$T=\alpha\sqrt n$ and use this same $T$ at all orders below.
Write $N=\lfloor\sqrt n\log n\rfloor$, $k=4\lceil25(1+\alpha)N\rceil$
and $n_0=n-2k-2N$.

**Result.** For all sufficiently large $n$ and every complete
signing $B$ of order $n_0$, there is a complete signing $A$ of
order $n$ containing $B$ with
$$
 \begin{aligned}
 0&\le\Phi(A)-\Phi(B)\le O_\alpha(n^{5/4}\sqrt{\log n}),\\
 0&\le U_A-U_B\le O_\alpha(n\log^2 n).                                 \tag{1}
 \end{aligned}
$$
A specified set of $\Theta(n)$ edges of $A$ has these properties.

1. Reversing any individual edge in this set strictly increases
   $U_A$. Thus (1) of the common-law comparison, using only
   single flips on these edges, gives zero.
2. Partition these very edges into pairs. The pair version of
   that bound certifies a simultaneous saving of at least
   $c_\alpha\sqrt n$ for some $c_\alpha>0$. In particular there
   is a set of reversals with that saving confined to these edges.

In particular, take $B$ to minimize the hard score, or take it
to minimize the pressure at this $T$. Both minima are monotone
in order at fixed $T$ by averaging over new spins. Thus (1)
puts $A$ within $O_\alpha(n^{-1/4}\sqrt{\log n})$ of the
normalized hard minimum or $O_\alpha(n^{-1/2}\log^2 n)$ of the
normalized pressure minimum respectively, dividing by $n^{3/2}$.
The two choices may require different $B$.
This does not assert that $A$ itself minimizes either quantity
or that all individual flips elsewhere are unprofitable.

## 1. Adding two cliques and a collection of pairs

Choose a global sign on $B$ so that its partition sum at
orientation $+$ is at least that at $-$. At the very end one
can negate the entire signing if needed, preserving all the
comparisons by symmetry in $s$.

Use two cliques $X,Z$ of size $k$ each, and $N$ pairs of new
vertices with spins $x_{i,1},x_{i,2}$. In $X$ label half of
the sites by $\xi_l=+1$ and half by $\xi_l=-1$, matching them
in twins with opposite labels. For clique spins $X_l,Z_l$ the
internal terms are
$$
    \tfrac12[(\sum_l \xi_l X_l)^2-k],\qquad
    \tfrac12[(\sum_l Z_l)^2-k] .
$$
Call the configuration good if $s=+$ and $X_l=\xi_l X$,
$Z_l=Z$ for some signs $X,Z$. Use
$$
 u_i=(x_{i,1}+x_{i,2})/2,\qquad v_i=(x_{i,1}-x_{i,2})/2.
$$
Call $i$ active if $u_i\ne0$. Exactly one coordinate is nonzero
in each pair. Set
$$
     g=4\lfloor\sqrt n/(4\log n)\rfloor,\qquad
     l_* = 2\left\lceil\frac{T}{4}\log(g/\delta)\right\rceil
$$
for a small fixed $0<\delta<1$, to be chosen depending on
$\alpha$. Both are even and below $k$ eventually.

Here is the full list of remaining couplings. Every random sign
in the list is independent except for the repetitions indicated.
Write $y$ for the old spins.

* The interaction of $X$ with pair $i$ is $2u_i\sum_l \xi_l b_l X_l$
  where $b_l=\pm1$ is constant on twins and $\sum_l b_l=g$.
  This is possible since $k,g$ are multiples of four.
  Select **any $g$** sites with $b_l=+1$ and call them $E$.
  Test both edges from each $l\in E$ to each pair $i$. The
  final set of tests will use a subset of the indices $i$.
* The interaction of $Z$ with pair $i$ is $2v_i\sum_l c_l Z_l$
  where $c_l=\pm1$ and $\sum_l c_l=l_*$.
* The two vertices of each pair have coupling $+1$. Between
  pairs $i,j$ use $4a_{ij}v_i v_j$ with $a_{ij}$ a fair sign.
  Between pair $i$ and old vertex $j$ use $2d_{ij}v_i y_j$
  with $d_{ij}$ a fair sign.
* Connect $X$ to every old vertex and every $Z$ vertex with
  a fresh fair sign per twin and target, the two members of
  the twin using the same sign. In $Z$ partition the vertices
  arbitrarily into twins and connect each twin to each old
  vertex by a fresh fair sign and its negative.

Expanding $2u_i,2v_i$ verifies completeness. On a good
configuration both clique interactions with the old vertices
and the interaction between cliques vanish. Conditional on
the cliques, $v,y$, and goodness, the spins $\sigma_i=X u_i$
on active sites are independent with common mean
$\tanh h$, $h=2g/T$. No interaction on these spins besides
the field is left.

## 2. Selecting a completion by its partition sum

Consider the joint law of the random completion and spins,
including $s$, obtained by multiplying their independent uniform
law by $\exp(sQ_A/T)$ and normalizing. The marginal on completions
weights each by its partition sum. Given a completion its spin
law is precisely the desired Gibbs law $\mu_A$. Given the spins
and orientation the random coefficients are independent with
tilts of their original signs by parameters of magnitude at most
$4/T$. In particular **simultaneously** for all signed spin tests,
the score contributed by the random coefficients has absolute
value $O_\alpha(n^{5/4}\sqrt{\log n})$ except with probability
$\exp(-\Omega_\alpha(n))$. Indeed there are $O_\alpha(nN)$
coefficients, their means have magnitude at most $4/T$, and
each has multiplier of absolute value at most four in any test.
The deterministic conditional mean bound is $O_\alpha(n\log n)$.
An exponential moment bound for the centered independent bounded
terms at a sufficiently large constant times $n\sqrt N$, and a
union bound over $2^{n+1}$ tests, give the claim uniformly in
the conditioning. All other new edges number $O_\alpha(n\log^2 n)$.
This proves the hard estimate of (1) on this event by score
comparison and monotonicity.

For the pressure, take the conditional expectation of **its
partition function**, with a fresh test spin independent of the
conditioning. At any such test the log moment of the random
terms divided by $T$ is bounded by $O_\alpha(nN/T^2)$ by the
same mean bound and the bounded centered exponential moment.
The fixed new edges cost at most $O_\alpha(n\log^2 n/T)$ in
the exponent. Integrating over the test gives a conditional
expectation at most $\exp((U_B+O_\alpha(n\log^2 n))/T)$.
Markov's inequality and monotonicity give the pressure estimate
in (1) except on a set of probability $o(1)$, by increasing
the constant. Both estimates hold also without conditioning.

### Failure of alignment is rare

Average the random coefficients first. Each term $aW$, with
$a$ a fresh sign, contributes a factor $\cosh(W/T)$, $|W|\le4$.
The factors involving old spins are independent of their values
since their multipliers only contain a single old sign.
For either orientation, up to a common factor depending on the
old spins only through the original partition sum, the new spin
weights are therefore given by the deterministic new interactions
and these coshes.

At $s=+$ replace the two cliques by the nearest aligned choices.
If a total of $r$ spins change, the internal energy rises by at
least $kr$ since the minority is at most half in each. The fields
from pairs can offset at most $4Nr$ in score. Only $O(nr)$
averaged coshes can change, each by $O_\alpha(1/n)$ in logarithm.
Hence the total log weight rises by at least $kr/(2T)$ for
large $n$. Summing $\binom{2k}r e^{-kr/(2T)}$ over positive $r$
gives $O_\alpha(n^{-30})$ since $k/(2T)\ge 49\log n$ for large
$n$. At $s=-$ the two
internal signed scores total at most $k$. Compare to a fixed
aligned $s=+$ configuration with internal score $k(k-1)$.
The other deterministic new terms can offset at most
$8kN+2N$ in score. The total logarithm of coshes is $O_\alpha(N)$
and the old partition sum favors $s=+$. Even including the
$2^{2k}$ clique choices, the ratio is at most
$\exp(-\Omega_\alpha(\sqrt n\log^2 n))$. Thus in the joint law
$$
  \Pr(\text{not good})\le O_\alpha(n^{-30}).             \tag{2}
$$

### Activity probabilities remain small on most sites

For a fixed completion let $p_i=\mu_A(u_i\ne0\mid\text{good})$.
Given goodness in the joint law, fix the common signs $X,Z$,
the old spins, and all pairs but $i$. In the marginal after
averaging the random coefficients the odds for activity at $i$
are
$$
 \frac{e^{2/T}\cosh h}
      {\cosh(2l_*/T)\cosh(2/T)^{n_0}\cosh(4/T)^b},
$$
where $b$ is the number of inactive other pairs. Indeed the
last two factors are precisely the random interactions of an
inactive pair. Since $g/T=o(1)$ and
$2l_*/T=\log(g/\delta)+O(1/T)$, the odds are between two
positive constants times $\delta/g$ for all large $n$. The
constants below can depend on $\alpha$ but are independent of
$\delta\in(0,1)$ once $n$ is sufficiently large depending on both.
Thus for the completion marginal **given goodness**, with
expectation denoted by $\mathbb E_*$, we have
$$
           c\delta/g\le\mathbb E_*p_i\le C\delta/g.               \tag{3}
$$

Crucially, $\mathbb E_*p_i^2\le C'\delta^2/g^2$ also. For a fixed
completion condition the good spin law on the same variables.
Before averaging coefficients the odds are
$$
     \frac{e^{2/T}\cosh h}{\cosh(2Zl_*/T+F_i)},\qquad
     F_i=\frac{2\sum_j d_{ij}y_j+4\sum_{j\ne i} a_{ij} v_j}{T},
$$
where $a_{ij}=a_{ji}$. This is bounded by
$C(\delta/g)e^{|F_i|}$. By Jensen the second moment of $p_i$
is bounded by $C^2(\delta/g)^2$ times the joint expectation of
$e^{2|F_i|}$ given goodness. Conditional on **all** spins the
terms in $F_i$ use independent signs of means bounded by $4/T$
as above. Its conditional mean and sum of squared multipliers
are $O_\alpha(1)$. The exponential moments at $\pm2$ are bounded
uniformly, proving the claim.

For each completion select $D=\{i:p_i\le 1/(4g)\}$, and write
$R=\#\{i\in D:u_i\ne0\}$. It follows that
$$
 \mathbb E_*\sum_{i\in D}p_i
   \ge (c\delta-4C'\delta^2)N/g .
$$
Fix $\delta$ small enough that the coefficient is positive.
Under the joint law given goodness,
$\mathbb E R^2=O_\alpha((N/g)^2)$, by bounding $R$ by the total
number of active sites. The latter has first and second factorial
moments bounded by $CN\delta/g$ and $C^2(N\delta/g)^2$ using
the uniform conditional probability bound preceding (3),
applied successively. Since $N/g\to\infty$, Cauchy–Schwarz
(or the second moment inequality) gives
$$
             \Pr\{R\ge c_1 N/g\mid\text{good}\}\ge c_2>0.          \tag{4}
$$

## 3. The edited moment, including misaligned cliques

On the edges between $l\in E$ and pair $i\in D$ use the
simultaneous reversal of its two edges as a single group in
[the coordinated comparison (1)](NOTE_2026-12-17_COORDINATED_EDITS.md#1-the-comparison).
All the groups are disjoint in edges. Give each weight
$\theta=1/8$. In the notation there put
$$
    q_{li}=\exp(-4s \xi_l X_l u_i/T)-1,\qquad
    V=\theta\sum_{l\in E,\,i\in D}q_{li}.
$$
We claim the following estimate in the joint law,
$$
           \mathbb E[\mathbf1_{\text{not good}}e^V]
                   \le O_\alpha(n^{-30}).              \tag{5}
$$
The set $D$ may depend on the completion, so the argument
needs a bound uniform in that choice.

First consider **any fixed completion** and condition on all
spins and $s$ except the signs of $u_i$ at active sites (holding
the activity pattern fixed). These signs are independent with
common field $H=2s\sum_l\xi_l b_l X_l/T$. In that conditioning
the log moment per tested active site equals
$$
 L=\theta g(\cosh(4/T)-1)+\log\cosh(H-z)-\log\cosh H,\qquad
 z=\theta s\sinh(4/T)\sum_{l\in E}\xi_l X_l.                         \tag{6}
$$
On good configurations it equals
$$
            (-2\theta+2\theta^2+o(1))h^2
$$
since $H=X h$, $z=X(2\theta+o(1))h$ and
$g/T^2=o(h^2)$. Thus $L\le-c_3 h^2$ for some $c_3>0$.

If $s=+$ but there are $r$ clique defects relative to the
nearest aligned spins, the same bound on $L$ with a smaller
constant holds for $r\le g/32$. In fact $XH/h$ is then in
$[15/16,17/16]$, and $Xz/h$ lies in $[1/5,3/10]$ for all large
$n$. Expand $\log\cosh w=w^2/2+O(w^4)$ on this interval of
arguments of order $h$. For $r>g/32$, we have
$|H|\le2(g+2r)/T$, $|z|=O(g/T)$, so
$$
      L\le O(g/T^2)+|zH|+z^2/2=O(gr/T^2)
$$
by $|\tanh H|\le |H|$. Multiplying by at most $N$ active sites
gives $O_\alpha(r)$ since $Ng\le n$. Thus the conditional moment
is at most $\exp(O_\alpha(r))$ in the positive orientation with
$r\ge1$ for **every completion**. This factor is absorbed by
the summation over $r$ in §2, since $k/(2T)\ge49\log n$ eventually. At negative
orientation even $|V|\le O(Ng/T)=O_\alpha(\sqrt n)$ is absorbed
by the stronger bound there. Averaging these conditional estimates
proves (5).

## 4. A single completion and all the tests

By (4) and (2) a fixed positive fraction of the partition-weighted
completions satisfy
$$
      \mu_A\{\text{good},\ R\ge c_1 N/g\}\ge c_2/2 .
$$
Indeed the mean of the left side is at least $c_2(1-o(1))$
and it is bounded by one. Choose one of these completions that
also satisfies (1) and
$$
    \mu_A\{\text{not good}\}\le n^{-2},\qquad
    \mathbb E_{\mu_A}[\mathbf1_{\text{not good}}e^V]\le n^{-2}.
$$
This is possible by Markov's inequality, (2), (5), and the score
bound of §2.

Then $|D|\ge 2c_1 c_2 N$ by
$\mathbb E_{\mu_A}(R\mid\text{good})=\sum_{i\in D}p_i\le |D|/(4g)$.
There are $2g|D|=\Theta(n)$ tested edges. Conditional on goodness,
for $l\in E$ the signed contribution of either tested edge
at $i\in D$ equals $X(u_i\pm v_i)$. The signs of the two cliques
enter the conditional weights through $X\sum_i u_i$ and
$Z\sum_i v_i$ separately. Reversing $X$ and all active spins
preserves the law. Thus the $X v_i$ term has zero mean, while
$\mathbb E(X u_i\mid\text{good})=p_i\tanh h$. After allowing
for bad configurations the signed edge mean is at most
$$
              \frac{1}{4g}\frac{2g}{T}+n^{-2}<\tanh(1/T).
$$
The individual reversal strictly increases the pressure by
[the flip formula (5)](NOTE_2026-12-17_COORDINATED_EDITS.md#4-the-unsigned-term-and-the-comparison-after-deletion).
For the restricted single-edge bound take $\nu=\mu_A$ to get
zero.

Finally, the conditional log moment of $V$ on good configurations
given the active sites and other spins as in §3 is $RL\le-c_3 Rh^2$.
Here $h^2 N/g=4gN/T^2\to4/\alpha^2$. Consequently
$$
    \mathbb E_{\mu_A} e^V
       \le 1-\tfrac12 c_2(1-e^{-c_1 c_3 h^2 N/g})+n^{-2}
       \le 1-c_4
$$
for fixed $c_4>0$ and all large $n$. In the pair comparison
evaluate the inner maximum at the specified weights before
minimizing over spin laws. The resulting bound is
$-T\log\mathbb E_{\mu_A}e^V$ by the Gibbs formula. This proves
the assertion for this very same completion.
