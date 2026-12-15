# Charging the first split in the directed shuffle

15 December 2026. Draft proof, dependent on the general receiving
estimate of [14 December, §2](NOTE_2026-12-14_DIRECTED_SHUFFLES.md).
We obtain

$$
 H=\limsup_{N\to\infty} \min_A\max_{x_i=\pm1}
 \frac{|x^TAx|}{2N^{3/2}} < 0.49978 .                              \tag{1}
$$

The minimum is over complete symmetric zero-diagonal signings. No
relation between the eigenvectors of a minimizing signing and a random
orthogonal matrix is assumed. This is an upper bound only.

## 1. A change in the counting argument

Use the signing in [the directed construction, §1](NOTE_2026-12-14_DIRECTED_SHUFFLES.md#1-a-complete-signing)
with $K=512$, $g=2K+1$, **nine** sending splits, and $k\ge9$ receiving
splits. Keep $m=q+1$ for a prime $q\equiv1\bmod4$, $L=2^k m$,
$M=gL$, $N=2M$. All choices of shuffles use the same laws as there.
The construction and count of missing entries there use just that
$K$ is the number of equal outgoing pieces, $K\mid L$. In particular
the $K$ sender coordinates under a routed coordinate have disjoint
supports for different coordinates reaching a given receiver.
After the receiving splits each leaf partitions the eligible inputs
into sets of size $K2^k$. The zero count per row and column before
filling is $K2^k$, giving $o(1)$ error in scaled operator norm at
fixed $K,k$. This is the same complete-sign conclusion as (2) there.

Each pair of spins specifies a sending symbol $a_i$ and a receiving
symbol $b_i$, one zero and one a sign. Let $p$ be the fraction of
nonzero $a_i$ in a group and $\bar p$ the group average. As in
(3)–(5) there, write $R$ for the orthogonal map from senders to
receivers, $S(a,b)$ for the contribution of the independent internal
edge signs before the factor four, and

$$
 Z=\sum_{a,b}\exp\left(-\tau\|Ra-b\|^2+
               \frac{2\tau}{\sqrt{KL}}S(a,b)\right).
$$

Use natural logs. Reversing $b$ negates both main terms in the
score, so the resulting signing has
$$
 \frac{\Phi(A)}{N^{3/2}}\le
 \sqrt{\frac{2K}{2K+1}}\left(\frac12+\frac{\log Z}{2\tau M}\right)+o(1).
 \tag{2}
$$
For fixed $a,b$ the internal average costs at most
$\tau^2 p(1-p)/K+o(1)$ in the log per pair, averaged over groups.
This uses half the cut size up to $O(L^{3/2})$ edges and
$\log\cosh x\le x^2/2$, exactly as before.

Write $I_s(P)=I(X;\sqrt s X+G)$ for $X\sim P$ and an independent
standard normal $G$. Write $P_p$ for a symmetric ternary law
with mass $p$ off zero. Fix
$$
 s=5.78,\quad t=22.7,\quad \tau=22.8,\quad \epsilon=10^{-5}.
$$

Use the receiving estimate (7) of the linked proof with
$f(w)=c e^{-tw^2}+b'(e^{-t(w-1)^2}+e^{-t(w+1)^2})$,
$c+2b'=2.8$, $0<c,b'\le1$. That argument works for any fixed
positive parameters with the translated Gaussian bound in §2 below.
The alphabet of the arrivals is fixed and bounded by $\sqrt K$.
On a receiving group with prescribed arrival vector of symmetrized
law $P$ the estimate for the expectation of the product of $f$ is
$\exp(L(\epsilon+\eta-I_s(P)))$ for any $\eta>0$, first taking
$k$ sufficiently large and then $m$ sufficiently large. The proof
uses only the translated bound, $f\le3$, convexity of
$\log f(w)+tw^2$, and the second moment bound on the finite input
alphabet. In the compactness argument $s,t$ are fixed and positive.

**Keep the first generation.** In a group, let $(X,Y)$ be the
joint type of the signed pairs entering the first split. Classify
the pairs by the following four probabilities.

| Event | Mass | Number of ordered choices |
| --- | ---: | ---: |
| Both zero | $d$ | 1 |
| Exactly one nonzero | $z$ | 4 |
| Equal nonzero | $u$ | 2 |
| Opposite nonzero | $v$ | 2 |

Thus $p=u+v+z/2$. The two symmetrized child laws are $P(z,u)$
and $P(z,v)$, where $P(z,u)$ puts total masses $z,u$ equally at
the two signs of $1/\sqrt2,\sqrt2$ respectively, with the remainder
at zero. Put $H_2(p)=-p\log p-(1-p)\log(1-p)$ and
$$
 H_*=-\sum_{\theta\in\{d,z,u,v\}}\theta\log\theta+
                 (2z+u+v)\log2
$$
where the sum counts the four entries with multiplicity and
$0\log0=0$. This bounds $H(X,Y)$ from above by conditioning on
the four classes.

For a fixed sending vector the first type costs at least
$H_2(p)+p\log2-H_*/2$ per pair in negative log probability,
up to $o(1)$ by the signed orbit count. From the first generation
**onward** use the monotonicity of accumulated type cost plus
$I_s$ in (8) of the linked proof. This is just subadditivity of
entropy after a two-coordinate rotation with independent Gaussian
noise and data processing for the input dependence. Concavity of
$I_s$ in the input law handles the pool at each receiver.
Consequently the first generation contributes its full cost
plus $[I_s(P(z,u))+I_s(P(z,v))]/2$ to the lower bound on the
total cost per pair, averaged over groups. The number of sender
records is polynomial in $L$ at fixed depth. This retains extra
information when a sender steers its entire energy into one branch.

As in (10)–(12) of the linked proof, the final receiver permutations
give a factor $\binom{L}{pL}^{-1}c^{-pL}(b')^{-(1-p)L}$ after
summing the targets on the complementary support. This cancels
the binomial in $\binom{L}{pL}2^{pL}$ choices for $a$. The remaining
$p\log2$ cancels the corresponding first-generation cost above.
Weights may be chosen **after fixing the sending records** and
before the receiving shuffles and final permutations. In fact the
choice $c=\max(0.8,\min(1,2.8p))$ maximizes the log weight term
for each $p$.

The net saving per pair, before the internal signs, is bounded
below by the following expression.
$$
 D=H_2(p)-\tfrac12H_*+
    \tfrac12[I_s(P(z,u))+I_s(P(z,v))]+p\log c+(1-p)\log b'.
$$
The scalar estimate in §3 is
$$
 D\ge \frac{\tau^2}{K}p(1-p)-\frac1{8000}-\frac{p}{1000}.
 \tag{3}
$$

Set aside $(\tau-t)\|Ra-b\|^2\ge2(\tau-t)M(\bar p-1/2)^2$
by the reverse triangle inequality. Averaging (3), adding the
internal sign cost and optimizing over $\bar p$ gives

$$
 \frac{\log\mathbb E Z}{M}\le
 \epsilon+\eta+o(1)+\frac1{8000}+\frac1{2000}
                 +\frac{10^{-6}}{8(\tau-t)} .
 \tag{4}
$$

Choose a realization with $Z\le\mathbb E Z$, use (2), and let
$\eta\downarrow0$. For each fixed depth the orders have consecutive
ratios tending to one by the prime number theorem in the progression
$1\bmod4$. Restricting from the next order therefore gives (1) by
[CORE](../CORE.md), with the last rational comparison checked below.

## 2. The translated bound

For every $w\in\mathbb R$ and $a\ge0$ we need
$\mathbb E f(w+\sqrt a G)\le e^\epsilon(1+sa)^{-1/2}$.
Put $y=1+2ta$, $A_0=s/(2t)$. After multiplying by $\sqrt{1+sa}$
the left side is the weighted sum of three exponentials with
parameter $t/y$ times $\sqrt{A_0+(1-A_0)/y}$. Order the distances
to the three centers increasingly. They are at least $0,1/2,1$
and the worst assignment of weights is $1,1,4/5$ in that order.

For $y\le27/20$, if the nearest distance is at most $1/8$,
the two others are at least $7/8$. Their combined cost is below
$\epsilon$. Otherwise the bound with distances $1/8,1/2,1$
and weights all one is below one. The checker lower bounds the
positive exponentials by Taylor sums through degree 59.

For $y\ge27/20$ use $e^{-w}\le1/(1+w+w^2/2)$ for $w\ge0$.
With $F_j=y^2+jy+j^2/2$, $B=F_{t/4}F_t$, the required inequality
follows from
$$
 y B^2-[1-A_0+A_0y]\,[B+y^2(F_t+(4/5)F_{t/4})]^2\ge0.
$$
All ten coefficients in powers of $y-27/20$ are positive.

## 3. A finite certificate over the entire simplex

Run [the integer checker](../scripts/first_split_bound.py) with
Python assertions enabled. It verifies (3) by the following
subdivision. Write $z=2\min(p,1-p)y$, $u=(p-z/2)r$,
$v=(p-z/2)(1-r)$, $d=1-p-z/2$. It suffices to use the box
$0\le p,y\le1$, $0\le r\le1/2$ by symmetry. The initial subdivision
splits $p$ into 16 equal intervals so that each box is on one side
of $1/2$. Each mass is affine in each variable separately there.
The joint weights for interpolating its eight corners are the
products of the three linear interpolation weights.

Replace $I_s$ by the information in the bin of the noisy observation,
a lower bound by data processing. Cut points are all multiples of
$1/5$ from $-6$ to 6, with both infinite tails. The Gaussian
shifts are $0,\pm1.7,\pm3.4$. This information and $H_2(p)$
are concave in their respective probability vectors, hence at
least the interpolation of the corner values. The weight term
uses one fixed admissible $c$ per box, chosen at the midpoint in
$p$, and is affine there. To lower bound the difference in (3)
we subtract two interpolation errors from the minimum corner value.

* The quadratic cost has error bounded by
  $(\tau^2/K)(p_{\max}-p_{\min})^2/4$.
* For each of the four masses in $H_*$ with range $[l,h]$,
  the error in $-x\log x$ is at most $3(h-l)/8$ and, when
  $l>0$, also at most $(h-l)^2/(8l)$. The second bound follows
  from the second derivative and the variance bound for the
  interval. For the first, translating the interval to start
  at zero increases the Jensen gap since the derivative of the
  translated gap is $\mathbb E\log(x+t)-\log(\mathbb E x+t)\le0$.
  On $[0,h-l]$ the chord error is at most $(h-l)/e$.
  Sum the smaller available errors and divide by two.

If this lower bound is negative, bisect an axis and check both
halves. Axis selection only affects running time. Splits are exact
dyadic subdivisions and a box too small to split causes failure.
No interpolation assumption is made on the optimizer of the
weight term. All vertices used by the checker have probabilities
with denominators dividing $2^{45}$.

**Arithmetic.** Bound $\pi$ by the alternating Machin series and
the normalizing factor by integer square roots. Integrate the
even and odd Taylor bounds for $e^{-x^2/2}$ through degrees 210
and 211 in $x^2/2$. Round probabilities outward to multiples of
$2^{-58}$. The symmetric mixture uses the positive half of the
bins twice. For the conditional entropy given the input, use one
of each reflected pair of shifts. At positive arguments normalize
the negative logarithm by powers of two and use the series for
$2\operatorname{arctanh}$ through degree 37. At series argument
$a\le 1/3$ the remainder is at most $3a^{39}/39$. The grid cache
also uses $(x-y)/x\le\log(x/y)\le(x-y)/y$ for $0<y\le x$.
On probability intervals of at most 16 grid units, concavity
bounds the entropy term below by the smaller endpoint bound.
For the upper bound add 41 times the interval width to the
left endpoint value. Indeed the increment from $l$ to $l+h$
is at most $-h\log h$ by subadditivity, and
$\log(2^{58})<41$. The code rounds each estimate in the
required direction.

The finite calculation checks the scalar inequalities. The
limiting estimate for the receiving shuffle is an analytic input.
Neither part identifies a matching lower bound.
