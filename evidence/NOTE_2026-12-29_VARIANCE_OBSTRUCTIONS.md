# Why prescribing the missing second moments does not suffice

29 December 2026. Analytic counterexamples for review. Consider the
[Gaussian rounding theorem](NOTE_2026-12-29_ROUNDING_TILTED_MEANS.md#1-the-rounding-statement).
At fixed $b>0$ use edge amplitude $a=b/\sqrt n$ and center zero.
The error allowed by that theorem is $o(1)$ on one row or $o(n)$
on a complete board when $p=o(n)$. Could it stay this small for
**all fixed** $\lambda>0$ and $p=\lambda n$ if the new law must also
preserve all individual second moments? The answer is negative.

## 1. One free row and a general spin law

Take $n=3m+1$, leaving the $3m$ edges from the first vertex free.
Tie the other spins within each successive triple and make the
$m$ resulting signs independent fair, independent also of the
first spin and orientation. Use just this spin prior and no other
interactions. For a coefficient vector $y$ the log partition is
$\sum_G\log\cosh(\sum_{i\in G} y_i)$, with $G$ the triples.
Every signing costs at least $m\log\cosh a\to b^2/6$ by oddness
of the group size. Equality is attainable.

Instead use independent centered Gaussian triples with each
covariance equal to $a^2 R$, where $R$ has diagonal one and
off-diagonal $-3/8$. Its eigenvalues are $1/4,11/8,11/8$.
Each marginal distribution is exactly the prescribed Gaussian
and the joint density has full support. Yet
$$
 \mathbb E L(y)+\frac{D(Q\Vert\gamma)}{\lambda n}
 \le \frac{3ma^2}8-\frac{m}{2\lambda n}\log\det R
 \longrightarrow \frac{b^2}{8}-\frac{\log\det R}{6\lambda}.
$$
Use $\log\cosh t\le t^2/2$ and the Gaussian density formula
with $\operatorname{tr}R=3$. This is strictly below $b^2/6$
for $\lambda>-4\log(\det R)/b^2$. The tied prior is allowed in
the rounding theorem. It is not the original prior.

## 2. The actual complete game

Use $n=5k$ and put copies of the
[signed pentagon](../README.md#a-game-on-five-vertices), divided by
two, on $k$ diagonal blocks. Write $M$ for this board. It has
row squared norms one, operator norm $\sqrt5/2$ and
$\Phi(M)/n=2/5$. For the operator norm square the signed pentagon
to obtain $5I-\mathbf1\mathbf1^T$. The score follows from the
five-vertex calculation and using the same orientation in every
copy.

Uniformly permute the vertices and independently switch the
vertex signs, obtaining $M'$. Set
$$
              Y=b\sqrt{(1-\eta)(n-1)/n}\,M'+\sqrt\eta\,G ,
                     \quad 0<\eta<1 ,
$$
where the unordered edges of $G$ are independent centered normals
of variance $b^2/n$, with law $\gamma$. Then $Y$ has mean zero and
covariance $(b^2/n)I$ on the *whole edge space*. Indeed the switches
kill every distinct-edge product and the uniform permutation makes
each expected squared entry of $M'$ equal to $1/(n-1)$.

With $d=\binom n2$, by convexity of relative entropy or by including
the permutation and switches first,
$$
 D(\mathcal L(Y)\Vert\gamma)\le -\tfrac d2\log\eta.
$$
For fixed $M'$ the translated Gaussian cost has its trace and mean
terms summing to $d$, since $\sum_{i<j}M_{ij}^2=n/2$. The formula
follows by integrating the log density ratio. Let $L$ now be the
original symmetric spin log partition, including the uniform
orientation. By the coordinate second derivative bound,
$$
 \frac1{bn}\left(\mathbb E L(Y)+
                   \frac{D(\mathcal L(Y)\Vert\gamma)}{\lambda n}\right)
       \le \frac25+\frac{b\eta}4-\frac{\log\eta}{4b\lambda}.         \tag{1}
$$
On the other hand every signing gives at least
$\alpha_n-(\log 2)/b$ in these units. Taking $b=100$,
$\eta=10^{-4}$ and $\lambda=1$ makes (1) less than $0.426$
while the latter lower bound is eventually above $0.448$
by the [draft bound](NOTE_2026-12-29_CENTERED_PRICES.md).
Thus this second counterexample uses the indicated lower-bound
draft, and works even under an **identity covariance constraint**
in units of the original entry variance.
The law in this example has rare entries of constant size.
It does not have Gaussian one-coordinate marginals.

The two examples have different scopes. In particular we have
not ruled out a comparison for the actual complete game under
a vanishing largest entry constraint and the two moment conditions.
Nor does this rule out bounds on individual variance derivatives
under extra hypotheses at exact minimizers.
