# The minimum as a tensor comparison and the cost of two new vertices

15 December 2026. Proof draft. The results hold for the actual
minimization over complete signings, with both orientations in one
test. The calculation in §3 is a comparison between orders, with
a quantity depending on the smaller signing still to be estimated.

## 1. Putting the signing in the spectral point

Let $n\ge3$, $E=E(K_n)$, $d=|E|$. Use the binary code

$$
 C=\{(s+b_i+b_j)_{i<j}:s,b_1,\dots,b_n\in\mathbb F_2\}
 \subseteq\mathbb F_2^E .
$$

Its size is $2^n$, since the kernel consists exactly of the two
constant $b$ with $s=0$ (sum around a triangle first). We use
the [augmented cut code identity](NOTE_2026-09-02_CUT_CODE_SPHERICAL_LIMIT_AUDIT.md#4-exact-cut-code-and-spherical-formulations)
$m_n=d-2\rho(C)$, where $\rho$ is Hamming covering radius. The same
identity for a prescribed word $w$ gives
$\Phi(A_w)=d-2\,\mathrm{dist}(w,C)$ for $A_{w,e}=(-1)^{w_e}$.

The Gaussian cut formula in [Arithmetic tensor geometry](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex)
applies to $C$. It assigns identical prices to the abelian code tensor
of $C$ and of every coset. In fact coordinatewise bit permutations
already map these tensors to one another. The different distances
of the cosets to zero must enter elsewhere.

Use the conventions of the [paired-wire note](NOTE_2026-12-15_TENSOR_PRICES.md).
Give each edge $e$ a separate site and add two more sites $u_0,u_1$.
For integers $a>b\ge1$ put $q=a/b$ and
$V_{e,j}=E_{e u_j}(a)E_{e u_{1-j}}(b)$, for $j=0,1$. Define

$$
 L=\prod_{e\in E}(V_{e,0}\oplus V_{e,1}),\qquad
 D=\bigoplus_{c\in C}\prod_{e\in E}V_{e,c_e}.
$$

Unlike the ordinary tensor of the code, this direct sum records the
whole word at every site. Only $D$ uses the code constraint. The
following identities use natural logs. Put
$Z_A(\beta)=\mathbb E_x\cosh(\beta Q_A(x))$ with uniform $x$,
$\beta=\frac12\log q$, and $\mathcal P_n(\beta)=\min_A\log Z_A(\beta)$.

**Claim.** Over all spectral points on these $d+2$ sites,

$$
 \min_F\frac{F(D)}{F(L)}
   =\min_{w\in\mathbb F_2^E}\sum_{c\in C}
       \frac{q^{d-\mathrm{dist}(w,c)}}{(1+q)^d}
   =\frac{|C|}{(2\cosh\beta)^d}\exp(\mathcal P_n(\beta)).
 \tag{1}
$$

Indeed, write $p_{e,j}=F(V_{e,j})/(F(V_{e,0})+F(V_{e,1}))$.
Then $F(D)/F(L)=\sum_c\prod_e p_{e,c_e}$, the probability of
membership in $C$ under independent bits. For an arbitrary spectral
point, $F(E_{ij}(a))=a^{d_F(i,j)}$ with $0\le d_F(i,j)\le1$.
To see the power law, use multiplication of alphabet sizes and
compare $a^m$ with the adjacent powers of two by restriction.
Thus $1/(1+q)\le p_{e,j}\le q/(1+q)$. The membership probability is
affine separately in each $p_{e,0}$. Its minimum on this box occurs
at a corner. Every corner is realized by one flattening rank, by
putting $u_0,u_1$ on opposite sides and $e$ opposite $u_{w_e}$.
This proves the first equality. For the second use
$d-2\,\mathrm{dist}(w,c)=\sum_e(-1)^{w_e+c_e}$ and the uniform
parametrization of $C$ by $(s,b)$.

In particular if $q=2^{n+1}$, the single number
$z=(1+q)^d\min_F F(D)/F(L)$ gives
$m_n=2\lfloor\log_q z\rfloor-d$. Indeed
$q^{d-\rho(C)}\le z\le |C|q^{d-\rho(C)}$ and $|C|<q$.
The same tensors work for all signings. Multiaffinity is used
**after** summing over the code, so minimization does not choose
a different signing for each spin.

## 2. Exact asymptotic rate by elementary routing

Let $R_m$ be the least number of direct copies of $D^m$ needed
to obtain $L^m$ by local linear restrictions. Set
$\gamma=-\log(\min_F F(D)/F(L))$. For every $m\ge1$,

$$
 \gamma\le\frac1m\log R_m\le\gamma+
 \frac{2d\log q}{\sqrt m}+
 \frac{2d\log(m+1)+(d+2)\log 2}{m}.                               \tag{2}
$$

Here is a proof for any nonempty binary code, without assuming
linearity or a spectral comparison theorem. The lower bound follows
by the minimizing cut. For the upper bound expand $L^m$ and group by
the fractions $r_e$ of ones at the $d$ sites. Every word array of
this type gives the same tensor up to local permutations. The number
of copies is $\prod_e\binom{m}{mr_e}\le \exp(m\sum_e H_2(r_e))$,
where $H_2$ denotes binary entropy in nats. Likewise all sequences
of $m$ codewords with the same vector of column averages $w$ give
equal products within $D^m$.

One copy of this latter product can supply one copy of the former
at global label cost at most
$2^d q^{m\|r-w\|_1}$. At a site the two incident wire sizes have
equal product in both tensors. One wire is long enough, and the
other needs an alphabet ratio $q^{m|r_e-w_e|}$. Project the longer
one down. Supply the shortfall with a global label rounded up to
the next integer, restricted to this wire. This proves the bound
also for nonintegral $q$. Disjoint label blocks allow different maps.

Write $h=\log q$ and let
$\lambda\in[-h,h]^d$ minimize
$\log\sum_c e^{\lambda\cdot c}-\lambda\cdot r$.
Take $p_c\propto e^{\lambda\cdot c}$ and $v=\sum_c p_c c$.
The gradient is $v-r$,
so $\lambda\cdot(v-r)=-h\|r-v\|_1$ by optimality in the box.
Consequently

$$
\begin{aligned}
 \sum_e H_2(r_e)-H(p)+h\|r-v\|_1
 &=\sum_e (H_2(r_e)+\lambda_e r_e)-\log\sum_c e^{\lambda\cdot c}\\
 &\le \sum_e\log(1+e^{\lambda_e})-\log\sum_c e^{\lambda\cdot c}\\
 &\le \gamma .
\end{aligned}                                                        \tag{3}
$$

The first inequality is binary entropy duality. The second uses
membership probability with log odds $\lambda_e$ and the same box
argument. Sample $m$ independent words from $p$. By the variance
bound for a Bernoulli average, $\mathbb E\|w-v\|_1\le d/(2\sqrt m)$.
Thus some $w$ within $d/\sqrt m$ of $v$ in this norm has probability
at least $1/(2(m+1)^d)$. Each individual sequence giving that $w$
has probability
$\exp(-mH(p)+m\lambda\cdot(w-v))\le\exp(-mH(p)+hd\sqrt m)$.
Thus at least $\exp(mH(p)-hd\sqrt m)/(2(m+1)^d)$ copies are
available. This count depends on the number of sites, avoiding a
factor exponential in the size of the code.

Allocate enough direct copies of $D^m$ for each $r$ separately,
counting only the chosen type of $D^m$. The number for that $r$ is at
most the ceiling of the required count times the label cost divided
by the available count. Indeed identical direct copies of a product
share a single global label. By (3) and the triangle inequality, the
quantity inside the ceiling is at most
$2^{d+1}(m+1)^d\exp(m\gamma+2hd\sqrt m)$. This upper bound is at
least one, so doubling it absorbs the ceiling. There are at most
$(m+1)^d$ choices of $r$. This proves (2). Even if the order varies,
the log cost per copy differs from $\gamma$ by $o(n^{3/2}\log q)$
for $q\ge2$ and $m/n\to\infty$.

## 3. Two restored vertices

The [one-row calculation](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#42-full-row-replacement-and-the-cavity-normalizer)
gives the cost of a whole sign row. We now keep *two* rows and their
joining edge. The motivation was the two restored patterns in
[The free energy of the Ising random perceptron](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-free-energy-of-the-Ising-random-perceptron-September-24-2026/build/sections/introduction.tex).
No independent-pattern law is used. In particular the Haar hypothesis
of [the orthogonally invariant pressure theorem](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/All-temperature-pressure-for-orthogonally-invariant-Ising-spin-glasses-September-25-2026/build/invariant-sk.tex)
is absent here.

Fix a complete signing $B$ on $V$, with $|V|=k$. For $S\subseteq V$
and $\epsilon=\pm1$ define

$$
 G_\epsilon(S)=\min_{a\in\{\pm1\}^S}
   \mathbb E_x\cosh(\beta(Q_B(x)+\epsilon))\cosh(2\beta a\cdot x_S),
 \qquad
 M_\epsilon(S)=\min_a\max_x (|Q_B(x)+\epsilon|+2|a\cdot x_S|).
$$

On the empty set the sum is zero. For $A$ ranging over all complete
extensions of $B$ by two vertices,

$$
\begin{aligned}
 \min_A Z_A(\beta)
    &=\tfrac12\min_{S\subseteq V}\big(G_+(S)+G_-(V\setminus S)\big),\\
 \min_A\Phi(A)
    &=\min_{S\subseteq V}\max\{M_+(S),M_-(V\setminus S)\}.
\end{aligned}                                                        \tag{4}
$$

Minimizing over $B$ therefore gives the exact order-$k+2$ minima.
Switch one restored vertex if necessary to make the joining edge
positive. For the two rows $a,b$ let $S=\{i:a_i=b_i\}$. If the
new spins agree the new energy is $Q_B+1\pm2a\cdot x_S$, and if
they disagree it is $Q_B-1\pm2a\cdot x_{V\setminus S}$. Average
or maximize over the two signs in each branch. The signs of $a$
on the two supports are independent choices and every split is
possible. This proves (4). At a global pressure minimum **every**
deleted pair gives an optimal split and two separate minimizers
on the indicated supports. For the maximum version the inactive
branch can have slack.

There is a second exact consequence for arbitrary $B$. For any
nonnegative weight $W(x)$ independent of the new signs set
$g(S)=\min_a\mathbb E W(x)\cosh(2\beta a\cdot x_S)$. Then
$g(S)/\cosh(2\beta)^{|S|}$ is nonincreasing under inclusion by
averaging the added signs. Write $Z=Z_B(\beta)$ and take
$W=\cosh(\beta Q_B)$. Write $Z_1,Z_2$ for the minimum partition
functions after adding one and two vertices respectively to $B$.
With the joining edge temporarily omitted write $Z_2^0$ for the
minimum. Then

$$
 Z_1\le Z_2^0=\min_{S}\frac{g(S)+g(V\setminus S)}2
 \le e^\beta Z_2 .                                                  \tag{5}
$$

Indeed, in the absence of the joining edge, the integrand after
averaging both new spins is $W\cosh(\beta a\cdot x)\cosh(\beta b\cdot x)$.
Dropping either hyperbolic cosine lowers the integral. Restoring
the edge changes the integrand by a factor between $e^{-\beta}$
and $e^\beta$.

The tempting bound $Z_2^0\ge Z_1^2/Z$ fails even on a complete
two-vertex base. Here $W$ is constant, $Z_1/Z=\cosh^2\beta$, and
$g(S)/Z=\cosh(2\beta)^{|S|}$. The split into singletons gives
$Z_2^0/Z=\cosh(2\beta)=\cosh^4\beta-\sinh^4\beta$. The two rows
can make their large fields occur on different spins.
