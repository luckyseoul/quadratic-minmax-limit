# Boolean saturation for all Paley orders, with an effective rate

**Status.** Analytic proof, independent review pending. The original MO
limit is OPEN. Theorem 1 establishes the
cube/sphere assertion E(2) in [solution.md](../solution.md) for every
admissible prime power. Optimality E(1) remains open.

Let $q=p^e\equiv1\pmod4$ be a prime power and $n=q+1$. Write $C$
for the symmetric Paley conference matrix on $\mathbf F_q\cup\{\infty\}$,
with finite block $B_{uv}=\chi(u-v)$ and border ones. Here $\chi$
is the quadratic character extended by zero. Put
$$
 Q_A(x)=x^TAx/2,\qquad \Phi(A)=\max_{x\in\{\pm1\}^n}|Q_A(x)|,
 \qquad \rho(C)=\frac{2\Phi(C)}{(q+1)\sqrt q}.
$$
The character autocorrelation proof in [CORE §6](../CORE.md) works over
any odd finite field since the same factorization counts $q-1$ pairs.
Thus $C^2=qI$, which gives $\rho\le1$.

**Prior work and scope.** This uses the [additive Fourier identity](NOTE_2026-09-12_paley_fourier_identity.md)
and the [October character decomposition](NOTE_2026-10-11_MAX_PLUS_FRAME_IDENTITY_ALL_P.md).
The [interval argument](E2_RHO_INT_ASYMPTOTICS.md) gives a limsup.
[Theorem S on the consultation branch](https://github.com/luckyseoul/quadratic-minmax-limit/blob/706377205b83e71f070016634b044211ea6aa4d6/evidence/NOTE_2026-11-13_PALEY_PHASE_MODEL.md)
already argues qualitative convergence for primes via joint phase
equidistribution, subject to citation review. Sections 3 and 8 there
leave small characteristic and an effective rate untreated. Both are
covered here by a different construction. No step uses Theorem S.
Section 3 below also proves the signed covariance conjecture in the October
note for every energy level.

## 1. An effective bound

**Theorem 1.** For any integer $d\ge1$, set $M=32^d$. If
$$
 q>M^2,\qquad q2^{-M}>M(\sqrt q+1),
 \tag{1}
$$
then
$$
 0\le1-\rho(C)\le \frac{1+4q(4/5)^d}{q+1}.
 \tag{2}
$$
Consequently, uniformly in the characteristic,
$$
 1-\rho(C)=O\big((\log q)^{-\log_{32}(5/4)}\big)
          =O\big((\log q)^{-1/16}\big).
$$
The threshold in (1) is very large. The bound is asymptotic.

The idea is to multiply independent translates of a square wave. Most
of the resulting Fourier weight is on integer vectors with a strict
majority of coordinates equal to $1$ or $-1$. Even after reduction
modulo $p$, two such vectors on the same projective line can differ
only by sign. This lets us put the heavy frequencies in one quadratic
class simultaneously.

### 1.1 Concentration on compatible frequencies

Use $w(t)=\operatorname{sgn}(\cos 2\pi t)$ on the unit circle, choosing
either sign at its two zeros. Its squared Fourier coefficients are
$$
 P(m)=|\widehat w(m)|^2=
 \begin{cases}
 4/(\pi^2 m^2)&m\text{ odd},\\
 0&m\text{ even}.
 \end{cases}
$$
This follows by integrating the two constant pieces. Parseval gives
$\sum_m P(m)=1$. For $h\in\mathbf Z^d$ let $W(h)=\prod_iP(h_i)$.
Retain the set $H$ where $W(h)\ge 32^{-d}$ and strictly more than
$d/2$ coordinates have absolute value one. Then
$$
 |H|\le 32^d,\qquad \sum_{h\notin H} W(h)\le 2(4/5)^d. \tag{3}
$$
Indeed, under the product law the count $X$ of unit coordinates is
binomial with parameter $b=8/\pi^2>4/5$. The probability of
$X\le d/2$ is at most
$\mathbb E 2^{d-2X}=(b/2+2(1-b))^d\le(4/5)^d$.
For the other tail,
$$
 \sum_{W(h)<32^{-d}}W(h)
 \le \left(32^{-1/4}\sum_m P(m)^{3/4}\right)^d
 < (4/5)^d .
$$
Here
$$
 \sum_m P(m)^{3/4}
 \le 2(2/\pi)^{3/2}(1+3^{-3/2}+3^{-1/2})
 <15/8<(4/5)32^{1/4}.
$$
The integral of $(2x+1)^{-3/2}$ from 1 to infinity bounds the
sum after the first two positive odd terms.

Each $h\in H$ defines a nonzero linear form $L_h(a)=\sum_i h_i a_i$
on $\mathbf F_q^d$ by reduction in the prime field. If $L_h=cL_k$
for $h,k\in H$, the two strict majorities intersect, so at a common
unit coordinate $c=\pm1$. Since $\chi(-1)=1$, proportional forms
impose identical quadratic-character requirements. This argument works
also when $p$ is fixed and $e\to\infty$.

### 1.2 Simultaneous choice of quadratic class

Choose one representative per projective class of the forms. For
either prescribed $s\in\{\pm1\}$, there exists $a\in\mathbf F_q^d$
with $\chi(L_h(a))=s$ for all $h\in H$.

To see this, write the representatives as $L_1,\dots,L_r$, $r\le M$.
The empty case is immediate. Choose $v$ with every $L_i(v)\ne0$
by avoiding at most $r$ hyperplanes. Choose $u$ so that the values
$b_i=-L_i(u)/L_i(v)$ are distinct. Each pair forbids a single proper
hyperplane of choices of $u$ by nonproportionality. Both choices exist
by (1), since a hyperplane has relative size $1/q$.

On the line $a=u+tv$ the conditions become
$\chi(t-b_i)=s_i:=s\chi(L_i(v))$. The number of solutions is at least
$$
 2^{-r}\sum_{t\in\mathbf F_q}\prod_i(1+s_i\chi(t-b_i))-r
 \ \ge\ q2^{-r}-r\sqrt q-r>0. \tag{4}
$$
The subtraction discards the $r$ roots, where a product need not be an
indicator. Each nonempty subset of size $j$ in the expansion contributes
a character sum of absolute value at most $(j-1)\sqrt q$ by the
multiplicative Weil bound (Lidl and Niederreiter, *Finite Fields*,
Theorem 5.41, also [stated here, Theorem 5](https://page.mi.fu-berlin.de/szabo/PDF/SubgraphsPNG.pdf#page=35)).
The polynomial is monic with $j$ distinct simple roots and the character
has order two. No extension-degree restriction is needed.

### 1.3 From phase averaging to a Boolean vector

Fix a nontrivial additive character $\psi(t)=\exp(2\pi i\ell(t))$,
where $\ell$ maps additively to $\mathbf R/\mathbf Z$. On the
character $t\mapsto\psi(bt)$, the eigenvalue of $B$ is
$\lambda_b=\chi(b)G$ for $b\ne0$, and $\lambda_0=0$.
Indeed substitute $z=u-v$ in the convolution and rescale. Here
$G=\sum_z\chi(z)\psi(z)$ is real since $\chi(-1)=1$, and
$G^2=q$ since $B^2=qI-J$ on the finite block, with $J$ all ones.
Take $s=G/\sqrt q$ in (4), so every retained frequency has
eigenvalue $+\sqrt q$.

For independent uniform circle phases $\theta_i$ use the Boolean vector
$$
 f_\theta(t)=\prod_{i=1}^d w(\theta_i+\ell(a_i t)).
$$
Parseval in the **phase variables** gives exactly
$$
 \mathbb E_\theta f_\theta^TBf_\theta
   = q\sum_{h\in\mathbf Z^d} W(h)\lambda_{L_h(a)}
   \ \ge\ q\sqrt q\left(1-4(4/5)^d\right). \tag{5}
$$
In detail, the coefficient at $h$ of $f_\theta(t)$ as a function of
$\theta$ is $\prod_i\widehat w(h_i)\,\psi(L_h(a)t)$. Taking the
inner product for two sites and summing against $B$ yields (5).
Distinct integer indices remain orthogonal in phase space even if their
field frequencies coincide. The series of weights is summable. In the
lower bound we charge all discarded weight from (3) at $-\sqrt q$.

Some phase attains at least the mean. Choose the border sign to make
the border contribution nonnegative and divide by $(q+1)\sqrt q$.
This proves (2). For large $q$ take
$d=\lfloor\log_{32}((\log_2 q)/4)\rfloor$. Then
$q2^{-M}\ge q^{3/4}$, so (1) holds eventually, and
$(5/4)^{16}>32$ gives the stated exponent. The opposite choice of
quadratic class gives the negative edge as well. QED.

## 2. Consequences for the limit problem

* For the prime case, the [November deficit identity](NOTE_2026-11-11_CONFERENCE_PARITY_CEILING.md#6-what-this-does-and-does-not-do)
  now has Boolean witnesses with
  $M_N(f)+(\sum f-x_\infty\sqrt q)^2/2=O(q^2(\log q)^{-1/16})$
  for every sufficiently large admissible prime. Thus the proposed
  fixed positive leakage floor fails on **every** unbounded prime
  subsequence, including those away from quartic resonance.
* Theorem E(2) in [solution.md](../solution.md) holds with
  $\rho_*=1$. Consequently $\Phi(C)/(q+1)^{3/2}\to 1/2$.
  This constrains the Paley construction. It gives no lower bound
  for the minimum over all signings. Even exact saturation at the
  ratio-dense square orders was already known in [CORE §8](../CORE.md).
* [The companion proof](NOTE_2026-12-12_ABELIAN_FOURIER_BOUND.md)
  gives qualitative saturation beyond finite fields and a necessary
  condition on arbitrary signings that beat the constant by a fixed amount.

## 3. Exact second moments on every Paley level

**Theorem 2.** Put $N=\binom n2$. For any attained value $t$ of $Q_C$,
let $x$ be uniform on that level, with or without quotienting by
antipodes. Then
$$
 \mathbb E[xx^T\mid Q_C=t]=I+(t/N)C. \tag{6}
$$
Both signs of $t$ occur equally often. On the union $|Q_C|=u>0$ this gives
$$
 \mathbb E xx^T=I,\qquad
 \mathbb E[\operatorname{sgn}(Q_C)xx^T]=(u/N)C. \tag{7}
$$

**Proof.** Use the signed projective action already used at square
orders in [Proposition 15.750](../solution.md). Represent the projective
points by $v_z=(z,1)^T$ and $v_\infty=(1,0)^T$. Then
$C_{ij}=\chi(\det(v_i,v_j))$. For $g\in\mathrm{GL}_2(\mathbf F_q)$
write $gv_i=c_i v_{\pi(i)}$. The signed permutation
$(Tx)_{\pi(i)}=\chi(c_i)x_i$ satisfies
$$
 C_{\pi(i)\pi(j)}(Tx)_{\pi(i)}(Tx)_{\pi(j)}
 =\chi(\det g) C_{ij} x_i x_j .
$$
Determinant-one maps act transitively on ordered distinct pairs of
projective points. Indeed the two source representatives form a basis,
and one target representative can be rescaled to set the determinant
to one. Such maps preserve the level, so the expected signed edge
$C_{ij}x_ix_j$ is the same on all $N$ edges. Summing gives $t$, proving
(6). A diagonal map with nonsquare determinant interchanges opposite
levels. This proves (7). QED.

**Consequences.** With $F=\Phi(C)$, equation (7) at $u=F$ proves the
[October §5 identities](NOTE_2026-10-11_MAX_PLUS_FRAME_IDENTITY_ALL_P.md#5-prime-orders-the-signed-tight-covariance-computed-not-proved)
previously checked at five primes. The square-order positive maximizing
case of (6) recovers the earlier $I+C/\sqrt q$.

* For every signing $A$ differing from $C$ on $k$ edges,
  $\Phi(A)\ge F|1-2k/N|$ by averaging $Q_A$ in (6) at $t=F$.
  This holds after any switching and relabeling. In particular an
  improvement by a fixed fraction of $F$ requires a positive fraction
  of all edges to change.
* For any added sign row $a$, the [one-row formula](NOTE_2026-10-11_FRAME_OBSTRUCTION_SINGLE_ROW_EXTENSION.md)
  and (6) on the better of the two tight levels give
  $$
   \Phi(C+a)\ge F+\sqrt{n+(2F/N)|Q_C(a)|}.
  $$
  Indeed the second moment of $a^Tx$ on level $t$ is
  $n+(2t/N)Q_C(a)$. This controls every extension of this particular
  source. An optimal signing of order $n+1$ may have no Paley deletion.
