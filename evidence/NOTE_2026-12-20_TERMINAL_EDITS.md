# The cost of choosing overlapping repairs after a deletion

20 December 2026. Analytic draft. The comparison below combines
[completion costs](NOTE_2026-12-15_COMPLETION_COSTS.md) with
[coordinated edits](NOTE_2026-12-17_COORDINATED_EDITS.md).
We keep a reference distribution on edits. The reference may read
**all deleted signs**. The designer then chooses new probabilities
after reading the survivor too. The bound uses one spin law for
all edits and admits a closed formula with no preimage count.

The idea is to keep a second observation after a perturbation and
to compare the *joint* entropy before estimating the cost. See the
[December 19 paper on the Riemann hypothesis for elliptic curves, §3.6](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L23420-L23464)
and its [residual indices](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L23744-L23752).
Here the residual information consists of the deleted signs and the
unselected proposals. The entropy below is ordinary Shannon entropy.
No arithmetic theorem from the paper enters the proof.

## 1. A terminal observation

Use the raw temperatures $T,S>0$, spin pressure $W_A$, signing
pressure $V_n$ and signing law $P_n$ of (1)–(3) of the completion
costs note. In particular $W_A=T\log\mathbb E_{s,x}e^{sQ_A(x)/T}$
on fair signs, $V_n=-S\log\mathbb E_{A\sim U_n}e^{-W_A/S}$,
and $P_n(A)=U_n(A)e^{(V_n-W_A)/S}$. Fix a deletion of $t$ vertices
and write $A=(B,a)$, with $B$ the survivor of order $k=n-t$ and
$a$ all missing signs. Under $U_n$ these are independent with laws
$U_k,U_a$. Write $\Delta=V_n-V_k$.

For each $a$, choose any probability $\pi_a$ on edits $I$ acting
by permutations $B\mapsto D_I(B,a)$ of survivor signings. Choose a
conditional probability $g(a\mid D)$, called the decoder. Make these
choices before drawing $A\sim P_n$. Then
$$
 \mathbb E_{P_n}\mathbb E_{I\sim\pi_a}
    \exp((W_A-W_{D_I}-\Delta)/S)
    \frac{g(a\mid D_I)}{U_a(a)}=1.                                  \tag{1}
$$
Indeed $W_A$ cancels against its term in $P_n$. At fixed $a,I$
the survivor remains uniform under a permutation, and summing
$g$ over $a$ leaves the integral of $P_k$.

Consequently except with probability at most $e^{-u}$,
**every** choice of edit law $\omega$ supported on the reference
support, including a choice using the entire $A$, satisfies
$$
 \Delta+Su\ \ge\
 \mathbb E_{\omega}\left[W_A-W_{D_I}
     +S\log\frac{g(a\mid D_I)}{U_a(a)}\right]
           -S D(\omega\Vert\pi_a).                                 \tag{2}
$$
Use Markov's inequality in (1), then Jensen under $\omega$ after
changing the weights. Take $\log 0=-\infty$. For one prescribed
reference and decoder per deletion, take $u=\log\binom nt+5\log n$
to have (2) simultaneously for all $1\le t\le n/2$ and all
deletions with failure probability at most $n^{-4}$. For a list
of $M_t$ choices per deletion add $\log M_t$ to $u$.

For an expected inequality at a fixed deletion one can take
$u=0$ by Jensen. Given any fixed rule for selecting $\omega$
from $A$, use the actual conditional law of $a$ given $D_I$
under this rule for $g$. Then the average logarithmic term is
$I(a;D_I)+D(P_a\Vert U_a)$, where $P_a$ is the marginal under $P_n$.
At $t=1$ the latter divergence is zero by vertex switches.
This gives a credit for preserving information about $a$.

Taking $g=U_a$ always removes the decoder term. For the identity
edit take $g(a\mid B)=P_n(a\mid B)$. Then
$W_A-W_B+S\log(g/U_a)=C_t(B)$ pointwise, recovering (8) of the
completion costs note on the deletion side. In particular the
two choices of decoder give different unedited tests.

## 2. Steering a random collection of disjoint edits

Let $\mathcal P$ be a list of singletons and unordered pairs of
survivor edges. An edit reverses the signs on a disjoint union
of groups $P\in\mathcal P$, so each fixed edit is a permutation.
For $v\ge0$ with $\sum_{P\ni e}v_P\le1/4$ on every edge $e$,
let $\pi_v$ be the [probability](NOTE_2026-12-17_COORDINATED_EDITS.md#2-rounding-by-a-generating-polynomial)
with generating function
$$
 \mathbb E_{\pi_v}\prod_{P\in I}z_P
 =\sum_{J\ {\rm disjoint}}\prod_{P\in J}v_P(z_P-1) .
$$
Thus $P$ is present with probability $v_P$. Fix $\kappa>1$ and put
$\Lambda=\kappa/(\kappa-1)$. Take any caps $b_P>0$ satisfying
$$
                  \sum_{P\ni e} b_P\le1/(4\kappa).
$$
For $0<r_P\le b_P$, $0\le z_P\le b_P$, let
$d(x,y)=x\log(x/y)-x+y$ with $0\log0=0$. Then
$$
  D(\pi_z\Vert\pi_r)
    \le\sum_P\left[d(z_P,r_P)
             +d(\kappa b_P-z_P,\kappa b_P-r_P)\right]
    \le \Lambda\sum_P d(z_P,r_P).                                  \tag{3}
$$
This estimate allows arbitrarily many overlaps.

**Proof.** Draw $J$ from $\pi_{\kappa b}$. Of the groups in $J$
retain each independently with probability $z_P/(\kappa b_P)$ or
$r_P/(\kappa b_P)$ respectively. Substituting into the generating
function gives exactly the two desired laws on the retained groups.
Before forgetting $J$, relative entropy is the sum of the binary
relative entropies times the inclusion probabilities $\kappa b_P$,
giving the middle expression of (3). Forgetting $J$ can only
decrease it by the chain rule. For the second inequality, at
$0<x\le b_P$ the second derivative of the middle summand as a
function of $x=z_P$ is
$$
 \frac1x+\frac1{\kappa b_P-x}\le\frac{\Lambda}x.
$$
Both sides have value and derivative zero at $r_P$, so integrate
twice and use continuity at zero.

In particular if $z_P\le C r_P$ for a fixed $C$, the cost is
$O_{\kappa,C}(\sum_P r_P)$. This bound uses only the expected number of
proposals in the reference draw. For instance spreading reference mass $m=n/\log^2 n$
over the $\binom{n-1}2$ singletons at equal weights and choosing
weights between zero and twice these references costs $O(m)$
nats. The preimage count for all deterministic lists of length
$m$ costs $\Theta(m\log n)$. These are different controls on
the designer. A randomized diffuse edit need not give the gain
of its best deterministic realization.

## 3. One spin law for adaptive repairs

In (2) take $\pi_a=\pi_r$ with $r,b,\mathcal P$ allowed to
depend on $a$, and $g=U_a$. The groups reverse ordinary signs
of magnitude one throughout. Set $\sigma=\Lambda S/T$.
Let $\mu_B$ be the spin law on $B$ and for any signed survivor
spin state $(s,x)$ put
$$
 Y_e=s B_e x_j x_l\quad (e=jl),\quad
 q_P=\exp\left(-\frac2T\sum_{e\in P}Y_e\right)-1,\qquad
 w_P(\nu)=-\mathbb E_\nu q_P.
$$
Write
$$
 \begin{aligned}
 \psi_P(w)&=\max_{0\le z\le b_P}\{zw-\sigma d(z,r_P)\},\\
 z_P(w)&=\min(b_P,r_P e^{w/\sigma}).
 \end{aligned}
$$
The maximum occurs at $z_P(w)$ and equals
$\sigma r_P(e^{w/\sigma}-1)$ when the cap is inactive.
On the same event as in (2) we have
$$
 \boxed{\displaystyle
 \Delta+Su\ \ge\
 W_A-W_B + T\min_\nu\left\{D(\nu\Vert\mu_B)
                         +\sum_P\psi_P(w_P(\nu))\right\}.}            \tag{4}
$$
In particular on the right one may optimize every group
simultaneously. A negative $w$ can cost up to $\sigma r_P$ when
the designer declines the proposal. To include no edits at no
cost, also use the identity reference at cost $S\log 2$ in $Su$.

**Proof.** For any weights $z$ in the box of caps,
[Jensen and the pair generating inequality](NOTE_2026-12-17_COORDINATED_EDITS.md#2-rounding-by-a-generating-polynomial)
give
$$
 \mathbb E_{\pi_z} W_{D_I}-W_B
 \le T\log \mathbb E_{\mu_B}\prod_P (1+z_P q_P)
 \le T\log \mathbb E_{\mu_B}\exp\left(\sum_P z_P q_P\right).
$$
Insert this and (3) into (2), then optimize $z$. The logarithmic
moment formula gives the maximum over $z$ of the minimum over
$\nu$ of
$$
  D(\nu\Vert\mu_B)+\sum_P(z_Pw_P(\nu)-\sigma d(z_P,r_P)).
$$
The sets are compact convex, and the expression is continuous,
convex in $\nu$ and concave in $z$. Equivalently, a maximizing
$z$ has all entries positive by the infinite derivative from
the entropy term at zero. The derivative of the inner minimum
at $z$ is the partial derivative with the optimizing tilted law
held fixed, by differentiating the finite log sum. The same $z$
then maximizes at this law, proving the interchange and (4).

The entropy price can be sharpened to the middle term of (3).
In particular one may use $\pi_b$ itself for the first draw if
$r_P<b_P$. Then $\psi_P(w)$ can be replaced by
$$
             \frac{S}{T}b_P
      \log\left(1+\frac{r_P}{b_P}(e^{Tw/S}-1)\right)                 \tag{5}
$$
for *any* caps of load at most $1/4$. Indeed use binary relative
entropy for thinning $J\sim\pi_b$, and optimize in $z_P/b_P$.
This is the exact conjugate of binary relative entropy. Both
endpoints now have infinite inward derivative in the maximization.

## 4. A computable credit for the missing row

For one deletion the decoder can recover a positive fraction of
the deletion scale using just the fourth spectral moment. Take
$m=n-1$ and
$$
 X=X(A)=\mathrm{tr}(A^4)/n^3,\qquad
 \delta=(2-5/n+3/n^2)-X .
$$
Here $2-5/n+3/n^2$ is the expectation under fair signs. For each
$i$ write $A=(B_i,a_i)$ with $a_i$ the deleted row.
Allow a different list $\mathcal P$ and different reference
weights at each vertex depending on its row. Suppose the caps
satisfy the load condition of (5) and, for a fixed $L$,
$$
                \max_e\sum_{P\ni e}b_P\le L/n .
$$
This permits total proposal mass of order $n$. Write $F_i$ for
the minimum in (4) with the sharper price (5). For each fixed
$0\le\lambda<1/2$, except on a set of $P_n$ probability at most
$n^{-4}$, whenever $X\le2$ we have
$$
 \boxed{\displaystyle
 V_n-V_{n-1}\ \ge\
 \frac1n\sum_i(W_A-W_{B_i}+T F_i)
 + S n\left(\lambda\delta
   -\frac{\lambda^2}{1-2\lambda}(X-1)\right)
 -O_{\lambda,L}(S\sqrt n).}                                        \tag{6}
$$
In particular for $1\le X<2$ the limiting expression in the
parentheses, maximized in $\lambda$ with $\delta$ replaced by
$2-X$, is
$$
             \frac14\left(\sqrt{3-X}-\sqrt{X-1}\right)^2 .
$$
For $X=1$ take the supremum. To choose $\lambda$ after seeing
$A$ one may first fix a finite list and add $S$ times its log
size to the error. At any fixed fourth moment deficit one
sufficiently small positive $\lambda$ already gives a credit
of order $\sqrt n$ when $S\asymp n^{-1/2}$.

### A one-sided moment bound

For a survivor signing $D$ set $M=D^2/n$, $h=(n-2)/n$,
$R(D)=\|M-hI\|_F^2$ and $q(D,y)=y^T(M-hI)y$.
Under independent fair signs $y$,
$$
       \log\mathbb E e^{-\lambda q(D,y)}
               \le \frac{\lambda^2}{1-2\lambda}R(D).                \tag{7}
$$
This needs no bound on the largest eigenvalue. For a trial law
with relative entropy $d$ from uniform, write
$y_j=p_j+e_j$ with $p_j$ the conditional mean given earlier signs.
As in [the temperature comparison](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#2-a-dimension-independent-temperature-range),
$\mathbb E\|p\|^2\le 2d$, and the $e_j$ are orthogonal with
second moments at most one. Put $N=M-hI$. Since $M$ is positive
semidefinite and $h\le1$, $p^TNp\ge-\|p\|^2$. The expectation of
$e^TNe$ vanishes. Only the strictly lower triangle of $N$ matters
in $\mathbb E p^TNe$. Its product with $e$ has expected squared
norm at most $R(D)/2$, so
$$
              -\mathbb E q(D,y)\le 2d+2\sqrt{dR(D)} .
$$
In the Gibbs formula for (7), maximize
$-(1-2\lambda)d+2\lambda\sqrt{dR(D)}$ over $d\ge0$.

### Effect of the edits

Use the decoder $g(y\mid D)$ proportional to
$U_a(y)\exp(-\lambda q(D,y))$. With $\mathcal E$ denoting the
average over $i$ followed by expectation over the chosen
$\pi_{z^{(i)}}$ at fixed $A$, let $B=B_i$, $a=a_i$, $D$ be the
edited survivor and $E=D-B$.
The weights $z^{(i)}$ are arbitrary in their boxes. Put
$u_j=\sum_l|E_{jl}|$. Since included groups are disjoint, $u_j$
is at most four times the number of selected groups touching
vertex $j$. The latter count has expectation at most $L$.
Each pair of different groups is included with probability at
most the product of their weights, by the generating function.
Thus $\mathcal E\sum_j u_j^2=O_L(n)$.

It follows that
$$
       \mathcal E\|Ea\|^2=O_L(n),\qquad
       \mathcal E\|D^2/n-B^2/n\|_F^2=O_L(1).
$$
For the second estimate use $D^2-B^2=ED+BE$, whose two terms
each have squared Frobenius norm at most $m\sum_j u_j^2$ by
the unit entries and transposition. Now
$$
 \begin{aligned}
 \mathcal E\|Ba\|^2 &=n^2 X-m^2,\\
 \mathcal E q(B,a)&=-n\delta,\\
 \mathcal E R(B)&=n(X-1)+O(1).
 \end{aligned}
$$
Indeed $Ba$ is the off-diagonal part of column $i$ of $A^2$,
and $\mathrm{tr}(A^4)=\mathrm{tr}(B^4)+4\|Ba\|^2+2m^2$.
The last bound uses $X\le2$. Cauchy–Schwarz in the two squared
norms therefore shows that replacing $B$ by $D$ in the last
two lines incurs error $O_L(\sqrt n)$ each. Apply (7) to the
decoder in (2), and for each $i$ choose the maximizing $z$
in the minimax argument for (4)–(5), ignoring the decoder
when selecting the probabilities. Averaging proves (6).
The simultaneous probability bound uses $u=5\log n$.
