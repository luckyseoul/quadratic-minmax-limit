# What does it buy to see some of the flips?

16 December 2026. Analytic draft for independent review.

On [the stored boards](deletion_game_20261215/README.md#how-much-hindsight-buys)
a vertex selected **after** all the noise frequently saves much
more than a vertex fixed in advance. Here we interpolate between
those two games without changing the law of the final board.

**Result.** At a fixed flip rate $0\lt q\lt1/2$, start at an exact
minimizer of the expected maximum. Reveal a first independent round
of reversals with probability $a$ on each edge, and only then choose
a vertex to delete. A second round completes the noise. If $a=O_q(1/n)$,
the extra expected saving over the best fixed deletion is at most
$O_q(\log n)$. There may already be order $n$ reversals at the time
of the choice. In fact even $a=O_q(1/\log^6 n)$ costs at most the
[allowance in the convergence comparison](../GOAL.md). This permits
a stronger player in a sufficient comparison, as specified in §4.
Section 7 also allows this player to edit surviving edges. For
example, at $a=1/n$ one may choose up to $O_q(n/\log^3 n)$ edits
after seeing the first reversals, provided one leaves the reversed
edges alone. There is no such restriction if only the locations
assigned fair signs are disclosed.

## 1. The two games

For a signing $A$ of order $n\ge4$ write
$$
 \Phi(A)=\max_{s,x_i=\pm1} s\sum_{i\lt j} A_{ij}x_i x_j,\qquad
 P_q(A)=\mathbb E\Phi(B_q(A)),\qquad M_q(n)=\min_A P_q(A).
$$
The board $B_q(A)$ has each edge independently reversed at rate
$q$. In evaluations on different templates couple by the same flips.
For a nonempty set $T$ of $t\le n/2$ vertices, write $A^{-T}$ for
the survivor and
$$
 d_T(A)=\Phi(A)-\Phi(A^{-T}),\qquad
 H_{T,q}(A)=P_q(A)-P_q(A^{-T})=\mathbb E d_T(B_q(A)).
$$
By restriction and the triangle inequality $0\le d_T\le tn$.
A sign reversal changes $d_T$ by at most four.

Choose a nonempty collection $\mathcal T$ of such $t$-sets, of
cardinality $L$. For $0\le a\le q\lt1/2$ define
$$
 b=\frac{q-a}{1-2a},\quad C=B_a(A),\qquad
 V(a)=\mathbb E_C\max_{T\in\mathcal T}H_{T,b}(C).                    \tag{1}
$$
The second round has rate $b$, with fresh independent signs, so
$a+b-2ab=q$. The player sees $C$ when choosing $T$. The case
$a=0$ is a fixed deletion, $a=q$ is full hindsight. The value
is nondecreasing since a later choice can ignore extra information.
More explicitly, split the later first round into the earlier one
and another independent round by the same rule. A player observing
only the later board can sample the earlier one from its conditional
law without affecting the fresh continuation.

## 2. The part of the variance seen by individual edges

Fix $A,T$ and $0\lt p\lt1/2$. Put $B=B_p(A)$, $D=d_T(B)$,
$h=\mathbb E D$, $\rho=1-2p$ and let $X_e$ indicate a reversal.
With $A^e$ the template reversed at $e$,
$$
 \Delta_e h=H_{T,p}(A^e)-H_{T,p}(A)
   =\frac{\rho}{p(1-p)}\operatorname{Cov}(D,X_e)
   =p^{\,\rm surv}_e-p^{\,\rm full}_e .                             \tag{2}
$$
The prices in (2) are the [single savings](NOTE_2026-12-16_RARE_EDGES.md#5-one-list-of-prices-for-all-edits-fixed-before-the-noise)
$P_p(U)-P_p(U^e)$, with zero survivor price on each removed edge.
The covariance formula follows by swapping the two probabilities of
$X_e$, the price formula by expanding the two savings. Thus
$$
 \frac{p(1-p)}{\rho^2}\sum_e(\Delta_e h)^2
 \le\operatorname{Var}(D).                                          \tag{3}
$$
This is the squared norm of the projection onto the individual
centered bits, which are mutually orthogonal. Removed edges count
toward (3), though only surviving edges are available for repairs.
If $A$ is an edge-local minimum of $P_p$, the full prices are
nonpositive. Thus the sum of squares of the positive survivor
prices is at most the sum in (3) before multiplication by its
prefactor, restricted to the surviving edges. This conclusion uses
the local optimum on the full template.

There is another bound which uses **only the mean**. For $h\gt0$,
$$
 \sum_e(\Delta_e h/h)^2
 \le \frac{\rho^2}{2p^2(1-p)^2}\log\frac{tn}{h}.                      \tag{4}
$$
Indeed tilt the product law by $D/h$. The relative entropy of this
law is at most $\log(tn/h)$ since its density is at most $tn/h$.
By the chain rule and convexity it is at least the sum of the
relative entropies of the new one-bit marginals from the old ones.
Each such term is at least twice the squared change of probability
by the second derivative $1/[x(1-x)]\ge4$. That change is
$\operatorname{Cov}(D,X_e)/h$, proving (4). This step requires
neither an optimum nor a variance estimate for the full score.

## 3. A bound uniform over first-round boards

For every $A$ and $q/2\le p\le q$ we have
$$
             H_{T,p}(A)\ge c_q t\sqrt n,\qquad c_q\gt0.              \tag{5}
$$
Delete one vertex at a time. Conditional on its survivor of order
$m\ge n/2$, take a surviving maximizer. Extending it gives an
increase at least $|S|$ where $S$ is the sum of the $m$ incident
signs multiplied by its spins. With $S'$ an independent copy
conditional on the survivor, $\mathbb E|S|\ge\mathbb E|S-S'|/2$.
The difference is a sum of independent symmetric variables of
magnitude at most two with total second moment $v=8mp(1-p)$.
Its fourth moment is at most $3v^2+4v$ by expansion. Interpolating
the first and fourth moments gives
$\mathbb E|S-S'|\ge v^{3/2}/\sqrt{3v^2+4v}$. Sum over the deletions
to obtain (5). The same proof gives an absolute multiple of
$t\sqrt{nq}$ if $nq\ge1$.

We prove, for $0\le a\le q/2$,
$$
  1\le\frac{V(a)}{V(0)}
  \le\exp\left[C_q\left(\sqrt{a\log(en)\log L}
                       +\frac{\log L}{t\sqrt n}\right)\right].       \tag{6}
$$
Let $A_s$ reverse each sign at the times of a separate rate-one
Poisson process. At time $s$ its flip probability is
$p(s)=(1-e^{-2s})/2$ by summing the probabilities of odd counts.
Take $p(u)=a$, $p(v)=q$. For each $T$ let
$$
 f(s,C)=H_{T,p(v-s)}(C),\qquad 0\le s\le u .
$$
This is the conditional expected final saving from a current state
$C$. The residual rate is between $b\ge q/2$ and $q$. Conditioning
on the jumps in a short interval gives
$\partial_s f=-\sum_e\Delta_e f$. Hence for real $k\ge1$,
$$
 \frac d{ds}\mathbb E f(s,A_s)^k
  =\mathbb E\left[f(s,A_s)^k\sum_e((1+z_e)^k-1-k z_e)\right],
 \qquad z_e=\Delta_e f/f,                                           \tag{7}
$$
where the sum is evaluated inside the expectation. The state space
is finite. By (4) and (5), $\sum z_e^2\le C_q\log(en)$ and
$|z_e|\le4/(c_qt\sqrt n)$. For $2\le k\le 2+t\sqrt n$ Taylor's
formula gives $(1+z_e)^k-1-kz_e\le C_q k^2 z_e^2$, since
$(1+|z_e|)^{k-2}\le e^{4/c_q}$. Integrating (7), summing over the
$L$ choices and taking the $k$th root yields
$$
 V(a)\le V(0)\exp\left[\frac{\log L}{k}
                                     + C_q k a\log(en)\right]        \tag{8}
$$
using $u=-\log(1-2a)/2=O_q(a)$. If $a\log(en)\gt\log L$ and $L\ge2$,
the elementary inequality $V(a)\le L V(0)$ already implies (6).
Otherwise take $k=2+\min(t\sqrt n,\sqrt{\log L/(a\log(en))})$ in
(8). For $L=1$ or $a=0$ the assertion follows directly by averaging.

## 4. Which comparisons the bound permits

For a global minimizing $A$ of $P_q$,
$$
       V(0)\le M_q(n)-M_q(n-t)\le C_qt\sqrt n.                       \tag{9}
$$
Use the [fair-row estimate](NOTE_2026-12-15_EDGE_ROW_COMPARISON.md#4-consequences-for-the-minima)
at order $n-t$. Thus for $t=1$ and all choices, (6) gives
$$
   0\le V(a)-V(0)\le
   C_q\sqrt n\left(\sqrt a\log(en)+\frac{\log(en)}{\sqrt n}\right)
                                                                    \tag{10}
$$
whenever $a\log^2(en)\le1$ and $a\le q/2$. In particular at
$a=O_q(\log^{-6}n)$ this is $O_q(\sqrt n/\log^2 n)$.
If for arbitrarily small fixed $q$ and every sufficiently large
order one can reach the [target in the proof map](../GOAL.md) with
this information and that allowance, then one can reach it without
any information after increasing the constant. The summable-error
argument applies with $q$ fixed. No comparison of minima at unequal
rates is required. The estimate does not cover full hindsight or
show that the extra information actually suffices.

## 5. Give up very large savings to see more flips

Fix a cap $R\gt0$. Let $V_R$ be (1) with each realized $d_T$
replaced by $\min(d_T,R)$ **before** taking its conditional mean.
Then uniformly in $A$, if $a\le q/2$ and $L\ge2$,
$$
 V_R(a)\le V(0)+C_q
          \left(R\sqrt{a\log L}+\log L\right).                      \tag{11}
$$
For a conditional mean $f$ of this capped variable, (3) gives
$\sum_e(\Delta_e f)^2\le C_q R^2$, since the variable has range
in $[0,R]$. Also $|\Delta_e f|\le4$. Repeat (7) with the
function $\exp(\theta f)$ and $0\lt\theta\le1$ to get
$$
 \frac d{ds}\mathbb E e^{\theta f}
 =\mathbb E\left[e^{\theta f}\sum_e
        (e^{\theta\Delta_e f}-1-\theta\Delta_e f)\right]
 \le C_q\theta^2 R^2\mathbb E e^{\theta f}.
$$
Argue as for (8), using $\theta=\min(1,\sqrt{(\log L)/a}/R)$
if $a\gt0$. The initial capped means are bounded by $V(0)$.

Take $R=K\sqrt n$ for a fixed $K$ and singleton deletions.
It now suffices to attain the target with the capped saving after
a first round of rate $a=O_q(\log^{-5}n)$. This statement needs
no upper tail bound because a lower bound on the capped saving is
already a lower bound on the actual saving. For a menu of bounded
size the exponent five improves to four. More generally (11)
gives a useful bound for any statistic with a uniform bound on
the conditional variance and a bounded change under a single
edge reversal. The cap does not provide an estimate for the
uncapped mean in the other direction.

## 6. How much variation survives in two continuations?

For $0\lt a\le q$, put $U_e=(X_e-q)/\sqrt{q(1-q)}$ with $X_e$
the **final** reversal indicator. Expand any statistic $D$ in
the orthonormal basis of products of distinct $U_e$. This is a
basis by independence, zero mean, unit variance and the dimension
$2^{\binom n2}$. Let $W_k(D)$ be the sum of squared coefficients
at degree $k$. Write $J_e$ for the early indicator. Then
$$
 \mathbb E[U_e\mid J_e]=
    \frac{(1-2b)(J_e-a)}{\sqrt{q(1-q)}},\qquad
 \lambda=\frac{(1-2b)^2a(1-a)}{q(1-q)}
          =1-\frac{b(1-b)}{q(1-q)} .
$$
All continuations of distinct edges are conditionally independent.
The conditional expectations of the product basis are still
orthogonal and have squared norms $\lambda^k$. For two independent
continuations $D_1,D_2$ of the same early board,
$$
 \begin{aligned}
 \operatorname{Cov}(D_1,D_2)
     &=\operatorname{Var}(\mathbb E[D\mid C])
       =\sum_{k\ge1}\lambda^k W_k(D),\\
 \lambda W_1(D)&\le\operatorname{Cov}(D_1,D_2)
       \le\lambda W_1(D)+\lambda^2(\operatorname{Var}D-W_1(D)).
                                                                    \tag{12}
 \end{aligned}
$$
For $D=d_T(B_q(A))$, (3) gives $W_1$ exactly on its left.
This controls the covariance of the **same choice** in two
continuations. The best expected choice is an average of a maximum
as in (1). It need not be the label of largest variance.

There is a useful cancellation in comparing labels. Write
$\bar d$ for the uniform mean over $\mathcal T$ and let
$D_T=d_T-\bar d$. The full score cancels identically. At degree
one, the projection of $\mathbb E[D_T\mid C]$ including its mean is
$$
 H_{T,q}(A)-\bar H+
   \frac1{1-2a}\sum_e(J_e-a)
                   (p^{\,\rm surv}_{T,e}-\bar p^{\,\rm surv}_e).
                                                                    \tag{13}
$$
Here $\bar H$ and $\bar p$ average over labels. This follows from
(2) and $(1-2b)/(1-2q)=1/(1-2a)$. A zero price for a missing edge
is essential. Formula (13) can be used to select a deletion using
only a table of survivor prices and the early bits.

Let $Z_T$ denote (13). The expected gain over the best fixed choice
satisfies
$$
 \left|V(a)-V(0)-\left(\mathbb E\max_T Z_T-
               \max_T\mathbb E Z_T\right)\right|
 \le\lambda\sqrt{\sum_T(\operatorname{Var}D_T-W_1(D_T))}.           \tag{14}
$$
Indeed the common component has unchanged expectation. Bound the
largest absolute residual by its Euclidean norm and use (12). The
same argument bounds the expected regret of choosing any maximizer
of $Z_T$ by twice the right side. The estimate can be loose for a
large collection. Formula (6) handles that case without assuming a
small residual.

## 7. Choose both the vertex and the edits

Take an exact minimizing template at order $n\ge7$. Allow a
choice of one vertex $i$ and up to $r$ surviving edges to reverse
before the continuation. The saving includes both deletion and
edits. Write $W_0$ for the best expected saving with both choices
fixed initially. Use $0\le a\le q/2$ and $a\log^2(en)\le1$.
Consider two experiments with the **same** final noise law.

* Reveal the first reversals at rate $a$. The rule may edit any
  surviving edge **except** an edge reversed in that first round.
* Mark each edge independently with probability $2a$. Replace
  marked signs by independent fair signs, then apply noise at
  rate $b$ to all signs. Reveal only the marks. All edits are
  allowed. Editing a marked edge has no effect in conditional
  expectation.

Let $W$ be the best expected saving with either type of information
under its stated rules. Write $l=\log(en)$. Then
$$
 W-W_0\le C_q\left[
       \sqrt{na}\,l+l+r\left(\sqrt{al}+\frac{l}{\sqrt n}\right)
                         \right].                                  \tag{15}
$$
The first rule can even be forced to forgo a fixed edit, so (15)
is an upper bound only. It fits the single-deletion allowance at
$r=O_q(\sqrt n)$ and $a=O_q(l^{-6})$, or at
$r=O_q(n/l^3)$ and $a=O_q(1/n)$. In the second regime there can be
order $n$ marks. The bound does not multiply the number of allowed
lists into a union bound.

**First choose a reference list for each vertex.** For a survivor
at $i$ let $S_i$ be a best fixed list. Let $p_{ie}$ be the expected
single saving at rate $q$ on the **already edited** survivor, zero
on a missing edge. For any $|T|\le r$, the move decomposition of
[the exchange argument](NOTE_2026-12-16_LOCAL_EDITS.md#2-why-tiny-moves-suffice)
and the [pricing bound (6)](NOTE_2026-12-16_RARE_EDGES.md#5-one-list-of-prices-for-all-edits-fixed-before-the-noise)
give
$$
           \sum_{e\in S_i\triangle T}p_{ie}
                       \le C_q r/\sqrt n.                          \tag{16}
$$
Indeed a single feasible move has nonpositive expected saving.
For a feasible exchange, the sum of the two single prices exceeds
the actual saving by at most $C_q/\sqrt n$. The disjoint moves are
all tested from $S_i$.

Let $J$ be the revealed set in either experiment. Couple the
second experiment to the first by generating a hidden first
reversal on half the marks independently. Its unconditional
first board has exactly the law in (1). For the second experiment
discard all edits on marks without changing the conditional value.
In either case we need consider only $T$ disjoint from $J$.

**Value of the reference lists.** Let $H_i$ be the conditional
expected unedited deletion saving and $G_i$ the conditional mean
gain from the reference list. Put $h_i=\mathbb E H_i$ and
$g_i=\mathbb E G_i$. Then $W_0=\max_i(h_i+g_i)$. We claim
$$
 \begin{aligned}
 \mathbb E\max_i (H_i-h_i)_+&\le C_q(\sqrt{na}\,l+l),\\
 \mathbb E\max_i |G_i-g_i|&\le C_q(r\sqrt{al}+l).                    \tag{17}
 \end{aligned}
$$
First condition on the actual first reversals. For the first line,
use (7)–(8) for $H_i/h_i$, including a constant one in the maximum.
Its initial value is one for every label. Subtract one and multiply
by $\max_i h_i\le C_q\sqrt n$ as in (9)–(10). For the second,
the realized gain from $S_i$ lies in $[-2r,2r]$ and changes by
at most four per bit. Use the exponential argument of §5 for
both signs of each centered statistic. In the marks experiment
take conditional expectations given the marks and use convexity
of each maximum. The reference lists themselves may meet $J$.

**Variation of a price away from its own bit.** For each surviving
$e$ in the reference problem, subtract the two maxima with the
sign at $e$ fixed respectively at the edited template sign and
its opposite. This difference $D_{ie}$ takes values in $[-2,2]$
and ignores the noise at $e$. Let $K_{ie}$ be its conditional mean
given the first reversals. Its initial mean is $p_{ie}/(1-2q)$.
We have
$$
 \mathbb E\max_{i,e}|K_{ie}-\mathbb E K_{ie}|
           \le C_q(\sqrt{al}+l/\sqrt n).                            \tag{18}
$$
In the Poisson proof, the squared changes of the current conditional
mean sum to at most $C_q$ by (3) for $D_{ie}$. Each change is
at most $C_q/\sqrt n$. To see the latter bound at any intermediate
state with remaining noise rate $p\in[b,q]$, the current single
price at $e$ equals this conditional mean times $\pm(1-2p)$.
For a change at $f\ne e$ the multiplier stays the same.
The change of that price is precisely the two-edit gain minus the
sum of the two singles. Use both sides of the pricing bound at
rate $p$ and divide by $1-2p\ge1-2q$. A change at $e$ itself
leaves the conditional mean unchanged. The exponential argument
in §5 therefore allows $0\lt\theta\le\sqrt n$, giving an upper
bound $C_q(l/\theta+a\theta)$ for the left side of (18) over
the at most $2n^3$ signed choices. Minimize over this range, or
use the constant initial board for $a=0$.

**Apply the prices.** For an unmarked edge in either experiment
the conditional price is
$(1-2b)\mathbb E[K_{ie}\mid J]$. Here in the first experiment
unmarked means unreversed. Thus on these edges it equals
$p_{ie}/(1-2a)$ up to errors whose maximum has expectation at
most the right side of (18). This uses conditional Jensen in the
marks experiment. For an edge in $J$ its absolute price is at
most two.

Conditionally on an actual first board the upper pricing bound
at rate $b$ applies to the change from $S_i$ to $T$. Average it
also over hidden signs if appropriate. The change uses at most
$2r$ edges and its conditional gain above the reference is at
most the sum of their conditional prices plus $C_q r/\sqrt n$.
On the unmarked part use (18) and then (16), at the expense of
restoring the missing terms in (16). All changed edges in $J$
belong to $S_i$, so the total charge for these terms and their
conditional prices is at most $C_q|S_i\cap J|$. Finally
$$
 \mathbb E\max_i |S_i\cap J|\le\log n+2ar(\exp(1)-1).
$$
This follows by taking exponential moments at one for the fixed
sets $S_i$ and summing. Combine with (17)–(18) to prove (15).

The restriction in the first experiment matters to this proof.
If a new edit is allowed on an observed reversal, the multiplier
for that edge changes sign. Then $T\cap J$ need not be a subset
of the reference list, and estimating the cost of restoring those
terms by the last display would be unjustified.

## 8. The cost of allowing reversals to be undone

Keep the first experiment in §7 and allow every edit. Write
$W_{\rm all}$ for its value and $p_e$ for the **full** prices at
the minimizing template before any information. Then $p_e\le0$.
For $r\le K\sqrt n$ and $a\le 1/n$ in the range of §7,
$$
 W_{\rm all}-W_0\le
       \frac{2}{1-2a}\mathbb E\operatorname{Top}_r
              ((-p_e\mathbf1_{\{e\in J\}})_e)
            +O_{q,K}(n^{1/4}\sqrt l+l).                            \tag{19}
$$
Here $\operatorname{Top}_r$ sums up to $r$ largest positive entries.
Only one list of full prices occurs, even though both $i$ and
the edit list may depend on all the first reversals.

Indeed in the proof of (15) use
$(1-2b)(1-2\mathbf1_{\{e\in J\}})K_{ie}$ as the conditional
price on every surviving edge. The difference from using
$p_{ie}/(1-2a)$ in (16), beyond (18), costs at most
$2/(1-2a)$ times the sum of $-p_{ie}$ on changed reversed edges,
where this last sum is a **signed** correction. The terms in
$S_i\cap J$ still cost $O_q(ar+l)$ after maximizing and averaging.
For terms in $T\cap J$ outside $S_i$, replace $p_{ie}$ by $p_e$.
For this replacement put $v_{ie}=p_{ie}-p_e$ on surviving edges
outside $S_i$, zero elsewhere. By (4), (9), and (5) the squared
changes in the conditional deletion mean at rate $q$ sum to
$O_q(nl)$ at the original template. The corresponding sum for
the gain of $S_i$ is $O_q(r^2)$ by (3) since its absolute value
is at most $2r$. Adding the two gains gives the full score minus
the edited survivor score. Its change on a template flip at a
surviving edge outside $S_i$ is exactly $v_{ie}$. Therefore
$$
             |v_{ie}|\le4,\qquad
             \sum_e v_{ie}^2\le C_q(nl+r^2).
$$
Using independent marks of rate $a$ here (the first reversals),
$$
 \mathbb E\max_i\sum_{e\in J}v_{ie}^2
       \le 16\log n+(\exp(1)-1)a\max_i\sum_e v_{ie}^2 .
$$
Take exponential moments at $1/16$ and use the chord of $\exp$
on $[0,1]$. By Cauchy–Schwarz the expected replacement error
in summing up to $r$ terms is $O_{q,K}(\sqrt{rl})$.
Equations (16)–(18) give (19).

For example, the additional term in (19) fits the convergence
allowance if $\sum_e p_e^2=O_q(n^{3/2}/l^4)$, since its expectation
before the prefactor is at most $\sqrt{ra\sum_e p_e^2}$.
This sufficient estimate on the full prices has **not** been
established here. The restricted choices in §7 need no such estimate.
