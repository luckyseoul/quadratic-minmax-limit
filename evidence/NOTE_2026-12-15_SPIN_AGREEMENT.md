# Agreement of near-maximizers under independent edge noise

15 December 2026. Analytic draft for independent review.

[The extension comparison](NOTE_2026-12-15_NOISY_EXTENSION.md)
bounded the number of near-maximizing spins. At constant deficit
one can locate them on **one common set of vertices**, without a
union bound over the spins. With independent flips of rate $q$,
on average at most $O(\sqrt{n/q})$ vertices must be set aside.
On the remaining vertices **every** spin within two of the absolute
maximum agrees up to global reversal. This includes all ties. The
argument also bounds the probability of a near tie between the
two orientations. The input before the flips can be arbitrary.

## 1. Count edge products changed by any contender

Let $A$ be any complete signing, $B$ the result of flipping its
edges independently with probability $0\lt q\le1/2$,
$Q_B(x)=\sum_{i\lt j}B_{ij}x_ix_j$,
$\Phi(B)=\max_{s,x}sQ_B(x)$ with $s,x_i=\pm1$. Let
$Z=B-(1-2q)A$. Work with a fixed maximizing pair $(s_*,x_*)$
for each $B$, chosen by a fixed rule, and write
$y_e^*=s_*x_{*,i}x_{*,j}$ for its signed edge products.

For $D\ge0$ let $\mathcal Y_D$ consist of all pairs $(s,x)$
with $sQ_B(x)\ge\Phi(B)-D$. In §§1–2 assume $D\lt4$. Define
$$
  I_D=\{ij:\text{some }(s,x)\in\mathcal Y_D
                       \text{ has }s x_i x_j\ne y_{ij}^*\},\qquad
  I_D^+=\{e\in I_D:B_e y_e^*=1\}.
$$
Then
$$
 4q(1-q)\,\mathbb E |I_D^+|\le
 \mathbb E\sum_e Z_e y_e^*\le\mathbb E\Phi(Z)\le4\sqrt q\,n^{3/2}.
                                                                      \tag{1}
$$
The estimate even works with any fixed extra potential $U(s,x)$
added to $sQ_B(x)$ in choosing the winning pair and defining
the deficits, provided the potential is independent of the edge
randomness. All subsequent estimates use the pure quadratic
objective unless specifically stated.

**Proof.** If $e\in I_D^+$, changing its sign lowers the score
of every state with product $y_e^*$ by two. The contender with
opposite product gains two. Since $D\lt4$, **every** maximizer
after the flip has opposite product. Now condition on all signs
except $B_e$. Write $p=\Pr(B_e=1)$, and $y^+,y^-$ for the products
of the chosen maximizing pairs with $B_e=1,-1$ respectively.
By comparing the two optima, $y^+\ge y^-$, regardless of the
tie rule. Thus
$$
  \mathbb E[Z_e y_e^*\mid B_{-e}]
   =2p(1-p)(y^+-y^-)
   =4p(1-p)\mathbf1_{\{y^+\ne y^-\}} .
$$
On either realization membership in $I_D^+$ requires the indicator
to be one. Sum and use $p(1-p)=q(1-q)$, followed by the
[symmetrization estimate in §2](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders).
The same proof works for just one fixed orientation and arbitrary
fixed additive potential.

## 2. A common restriction, including the two orientations

For a fixed $B$ write $C_{ij}=B_{ij}y_{ij}^*$ and
$C(E)=\sum_{ij\in E}C_{ij}$. At the chosen maximum every cut
has nonnegative $C$-sum, since flipping all spins on one side
changes the score by minus twice this sum. Hence every partition
has nonnegative total $C$-sum across its classes, by summing
the cuts around the classes and dividing by two. Also every cut
has $C$-sum at most $\Phi(B)$ by comparing to the negative
orientation after that same spin flip.

Consider first only contenders with $s=s_*$. Put $i\sim j$ if
$x_i x_{*,i}=x_j x_{*,j}$ for every such contender. This is an
equivalence relation. The edges between classes are exactly
the products changed by some such contender. At least half of
these edges belong to $I_D^+$. If the largest class has size
$n-b$, the number of crossing edges is at least $nb/2$ since the
sum of squared class sizes is at most $n(n-b)$. Thus
$$
                      b\le 4 |I_D^+|/n .                             \tag{2}
$$
On the largest class every such $x$ agrees up to sign with $x_*$.

If even one contender has $s=-s_*$, split into two parts according
to $x_i x_{*,i}$ for that contender. All edges **within** the two
parts have opposite signed products. The $C$-sum on them is
$\Phi(B)$ minus a cut sum, hence nonnegative. There are at least
$n(n-2)/4$ such edges, so $|I_D^+|\ge n(n-2)/8$. Consequently
for $n\ge4$,
$$
 \begin{aligned}
 \Pr\{\mathcal Y_D\text{ has both orientations}\}
 &\le\frac{8\sqrt n}{(n-2)(1-q)\sqrt q},\\
 \mathbb E b_{\rm all}
 &\le\frac{16}{1-q}\sqrt{n/q}.                                      \tag{3}
 \end{aligned}
$$
Here $b_{\rm all}$ is the minimum number of discarded vertices
so that all contenders agree on the rest up to reversal. In the
two-orientation case discard all vertices, using
$n\le16 |I_D^+|/n$. Otherwise use (2). This proves (3) by (1).
In particular even the logarithm of the number of contenders is
at most $(b_{\rm all}+2)\log2$, pointwise. For the unweighted
sign problem every deficit is an even integer. All $D\in[2,4)$
give the same family. The strict inequality $D\lt4$ is used at
the switch in (1).

The fixed-orientation version of (2) extends to
$sQ_B(x)+v\cdot x$ for deterministic $v$. The signed fields
$w_i=v_i x_{*,i}$ can be negative. Summing the optimality
inequalities over classes gives
$2C(\text{crossing edges})+\sum_i w_i\ge0$. Therefore
$$
       b\le\frac{4|I_D^+|+\|v\|_1}{n}.                               \tag{4}
$$
Indeed $\#\{\text{crossing edges}\}\le2|I_D^+|+\|v\|_1/2$.
All results for one orientation permit random $v$ independent
of $B$, by conditioning.

## 3. A gap between two constrained maxima

The argument extends to growing deficits if the contenders can be
separated in advance. Let $\mathcal A_1,\mathcal A_2$ be any two
nonempty sets of signed spins fixed independently of $B$, and
$U_j$ arbitrary fixed potentials. Take the maxima $F_j$ of
$s Q_B(x)+U_j(s,x)$ over the respective sets, with chosen maximizing
products $y^j$. For all $D\ge0$, put $G=F_1-F_2$ and let $d$
count the edges at which $y^1$ and $y^2$ differ. Then
$$
  \mathbb E[d\,\mathbf1_{\{|G|\le D\}}]
       \le 4(D+5)n^{3/2}/\sqrt q .                                  \tag{5}
$$
In particular, taking the two orientations, the distance is always
at least $n(n-2)/4$ by the within-part count of §2. For $n\ge4$ and
$P_\pm=\max_x(\pm Q_B(x))$,
$$
       \Pr\{|P_+-P_-|\le D\}
             \le 32(D+5)/\sqrt{nq}.                                  \tag{6}
$$

**Proof.** Let $B^e$ reverse edge $e$ and use the rate
$c_e(B)=\Pr\{\text{a fresh copy of }B_e=-B_e\mid B\}$.
The generator $\mathcal L F=\sum_e c_e(B)(F(B^e)-F(B))$
is reversible since each direction between neighbors has the
same probability times rate. For each of the two maxima,
$$
 F_j(B^e)-F_j(B)=-2B_e y^j_e+r^j_e,\qquad 0\le r^j_e\le4 .
$$
This uses the old winner as a candidate after the flip and
the two-point Lipschitz bound. Since $2c_e(B)B_e=Z_e$,
$$
   \mathcal L F_j=-Z\cdot y^j+R_j,\qquad
   R_j=\sum_e c_e(B)r^j_e\ge0,\qquad
   \mathbb E R_j=\mathbb E Z\cdot y^j\le W:=\mathbb E\Phi(Z).
$$
Thus $\mathbb E|\mathcal L G|\le4W$. Let $g$ be the projection
of the real line onto $[-D-4,D+4]$. Write $\Delta_e$ for the
difference at a flip. By reversibility,
$$
 \mathbb E\sum_e c_e(\Delta_e G)^2\mathbf1_{\{|G|\le D\}}
 \le\mathbb E\sum_e c_e\Delta_e G\,\Delta_e(g(G))
 =-2\mathbb E g(G)\mathcal L G
 \le8(D+4)W.
$$
Indeed all the products are nonnegative, with equality of the
two summands on the event in the left side since $|\Delta_e G|\le4$.
Whenever the two products disagree,
$4\le|\Delta_e G|+r^1_e+r^2_e$. In particular
$16\mathbf1_{\{y^1_e\ne y^2_e\}}\le 2(\Delta_e G)^2+8(r^1_e+r^2_e)$, by using
$|r^1_e-r^2_e|^2\le4(r^1_e+r^2_e)$ in the squared difference formula. Summing with weights $c_e\ge q$ gives
$\mathbb E[d\mathbf1_{\{|G|\le D\}}]\le (D+5)W/q$.
Use $W\le4\sqrt q\,n^{3/2}$.

## 4. All contenders at a growing deficit

At fixed $q\gt0$, assume $\mathbb E\Phi(B)\le C n^{3/2}$ as in
[the square-root extension bound (6)](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders).
For every $D=D_n\ge0$ with $D=o(\sqrt n)$,
$$
 \max_{(s,x)\in\mathcal Y_D}
        \min_{\tau=\pm1} d_H(x,\tau x_*)=o_{\Pr}(n).                  \tag{7}
$$
Here $d_H$ counts differing coordinates. In words, **all** of
these spins lie in one Hamming ball up to reversal with sublinear
radius in probability. By (6) there is only one orientation with
high probability as well. The input may change arbitrarily with $n$.
Unlike (3), (7) does not require the exceptional coordinates to be the
same for every spin.

The issue is that the contender can depend on the whole random
signing. We first use an independent test field and then bias it
toward a selected contender. On a set of large probability the change of
measure has bounded second moment at each fixed bias parameter.

**Stability under a weak row.** Let $a$ be independent of $B$ with independent centered
entries in $[-1,1]$. Put
$$
   F_1=\max_{s,x}(sQ_B(x)+h a\cdot x),\quad F_2=\Phi(B),\qquad
   U(B)=\mathbb E_a\big[\max_x (|Q_B(x)|+|a\cdot x|)-\Phi(B)\big].
$$
Take $0\lt h\le1$. The expression at strength one is exactly the
one-row extension for a fair sign row. For any such bounded
input it is at most that extension in expectation. Round the entries
independently to signs of the given means, use convexity in $a$,
and note that the resulting signs are independent and fair.
By convexity in $h$,
$$
     0\le\mathbb E(F_1-F_2)\le h\,\mathbb E U(B)
        \le h C_0\sqrt n,\qquad C_0=16(C+1)\lceil1/q\rceil .          \tag{8}
$$
Use (5) conditional on $a$, with the two sets equal to the whole
space. If $x_h$ is the winning spin at $F_1$ and
$d_\pm(x_h,x_*)=\min_\tau d_H(x_h,\tau x_*)\ge\delta n$ with
$0\lt\delta\le1/2$, then
$d\ge\delta n^2/4$ for $n\ge4$. For equal orientations use the
crossing count $d_\pm(n-d_\pm)$, and for opposite ones the
within-part count of §3. By (5), (8) and Markov, for every $z\gt0$,
$$
 \Pr\{d_\pm(x_h,x_*)\ge\delta n\}
      \le \frac{h C_0}z+\frac{16(z+5/\sqrt n)}{\delta\sqrt q}
       =:p_* .                                                       \tag{9}
$$
In particular if $h\to0$, take $z=\sqrt h$.

**Testing the whole set.** Fix $0\lt\delta\le1/4$ and a constant
$K\gt0$. If $\mathcal Y_D$ contains a spin at distance at least
$2\delta n$ up to sign from $x_*$, select such a spin $y$ by
a deterministic rule. Otherwise set $y=x_*$. Take $a_i$ independent with density
$$
       f(u)=\tfrac{15}{16}(1-u^2)^2\mathbf1_{\{|u|\le1\}} .
$$
Set $a'=a+\rho y$, $\rho=K/\sqrt n\le1/4$. For any event of
$(B,a)$ with probability at most $p$, its probability under
$(B,a')$ is at most
$$
                72 n\rho^3+\exp(200 n\rho^2)\sqrt p.                 \tag{10}
$$
Indeed the shifted row leaves the box $|v_i|\le1-2\rho$ with
probability at most $72 n\rho^3$, by integrating
$f(u)\le4(1-|u|)^2$ on boundary strips of width $3\rho$. On
the box, for $g(u)=f(u\pm\rho)$,
$$
     \frac{(g(u)-f(u))^2}{f(u)}\le 200\rho^2 .
$$
For $d=1-|u|\ge2\rho$, we have
$\sqrt{f(u)}\ge\sqrt{15/16}\,d$, and on the segment from $u$ to
$u\pm\rho$ the derivative has magnitude at most
$(15/2)(d+\rho)\le(45/4)d$. Integrating
$g^2/f=2g-f+(g-f)^2/f$ over $|u|\le1-2\rho$ costs at most
$1+400\rho^2$ because the centered interval has at least the
$f$-mass of its translate by symmetry and monotonicity. Take products given
$B$ and apply Cauchy–Schwarz, proving (10). The use of a continuous
field allows a deterministic translation on every coordinate.
It avoids assuming that a maximizing spin is independent of
the positions that a random discrete bias would resample.

At any spin $x$ with $d_\pm(x,x_*)\lt\delta n$, on the event that
a distant contender exists, we have $y\cdot x\le(1-2\delta)n$.
Thus its score with the translated field is at most
$$
        F_2+(F_1-F_2)+hK(1-2\delta)\sqrt n .
$$
The score at $y$ is at least $F_2-D+h a\cdot y+hK\sqrt n$.
If $D\le\delta hK\sqrt n/2$,
$F_1-F_2\le\delta hK\sqrt n/2$ and
$a\cdot y\ge-\delta K\sqrt n/2$, **every** translated winner
is at distance at least $\delta n$ from $x_*$ up to sign.
The latter two conditions fail with probability at most
$2C_0/(\delta K)+4/(\delta K)^2$ by (8) and conditional variance
at most $n$. Consequently
$$
 \begin{aligned}
 \Pr\{\exists (s,y)\in\mathcal Y_D:
                    d_\pm(y,x_*)\ge2\delta n\}
 \le \frac{2C_0}{\delta K}+\frac4{(\delta K)^2}
       +\frac{72K^3}{\sqrt n}+e^{200K^2}\sqrt{p_*}.                 \tag{11}
 \end{aligned}
$$
Take $h=\sqrt{(D+1)/\sqrt n}$ eventually, $z=\sqrt h$. At fixed
$q,C,K,\delta$, $p_*\to0$ and $D/(h\sqrt n)\to0$.
Take the upper limit first and then send $K\to\infty$. This proves
(7), without requiring the contender to be chosen before $B$.

## 5. Scope for the original comparison

At $0\le D\lt4$ the proof of (3) gives a common set of coordinates
and allows $q$ to tend to zero provided $nq\to\infty$ for a
vanishing exceptional fraction. At fixed $q$ the proof of (7)
reaches every $D=o(\sqrt n)$, with the exceptional coordinates
allowed to vary with the contender. The absolute score itself
has not been smoothed in either assertion. The distribution of
the edge signs has changed.

There are two limitations. First, at $D$ a fixed positive
multiple of $\sqrt n$ the choice of a vanishing $h$ in (11)
no longer works. Second, (4) does not automatically improve the
dependence on $q$ in the extension theorem. A change to a row
entry can switch the maximizing spin to nearly its global
negative. Many coordinates can change even when very few old
products change. A direct charge of every such switch to changed
products has no justification. The
[finite checks](spin_agreement_20261215/result.json) on
[these inputs](spin_agreement_20261215/inputs.json) test the switch,
partition, generator and translation calculations. The probability
limits use the proof.
