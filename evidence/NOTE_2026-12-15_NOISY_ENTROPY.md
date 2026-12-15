# The spin entropy at positive temperature after independent edge flips

15 December 2026. Supporting proof draft for independent review.

Let $B$ be obtained from any fixed complete signing $A$ of order
$n\ge4$ by independent flips of rate $q\in(0,1/2]$. Put
$Z=B-(1-2q)A$, $Y_B=s\sum_{i\lt j}B_{ij}x_ix_j$ and
$\Phi(B)=\max_{s,x}Y_B$, with $s,x_i=\pm1$.
No bound on the deterministic template is required.
We extend [the product switch argument](NOTE_2026-12-15_SPIN_AGREEMENT.md)
to the actual Gibbs distribution and use the result on the
[deficit partition sum](NOTE_2026-09-23_PARTITION_EXTENSION.md).
This comparison uses the log of a **sum** over spins. When
using the log of the uniform average instead, subtract the
explicit term in (5).

## 1. Two samples from the same Gibbs law

Write $\mu$ for the conditional law on $(s,x)$ proportional to
$\exp(Y_B/T)$ for $T\gt0$. Take two independent samples given
$B$, denoted by $(s,x),(s',x')$. Write $y_e=sx_i x_j$,
$r_e=\langle y_e\rangle_\mu$, and let $d$ be the number of
edges where $y_e\ne y'_e$. Put $u=\tanh(1/T)$. Then
$$
 \mathbb E d=\tfrac12\mathbb E\sum_e(1-r_e^2)
      \le \frac{(1+u)^2}{8q(1-q)u}\mathbb E\Phi(Z)
      \le \frac{2(T+2)n^{3/2}}{\sqrt q}.                              \tag{1}
$$
The bound holds also on adding an arbitrary fixed potential
$U(s,x)$ to the Hamiltonian, independent of the edge noise.

**Proof.** Fix all signs but $B_e$ and let $z$ be the mean of
$y_e$ with the corresponding interaction set to zero. The two
possible means are $r_\pm=(z\pm u)/(1\pm zu)$. Thus
$$
 \mathbb E[Z_e r_e\mid B_{-e}]=
     2q(1-q)(r_+-r_-),\qquad
 \frac{r_+-r_-}{1-r_\pm^2}
 =\frac{2u(1\pm uz)}{(1-u^2)(1\mp uz)}
 \ge\frac{2u}{(1+u)^2}.
$$
Sum and use $\sum_e Z_e r_e\le\Phi(Z)$ and
$\mathbb E\Phi(Z)\le4\sqrt q\,n^{3/2}$ from
[the symmetrization bound](NOTE_2026-12-15_NOISY_EXTENSION.md#2-the-smoothed-minima-and-the-original-orders).
Use $1+u\le2$, $1-q\ge1/2$ and $1/u\le1+T$ by $e^{2/T}-1\ge2/T$.

## 2. Spin entropy and the count at a specified deficit

Use the natural binary entropy $h(p)$ and define
$$
  a_T=\min\left(\frac12,\frac{8(T+2)}{\sqrt{nq}}\right),\qquad
  B_T=2\log2+n h(a_T).
$$
The expected Shannon entropy satisfies
$$
                     \mathbb E\mathcal H(\mu)\le B_T .               \tag{2}
$$
We have $d_\pm(x,x')=\min_{\tau=\pm1}d_H(x,\tau x')\le4d/n$. For
equal orientations use $d=d_\pm(n-d_\pm)$, and
otherwise $d\ge n(n-2)/4$ as in
[the agreement proof](NOTE_2026-12-15_SPIN_AGREEMENT.md#3-a-gap-between-two-constrained-maxima).
Given $B$ and the second sample, the first can be encoded by
its orientation, its global reversal relative to the second,
and the $n$ indicators where it differs after the better reversal.
The conditional entropy equals $\mathbb E\mathcal H(\mu)$ by
conditional independence. Use subadditivity and concavity of
$h$ with (1) and $d_\pm\le n/2$.

For the remainder take no extra potential, and define
$$
 \begin{aligned}
 P_B(T)&=T\log\sum_{s,x}e^{Y_B/T},\\
 S_B(1/T)&=\sum_x e^{-(\Phi(B)-|Q_B(x)|)/T},\\
 N_D(B)&=\#\{x:\Phi(B)-|Q_B(x)|\le D\}.
 \end{aligned}
$$
By direct differentiation $P'_B(T)=\mathcal H(\mu)$ and
$P_B(0)=\Phi(B)$ by continuous extension. Thus
$$
 \begin{aligned}
 0\le\mathbb E[P_B(T)-\Phi(B)]&\le\int_0^T B_v\,dv\le T B_T,\\
 \mathbb E\log S_B(1/T)&\le B_T,\qquad
 \mathbb E\log N_D(B)\le B_T+D/T .                                  \tag{3}
 \end{aligned}
$$
For the last line use
$e^{-D/T}N_D(B)\le S_B(1/T)\le e^{(P_B(T)-\Phi(B))/T}$
by keeping a best orientation for each spin.

For example take $T=\max(1,\sqrt{D\sqrt{q/n}})$.
With $w=(nq)^{-1/2}+\sqrt{D/(n^{3/2}\sqrt q)}$ this gives
$$
        \mathbb E\log N_D(B)/n=O(w\log(e/w))\qquad(w\to0).            \tag{4}
$$
Indeed $a_T=O(w)$ and $D/(nT)\le w$. Use
$h(p)\le p\log(e/p)$ for $p\le1/2$.
Thus $nq\to\infty$ and $D=o(n^{3/2}\sqrt q)$ imply subexponential
size in probability, by Markov. For deficit $D=n$ only $nq\to\infty$
is required. This sharpens the sufficient range $q\sqrt n\to\infty$
of the [previous bound (9)](NOTE_2026-12-15_NOISY_EXTENSION.md#3-how-many-spins-remain-near-the-maximum)
and removes the bound on the mean score. For an exact minimizing
template the expected excess over $m_n$ is at most
$4\sqrt q\,n^{3/2}$. Thus the noise error and the threshold for
the count are now on the **same** scale. The little-o hypothesis
in (4) still prevents transferring the estimate directly to the
template.

With $T=\theta\sqrt n$ and fixed $q$, the first inequality in
(3) gives
$$
 \limsup_{n\to\infty}
 \frac{\mathbb E[P_B(T)-\Phi(B)]}{n^{3/2}}
       \le\theta h(\min(1/2,8\theta/\sqrt q))
       =O_q(\theta^2\log(1/\theta))\quad(\theta\downarrow0).
$$
For the [average convention](NOTE_2026-12-15_COMPLETION_COSTS.md),
the exact conversion is
$$
                     W_B(T)=P_B(T)-(n+1)T\log2.                      \tag{5}
$$
The deterministic linear correction is essential.

## 3. A direct row estimate, including almost global reversals

A sharper one-row estimate follows by applying the
[agreement bound (4)](NOTE_2026-12-15_SPIN_AGREEMENT.md#2-a-common-restriction-including-the-two-orientations)
to a partly activated row. Let $a$ be a fair independent sign row
of length $n$. Let $B^{+1}$ append this row as a new vertex.
For **every** template,
$$
  \mathbb E\big[(\Phi(B^{+1})-\Phi(B))^2\big]
      \le 2n\left(3+\frac8{1-q}\sqrt{n/q}\right).                    \tag{6}
$$
In particular the expected cost is
$O(n^{3/4}q^{-1/4})=O(n(nq)^{-1/4})$. This is sublinear whenever
$nq\to\infty$. The grouping argument remains better when
$q\gg n^{-1/3}$ for bounded normalized scores.

**Proof.** Fix an orientation $s$ and $0\lt h\lt1$. For each
$B,a$ take a maximizer $X=X(a)$ of
$sQ_B(x)+h a\cdot x$ with a fixed ordering of spins to break
ties. Put $R(a)=a\cdot X(a)\ge0$ by global reversal. Write
$a^i$ for $a$ with entry $i$ reversed. Testing the old maximum
at the new field and conversely shows that **all** $X(a^i)$
are within $4h$ of the maximum for the field $h a$. The strict
inequality $4h\lt4$ matters.

Choose a largest set $I$ on which all spins this close agree up
to reversal, and put $b=n-|I|$. Given $a$, equations (1) and
(4) of the agreement note give
$$
      \mathbb E_B b\le \frac4{1-q}\sqrt{n/q}+1.
$$
Since $a$ and $a^i$ have the same law,
$$
   \mathbb E R(a)^2
    =\frac12\mathbb E\sum_i a_i
       \big(X_i(a)R(a)-X_i(a^i)R(a^i)\big).                          \tag{7}
$$
For $i\in I$, expand both products into sums over $j$. The terms
at $j\in I\setminus\{i\}$ cancel exactly, even if the new winner
has reversed on the entire set $I$. The difference is bounded
by $2(b+1)$. For the $b$ other indices use $2n$. Thus the right
side is at most $n(1+2\mathbb E b)$.

The increase in the fixed-orientation maximum at field $h a$
over the zero-field maximum lies between zero and $hR(a)$.
Take $h\uparrow1$ on the **values** by continuity. The square
of the larger increase over the two orientations is at most
the sum of their squares. Since at $h=1$ maximizing also over
$s$ gives $\max_x(|Q_B(x)|+|a\cdot x|)=\Phi(B^{+1})$, this
proves (6). No continuity of the selected spins is used.

For a block of $1\le t\le n$ fair new vertices one can iterate,
using the bound also for mixed probabilities. For clarity, write
the conditional covariance in the proof of the agreement note
with each edge's own probability $p_e\in[q,1-q]$. Then
$p_e(1-p_e)\ge q(1-q)$. At stage $j$ after $j$ additions
the expected number of disagreements with an independent copy
is at most $qn^2+2nj$. Thus the symmetrization step bounds
$\mathbb E\Phi(Z)$ by $O(n^{3/2}\sqrt{q+j/n})$, now centering at
the actual means. For $t\le nq$ this changes (6) only by an
absolute factor, giving $O(t n^{3/4}q^{-1/4})$ in expectation.
For $t\gt nq$ use the independent new-edge bound $O(n\sqrt t)$
from the same exponential estimate with at most $2nt$ new signs.
This second estimate is also useful when $t\le nq$. No uniform
one-step bound is being asserted conditional on a realized $B$.

## 4. Scope

Choosing $q$ just above $1/n$ now suffices for the sublinear
one-row estimate on the perturbed template. It does not give
$m_{n+1}-m_n=o(n)$, since the cost of obtaining $B$ via (4)
of the extension note could exceed $n$ there. A **linear**
rather than quadratic control of $R$ at the scale $\sqrt{n/q}$
would give a sharper dependence on $q$ at bounded scores. In
(7) the cancellation on $I$ is exact but the other coordinates
still cost $O(nb)$ in the square. The fixed noise construction
also has to address the coefficient of $\sqrt n$.

The [checks](noisy_entropy_20261215/result.json) on
[these inputs](noisy_entropy_20261215/inputs.json) test the
conditional identities, overlap counts, entropy accounting
and the cancellation in (7). The probability limits use the proof.
