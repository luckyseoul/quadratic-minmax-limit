# A common prediction for the next deleted vertex

20 December 2026. Analytic draft for independent review.

The [finiteness paper](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/build/main.tex#L5022-L5076)
balances a common center against many endpoints. It
[draws twice given shared data](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/build/main.tex#L5504-L5608)
and [compares prediction at successive scales](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Finiteness-of-Tate-Shafarevich-groups-of-abelian-varieties-over-number-fields-December-19-2026/build/main.tex#L6173-L6246).
Here two samples share a hidden action. An exact variance identity controls
successive restrictions by a bounded potential. This is an adaptation
of the prediction idea. It uses no arithmetic theorem or packing bound.

## 1. Actual restrictions with no perturbations

Let $C$ be a real symmetric zero-diagonal matrix of order $n$ with
$|C_{ij}|\le B$, $\Phi(C)\le Hn^{3/2}$, and $T\ge L\sqrt n$ for fixed
$B,H,L>0$. Write $Q_C=\sum_{i<j} C_{ij}x_i x_j$. Use
$Z_C=\mathbb E_{\rm fair}\exp(sQ_C/T)$, where the spins and orientation
$s$ are fair independent signs. Write $\mu$ for this tilted probability
law. All quantities below are recomputed at the **same** temperature on
each current board of order $m$, denoting its matrix again by $C$. For
each remaining index put
$$
 W_i=\exp(-s x_i(Cx)_i/T),\qquad
 q_i=\mathbb E_\mu W_i=Z_{C^{-i}}/Z_C,\qquad
 V=m^{-1}\sum_i q_i^2.
$$
Take two independent samples $X,X'$ including their orientations
from $\mu$. Set $G=m^{-1}\sum_i W_i(X)W_i(X')$. Choose the next
deleted vertex with probabilities $q_i^2/(mV)$ and repeat.

**Claim.** Over $t\le n/2$ successive deletions,
$$
 \sum_{r=0}^{t-1}\mathbb E\,{\rm Var}_{\mu_r^{\otimes2}}G_r
      \le 1+O(t/n).                                                \tag{1}
$$
Here $r$ counts preceding deletions and the outer expectation is over
their choices. In particular a uniformly chosen stage has
$$
 \mathbb E\frac{1}{m^2}\sum_{i,j}
       {\rm Cov}_{\mu_r}(W_i,W_j)^2=O(1/t).                          \tag{2}
$$
Conditional on the current board the density $G/V$ relative to
$\mu^{\otimes2}$ describes first choosing $i$ by these probabilities,
then drawing **two** independent spins and orientations on the same
smaller board, adding independent fair spins at $i$. At a uniformly chosen
stage the expected $\chi^2$ divergence of this mixture from
$\mu^{\otimes2}$ is $O(1/t)$.

**Proof.** The [two-star identities (7)](NOTE_2026-12-15_FLIP_SCORES.md#3-an-exact-matrix-inequality-for-all-deleted-pairs)
give $\mathbb E_\mu W_i^2=1$ and
$\mathbb E_\mu W_i W_j=\cosh(C_{ij}/T)q_i q_j^{-i}$ for $i\ne j$,
where $q_j^{-i}$ is computed after removing $i$. Indeed the first
identity reverses $x_i$, and the second cancels both stars leaving
their mutual interaction reversed. These identities persist after
mixing orientations by their partition functions. Thus
$$
 \mathbb E_{\mu^{\otimes2}} G^2
  =\frac1m+\frac1{m^2}\sum_{i\ne j}
      \cosh^2(C_{ij}/T)\,q_i^2(q_j^{-i})^2
  = V\mathbb E[V_{\rm next}\mid C]+O(1/n).
$$
Here $q_i\le1$ by Jensen. Also $q_i=\mathbb E_\mu\operatorname{sech}((Cx)_i/T)$
by summing one spin, so $V\ge \exp(-16H/L)$ by Jensen, $m\ge n/2$
and $\sum_i |(Cx)_i|\le4\Phi(C)\le4H n^{3/2}$. The last inequalities
use polarization, independent rounding on the solid cube and restriction.
Subtract $(\mathbb E G)^2=V^2$, divide by $V$, and sum expected
increments to obtain (1). The density assertion follows since
$W_i/q_i$ is the density after erasing $i$ and restoring it fairly.
Finally,
$$
 {\rm Var}\,G=
 2\,{\rm Var}_{\mu}\left(\frac1m\sum_i q_i W_i\right)
 +\frac1{m^2}\sum_{i,j}{\rm Cov}_\mu(W_i,W_j)^2                     \tag{3}
$$
by expanding the second moment. This proves (2).

For every real observable $F$ on the current state, Cauchy–Schwarz
or the Gram matrix of the centered $W_i$ gives
$$
 \mathbb E_{i\mid C}(\mathbb E_{\mu^{-i}}F-\mathbb E_\mu F)^2
 \le \frac{{\rm Var}_\mu F}{V}
 \left(\frac1{m^2}\sum_{i,j}{\rm Cov}_\mu(W_i,W_j)^2\right)^{1/2},
$$
using the fair extension of $\mu^{-i}$. In fact the left side is
$\sum_i{\rm Cov}(W_i,F)^2/(mV)$, and the largest eigenvalue of the
Gram matrix is at most its Frobenius norm. This holds simultaneously
for all $F$ chosen before the deletion. It allows each $F$ to depend
on the board and history.

The weights $q_i^2$ favor cheap deletions. The next section gives a
way to obtain regular states under this deletion policy, while
charging for the stages when regularization is needed.

## 2. Auxiliary probes and the coefficient test

Specialize to complete signings at $T\asymp\sqrt n$. Each step
consumes one untouched (active) vertex $i$. Use a finite list of
types $a$ with weights $p_a$ summing to one before reweighting.
The factors $W_{ia}$ under the **current** spin law are as follows.

* Ordinary deletion with factor $W_i$ has weight $p_0=1-\epsilon$.
  Drop the vertex, equivalently keep it independent and fair.
* The remaining types have total weight $\epsilon\le1/2$. They
  multiply the law by $1+x_i/2$ or $1+s/2$, or use a factor
  $\exp(-u s x_i(Cx)_i/T)$ with $0\le u\le1$ to multiply all current
  incident coefficients by $1-u$. Retain the vertex, but never
  choose it again. Keep all these probe changes in force.

Let $m$ be the number of active vertices. Use $q_{ia}=\mathbb E_\mu W_{ia}$,
$V=\sum_{ia}p_a q_{ia}^2/m$ and
$G=\sum_{ia}p_a W_{ia}(X)W_{ia}(X')/m$.
Choose $(i,a)$ with probabilities $p_a q_{ia}^2/(mV)$ and apply that
action. Here $\mu$ includes all previous probe modifications.

After an action the new law is exactly the old one tilted by
$W_{ia}$, keeping a fair spin at a deletion. Each factor has mean
square at most $9/4$. For exponential factors sum over $x_i$ using
$\cosh((1-2u)z)\le\cosh z$ since active vertices have no pinning
field. The matrix $C$ is obtained by multiplying the original
matrix on both sides by a common diagonal contraction, so the
score and entry caps persist. As in §1, $V\gtrsim1$ and $V=O(1)$.

For distinct active $i,j$, after action $(i,a)$ the new factor at
$(j,b)$ differs from the old one by a multiplicative factor in
$[\exp(-1/T),\exp(1/T)]$. At most the mutual interaction has changed
in that star. Therefore
$$
 \mathbb E_\mu W_{ia}W_{jb}
   =q_{ia}\,q_{jb}^{-ia}\exp(O(1/T)),
$$
where the superscript means after action $(i,a)$. Terms with $i=j$
in the second moment cost $O(1/m)$ by Cauchy–Schwarz. As in §1,
now with $O(1/T+1/m)$ error per step, for $t=\lfloor\sqrt n\rfloor$
$$
 \sum_{r<t}\mathbb E\,{\rm Var}_{\mu_r^{\otimes2}}G_r=O(1),\qquad
 {\rm Var}\,G\ \ge\sum_{i,j,a,b}\frac{p_a p_b}{m^2}
                           {\rm Cov}_\mu(W_{ia},W_{jb})^2.           \tag{4}
$$
The inequality follows by the same expansion as (3). Here the
weights $p_a$ are fixed through the whole run.
The expected number of probes is $O(t\epsilon)$.

Choose a fixed list consisting of $1+x_i/2$, $1+s/2$ and any
fixed finite number of weakenings in addition to ordinary deletion.
Give each probe type the same share of $\epsilon=n^{-1/16}$.
At every stage except for $O(n^{1/4})$ in expectation,
$$
  \max_{a,b}\frac1{m^2}\sum_{i,j}
           {\rm Cov}_\mu(W_{ia},W_{jb})^2\le n^{-1/8}.               \tag{5}
$$
Indeed failure costs at least a constant times $n^{-1/4}$ in (4).
Thus $\operatorname{Var}_\mu(s)=O(n^{-1/16})$ and
$m^{-2}\sum_{i,j}\operatorname{Cov}_\mu(x_i,x_j)^2=O(n^{-1/8})$
when (5) holds. Nonzero magnetizations due to probe fields are
allowed. Markov's inequality also bounds the expected number of
stages with more than $t n^{-1/32}$ accumulated probes by
$O(t n^{-1/32})$.

Use [the cubic temperature price (8)](NOTE_2026-12-15_CUBIC_TEMPERATURE.md#3-comparing-every-order-without-rescaling)
at a negative-bias order. Start from the exact cubic minimum $A$
at its optimizing $T$. Write $p_* = 3\bar e_A/4-d_A$ in the
notation there. Under oscillation, for all sufficiently large fixed $K$ and any
fixed $b>0$ there are arbitrarily large such orders $n$ where
**all** complete signings $B$ of order $n-t$ satisfy
$$
 \log Z_A-\log Z_B \le t(p_*-bc_A/\log^2 n).                         \tag{6}
$$
After the $t$ steps, remove every probed vertex as well. This gives
an actual restriction $B$. Its log saving in (6) is at least the
sum over ordinary steps of $-\log q_i$ minus $O(1)$ times the number
of probes. In fact during the procedure the log savings telescope,
and each probe has $q_{ia}\le3/2$. At the end each retained spin
or orientation factor is at least $1/2$. Once these factors are
removed, averaging the remaining probed spins by Jensen leaves the
original coefficients on the untouched vertices and gives partition
function at least $Z_B$.

Consequently it would suffice, for arbitrarily large fixed $K$, to
prove the following **one-step estimate only at regular stages** of
this procedure on sufficiently large exact cubic minima.
$$
  \frac{\sum_{i=1}^m q_i^2(-\log q_i)}
       {\sum_{i=1}^m q_i^2}
   \ \ge\ p_*-C_K/\log^2 n .                                        \tag{7}
$$
Here $q_i$ denotes the current ordinary deletion ratio, regular means
(5) and at most $t n^{-1/32}$ probes so far, and $p_*$ is evaluated
at the **initial** board. Indeed, conditional on an ordinary deletion
the left side is its expected log saving. Ordinary deletions always
save a nonnegative amount. Since $p_*=O_K(1)$, summing and subtracting
the losses gives a lower bound
$t(p_*-C_K/\log^2 n-o_K(1/\log^2 n))$ in expectation in (6),
contradicting that inequality for $bK>C_K+1$.

The estimate (7) is open. The procedure biases ordinary choices
toward smaller savings, and probed states are sparse changes to a
restriction of an exact optimizer. They need not be optimizers
themselves. Small average covariance does not control the diagonal
one-site costs in (7). This is a reduction to specific regular
states, with the original coefficient still to be proved.
