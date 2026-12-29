# When can opposite orientations hide large overlaps?

29 December 2026. Analytic draft for independent review.

Write $Q(x)=x^TAx/2$ for a complete signing of order $n\ge2$,
$P_s=\max_{x\in\{\pm1\}^n}sQ(x)$ for $s=\pm1$, $\Phi=\max_s P_s$
and $m_n=\min_A\Phi(A)$. Use $W=\max_s W_s$ for the supremum over
widths in the [affine allocation program](NOTE_2026-12-14_AFFINE_ALLOCATIONS.md#3-the-finite-linear-program).
It satisfies $W_s\ge P_s$. Define
$$
 \eta=(\Phi-m_n)/n^{3/2},\qquad \delta=(W-\Phi)/n^{3/2}.
$$

**Claim.** If $W\le Cn^{3/2}$, there exists a law on pairs $(s,x)$
of an orientation and a Boolean play with
$$
 \begin{aligned}
 0\le \Phi-sQ(x)&\le O_C(\eta+n^{-1/8})\,n^{3/2}
                    &&\text{throughout its support},\\
 \mathbb E\left(\frac{x^Ty}{n}\right)^2
 &=\frac{\|\mathbb E xx^T\|_F^2}{n^2}
 \le O_C(\delta+\eta+n^{-1/8}),                                    \tag{1}
 \end{aligned}
$$
where $(t,y)$ is an independent copy. The law can be made invariant
under $x\mapsto-x$. There is no lower bound required on the probability
of either sign. For near-minimizers with $\delta=o(1)$, any fixed number
of mutually asymptotically orthogonal near-winners can therefore be
found in a **single** orientation. Condition on the more probable
orientation and use Markov's inequality on all pairs of independent
draws. The orientation may depend on the board.

The [September variational bound (7)](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#2-one-common-near-maximizing-ensemble-for-a-norm-minimizer)
controls $\mathbb E sxx^T$. Its square counts opposite-sign pairs
**negatively**, so by itself it permits complete cancellation of two
identical large second moments. Here we first change the edge penalties,
then show opposite-sign pairs have small overlap in the resulting
weighted inner product. Finally we remove the weights.

## 1. Weighted variational bound without a maximum weight hypothesis

Take any nonnegative $d_i$ with $\sum_i d_i\le C_0 n$ and let
$D=\operatorname{diag}(d_i)$. There is a law with
$\Gamma=\mathbb E sxx^T$ satisfying
$$
 \frac{\Phi-\mathbb E sQ(x)}{n^{3/2}}
   +\frac1{n^2}\sum_{i<j}d_i d_j|\Gamma_{ij}|
 \le \eta+O_{C_0}(n^{-1/8}).                                        \tag{2}
$$
The weights are chosen **before** the law. This assertion does not
use $W$.

For every real symmetric zero-diagonal $B$ with
$|B_{ij}|\le d_i d_j$, set $H=A+B/\sqrt n$ and
$u_i=(1+d_i^2/\sqrt n)^{-1/2}$. The matrix with entries
$R_{ij}=u_i H_{ij}u_j$ lies in the edge cube by Cauchy–Schwarz on the
vectors $(1,n^{-1/4}d_i)$. It satisfies $\Phi(R)\le\Phi(H)$ by
multiaffinity. Round its edges independently to signs of the indicated
means. Each centered error is bounded by 2, with variance at most
$$
 1-R_{ij}^2\le2(1-A_{ij}R_{ij})
 \le 2(1-u_i)+2(1-u_j)+2d_i d_j/\sqrt n .
$$
Since $1-u_i\le\min(1,d_i^2/\sqrt n)\le d_i n^{-1/4}$,
the total variance is $O_{C_0}(n^{7/4})$. By
[the Bernstein bound (1)](NOTE_2026-09-05_GLOBAL_OPTIMIZER_VARIATIONAL_CONTROL.md#1-uniform-sparse-rounding-near-the-sign-domain)
some rounding has error in $\Phi$ at most $O_{C_0}(n^{11/8})$.
Thus $\Phi(H)\ge m_n-O_{C_0}(n^{11/8})$ uniformly over the
weighted box. By finite minimax, minimizing $\Phi(H)$ there gives
$$
 \max_\mu\left[\mathbb E_\mu sQ(x)
        -n^{-1/2}\sum_{i<j}d_i d_j|\mathbb E_\mu s x_i x_j|\right].
$$
Choose a maximizing law to prove (2).

## 2. Few weak fields under small allocation deficit

Put $f^s_i(x)=s x_i(Ax)_i$. We use the
[same-orientation field estimate (6)](NOTE_2026-12-29_AFFINE_FIELD_PRICES.md#3-how-far-can-the-fields-of-two-plays-differ):
$$
 \|f^s(x)-f^s(y)\|_1^2
 \le 16\pi W\left(W-\tfrac12 s(Q(x)+Q(y))\right).                    \tag{3}
$$
For $W\le Cn^{3/2}$ there is $a=a(C)>0$ such that for **every**
$s,x$, writing $\Delta=(W-sQ(x))/n^{3/2}$,
$$
 \frac1n\#\{i:f_i^s(x)\le a\sqrt n\}
   \le O_C(\sqrt\Delta+n^{-1/2}).                                   \tag{4}
$$
A one-site flip loses too much precision once $W-\Phi\gg\sqrt n$.
Compare [the earlier weak-site bound (9)](NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md#6-local-fields-of-individual-witnesses)
for $\Phi/n^{3/2}\le1/2+o(1)$, which needs no allocation condition.
It bounds the limiting fraction by $\sqrt{200a/9}$ at each cutoff
$a$. Here we obtain a **fixed positive** cutoff with vanishing
exceptional fraction when $\Delta\to0$.

Take $r$ weak sites $I$ as on the left of (4), at most
$\lfloor n/2\rfloor$. With $q=r/n$ flip them independently with
probability $\theta=bq$ to get $y$, for $0<b\le1$. Denote by $x_I$
the restriction padded by zero. The mean loss is
$$
 \mathbb E\,s(Q(x)-Q(y))=
 2\theta\sum_{i\in I} f_i^s(x)-4\theta^2 sQ(x_I)
 \le (2a\theta q+4C\theta^2)n^{3/2}.                                \tag{5}
$$
When $\theta r<1$ already $q<1/\sqrt{bn}$. Otherwise, at each
$i\notin I$, the field difference is twice a sum $Z$ of $r$ independent
Bernoulli variables of parameter $\theta$ with fixed signs. For an
independent copy $Z'$, the variance $V$ of $Z-Z'$ is
$2\theta(1-\theta)r\ge\theta r\ge1$. Its fourth moment is at most
$3V^2+V\le4V^2$ by independence, centering and bounded summands.
By interpolation,
$$
 2\mathbb E|Z|\ge\mathbb E|Z-Z'|\ge\sqrt V/2.
$$
Consequently the expected $\ell^1$ difference is at least
$n\sqrt{\theta r}/4$. Jensen, (3) and (5) give
$$
 \frac{bq^2}{16}\le16\pi C\big(\Delta+(a b+2Cb^2)q^2\big).
$$
Choose $b,a>0$ small enough that $16\pi C(a+2Cb)\le1/32$.
This gives (4), since we may take the smaller of the weak count
and $\lfloor n/2\rfloor$, losing at most a factor of three.

## 3. Removing the sign

For each $s$ fix a Boolean maximizer $z_s$ of $sQ$ and let
$$
 d_i^s=f_i^s(z_s)/\sqrt n,\qquad d_i=d_i^++d_i^-.
$$
Each $d_i^s\ge0$ by the single-coordinate test. We have
$\sum_i d_i=2(P_++P_-)/\sqrt n\le4Cn$ and $d_i\le2\sqrt n$.
Use these weights in (2). Write
$\Sigma=\mathbb E xx^T$ and $\epsilon=\eta+n^{-1/8}$. Since
$|\Gamma_{ij}|\le1$, (2) implies
$$
 \operatorname{tr}(D\Gamma D\Gamma)
  =\sum_{ij} d_i d_j\Gamma_{ij}^2\le O_C(\epsilon)n^2.               \tag{6}
$$
Indeed the diagonal costs at most $\sum_i d_i^2\le8Cn^{3/2}$.

The key use of symmetry is the **exact** identity for $t=-s$
$$
 \sum_i x_i y_i\big(f_i^s(x)+f_i^t(y)\big)
       =s y^TAx+t x^TAy=0.                                        \tag{7}
$$
In (7) replace each field by that of its fixed maximizing play.
By (3) and $P_s\ge sQ(x)$ the errors obey
$$
 \|f^s(x)-f^s(z_s)\|_1^2\le16\pi W(W-sQ(x)).
$$
On $s\ne t$, multiplying the weighted inner product by $\sqrt n$
therefore bounds its absolute value by the sum of the two field
errors in $\ell^1$. Squaring and averaging **without conditioning**
yields
$$
 \mathbb E[\mathbf1_{s\ne t}(x^TDy)^2]
 \le \frac{64\pi W}n(W-\mathbb E sQ(x))
 \le O_C(\delta+\epsilon)n^2.                                      \tag{8}
$$
Adding twice (8) to (6) bounds
$\operatorname{tr}(D\Sigma D\Sigma)=\mathbb E(x^TDy)^2$
by $O_C(\delta+\epsilon)n^2$.

## 4. Removing the weights and restricting the support

Let $G=\{i:d_i>a\}$ for the constant in (4), and $B=G^c$.
Use (4) at a maximizer of $\Phi$ to obtain
$|B|/n=O_C(\sqrt\delta+n^{-1/2})$.
The good principal block satisfies
$$
 \|\Sigma_{GG}\|_F^2\le a^{-2}\operatorname{tr}(D\Sigma D\Sigma).
$$
There is no need to pay for $n|B|$ entries separately. By the
triangle inequality for the $L^2$ norm of $x^Ty$ over independent
copies,
$$
 \|\Sigma\|_F
 \le \|\Sigma_{GG}\|_F+|B|.
$$
This proves the second estimate of (1) for the initial law.

Retain only plays with deficit at most twice the initial mean deficit.
Their mass is at least $1/2$ and the mean of the nonnegative squared
overlap for two retained draws increases by a factor of at most four.
This proves both estimates. A final independent global sign flip costs
nothing. $\square$

## 5. A weaker hypothesis involving only Boolean plays

For a near-minimizing sequence $\eta\to0$, choose any $\rho_n\to0$
with $(\eta+n^{-1/8})/\rho_n\to0$. Write
$H_s=\{x:sQ(x)\ge\Phi-\rho_n n^{3/2}\}$.
With empty-set diameter zero, the hypothesis
$$
 \max_s \operatorname{diam}_{\ell^1}\{f^s(x):x\in H_s\}
             =o(n^{3/2})                                             \tag{9}
$$
suffices for a law with support as in (1) and
$\|\mathbb E xx^T\|_F=o(n)$. No $W$ occurs in this hypothesis.
If just one orientation has any plays in its cap, (9) can be dropped.

Indeed use (2) with the same weights. Both draws fall in their caps
except with probability $o(1)$. On those caps either there are no
opposite-sign pairs or (7) and (9) give $|x^TDy|=o(n)$ for these
pairs. Elsewhere use $\sum_i d_i=O(n)$. Thus (8) is $o(n^2)$, as is
(6). For fixed $a>0$, use the same block inequality as in §4, with
[the December 13 bound (9)](NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md#6-local-fields-of-individual-witnesses)
at a Boolean maximizer of $\Phi$ to get
$\limsup |B|/n\le\sqrt{200a/9}$. Its score hypothesis follows from
$\eta\to0$ and [the reviewed upper bound](../CORE.md). Take $n\to\infty$
before $a\downarrow0$, then restrict the support as in §4. $\square$

Conversely, suppose all laws on the two caps have normalized
squared overlap bounded below by a fixed positive number. Then both
orientations must be present and there must be a same-orientation
pair with macroscopic field difference, along any such subsequence.
This follows by passing to a further subsequence if either assertion
fails. By [field separation (7)](NOTE_2026-12-29_AFFINE_FIELD_PRICES.md#3-how-far-can-the-fields-of-two-plays-differ)
such a pair incurs positive normalized allocation excess.

**Scope.** The weighted signed estimate (2) is unconditional.
The quantitative unsigned conclusion uses the allocation
deficit in (4) and (8). The law need not be the uniform law on
maximizers or a prescribed Gibbs distribution. In particular the
[opposite-phase trace counterexample](NOTE_2026-09-05_NEAR_MINIMIZER_OPPOSITE_PHASE_COUNTERFAMILY.md)
concerns $\operatorname{tr}(AUAV)$ for prescribed Gibbs laws.
Diffuseness alone does not bound the score after deleting a vertex
or adding a row.
