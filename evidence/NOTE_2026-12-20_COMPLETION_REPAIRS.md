# Keeping the completion cost when repairs depend on the board

20 December 2026. Analytic draft. A randomized repair may inspect
the whole survivor and the removed signs. We keep the **exact**
[completion cost](NOTE_2026-12-15_COMPLETION_COSTS.md) and measure
how much probability the rule directs to each possible output.
A rule preserving uniform measure pays nothing for this step.
With the exact completion cost in hand, reading the removed signs
cannot improve the *mean* optimized bound for the same averaged
rule. We also give the resulting test at the optimizing temperatures.

## 1. All probability kernels on survivor signings

Use the notation of [the terminal comparison](NOTE_2026-12-20_TERMINAL_EDITS.md).
At fixed raw temperatures $T,S>0$ delete a fixed set of $t$
vertices of $A\sim P_n$ and write $A=(B,a)$, $k=n-t$.
Let $p_B$ be the conditional distribution of $a$ given $B$,
$R$ the marginal distribution of $B$, and $C_t$ the price in
[(6) of the completion note](NOTE_2026-12-15_COMPLETION_COSTS.md#2-a-price-common-to-deletion-and-extension).
In particular
$$
 \Delta=V_n-V_k,\qquad R(B)=P_k(B)\exp((\Delta-C_t(B))/S).
$$
Prescribe any stochastic rule $K_{B,a}(D)$ to propose a signing
$D$ of order $k$. Set
$$
 K_B(D)=\sum_a p_B(a)K_{B,a}(D),\qquad
                   h(D)=\sum_B K_B(D).
$$
The sum in $h$ has **no** factor $R(B)$. It is the density of
the output relative to uniform if $B$ is uniform and $a$ is
then drawn from $p_B$. Zero columns may be ignored. We have
$$
 \mathbb E_{P_n}\sum_D K_{B,a}(D)
     \frac{\exp((C_t(B)+W_B-W_D-\Delta)/S)}{h(D)}
        =\sum_{D:h(D)>0} P_k(D)\le1.                               \tag{1}
$$
Indeed averaging over $a$ gives $K_B$. The factor
$\exp((C_t-\Delta)/S)$ converts $R$ to $P_k$, and
$P_k(B)e^{(W_B-W_D)/S}=P_k(D)$.

Except with probability $e^{-u}$ or less, simultaneously for
every law $\omega$ on outputs supported on the proposal at $A$,
$$
 \boxed{\displaystyle
 \Delta+Su\ \ge\
 C_t(B)+\mathbb E_\omega[W_B-W_D-S\log h(D)]
                      -S D(\omega\Vert K_{B,a}).}                   \tag{2}
$$
Apply Markov and the log-sum inequality to (1). The rule $\omega$
can use all observations. For an expected comparison use $u=0$
by Jensen. For one prescription per deletion take
$u=\log\binom nt+5\log n$ to cover all $1\le t\le n/2$ and all
sets simultaneously with failure probability at most $n^{-4}$.
If edits have labels with repeated outputs, one can charge the
relative entropy on labels as an upper bound by the chain rule.
Deterministic maps with at most $m_t$ preimages recover the
earlier $S\log m_t$ allowance when independent of $a$.

**When the columns sum to one.** In this case $h=1$. For example,
a rule independent of $a$ can freeze a predetermined exterior and
choose any mixture of permutations of the remaining signs based
on that exterior. Within each fixed exterior the column sums
are one. More generally it may choose which sign to reverse by
probabilities $r_e(B)$ depending on all signs except $B_e$,
with $\sum_e r_e(B)\le1$. Put the remaining probability on doing
nothing. The contribution into $D$ from flipping $e$ is $r_e(D)$,
so the column sum is one. These rules can be composed with fresh
coins, recomputing the probabilities after each move. A partition
into sets with a uniform draw inside each set also works.

In particular let $K$ use fixed reference weights on the
[overlapping groups](NOTE_2026-12-20_TERMINAL_EDITS.md#2-steering-a-random-collection-of-disjoint-edits),
possibly based on the frozen exterior. Let $F$ be the minimum
in (4) there with the sharper price (5). By (2) and the very
same thinning and spin calculation,
$$
                     \Delta+Su\ge C_t(B)+T F.                       \tag{3}
$$
One can use this for any admissible caps, with no diffuseness
condition. The alternative [row tests](NOTE_2026-12-20_TERMINAL_RESOLVENT.md)
allow a reference chosen directly from $a$ without computing $p_B$
or $h$. Their credit goes with $W_A-W_B$. Adding it to $C_t(B)$
would double count information.

## 2. The effect of reading the deleted signs

Let the rule $\omega_{B,a}$ vary freely after observing $B,a$ and
put $\omega_B=\sum_a p_B(a)\omega_{B,a}$. Conditional on $B$, all
terms in (2) average to their values at $\omega_B,K_B$ except
that
$$
  \sum_a p_B(a)D(\omega_{B,a}\Vert K_{B,a})
                         \ge D(\omega_B\Vert K_B).                  \tag{4}
$$
This is the chain rule on the pair $(a,D)$, dropping the
conditional divergence given $D$. Both references give the same
$h$. Thus **every** mean bound in (2) is matched or improved by
using the two averaged rules on $B$ alone. This applies even if
the original proposal depends on $a$. Implementing the average
can require computing a conditional partition function. The
comparison has no computational efficiency claim. It also does
not replace every particular realization by a better one.

For a fixed averaged reference $K_B$, the best gain over $C_t$
in (2) is
$$
 L(B)=S\log\sum_D K_B(D)\frac{P_k(D)}{P_k(B)h(D)} .
$$
Define $Q(B)=\sum_D P_k(D)K_B(D)/h(D)$, with the same convention
for zero columns. This is the distribution obtained by running
the proposal backwards from $P_k$, with missing mass on unused
columns. Therefore
$$
 \Delta-\mathbb E_R[C_t(B)+L(B)]=S D(R\Vert Q).                     \tag{5}
$$
For a subprobability use $D(R\Vert Q)=\sum_B R(B)\log(R(B)/Q(B))$.
It is nonnegative by Jensen. The equality follows from
$L=S\log(Q/P_k)$ and the formula for $R$. The gain over the
identity proposal is exactly the reduction in divergence times $S$.
Allowing all rules without controlling their construction would be
circular. For instance $K_B=P_k$ gives $Q=U_k$ and usually hurts.
Choosing a kernel that makes $Q=R$ would recover $\Delta$.

For the uniform draw within each set of a partition, $Q$ is
constant within each set. Write $J$ for the set containing $B$.
Then
$$
 \mathbb E_R L/S=
 \mathbb E_{R_J}\left[
 D(R(\cdot\mid J)\Vert P_k(\cdot\mid J))-
 D(R(\cdot\mid J)\Vert U_k(\cdot\mid J))\right].
$$
Indeed $Q(J)=P_k(J)$ for every set. This formula tests which
sets are useful even if the possible edits overlap extensively.

## 3. Which part of the entropy is available for the slope?

At the [two optimizing temperatures](NOTE_2026-12-15_COMPLETION_COSTS.md#1-keeping-two-raw-temperatures-fixed)
write $D_e=D(P_n\Vert U_n)$, $D_x=\mathbb E_{P_n}D(\mu_A\Vert u)$,
$E=\mathbb E_{P_n}\mathbb E_{\mu_A}sQ_A$. Thus
$M(n)=E-2TD_x/3+4SD_e/3$. Use one fixed deletion, $k=n-1$.
For its lost row define
$$
 J_a=\mathbb E_R D(p_B\Vert U_a),\qquad
 J_x=\mathbb E_{P_n}D(\mu_A\Vert\widehat\mu_B),
$$
where $\widehat\mu_B$ restores the missing spin independently and
fairly with the old orientation retained. By the chain rule and
[the restriction entropy inequality](NOTE_2026-12-15_SIGNING_PRICES.md#1-a-soft-minimum-over-signings),
$$
 J_a=D_e-D(R\Vert U_k)\ \ge\ 2D_e/n.
$$
Indeed in a fixed order of the edges, conditioning on only the
retained past decreases the mean divergence of each retained
sign from fair. Average over deletions, using exchangeability.
The density ratios of the two conditional laws give
$$
 \mathbb E_R C_1(B)
     =\mathbb E_{P_n}(W_A-W_B)+SJ_a
     =2E/n-TJ_x+SJ_a .                                              \tag{6}
$$
Here the mean score of the missing star under $\mu_A$ averages
to $2E/n$ since each edge belongs to two stars. Combining (5)
and (6) gives the exact accounting
$$
 \begin{aligned}
 \Delta-\frac{3M(n)}{2n}
   &=\frac{E}{2n}-T(J_x-D_x/n)
          +S(J_a-2D_e/n)+\mathbb E_R L+S D(R\Vert Q).                \tag{7}
 \end{aligned}
$$
The argument needs no sign for $J_x-D_x/n$. A lower bound
is $-(\log 2)/n$. Indeed, by the chain rule $J_x$ dominates
the mean conditional divergence of the lost spin given all
other spins and the orientation. Expose the orientation first
in a chain rule for $D_x$. Each subsequent spin contributes
at most its divergence when exposed last. Sum over the spins
and use exchangeability and the orientation bound $\log 2$.

Consequently it suffices for arbitrarily large fixed $K$ and
all sufficiently large $n$ to exhibit one averaged reference
at one optimizing pair of temperatures with
$$
 T(J_x-D_x/n)
  \ \le\ \frac E{2n}+S(J_a-2D_e/n)+\mathbb E_R L
                    +O_K(\sqrt n/\log^2 n).                         \tag{8}
$$
Use (7), drop the nonnegative last term and compare at the same
temperatures at order $k$, where the penalties cancel. The
normalized downward error is summable, and (2) of the completion
note allows $K$ to increase last. One may replace $\mathbb E_R L$
by any proved lower bound, including $T\mathbb E_R F$ in (3).
The full $SJ_a$ pays at least the signing entropy component
$2S D_e/n$ of the target. Only its **excess** helps with the
spin term. This is why an order-$\sqrt n$ decoder credit alone
does not settle (8).

## 4. A partial observation can improve the comparison

There is a second way to exploit a common observation. Keep
$t=n-k$ fixed. For a partial observation $z$ of the signs on
the first $k$ vertices define
$$
 F_m(z)=-S\log\mathbb E_{U_m}[\exp(-W_A/S)\mid z],
               \qquad m=k,n .
$$
Use the *same* observation procedure on both orders, querying only
the common edges. The next edge may depend arbitrarily on past
answers and on independent random coins. Include the history
and the coins in the transcript. Let $R_z,P_z$ denote the
probabilities of this transcript under $P_n,P_k$, conditional
on the coins. Put $H(z)=F_n(z)-F_k(z)$. For **every** stage
$$
 \begin{aligned}
 H(z)&=\Delta+S\log(P_z/R_z)\\
     &=S\log\mathbb E_{R}\left[e^{C_t(B)/S}\mid z\right].            \tag{9}
 \end{aligned}
$$
Indeed the fair transcript probabilities are equal at both
orders. The first equality follows by dividing the Gibbs
probabilities. The second follows by summing
$P_k(B)=R(B)e^{(C_t(B)-\Delta)/S}$ over the possible completions
of the transcript. At the full survivor, $H=C_t(B)$. If $z$
is the induced signing $D$ on $j$ fixed vertices,
$$
            H(z)=C_{n-j}(D)-C_{k-j}(D),\qquad C_0=0.
$$
All these costs use the original temperatures. In particular
an extra unobserved vertex gives $C_{t+1}(D)-C_1(D)$.

The likelihood ratio $P_z/R_z$ under $P_n$ is a positive
martingale starting at one. It is the conditional expectation
of the terminal ratio, by (9). Stopping at the first crossing
of $e^u$ gives
$$
 \Pr_{P_n}\left\{\max_z H(z)>\Delta+Su\right\}\le e^{-u}              \tag{10}
$$
along **one** procedure, even if we select its stage afterwards.
Likewise the minimum of $H$ under $P_k$ is at least $\Delta-Su$
except with probability $e^{-u}$ by reversing the ratio. This
permits arbitrary predictable orders. Choosing among $N$ separately
prescribed procedures after seeing the board costs $S\log N$
by a union bound. The empty transcript gives $\Delta$ itself
and would be circular as an estimate.

For any fixed or stopped transcript $\mathcal Z$ the improvement
in mean over simply keeping the entire survivor is exactly
$$
 \mathbb E_R[H(\mathcal Z)-C_t(B)]
      =S\mathbb E_{\mathcal Z\sim R}
          D(R(\cdot\mid\mathcal Z)\Vert P_k(\cdot\mid\mathcal Z))
      \ge0 .                                                        \tag{11}
$$
Subtract the two log ratios and average. Equivalently, over
**all** resamplings $\nu_z$ of the unobserved part of $B$,
$$
 H(z)=\max_{\nu_z}\{\mathbb E_{\nu_z}C_t(B)
                       -S D(\nu_z\Vert R(\cdot\mid z))\}.
$$
The maximizer is $P_k(\cdot\mid z)$ by (9). For instance an event
on the hidden row having conditional probability $p>0$ on which
$C_t\ge c$ gives $H\ge c+S\log p$. This works even for exponentially
rare rows when their gain pays for their probability. A choice
based on the best row alone would omit the logarithmic term.

This makes the exact test (8) stronger for any fixed partial
observation. For $t=1$ one may replace $\mathbb E_R L$ by (11)
since $\Delta-\mathbb E_R H=S D(R_{\mathcal Z}\Vert
(P_k)_{\mathcal Z})\ge0$, including the coins in the laws.
The two improvements cannot automatically be added. In particular
(11) already includes the divergence inside the observed sets,
whereas a uniform redraw in §2 loses the divergence to uniform.
One useful outstanding case hides the edges incident to one
more vertex and asks how far the two conditional row laws in
(11) separate. No bound here guarantees the excess needed in (8).
