# From single exchanges to the best repair

16 December 2026. Analytic draft for independent review.

**Result.** On any fixed noisy survivor of order $m\ge6$, allow at
most $r$ sign reversals fixed before the noise. Whenever adding,
dropping or exchanging one edit fails to help, the loss compared
with the best allowed list is at most $O(r/\sqrt{mq})$. This holds
even in comparison with a **fractional** list. The bound uses the
[rare-edge estimate](NOTE_2026-12-16_RARE_EDGES.md#5-one-list-of-prices-for-all-edits-fixed-before-the-noise)
only for **one or two** reversals on the current signing.

For the [one-deletion comparison](../GOAL.md) this permits
$r=O_q(n/\log^2 n)$ edits. One can also certify an upper bound on
the best repair using a single rule for responding to the random
survivor. The rule may depend on the realized noise. The list of
edits cannot.

## 1. A certificate from any response

Let $A$ be any complete signing of order $m$, and $B$ its noisy
version with independent flip probabilities $0\lt q\le1/2$.
A response is a signed spin product $y_{ij}=s x_i x_j$ with
$s,x_i=\pm1$. Write $\Phi(B)=\max_y B\cdot y$, counting each edge
once. Use the same definition for real edge weights. For an integer
$0\le r\le\binom m2$ put
$$
 \begin{aligned}
 \mathcal P_r&=\{t:0\le t_e\le1,\ \sum_e t_e\le r\},\\
 F(t)&=\mathbb E\Phi(((1-2t_e)B_e)_e),\qquad
 G(t)=F(0)-F(t),\\
 g_r&=\max_{|S|\le r}G(\mathbf1_S),\qquad
 g_r^*=\max_{t\in\mathcal P_r}G(t).
 \end{aligned}                                                     \tag{1}
$$
A point $t$ is fixed before $B$. Write $S$ for its indicator
where the meaning is clear. The score $F(S)$ is exactly the
expected score after the template edits, since reversals commute.
The function $G$ is concave and piecewise linear on the box.

For **any** rule choosing $y$ from $B$, including a randomized rule,
put
$$
 D_y=\mathbb E[\Phi(B)-B\cdot y],\qquad
 w_e(y)=2\mathbb E[B_e y_e],\qquad
 U_r(y)=D_y+\operatorname{Top}_r(w(y)),                              \tag{2}
$$
where $\operatorname{Top}_r$ adds up to $r$ largest positive entries.
For every $t\in\mathcal P_r$,
$$
      G(t)\le D_y+w(y)\cdot t\le U_r(y).                             \tag{3}
$$
The first inequality tests that response on the modified board.
The second follows by filling the largest positive coordinates
first. A single rule thus upper bounds **all** allowed savings.
For the rule $y_S$ that maximizes on the edited board $B^S$,
the first inequality is an equality at $t=S$. This rule uses
only responses of deficit at most $4|S|$ on $B$. Indeed at most
$2|S|$ points can change for either of two responses.

## 2. Why tiny moves suffice

Let $S$ have size at most $r$. Its neighbors result from adding
one element when space remains, dropping one, or replacing one
by another. Suppose that
$$
              G(S')-G(S)\le\eta\quad\text{for every neighbor }S',
                 \qquad \eta\ge0.                                  \tag{4}
$$
Then for an absolute constant $C$,
$$
  G(S)\le g_r\le g_r^*\le U_r(y_S)
             \le G(S)+r\big(\eta+C/\sqrt{mq}\big).                   \tag{5}
$$

**Proof.** Write $w=w(y_S)$. On the current template $A^S$, the
prices of testing the old winner are $w_e$ outside $S$ and $-w_e$
inside $S$. Their sum over the one or two changed positions equals
$w\cdot(\mathbf1_{S'}-\mathbf1_S)$. The
[first line of (6) in the pricing bound](NOTE_2026-12-16_RARE_EDGES.md#5-one-list-of-prices-for-all-edits-fixed-before-the-noise)
gives
$$
 0\le w\cdot(\mathbf1_{S'}-\mathbf1_S)-[G(S')-G(S)]
                \le C/\sqrt{mq}.                                   \tag{6}
$$
This use of the estimate is legitimate at **every fixed** $S$.
It needs no estimate for independent noise on a board with
fractional coefficients.

Let $R$ realize $\operatorname{Top}_r(w)$. Pair as many members of
$S\setminus R$ with members of $R\setminus S$ as possible. Take
their exchanges and the remaining individual drops or additions.
Each move by itself is feasible from $S$. If additions remain then
$|S|\lt |R|\le r$. Their direction vectors sum to
$\mathbf1_R-\mathbf1_S$, and their count is at most $r$. Thus
$$
 U_r(y_S)-G(S)=w\cdot(\mathbf1_R-\mathbf1_S)
        \le r(\eta+C/\sqrt{mq}).
$$
This proves (5). All comparisons use the same winner, even for
moves that conflict when performed one at a time.

For $\eta\gt0$ start at the empty set and take any available move
improving by more than $\eta$. Since $G(S)\le2r$, this takes at
most $2r/\eta$ moves. This counts calls to an expected-score
oracle up to the cost of scanning the neighborhoods. Evaluating
the oracle exactly may still be expensive. With additive error
$\delta$ in each computed difference, take moves whose computed
gain exceeds $\eta+\delta$. The same count holds and the final
bound uses $\eta+2\delta$ in (5), provided all the errors obey
that tolerance.

## 3. An equivalent obstruction in terms of responses

Taking $S$ to be a best integral list in (5) gives
$$
 g_r\le g_r^*\le
 \min_{y:\ \Phi(B)-B\cdot y\le4r} U_r(y)
       \le g_r+C r/\sqrt{mq}.                                      \tag{7}
$$
The middle minimum can use just deterministic rules satisfying
the deficit condition for every $B$. Allowing arbitrary responses
without the condition still gives the two outside bounds, by (3).
A minimizing rule for (2) need not optimize on the unedited board.
It can pay some deficit to reduce the biggest positive entries.

Now take $A$ in (1) to be the restriction at vertex $i$ of a
minimizing order-$n$ template for $P_q$. Write $m=n-1$,
$M=M_q(n)$ and $h_i=M-F_i(0)$, with $i$ subscripts denoting
the corresponding survivor problem. For any allowed integral edit,
$$
             M-M_q(n-1)\ge h_i+G_i(S).
$$
At fixed $q$ put $E_n=\sqrt n/\log^2 n$ and
$r=O_q(n/\log^2 n)$. Up to changing the constant in an $O_q(E_n)$
allowance, the following tests on that **same survivor** are
equivalent. The required lower bound in each is $3M/(2n)-O_q(E_n)$.

* $h_i+G_i(S)$ for some allowed integral list.
* $h_i+G_i(t)$ for some fractional list in $\mathcal P_r$.
* $h_i+G_i(S)$ at **any** stopping point (4) with
  $\eta=O_q(1/\sqrt n)$.
* $h_i+D_y+\operatorname{Top}_r(w(y))$ for **every** response
  rule on that survivor of pointwise deficit at most $4r$.

Use (5) and (7). The existential quantifier over vertices is outside
each test. At $r=0$ the tests reduce to the unedited comparison.
The last test can seek a tradeoff between the cost of moving off
a winner and the cost of making many edge correlations small. It
is essential to keep the **mean signed** correlations in (2),
before taking their positive parts.

If one of the tests holds at a suitable vertex for every large
order and arbitrarily small fixed $q$, the
[convergence argument](../GOAL.md) applies. No claim is made that
a list within this budget exists. At $r$ proportional to $n$ the
error in (5) can itself be of order $\sqrt n$. At order ten,
[an exact example](deletion_game_20261215/README.md#an-exact-four-edit-barrier)
already precludes zero loss at every stopping point.
