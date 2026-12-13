# A square-root extension test using separated stable states

13 December 2026. Research proof for independent review. The original
limit is open. The obstruction below is necessary for each individual
nondecreasing step. The extension result has a hypothesis on the
geometry of the stable states.

## 1. A necessary condition on actual minimizers

Write $Q_A(x)=x^TAx/2$, $F=\Phi(A)=\max_x|Q_A(x)|$ on the sign cube,
$m_n=\min_A\Phi(A)$ and $\alpha_n=m_n/n^{3/2}$ for complete symmetric
zero-diagonal signings $A$ of order $n$. Call $x$ stable if for some
$\sigma=\pm1$ all $\sigma x_i(Ax)_i\ge0$. Identify $x$ and $-x$,
and write $D_x=F-|Q_A(x)|$. That stable orientation realizes
$|Q_A(x)|$ by summing the inequalities.

**Theorem.** Suppose $m_{n+1}\ge m_n+r$, $r>0$. For **every** minimizer
at order $n$, there are integers $s\ge0$ and $\ell\ge1$ with the
following property. Set
$$
 t=2^s r,\quad d=n4^{-\ell},\quad
 b=\frac{d}{64(s+1)^2(\ell+1)^2},\quad k=\lfloor b\rfloor.
$$
Even after projecting away **any** subspace $V$ of dimension at most
$k$, one can find more than
$$
        b\exp\!\left(\frac{t^2}{2048\,d\,(\ell+1)^5}\right)             \tag{1}
$$
stable classes with
$$
 t\le r+D_x<2t,\qquad r+D_x\le n,\qquad
 \min_{\pm}\|P_{V^\perp}(x\pm y)\|_2>\sqrt d\quad(x\ne y).               \tag{2}
$$
The scales are chosen before the subspace. The witnesses can depend on
the subspace. In particular their ordinary Hamming distances up to a
global sign exceed $d/4$.

For the original limit the relevant choice is
$r=r_n=m_n((1+1/n)^{3/2}-1)$. Here $r_n/\sqrt n$ stays bounded above
and bounded away from zero by [the reviewed bounds](../CORE.md).
Thus (1)–(2) are necessary at every step with
$\alpha_{n+1}\ge\alpha_n$. The same assertion applies to an individual
signing at any $r$ for which no incident sign row costs strictly less
than $r$. The proof produces a row under the negation of the condition
and keeps **all** old entries.

There is a useful dichotomy along any infinite sequence of such steps.

* If the two witness indices stay bounded on a subsequence, there are
  $\Omega(n)$ stable classes at deficit $O(\sqrt n)$ with pairwise
  distance $\Omega(n)$, still separated in Euclidean norm by
  $\Omega(\sqrt n)$ after removing any subspace of sufficiently small
  fixed positive relative dimension.
* If $s+\ell\to\infty$, the required count divided by $n$ tends to
  infinity. The logarithm of that ratio is at least
  $c\,4^{s+\ell}/(\ell+1)^5$ eventually, with an absolute $c>0$.
  This follows by taking logs in (1), since the losses from $b/n$
  are $O(1+\ell+\log(s+1))$.

In particular a single large jump $m_{n+1}-m_n\ge\delta n$ for fixed
$\delta>0$ requires $\exp(\Omega_\delta(n))$ classes separated at
linear distance after arbitrary projections of rank loss
$\Omega_\delta(n)$ (with a sufficiently small constant). Here
$t\le n$ bounds $s$ and (1) together with the cube size bounds $\ell$.

## 2. What the test adds

The [stable-state identity](NOTE_2026-09-23_STABLE_STATE_EXTENSION_REDUCTION.md)
gives the exact cost of appending $a\in\{\pm1\}^n$:
$$
 \Phi(A+a)-F=\max_{x\ {\rm stable}}\bigl(|a\cdot x|-D_x\bigr).           \tag{3}
$$
Indeed the added spin chooses the orientation of its linear term.
For each fixed orientation, flipping a site with negative oriented
field raises the old oriented score by at least two by integrality
and costs at most two in absolute linear score. Repetition ends at a
stable state. This is why the proof has to treat positive deficits too.

The [reciprocal-square test](NOTE_2026-09-24_KOMLOS_ONE_VERTEX_EXTENSION.md)
uses a sum over individual active classes. The
[nullspace test](NOTE_2026-09-28_LOW_DIMENSIONAL_NULLSPACE_EXTENSION.md)
uses one approximating space and a final independent rounding on the
fractional coordinates. Here we change the space with the scale, and
pay for differences between representatives. The
[deletion theorem](NOTE_2026-12-13_DELETION_AND_PACKING.md) concerns
near-maximizers at orders with a restriction hypothesis. It does not
require one-spin stability. The [entropy bound](NOTE_2026-12-13_ENTROPY_AND_EXTENSION.md)
counts all high states and gives a linear one-row upper bound.
We do not assume either December result.

**Example of the scope.** Consider any sequence of signings. Suppose
for fixed $C,p>0$ the number of stable classes of deficit at most $u$
is at most $n^C\exp(Cu/\sqrt n)$ for $0\le u\le n$. Suppose also that
those of deficit at most $\sqrt n\log n$ are covered, up to global
sign, by at most $n^{1-p}$ Hamming balls of radius $n^{1-p}$.
Then the minimum extension cost is $o(\sqrt n)$.

To prove this, fix any $\eta>0$ and suppose a row costing less than
$r=\eta\sqrt n$ fails to exist on a subsequence. By (1) and the
count bound, with $V=0$,
$$
 \frac{\eta^2 4^{s+\ell}}{2048(\ell+1)^5}
 \le C\log n+2C\eta\,2^s+O(1+\ell+\log(s+1)).
$$
This forces $4^s=O_\eta(\log n)$ and $\ell=O_\eta(\log\log n)$,
where constants may also depend on $C$. Indeed
$4^\ell/(\ell+1)^5$ has a positive infimum and grows at least as
a constant times $2^\ell$, so the linear term in $2^s$ and the last
error can be absorbed into half the left side plus a constant.
Thus $2t<\sqrt n\log n$ eventually and both $d$ and $b$ are at least
$n/(\log n)^{O_\eta(1)}$. Each ball then contains at most one witness,
contradicting (1). This proves the example. The hypotheses allow
polynomially many tight states in the balls and exponentially many
states in more distant deficit ranges. They have not been verified for
the minimizers.

## 3. Partial rounding with exact linear constraints

We include the short walk argument to specify the constants.
This is the usual partial coloring method with a subspace of directions
held fixed. Let $z\in[-1,1]^m$, and let $W\subseteq\mathbb R^m$ have
dimension at most $m/16$. For a finite list of vectors $v_i$ and numbers
$u_i\ge0$ suppose
$$
                \sum_i 2e^{-u_i^2/8}\le m/8 .                          \tag{4}
$$
There is $z'$ in the cube with at least half its coordinates integral
(equal to $1$ or $-1$), with $z'-z\perp W$ and
$$
          |v_i\cdot(z'-z)|\le u_i\|P_{W^\perp}v_i\|_2
                           \quad\text{for every }i.                   \tag{5}
$$

For a proof, start at $z$ and run standard Brownian motion projected
onto $W^\perp$. Whenever a coordinate hits a cube face, hold that
coordinate fixed. When a bound (5) is hit, also restrict subsequent
increments to the kernel of that functional. Include all starting
equalities at time zero, dropping identically zero projected vectors.
The resulting motion is defined by successive orthogonal projections,
with finitely many constraint additions, up to time 4. At zero
remaining dimension keep the position fixed.

For a fixed $i$ the scalar displacement is a continuous martingale
with quadratic variation at most $4\|P_{W^\perp}v_i\|_2^2$.
The probability of hitting either bound by time 4 is at most
$2e^{-u_i^2/8}$. Indeed for one sign stop the exponential martingale
$\exp(\lambda M-\lambda^2\langle M\rangle/2)$ at the hit or time 4
and optimize over $\lambda>0$. This formula also follows by conditioning
on the successive starts of the projected Brownian segments.
For $u_i=0$ use the trivial probability bound. The expected number
$B$ of inequalities hit is therefore at most $m/8$.

Let $J$ be the number of coordinates frozen by time 4. At each time
the dimension of motion is at least $m-\dim W-J-B$, using the final
counts. The expected squared norm of the final point equals
$\|z\|_2^2$ plus the expected time integral of that dimension, by
the coordinate second-moment identity for Brownian motion stopped
at bounded times. Thus
$$
 m\ge4(m-\dim W-\mathbb E J-\mathbb E B).
$$
In particular $\mathbb E J\ge9m/16$. Some outcome proves (5) with at
least half the coordinates frozen. This is an existence argument.

## 4. Building the row

Fix $r>0$. Drop all classes with $D_x+r>n$, which satisfy the desired
strict inequality for every sign row. Group the rest by the index $s$
in (2). Denote the group by $\mathcal X_s$ and set $t_s=2^s r$.
For every $\ell\ge1$ set $d_\ell=n4^{-\ell}$ and
$b_{s\ell}=d_\ell/(64(s+1)^2(\ell+1)^2)$.

Suppose the obstruction fails. Then for each nonempty group and level
there is a subspace $V_{s\ell}$ of dimension at most $\lfloor b_{s\ell}\rfloor$
such that a maximal set of classes separated as in (2) has size
$P_{s\ell}$ satisfying
$$
 P_{s\ell}\le b_{s\ell}
 \exp\!\left(\frac{t_s^2}{2048\,d_\ell(\ell+1)^5}\right).              \tag{6}
$$
Use such a set as centers. Maximality gives a cover at radius
$\sqrt{d_\ell}$ in the projected distance up to sign. For all
sufficiently large $\ell$, the allowed dimension is zero and the radius
is less than one, hence every class is a center. The use of arbitrarily
fine levels below can therefore be stopped at a finite common level.

Begin the row at zero. In a phase let $J$ be its $m$ still fractional
coordinates. Use the levels starting at the **first** $h\ge1$ with
$d_h\le m$, so $m\le4d_h$. On $J$ require all changes to be orthogonal
to the space $W$ spanned by the restrictions of the $V_{s\ell}$ for
all $s$ and $\ell\ge h$. This is affordable since
$$
 \dim W\le\sum_{s\ge0}\sum_{\ell\ge h} b_{s\ell}
 \le\frac m{64}\sum_{s\ge0}\frac1{(s+1)^2}
               \sum_{\ell\ge1}\frac1{(\ell+1)^2}<m/16 .
$$

For each center at level $h$ take the link vector to be the center
itself. For each finer center subtract a representative of its parent
at the preceding level of the same group, choosing the parent and its
sign to realize the covering bound. Each restricted link $v$ at level
$\ell$ satisfies
$$
                 \|P_{W^\perp}v\|_2\le2\sqrt{d_\ell}.                  \tag{7}
$$
For the first level use $\sqrt m\le2\sqrt{d_h}$. For a finer link,
before restriction it differs from a vector in $V_{s,\ell-1}$ by a
vector of norm at most $\sqrt{d_{\ell-1}}=2\sqrt{d_\ell}$.
Restriction cannot increase that norm and the restricted subspace is
included in $W$. This permits unrelated subspaces at different levels.

Use the same threshold on all links of a group and level,
$$
       u_{s\ell}=\sqrt{8\log_+(P_{s\ell}/b_{s\ell})},
       \qquad \log_+ x=\max(0,\log x).
$$
Their total contribution to (4) is at most $2b_{s\ell}$, including
when $u_{s\ell}=0$. Summing gives at most $m/8$. Apply §3 to the
fractional coordinates and keep all other entries fixed. This halves
the number of fractional coordinates or better. Repeat to obtain a
sign row $a$.

In each phase any original class is the endpoint of a chain of links,
up to signs, starting at level $h$. Its change in inner product is at
most the sum of (5) along that chain. Level $\ell$ can be used only
while $m\ge d_\ell$ and therefore in at most $2\ell+1$ phases. This
gives the finite test, with a convergent infinite sum as a convenient
upper estimate,
$$
 |a\cdot x|\le\sum_{\ell\ge1}
  2(2\ell+1)\sqrt{8d_\ell\log_+(P_{s\ell}/b_{s\ell})}
       \qquad (x\in\mathcal X_s).                                    \tag{8}
$$
By (6) the right side is at most
$$
 \frac{t_s}{8}\sum_{\ell\ge1}\frac{2\ell+1}{(\ell+1)^{5/2}}
 \le \frac{t_s}{4}\sum_{\ell\ge1}(\ell+1)^{-3/2}
 \le \frac{t_s}{2}.
$$
We used $\sum_{j\ge2} j^{-3/2}\le\int_1^\infty v^{-3/2}\,dv=2$.
Consequently $|a\cdot x|<r+D_x$ for every class. Equation (3)
proves the theorem by contraposition.

## 5. Orders where separation is forced even after old edges change

Write $\Delta_n=m_{n+1}-m_n$. If an order-$n$ signing has
$F\le m_n+\Delta_n-r$, every one-row extension costs at least $r$.
Thus (1)–(2) apply even after changing **any**
$\lfloor(\Delta_n-r)/2\rfloor$ edges of any optimizer when
$0<r\le\Delta_n$. Each edit increases the old score by at most two.
The witness scales may depend on the edited signing.

Here are two unconditional consequences.

1. For every large $N$, at least $\sqrt N/100$ indices $n\in[N,4N)$
   satisfy (1)–(2) at $r=0.40\sqrt n$ for every signing obtainable by
   changing at most $\lfloor0.01\sqrt n\rfloor$ edges of a minimizer.
   Indeed $\sum_{n=N}^{4N-1}\Delta_n=m_{4N}-m_N>2N^{3/2}$
   eventually by $8/\pi-1/2>2$. The sum of $0.42\sqrt n$ over the
   same interval is at most $0.42(14/3)N^{3/2}=1.96N^{3/2}$.
   As $\Delta_n\le n\le4N$, at least $\sqrt N/100$ increments must
   exceed $0.42\sqrt n$. Apply the edit bound.

2. Fix $0<\epsilon<1/4$. There are arbitrarily large $N$ for which
   at least $\epsilon\sqrt N/5$ indices in the same interval satisfy
   (1)–(2) at $r=r_n-\epsilon\sqrt n$, even after
   $\lfloor\epsilon\sqrt n/4\rfloor$ arbitrary edits of a minimizer.
   To see this, take a sequence $N$ with $\alpha_{4N}$ approaching
   the limsup. Such a sequence exists by rounding orders up to a
   multiple of four and using monotonicity of $m_n$. Then
   $\alpha_{4N}-\alpha_N\ge-o(1)$. For any index with
   $\Delta_n<r_n-\epsilon\sqrt n/2$, the normalized increment is
   at most $-\epsilon/(10N)$ for all large $N$, by
   $$(\alpha_{n+1}-\alpha_n)=(\Delta_n-r_n)/(n+1)^{3/2}.$$
   At all other indices it is at most $1/\sqrt N$. If there were
   fewer than $\epsilon\sqrt N/5$ of these other indices the sum
   would be at most $-\epsilon/10+o(1)$, a contradiction. The edit
   bound now applies, since $r_n-\epsilon\sqrt n>0$ eventually.

In particular the packing requirement arbitrarily close to the neutral
coefficient from below is compatible with convergence. The count of
indices here does not give a positive density of increasing steps.

## 6. The outstanding comparison

Establishing (6) at $r_n$ on even a single minimizer for every sufficiently
large order would force eventual decrease of $\alpha_n$ and convergence.
It would suffice to do so with $r_n+\rho_n$ and
$\sum_n\rho_n/(n+1)^{3/2}<\infty$ for nonnegative $\rho_n$, by summing
the resulting upper bounds on positive normalized increments.
No such all-orders estimate on the projected packing numbers is known
here. Failure of (6) alone gives no lower bound on the true extension
cost. The theorem does not establish that minimizers alternate between
the two regimes in §1 or that either regime entails oscillation.
