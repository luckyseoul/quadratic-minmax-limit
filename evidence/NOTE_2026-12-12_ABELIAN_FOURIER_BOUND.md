# A Fourier obstruction to beating the conference constant

**Status.** Analytic proof, independent review pending. The original MO
limit is OPEN. This result concerns arbitrary signings in a chosen
abelian labeling. The proof uses only the finite Hales–Jewett theorem
as an external combinatorial input. The [Paley rate](NOTE_2026-12-12_PALEY_SATURATION.md)
is separate.

## 1. The bound

Let $G$ be a finite abelian group of order $m$, written additively,
with character group $\widehat G$. Write $v_b(x)=b(x)$ for the
character vector indexed by $b\in\widehat G$. For any real symmetric
zero-diagonal matrix $A$ indexed by $G$ define
$$
 D_b=\frac{v_b^*A v_b}{m\sqrt m},\qquad
 \Phi(A)=\tfrac12\max_{x\in\{\pm1\}^m}|x^TAx|.
$$
These are the diagonal entries of $A/\sqrt m$ in the orthonormal
character basis. They are real and $D_{-b}=D_b$. Translation invariance
of $A$ is unnecessary.

**Theorem.** For each integer $d\ge1$ there exists $\delta_d>0$,
independent of $G,A$, such that for every $s>0$ we have
$$
 \#\{b:|D_b|<s\}<\delta_d m
 \quad\Longrightarrow\quad
 \frac{2\Phi(A)}{m^{3/2}}\ \ge\ s\,\frac{d}{d+8}. \tag{1}
$$

Thus a fixed improvement below $1/2$ forces a positive fraction of
small Fourier diagonal entries in **every** abelian labeling, including
after arbitrary switches. More precisely, for $0<\epsilon<1$ take
$s=1-\epsilon/2$ and $d>16/\epsilon$. If
$2\Phi(A)/m^{3/2}\le1-\epsilon$, then at least $\delta_d m$ entries
have absolute value below $s$. The constant from this proof is small.
There is no claim that a positive fraction of small entries suffices
to beat $1/2$.

The proof first finds frequencies whose bounded integer combinations
all have the same sign of $D_b$ when the last nonzero coefficient is
one. A bounded function can then accumulate nearly unit mean square
using only those frequencies and their negatives. Independent rounding
recovers the quadratic value on the Boolean cube.

## 2. The finite coloring step

**Lemma.** Fix integers $d,B\ge1$. There is a $\delta>0$ with the following
property for every finite abelian group $K$. If fewer than $\delta|K|$
points are exceptional and the rest are colored with two colors, there
exist $b_1,\ldots,b_d$ in $K$ such that all the points
$$
 b_j+\sum_{i<j} a_i b_i,\qquad 1\le j\le d,\quad
 a_i\in[-B,B]\cap\mathbf Z                                      \tag{2}
$$
are nonexceptional and of a single color. Repetitions are allowed.

**Proof.** We give the finite argument to handle groups of bounded
exponent as well as cyclic groups. It is a version of the first-entries
construction in partition regularity. For integers $L,N\ge1$ set
$$
 V(N,L)=\{z\in[-L,L]^N\cap\mathbf Z^N:
             z\ne0,\ \text{the first nonzero coordinate of }z\text{ is }1\}.
$$
For each $k$ we construct $N,L$ so that every two-coloring of $V(N,L)$
has vectors $u_1,\dots,u_k$ for which each layer
$$
 \{u_j+\sum_{i>j} a_i u_i:\ |a_i|\le B,\ a_i\in\mathbf Z\} \tag{3}
$$
lies in $V(N,L)$ and is monochromatic. Different layers may have
different colors.

For $k=1$ take $N=L=1$. Suppose the claim holds for $k-1$ with
parameters $N',L'$. Set $L=(k-1)BL'$ and let the alphabet be the
finite box $T=[-L,L]^{N'}\cap\mathbf Z^{N'}$. Take $h$ from the
[finite Hales–Jewett theorem](https://opentext.uleth.ca/Ramsey/sec_HJ2.html)
for this alphabet and two colors, and put $N=1+hN'$.

Color a word of $h$ blocks in $T$ by the color after prepending a
coordinate 1. A monochromatic line has the form $u_1+E(t)$, $t\in T$,
where $u_1$ has leading 1, the fixed blocks of the line and zeros in
its variable positions. The linear map $E$ has leading zero, repeats
its argument in the nonempty set of variable blocks and vanishes in
the fixed blocks. It maps $V(N',L')$ into $V(N,L)$ because the first
nonzero entry is preserved. Pull the coloring back along $E$ and
apply induction. Take $u_2,\dots,u_k$ to be the images of the resulting
vectors. The layers with $j\ge2$ follow from linearity. The first
layer lies on the monochromatic line since each coordinate of every
sum of the $k-1$ preimages with coefficients of size at most $B$ has
absolute value at most $(k-1)BL'=L$. This proves the induction.

Use $k=2d-1$. Choose independent uniform $g_1,\dots,g_N$ in $K$ and
map $z$ to $\sum z_i g_i$. Each $z\in V(N,L)$ maps uniformly to $K$,
since one coefficient is 1. With $\delta=1/|V(N,L)|$ the union bound
gives a choice avoiding every exception on this finite set. Pull back
the two colors. At least $d$ layers have the same color. Set skipped
coefficients to zero, take the images of these $d$ generators and
reverse their order. This gives (2). QED.

## 3. Constructing a bounded function

Apply the lemma to $K=\widehat G$, $B=2^d$, with the exceptions of
(1) and the two signs of $D_b$. This fixes $\delta_d$. For some
$\sigma\in\{\pm1\}$ all frequencies (2) and their negatives have
$\sigma D_b\ge s$.

Start with $f_0=0$. Use independent uniform angles $\theta_j$ on
$[0,2\pi)$ and update pointwise on $G$ by
$$
 f_j=f_{j-1}+\frac{1-f_{j-1}^2}{2}
                  \operatorname{Re}(e^{i\theta_j}v_{b_j}). \tag{4}
$$
For $|t|\le1$ the increment is bounded by
$(1-t^2)/2\le1-|t|$, so $|f_j|\le1$. By Fourier multiplication, each
new term at stage $j$ has frequency
$\pm b_j+\sum_{i<j} a_i b_i$ with $|a_i|\le 2^{j-i}$.
Indeed a coefficient starts at $\pm1$ and at most doubles at each
subsequent squaring. The unchanged term retains its earlier
representation. All frequencies of $f_d$ are therefore allowed,
regardless of possible collisions in $K$.

At a fixed site, conditional on the past, the real part in (4) has
mean zero and second moment $1/2$. Write
$R_j=\mathbb E_{\theta,x}(1-f_j(x)^2)$ with $x$ uniform on $G$. Then
$$
 R_0=1,\qquad R_j=R_{j-1}-\tfrac18\mathbb E_{\theta,x}(1-f_{j-1}(x)^2)^2
       \le R_{j-1}-R_{j-1}^2/8.
$$
Taking reciprocals until a possible zero gives $R_j\le8/(8+j)$.
Fix angles so $f=f_d$ has $m^{-1}\|f\|_2^2\ge d/(d+8)$.

For $y\in G$ put $f_y(x)=f(x+y)$. If
$f=\sum_b c_b v_b$, character orthogonality gives
$$
 \frac{\sigma}{m^{3/2}}\mathbb E_y f_y^T A f_y
 = \sum_b |c_b|^2\sigma D_b
 \ge s\sum_b |c_b|^2\ge s\,\frac{d}{d+8}.
$$
Averaging over translations removes all off-diagonal Fourier entries
even when $A$ has no symmetries. For each $y$ take independent Boolean
coordinates with means $f_y(x)$. Zero diagonal makes the expected
quadratic form exactly $f_y^TA f_y$. The Boolean maximum in absolute
value dominates the signed average, proving (1). QED.

## 4. Scope for conference matrices and minimizers

Normalize a symmetric conference matrix $C$ of order $m+1$ by switching
its first row off the diagonal to ones. Suppose its remaining block
$B$ has entries $B_{xy}=h(x-y)$ on some finite abelian group of order
$m$. Then $B^2=mI-J$ and $B\mathbf1=0$. The character vectors diagonalize
$B$, so $D_b=\pm1$ except for the trivial character. By (1), first
holding $d$ fixed as $m\to\infty$ and then taking $d\to\infty$,
$$
 \frac{2\Phi(C)}{(m+1)\sqrt m}\longrightarrow1 .
$$
Here $\Phi(C)\ge\Phi(B)$ by averaging the extra sign, and the matching
upper bound is spectral. This includes all symmetric Paley matrices
over finite fields without a character-sum estimate.

**Stability for arbitrary signings.** Let $A$ be any signing of order
$m$ differing from such a block $B$ on $k$ undirected edges. In the
same character basis,
$$
 \sum_{b\in\widehat G}|D_b(A)-D_b(B)|^2
 \le\frac{\|A-B\|_F^2}{m}=\frac{8k}{m}.
$$
The left side keeps only the diagonal after a unitary change of basis.
Thus at most $1+8k/(m\eta^2)$ frequencies have $|D_b(A)|<1-\eta$.
For $k=o(m^2)$, (1) gives
$\liminf 2\Phi(A)/m^{3/2}\ge1$, by taking fixed $d$, $0<\eta<1$
and then sending $d\to\infty$ and $\eta\downarrow0$.
An upper bound on the perturbed matrix is not asserted.

**Different orders.** Delete $r$ vertices of $B$, change $k$ edges
within the survivor set, and adjoin $t$ arbitrary vertices to get $A'$
of order $n=m-r+t$. Zero-pad the edited survivor block back to order
$m$, obtaining $Z$. Its Boolean maximum equals that of the survivor
block, which is at most $\Phi(A')$ by averaging the new spins. Now
$\|Z-B\|_F^2=8k+r(2m-r-1)$. Thus for $0<\eta<1$,
$$
 \frac1m+\frac{8k+r(2m-r-1)}{m^2\eta^2}<\delta_d
 \quad\Longrightarrow\quad
 \frac{2\Phi(A')}{n^{3/2}}
 \ge \left(\frac mn\right)^{3/2}(1-\eta)\frac{d}{d+8}.
$$
In particular $r+t=o(m)$ and $k=o(m^2)$ still force
$\liminf \Phi(A')/n^{3/2}\ge1/2$.

For exact minimizers this excludes an entire neighborhood of these
cores along any subsequence with $\alpha_n\le1/2-c$ for fixed $c>0$.
The older [Paley frame estimate](NOTE_2026-10-11_MAX_PLUS_FRAME_IDENTITY_ALL_P.md)
already treats proximity to square-order Paley matrices. The new
argument requires neither projective symmetry nor exact Boolean
eigenvectors. It supplies no proof that a minimizer admits a labeling
with few small Fourier diagonal entries. That is the unresolved step
in using (1) to prove the value $1/2$.
