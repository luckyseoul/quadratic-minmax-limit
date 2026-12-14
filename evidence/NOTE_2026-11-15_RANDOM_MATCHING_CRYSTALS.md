# Crystals die in random-matching Hadamard matrices; the flat symmetric gadget keeps them

2026-11-15. Claude Opus 5.5 (`claude-opus-5-5`), same session as the 11-13
note (Fable 5.2 earlier in the session). Asked for a new route aimed at the
limit itself.

**Status.** The original MO limit is still OPEN. Nothing below was entered in
`src/original_mo_status.py`. Draft; independent review pending. The note is
about the bilinear twin of the MO constant and about why its symmetry-free
mechanism does not transfer to signings.

- Proved: Proposition 1 (exact recursion), Corollary 2 (finite order, by
  Markov), Lemma 3 (identity), Proposition 4 and Corollary 5 (symmetric
  gadget).
- Exact certificates: §2, in rational arithmetic, cross-checked by exhaustive
  enumeration of the ensemble at orders 4 and 8.
- Numerical observations, not bounds: §3, Observation 6.
- Conjecture and open targets: §6, §7.

No cross-order bound for `m_n` is claimed and no amplification is attempted.
The 2026-09-13 instruction on Hadamard routes stands: the gadget of §5 is
recorded only as an obstruction, and no gadget family was scanned.

**Dedup check.** `*.md` and `*.py` searched for `random matching`,
`random-matching`, `bent`, `crystal`, `glass`, `Berlekamp`, `quadrupl`,
`[[A, A, B, B]`. On file: the Gale--Berlekamp order of magnitude
(`NOTE_2026-09-02_CUT_CODE_SPHERICAL_LIMIT_AUDIT.md`, arXiv:2111.00445);
"crystalline" for Paley and lift matrices (11-11 and 11-12 notes); the Haar
first moment `sqrt(15)/8` for Haar conjugates (ROM note, Lemma 1). Not on
file: a random ensemble of Hadamard (sign) matrices, any count of crystals,
the gadget of §5.

## 0. The object and the implication

For an `N x N` sign matrix `B` put `b(B) = max_{x,y} x^T B y = max_y |By|_1`.
For a Hadamard matrix `|Hy|_1 <= sqrt(N) |Hy|_2 = N^(3/2)`, with equality iff
`|(Hy)_i| = sqrt(N)` for every `i`. Call such a `y` a **crystal** of `H`. For
Sylvester's matrix the crystals are the bent functions. The Gale--Berlekamp
minimum `F(N) = min_B b(B)` lies between `sqrt(2/pi) N^(3/2) (1+o(1))` and
`N^(3/2) (1+o(1))`; whether `F(N) >= (1+o(1)) N^(3/2)` is open (Dumitrescu,
arXiv:2412.16994, §5.3).

The two problems have the same shape. Every known upper construction is a
flat matrix with crystals or near-crystals: Sylvester (bent functions),
Paley (Theorem S of the 11-13 note). A constant below the ceiling needs flat
matrices without near-crystals. The ROM note proved this for Haar conjugates,
which are not sign matrices; the 11-13 entry asked for candidates "with no
such symmetry".

Implication tested here: *removing symmetry by random permutations removes
crystals.* For Hadamard matrices there is a natural ensemble to test it on,
and the test is exact. For signings it fails for a structural reason (§5).

## 1. The ensemble and the exact recursion

    H_1 = [1],     H_2N = [[A, P B], [A, -P B]],

with `A`, `B` independent copies of `H_N` and `P` a uniform `N x N`
permutation matrix. `H_2N H_2N^T = 2N I`, so every `H_N` (`N = 2^k`) is
Hadamard. Sylvester's matrix is the member with `P = I` at every level.

Write `type(w)` for the multiset of `|w_i|` and

    X_N(tau) = E #{ y in {+-1}^N : type(H_N y) = tau }.

**Proposition 1 (exact recursion).** For `y = (y0, y1)`, `a = A y0`,
`b = B y1`,

    H_2N y = (a + P b, a - P b),      {|s+t|, |s-t|} = {|s| + |t|, ||s| - |t||},

so `type(H_2N y)` is a function of `type(a)`, `type(b)` and the table
`T = (t_ij)` counting the magnitude-`u_i` entries of `a` that `P` matches
with magnitude-`v_j` entries of `b`. For row counts `r_i` and column counts
`c_j`, a uniform `P` gives

    P(T) = prod_i r_i! prod_j c_j! / (N! prod_ij t_ij!),

and therefore

    X_2N(tau) = sum_{alpha, beta} X_N(alpha) X_N(beta) sum_{T : margins alpha, beta, type(T) = tau} P(T).

*Proof.* `A`, `B` and `P` are independent and `y0`, `y1` range independently
over the cube. The number of permutations that realise `T` is
`prod r_i! prod c_j! / prod t_ij!`. QED.

`scripts/random_matching/rm_lib.py` runs this in exact rationals. Checks:
`sum_tau X_N(tau) = 2^N` for every `N <= 32` (166 types at order 32), and
exhaustive enumeration of the ensemble at orders 4 and 8 (all `A`, `B`, `P`)
reproduces `X_4` and `X_8` exactly.

**Crystal reduction.** A crystal at order `4M` has
`|a| + |b| = ||a| - |b|| = 2 sqrt(M)` in every matched pair, so `a` and `b`
are half-flat (`M` entries `+-2 sqrt(M)`, `M` zeros) and `P` must carry the
nonzero set of `b` onto the zero set of `a`. Hence, exactly,

    X_4M(flat) = X_2M(half-flat)^2 / C(2M, M).

The half-flat count at order `2M` is computed by following only the
magnitudes that can produce it (`chain_flat`); the identity above is
asserted in every run.

## 2. Exact values

    N     E #crystals of H_N         Sylvester member (bent functions, OEIS A004491)
    4     8                           8
    16    896/5 = 179.2               896
    64    17.534176...                5,425,430,528
    256   1.3802555 x 10^-19          99,270,589,265,934,370,305,785,861,242,880  (about 2^106.3)

    half-flat images:  X_8 = 112,  X_32 = 9175400192/89375 = 102,661.8,  X_128 = 1.8182052 x 10^9

Exact numerators and denominators: `evidence/random_matching_20261115/exact_counts.json`.

**Corollary 2.** In the random-matching ensemble,
`P(b(H_256) = 256^(3/2)) <= 1.381 x 10^-19`.
*Proof.* Markov's inequality on the crystal count. QED.

Per coordinate, `log2 X(half-flat) / N` is `0.851`, `0.520`, `0.240` at
orders 8, 32, 128. A crystal at the next order needs this above about one
half (`C(2M, M)` is about `2^(2M)`): it is just above at 32, which gives
`X_64 = 17.5`, and far below at 128, which gives `10^-19` at 256. The
Sylvester member of the same ensemble keeps about `2^106` crystals at 256.
At these orders crystals are a property of the identity permutations, not of
Hadamard matrices.

Order 1024 (`crystals.py 5`) did not finish: the order-64 step with nine
admissible magnitudes ran 25 minutes on 2 cores. Nothing above depends on it.

## 3. Monte Carlo check

`scripts/random_matching/mc_check.py 600 2000`, seed 20261115, brute force
on sampled matrices:

- Order 16, 600 matrices, full histogram over all `2^16` vectors: each of
  the 10 types within 3% of `X_16`; crystals 174.3 against 179.2.
- Order 32, 4000 matrices: half-flat images 101,747 +- 1,623 against
  102,661.8.
- Order 64, 2000 matrices: crystals 14.6 +- 2.3 against 17.53. 89.9% of the
  matrices have none and one has 2624. The count is heavy-tailed (crystals
  come in sign orbits of size at least four), so the sample mean converges
  slowly.

## 4. The one-level identity for near-crystals

**Lemma 3.** Let `alpha, beta` be non-negative vectors of length `N` with
`sum alpha^2 + sum beta^2 = 2N`, and `M = max(alpha, beta)`,
`m = min(alpha, beta)` entrywise. Then

    sum_nu [ (M_nu - sqrt 2)^2 + m_nu^2 ] = 4N - 2 sqrt(2) sum_nu M_nu.

*Proof.* `sum (M^2 + m^2) = sum (alpha^2 + beta^2) = 2N`; expand the
square. QED.

With `alpha = |a| / sqrt(N)` and `beta = |P b| / sqrt(N)` one has
`|H_2N y|_1 = 2 sqrt(N) sum M`. So `|H_2N y|_1 >= (1 - delta)(2N)^(3/2)` iff
`sum [(M - sqrt 2)^2 + m^2] <= 4 delta N`: a near-crystal at `2N` is, up to
`l2` mass `4 delta N`, a pair of near-half-flat children whose supports `P`
makes nearly complementary. This is the one-level step that a near-crystal
version of §2 has to iterate.

## 5. The symmetric side: why it does not transfer

**Proposition 4 (quadrupling identity).** For symmetric `A`, `D` (any
diagonal) and any `B`, all of order `q`, let

    Q(A, D, B) = [[A,   A,   B,  B],
                  [A,   A,  -B, -B],
                  [B^T, -B^T, D, -D],
                  [B^T, -B^T, -D, D]].

For `x = (x1, x2, x3, x4)` put `p = (x1+x2)/2`, `p' = (x1-x2)/2`,
`s = (x3+x4)/2`, `s' = (x3-x4)/2` (vectors in `{0, +-1}^q`; `p` and `p'`
have complementary supports, and so do `s` and `s'`). Then

    x^T Q x = 4 [ p^T A p + s'^T D s' + 2 p'^T B s ].

If `A^2 = D^2 = qI` and `B B^T = qI`, then `Q^2 = 4qI` for every row and
column permutation of `B`. For sign blocks, `Q - diag(Q)` is then a
signing of order `4q`. The diagonal perturbation has operator norm one,
so the signing is asymptotically flat. The exact square identity is for `Q`.

*Proof.* With `1 = (1,1)^T` and `u = (1,-1)^T`,

    Q = [[1 1^T (x) A,  u 1^T (x) B], [1 u^T (x) B^T,  u u^T (x) D]].

The diagonal blocks give `(x1+x2)^T A (x1+x2) = 4 p^T A p` and
`(x3-x4)^T D (x3-x4) = 4 s'^T D s'`; the two off-diagonal blocks give
`2 (x1-x2)^T B (x3+x4) = 8 p'^T B s`. For the square, `1^T u = 0` kills the
off-diagonal blocks, and `1 1^T + u u^T = 2 I_2` turns each diagonal block
into `2q (1 1^T + u u^T) (x) I = 4q I`. QED.

Checked exhaustively for random blocks of orders 1 to 3 (18 cases), and with
Sylvester blocks of orders 4 and 16 under random permutations of `B`
(`symmetric_checks.py`).

**Corollary 5 (inheritance).** If `p, s'` in `{+-1}^q` are crystals of `A`
and `D` (`p^T A p = s'^T D s' = q^(3/2)`), then `x = (p, p, s', -s')` has
`x^T Q x = 8 q^(3/2)` for every `B` and every permutation of it.
For symmetric Hadamard `A,D` and Hadamard `B`, this is
`lambda_max(Q) |x|^2`. More generally under these Hadamard hypotheses
and `lambda_max(A) = lambda_max(D) = sqrt(q)`, maximizing separately
in `p,s'` gives `rho(Q) >= (rho(A) + rho(D)) / 2`, with
`rho(M) = max_x x^T M x / (lambda_max(M) n)`.

*Proof.* `x1 = x2 = p` gives `p' = 0`, and `x3 = -x4 = s'` gives `s = 0`;
apply Proposition 4. QED.

So a random permutation of `B` cannot remove crystals from this gadget: they
pass up through the `1 1^T (x) A` and `u u^T (x) D` blocks without using `B`,
and the order-1 seed `[1]` is crystalline. In §1 a crystal at `2N` needs the two
halves to agree through `P`; here it does not.

**Observation 6 (the recursion without the gadget is not flat).**
`S_2N = [[S_N, H_N], [H_N^T, S'_N]]`, with `S_N`, `S'_N` independent copies
from the same recursion, `H_N` random-matching and `S_1 = [0]`, is a signing
at every order `2^k` and has no inheritance. It is not flat: at `n = 2048`,
`lambda_max / sqrt(n-1) = 1.74` and the fourth spectral moment is `1.667`.
The value `5/3` is the free-CLT prediction: level `j` adds a free `+-1`
component of variance `2^-j`, so `kappa_4 = -sum_{j>=1} 4^-j = -1/3` and
`m_4 = 2 kappa_2^2 + kappa_4 = 5/3`. Explicit states, re-evaluated in exact
integers, give lower bounds on `Phi(S)/n^(3/2)` from `0.648` to `0.685`
on three samples at each of
`n = 64, 128, 256` (uniform random signings `>= 0.707`; the same annealer
returns the exact `229` for Paley `C62`). These observations give no
lower bound on the minimum over signings. The historical JSON records
scores only, so those individual states cannot be replayed from it.

## 6. What this does and does not do

It does not prove convergence and it does not bound any `m_n`.

- Bilinear: Corollary 2 is a family of sign matrices without symmetry that
  misses the Hadamard ceiling with probability `1 - O(10^-19)` at order 256,
  while its Sylvester member attains the ceiling about `2^106` ways. The ROM
  lemma needed Haar conjugates; these matrices are `+-1`.
- Symmetric: the mechanism behind Corollary 2 (two halves that must agree
  through a uniform permutation) is blocked in the flat gadget by inheritance
  (Corollary 5), and the recursion without the gadget is not flat
  (Observation 6).

**Conjecture G (bilinear).** In the random-matching ensemble
`b(H_N) <= (sqrt(15)/4 + o(1)) N^(3/2)` with probability tending to one.
(`sqrt(15)/4 = 0.9682` is the Haar first-moment value, `4^N (1 - rho^2)^(N/2) < 1`,
the same constant as the ROM lemma.) A bound `b(H_N) <= (1 - delta) N^(3/2)`
with high probability, for one `delta > 0`, would answer the §5.3 question of
arXiv:2412.16994 negatively along `N = 2^k`.

**What this leaves for the MO limit (heuristic).** E(1)
(`alpha_n >= 1/2 - o(1)`) requires, in particular, every flat signing to be
asymptotically crystalline. The bilinear form of that requirement fails for
exact crystals once symmetry is removed (§2). For signings it becomes a
rigidity question: does every flat or nearly flat symmetric sign family carry
crystals up without cooperation, as in Corollary 5? If yes, E(1) is the right
target. If some flat symmetric family forces cooperation through random
choices, statement (U) of the ROM note becomes plausible for that family, and
a limit, if it exists, is below 1/2. This note proves neither.

## 7. Next unresolved targets

1. Bilinear, decisive for the weak form of Conjecture G:
   `E #{y : |H_N y|_1 >= (1 - delta) N^(3/2)} -> 0` for one `delta > 0`.
   Lemma 3 is the one-level step. The obstacle is that near-half-flat images
   are not on a lattice, so the exact type recursion of §1 has to become a
   recursion with tolerances and an a-priori counting cap at a fixed depth.
2. Symmetric: a flat or nearly flat family of signings in which a top-level
   crystal needs two independent halves to agree through a uniformly random
   permutation, or a proof that flatness of symmetric sign matrices excludes
   this. A candidate must avoid the `1 1^T (x) A`, `u u^T (x) D` blocks of
   Proposition 4 and the free sum of Observation 6.

Not substitutes: exact crystal counts beyond order 256 (they fall; near-crystals
are what is open), more annealing on Observation 6, or scans of gadget
instances.

## Sources

- A. Dumitrescu, *Geometric variants of the Gale--Berlekamp switching game*,
  [arXiv:2412.16994](https://arxiv.org/abs/2412.16994), §5.3.
- The Gale--Berlekamp bounds as recorded in
  `NOTE_2026-09-02_CUT_CODE_SPHERICAL_LIMIT_AUDIT.md` (arXiv:2111.00445).
- OEIS [A004491](https://oeis.org/A004491), number of bent functions of `2n`
  variables: 2, 8, 896, 5425430528, 99270589265934370305785861242880.
- P. Langevin, G. Leander, *Counting all bent functions in dimension eight
  99270589265934370305785861242880*, Des. Codes Cryptogr. (2011),
  doi:10.1007/s10623-010-9455-z.

## Repro

    cd scripts/random_matching
    python3 crystals.py               # §2, about 2 s
    python3 mc_check.py 600 2000      # §3, about 7 min on 2 cores
    python3 symmetric_checks.py       # §5, under a minute
    gcc -O3 -o sa sa.c -lm && python3 naive_recursion.py   # Observation 6, about 2 min
    cd ../.. && python3 -m pytest -q tests/test_random_matching_note.py

Receipts in `evidence/random_matching_20261115/`: `exact_counts.json`,
`monte_carlo.json`, `symmetric_checks.json`, `naive_recursion.json`.
Host: 2 cores, no GPU.
