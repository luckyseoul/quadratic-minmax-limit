# Random-matching Hadamard ensemble and the symmetric gadget

Scripts behind `evidence/NOTE_2026-11-15_RANDOM_MATCHING_CRYSTALS.md`.

- `rm_lib.py` — the ensemble `H_1 = [1]`, `H_2N = [[A, PB], [A, -PB]]`; the exact
  first-moment recursion over image types (`step`, `full_tables`, `chain_flat`,
  exact rationals); exhaustive enumeration of the ensemble at orders 4 and 8;
  sampling; the quadrupling gadget `quad(A, D, B)` and its form identity; the
  one-level identity of Lemma 3.
- `crystals.py [K]` — exact `E #crystals` at orders `4^k`, `k <= K`, and the
  half-flat counts that feed them. `K = 4` (default, about 2 s) reaches order
  256 and writes `evidence/random_matching_20261115/exact_counts.json`.
  `K = 5` attempts order 1024 (the order-64 step with nine magnitudes did not
  finish in 25 minutes on 2 cores; not shipped).
- `mc_check.py [M16] [M64]` — brute-force checks on sampled matrices: full type
  histogram at order 16, half-flat counts at order 32, crystal counts at order
  64 (support matching of the two order-32 halves, no `2^64` enumeration).
  Writes `monte_carlo.json`. Defaults 600 and 60; the receipt used 600 and 2000.
- `symmetric_checks.py` — Proposition 4 (form identity, exhaustive, random
  blocks), `Q^2 = 4qI` with Hadamard blocks, Corollary 5 (crystal inheritance
  for random `B` and `P`), and the spectrum of the naive symmetric recursion
  (Observation 6). Writes `symmetric_checks.json`.
- `sa.c`, `naive_recursion.py` — annealing witnesses for Observation 6: explicit
  states, re-evaluated in exact integers, giving certified lower bounds on
  `Phi` for sampled members of the naive recursion, for random signings, and
  for Paley `C62` (returns the exact 229). Build with
  `gcc -O3 -o sa sa.c -lm` first; the binary is not tracked. Writes
  `naive_recursion.json`.

Python 3 with numpy. Seeds are fixed (`20261115`).
