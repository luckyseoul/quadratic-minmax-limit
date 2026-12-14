# Seidel quadratic limit

Read [INTEGRATION_STATUS.md](INTEGRATION_STATUS.md) for the November 13
software corrections and the limits of the unchanged historical results.
The scoped external software check passed 10 tests; 2 optional language
checks were skipped because PowerShell and Mono were unavailable. See the
[raw receipt](integration_20261113/order16_tests.json) and
[tested input hashes](integration_20261113/order16_inputs.json).
Both skipped checks [passed on December 14](../branch_integration_20261214/order16_compilers/result.json).

## Finite conditional arithmetic

**Theorem:** given \(F(8)=10\) and \(F(16)\in\{28,30\}\), the CORE §7 doubling
inequality \(H(16)\le 2H(8)\) holds if and only if \(F(16)=28\).
Proof: \(28^2 < 8\cdot10^2 < 30^2\) (i.e. \(784<800<900\)).

See [RESULT.md](RESULT.md).

## Experiments

Finite diagnostics for whether Ivanisvili’s sequence

\[
\alpha_n = n^{-3/2}
\min_{a_{ij}=\pm1}
\max_{x\in\{\pm1\}^n}
\Bigl|\sum_{i<j}a_{ij}x_ix_j\Bigr|
\]

can obey a one-sided all-future modulus (sufficient for convergence; see
[HANDOFF 2026-11-04](https://github.com/luckyseoul/quadratic-minmax-limit)).

The limit itself remains open.

## Reproduce

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File experiment/Run-Experiment1.ps1 -OutputDir NEW-EXP1-DIRECTORY
powershell -NoProfile -ExecutionPolicy Bypass -File experiment/Run-Experiment2.ps1 -OutputDir NEW-EXP2-DIRECTORY
powershell -NoProfile -ExecutionPolicy Bypass -File experiment/Run-Experiment3.ps1 -OutputDir NEW-EXP3-DIRECTORY
powershell -NoProfile -ExecutionPolicy Bypass -File experiment/Run-Experiment4.ps1 -OutputDir NEW-EXP4-DIRECTORY
```

The output directories must not exist. Without an explicit output path, each
runner reserves a fresh directory under `runs/`. The original `results/`
record is preserved. These commands are finite diagnostics and do not
authorize a new signing census or a hunt for order 16.

Method cards: [METHOD.md](METHOD.md), [METHOD2.md](METHOD2.md),
[METHOD3.md](METHOD3.md), [METHOD4.md](METHOD4.md).

## Upstream research

- https://github.com/luckyseoul/quadratic-minmax-limit
- https://github.com/Robby955/mo-413935-research
- https://oeis.org/A399208
- https://mathoverflow.net/questions/413935
