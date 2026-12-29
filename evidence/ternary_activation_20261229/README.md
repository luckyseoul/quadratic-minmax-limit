# Ternary activation and Boolean prefix checks

All work here concerns [the centered-field calculation](../NOTE_2026-12-29_TERNARY_ACTIVATION.md).
A coefficient bound for this method does not bound the Boolean maximum
from above or certify a limit.

The runs used Soulkiller on 29 December, Python 3.14.4. The two
certificate runs used separate fresh staging directories. The files
in the input manifests were verified before and after each run. Both
commands returned zero. The output names below are the names of the
archived copies. Run from the repository root.

| Command | Inputs | Output | CPU allocation |
|---|---|---|---|
| `python3 -B -m scripts.ternary_activation` | [Hashes](inputs.sha256) | [Integer interval enclosures and ternary ceiling](result.json) | 12 processes on 88 logical CPUs for independent panels |
| `python3 -B -m scripts.boolean_prefix_ceiling` | [Hashes](boolean-inputs.sha256) | [Boolean ceiling](boolean.json) | One process for rational and Gaussian constants |

The shared interval arithmetic comes from
[centered_fields.py](../../scripts/centered_fields.py). Importing it
does not execute the old optimizer or verification run.

## Exploration only

[threshold.py](threshold.py) ran as `python3 -B threshold.py` with
NumPy 2.4.4 and SciPy 1.17.1, ten processes and one BLAS thread each.
Its [floating-point proposals](optimized.jsonl) used the tangent cut.
The script hash is `555e729f474db5fcb1eb49da0b99b7a5e4588d3b975788a31baa11643c1ddb82`.
The output hash is `ddae5ead07b85654f771d3ff1f9f38505fb6d9019fb19bac8319d7055e997a1a`.
The field named `limit` is the unconstrained Bessel bound for a
single profile. It is neither an achieved coefficient nor a prediction
of the original limit.

An earlier trial maximized over the cut without checking the
prefix constraints. Its high values are inadmissible. The certificate
uses a fixed rational cut, checks the strict inequality on its
derivative, and does not use floating-point proposals as inputs.
The shorter ceiling calculation uses an independent set of constants.
Both certificates are arithmetic checks. The projection, expansion
and asymptotic arguments require mathematical review.
