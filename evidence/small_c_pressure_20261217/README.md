# An actual pressure limit at small positive coupling

17 December 2026. Research drafts awaiting independent review.
Let $A$ be uniform over complete signings, $x$ be uniform over
spins, and $Q_A(x)=\sum_{i<j}A_{ij}x_i x_j$. The usual symmetric
pressure uses $H_n(A)=\log\mathbb E_x\cosh(c Q_A(x)/\sqrt n)$.
Write
$$
    V_n(c,\lambda)=-\frac1{\lambda n^2}
                     \log\mathbb E_A\exp(-\lambda n H_n(A)).
$$
Two elementary estimates give
$$
   c\alpha_n-(1+1/n)\log 2\le V_n(c,\lambda)
                     \le c\alpha_n+\frac{\log2}{2\lambda}.
$$
Keep one maximizing spin and one orientation for the lower bound,
and one minimizing signing for the upper bound. Thus convergence at
arbitrarily large fixed $c$ with $c\lambda\to\infty$ would answer
the original question. All order limits are taken before varying $c$.

## What the calculation proves

For $0<c\le2^{-16}$ and $0<128e^4\lambda c^2\le1$, the following
limit exists. The same limit holds for **any** $H_n$ between the
half-sum and the maximum of the two oriented spin logs. Let $r(v)$
be the unique nonnegative solution of
$$
 v=\frac{r}{1+r}
       \left(1+\frac{\lambda r^3}{1+2r}\right)^2
       \left(1+\frac{\lambda r^2}{1+r}\right).
$$
Then
$$
 \lim_{n\to\infty}V_n(c,\lambda)=
         \frac14\int_0^{c^2}\frac{r(v)(1+\lambda r(v)^2)}
                                      {1+r(v)}\,\frac{dv}{v}.
$$
The order limit here concerns the real function. The ordinary
symmetric pressure has a divergent coefficient at degree 18,
and the smoothed orientation of order $d/n$ has
[shrinking Taylor radius](../NOTE_2026-12-16_PRESSURE_RADIUS.md).
Neither issue enters the following proof.

| Step | Conclusion | Point to check |
| --- | --- | --- |
| [Orientation](../NOTE_2026-12-16_SMALL_C_ORIENTATION.md) | All choices above have the same limit if one does. | The bound (7) is a matrix bound on mixed differences after smoothing. |
| [Spin covariance](../NOTE_2026-12-16_SPIN_CAVITY.md) | The half-sum can be replaced by a function of eigenvalues with a Gaussian smoothing. | Conditioning on a row and then averaging gives (8). Equation (11) bounds how much the smoothing error changes across one row. |
| [Spectral equation](../NOTE_2026-12-16_SPECTRAL_ROW.md) | Every subsequence has a limiting eigenvalue law on a further subsequence, satisfying (1). | The conditional law of a row is dominated in (5), then a second deleted row yields (13). |
| [Identification](../NOTE_2026-12-16_SMALL_C_LIMIT.md) | A repeated root identifies the limit. Integrating in $c$ yields the formula. | The integration uses derivatives of the smoothed functions, bounded on the whole sign cube. |

[The count](../NOTE_2026-12-17_PRESSURE_COUNTS.md) determines
the limiting logarithm of the number of signings meeting a
pressure threshold for a nonempty interval of thresholds.
[The planar calculation](../NOTE_2026-12-16_PLANAR_SERIES.md)
independently computes the limiting series of the smoothed
orientation by counting maps on the sphere. It gives exactly
the expression above. Neither the map calculation nor the
limit of the derivatives at zero is needed for real convergence.

## What to keep for larger coupling

[The operator estimate](../NOTE_2026-12-16_SIGNING_OPERATOR.md)
has **no** smallness condition on the fixed coupling for its
stated family of objectives, including the smoothed orientation.
Its lower bound on the covariance of spin products does not supply
the upper bounds or the variance estimate on signings used here.

The analytic continuation of the integral grows as $c^{4/5}$
at fixed $\lambda$. The pressure is bounded below by a linear
function of $c$. Moreover, the [spectral equation itself](../NOTE_2026-12-17_SPECTRAL_BOUNDARY.md)
loses its positive solution at an explicit finite parameter.
A relaxation allowing an atom at zero recovers a measure, but
its proposed pressure derivative eventually violates the
signing entropy bound. The calculation of the feasible measures
does **not** assert that the real pressures follow those measures
outside the proved interval. An argument through the change
of behavior needs new control of the spin response.

## Checks

The [finite tests](../../tests/test_small_c_pressure.py) use
independent embeddings through eight edges, Taylor coefficients
from [stored finite games](../pressure_series_20261216/coefficients.json),
root deletion through 52 edges, enumeration of spins, variance
and smoothing identities, numerical integrals and symbolic
factorization. The cases outside the indicated range test the
equations as algebra. No finite test proves the order limit.

The [initial run](initial/result.json) with [its inputs](initial/inputs.json)
had 110 successes and two failures in the atom test at the
endpoint. Subtracting two nearly equal squares before taking a
square root gave errors of order $10^{-8}$. For $w$ above
the boundary $w_*$, write $d_*=1+2r_*$. The replacement computes
$$
 d^2-b=d(d-d_*)=
 \frac{d(w-w_*)}{d+d_*-1-1/\lambda}.
$$
Here $b$ is the upper endpoint in (7) of the spectral boundary
note. The expression is exactly zero at equality. The tolerances
are unchanged. The [new run](result.json) with [these inputs](inputs.json)
passed all 112 checks. The command and environment are recorded
in the result file.
