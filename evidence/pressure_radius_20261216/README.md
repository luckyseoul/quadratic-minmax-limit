# The first zero of the scalar integral

16 December 2026. Finite enclosure for the constant in
[the radius draft](../NOTE_2026-12-16_PRESSURE_RADIUS.md#2-the-scalar-integral).

**Conclusion.** Exactly one zero lies in the upper half-plane
with real part at most $7/4$. The [certificate](interval.json)
bounds its real part $a_*$ between
$1.723503033888471557697870786672$ and
$1.723503033888471557697870786673$. The imaginary part lies between
$1.851037955019316640035971968687$ and
$1.851037955019316640035971968688$.

## Reducing to a rectangle

Section 2 of the draft excludes $\Re z\le0$ and real zeros.
For $0\le\Re z\le7/4$ and $\Im z\ge4$ rotate $y$ in the integral
for $\Psi$ by $\pi/10$. With $a=-z e^{\mathrm i\pi/5}$ we have
$\Re a\ge |z|/5$ since
$\sin(\pi/5)-(7/16)\cos(\pi/5)>\sqrt{1+(7/16)^2}/5$.
Compare with the Gaussian integral on this line. The quartic
factor differs from one by at most $r^4/12$ at $y=r e^{\mathrm i\pi/10}$,
by integrating its derivative in the exponent multiplier.
Thus the absolute error is at most $1/(4(\Re a)^{5/2})$,
using the fourth Gaussian moment. This bound alone gives a
relative error $5^{5/2}/(4|z|^2)<1$ for $|z|\ge4$.
So it remains to count zeros in $[0,7/4]+\mathrm i[0,4]$.

## Counting by intervals

Write $f=\Psi/\Psi(0)=\sum_{k\ge0} a_k z^k$. Direct integration
at zero and the differential equation in §6 of the draft give
$$
 a_0=1,\quad a_1=\sqrt3\,\Gamma(3/4)/\Gamma(1/4),\qquad
 a_{k+2}=\frac{3+6k}{4(k+1)(k+2)}a_k.
$$
For $k\ge300$ the ratio $25a_{k+2}/a_k$ is below $1/8$.
Hence on $|z|\le5$ the polynomial $p$ through degree 299
has error at most $5^{300}(a_{300}+5a_{301})8/7$.
For $\Re z\le2$ the integral gives $|f'(z)|\le f'(2)$.
The positive series for $f'(2)$ has the same geometric bound
on its tail since the radius is now two and the new factor
is $(k+2)/k$ in the ratios. The script checks the respective
bounds $10^{-60}$ and 64 with ball arithmetic.

For each segment from $u$ to $v$ along a counterclockwise
boundary, enclose $f$ by the disk centered at $p(u)$ with
radius $f'(2)|v-u|$ plus the polynomial error, using rigorous
upper bounds. Subdivide until the disk excludes zero. The
straight line from $p(u)$ to $p(v)$ is checked to belong to
this disk or to the disk enlarged to radius $|p(v)-p(u)|$
when this is still below $|p(u)|$. Thus the polygon has the same
winding as the curve by a straight line homotopy. Multiply
all vertices by $1+\mathrm i$ to avoid ray endpoints and count
oriented crossings of the positive real ray. All required
signs are checked by intervals, including ray avoidance at
vertices. The argument principle gives one zero on the inside
of each of two nested rectangles, with 1208 segments for the
outer one and 273 for the smaller. Only the choice of the small
rectangle used [a floating point estimate](../../scripts/pressure_zero_seed.py)
and Newton iteration. The boundary counts use the exact decimal
rectangles.

## Reproduction

Use Python with python-flint 0.9.0 in a fresh directory containing
the [three inputs](inputs.sha256) at their repository paths. The
[checker](../../scripts/pressure_zero_certificate.py) writes a
fresh file only. Its assertions are mandatory.
Its reference to §7 of the radius draft refers to this separate
enclosure note, following the six analytic sections.

```sh
sha256sum -c inputs.sha256
python -B scripts/pressure_zero_certificate.py interval.json
```

The [independent tests](../../tests/test_pressure_radius_and_matching.py)
check finite spin sums and projection identities. The enclosures
concern $\Psi$, and the analytic argument connecting $\Psi$ to
the pressure needs its own review.
