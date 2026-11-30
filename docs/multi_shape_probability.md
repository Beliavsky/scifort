# Probability interfaces with multiple shape parameters

These 20 families expose `pdf`, `logpdf`, `cdf`, `sf`, `logcdf`, `logsf`,
`ppf` and `isf` through scalar, bulk and elementwise C calls and Python
broadcasting. All shape arguments are required, in the order shown.

| Family | Shape parameters in order | Native shape contract | Native source |
| --- | --- | --- | --- |
| `f` | `dfn`, `dfd` | finite `dfn > 0`, `dfd > 0` | [f_distribution.f90](../src/stats/f_distribution.f90) |
| `betaprime` | `a`, `b` | finite `a > 0`, `b > 0` | [betaprime.f90](../src/stats/betaprime.f90) |
| `burr12` | `c`, `d` | finite `c > 0`, `d > 0` | [burr12.f90](../src/stats/burr12.f90) |
| `exponweib` | `a`, `c` | finite `a > 0`, `c > 0` | [exponweib.f90](../src/stats/exponweib.f90) |
| `powerlognorm` | `c`, `s` | finite `c > 0`, `s > 0` | [powerlognorm.f90](../src/stats/powerlognorm.f90) |
| `truncnorm` | `a`, `b` | finite `a < b`; standardized bounds | [truncnorm.f90](../src/stats/truncnorm.f90) |
| `loguniform` | `a`, `b` | finite `0 < a < b`; standardized bounds | [loguniform.f90](../src/stats/loguniform.f90) |
| `truncpareto` | `b`, `c` | finite `b /= 0`, `c > 1` | [truncpareto.f90](../src/stats/truncpareto.f90) |
| `johnsonsb` | `a`, `b` | finite `a`, finite `b > 0` | [johnsonsb.f90](../src/stats/johnsonsb.f90) |
| `johnsonsu` | `a`, `b` | finite `a`, finite `b > 0` | [johnsonsu.f90](../src/stats/johnsonsu.f90) |
| `trapezoid` | `c`, `d` | finite `0 <= c <= d <= 1` | [trapezoid.f90](../src/stats/trapezoid.f90) |
| `burr` | `c`, `d` | finite `c > 0`, `d > 0` | [burr.f90](../src/stats/burr.f90) |
| `mielke` | `k`, `s` | finite `k > 0`, `s > 0` | [mielke.f90](../src/stats/mielke.f90) |
| `kappa4` | `h`, `k` | finite `h`, `k`; either may be negative or zero | [kappa4.f90](../src/stats/kappa4.f90) |
| `truncweibull_min` | `c`, `a`, `b` | finite `c > 0`, `0 <= a < b` | [truncweibull_min.f90](../src/stats/truncweibull_min.f90) |
| `gengamma` | `a`, `c` | finite `a > 0`, finite `c /= 0` | [gengamma.f90](../src/stats/gengamma.f90) |
| `crystalball` | `beta`, `m` | finite `beta > 0`, `m > 1` | [crystalball.f90](../src/stats/crystalball.f90) |
| `jf_skew_t` | `a`, `b` | finite `a > 0`, `b > 0` | [jf_skew_t.f90](../src/stats/jf_skew_t.f90) |
| `genexpon` | `a`, `b`, `c` | finite `a > 0`, `b > 0`, `c > 0` | [genexpon.f90](../src/stats/genexpon.f90) |
| `dpareto_lognorm` | `u`, `s`, `a`, `b` | finite `u`, finite positive `s`, `a`, `b` | [dpareto_lognorm.f90](../src/stats/dpareto_lognorm.f90) |

Location and scale follow the shape parameters. Python defaults to `loc=0`
and `scale=1`; C requires both. Location must be finite and scale finite and
positive. The interfaces retain native mathematical behavior and numerical
accuracy limits. They do not introduce a separate uniform-only numerical
validation rule.

## Coupled bounds and SciFort extensions

Truncation bounds are standardized: `truncnorm` support is
`[loc + scale*a, loc + scale*b]`, rather than `[a,b]` in physical units.
Native truncated normal and truncated Weibull require finite truncation bounds;
infinite bounds accepted by some SciPy calls remain outside these native APIs.
Log-uniform support is likewise `[loc + scale*a, loc + scale*b]`.
Truncated Pareto support is `[loc + scale, loc + scale*c]`.
Trapezoid plateau edges obey `c <= d`; equality gives a triangular limit,
and `(c,d)=(0,1)` gives the uniform distribution.

Negative truncated-Pareto exponent `b` is a **SciFort extension** of the shared
positive-exponent distribution. It retains the existing native API and is
checked independently: with `b=-2`, `c=4`, the standardized CDF is
`(x*x-1)/15` on `[1,4]`. The zero exponent remains invalid. Generalized gamma
accepts negative nonzero `c`; kappa4 accepts signed and zero `h` and `k`.
These are native parameter contracts, not inferred positivity restrictions.

## Reviewed differences from SciPy 1.15.3

- Beta-prime retains the native right-hand density limit at the lower support
  endpoint. For `a < 1`, PDF and log-PDF return positive infinity, whereas
  the installed SciPy returns zero and negative infinity there. The defining
  density is proportional to `x**(a-1)` near zero.
- Kappa4 with `h=-1`, `k=0` is logistic. Native quantiles agree with the
  logistic identity; the installed SciPy kappa4 quantile methods return NaN
  for reviewed interior probabilities at this parameter pair. Tests use the
  independent public logistic methods for this case.

Finite endpoint quantiles are compared within a few binary64 ulps rather
than requiring identical rounding of equivalent formulas. Infinite and NaN
endpoint classifications remain checked explicitly.

## C calling and memory contracts

Include [scifort.h](../include/scifort.h). For a two-shape family:

```c
double scifort_FAMILY_METHOD_f64(double x, double a, double b,
    double loc, double scale);
void scifort_FAMILY_METHOD_vec_f64(size_t n, const double *x,
    double a, double b, double loc, double scale, double *out, int *status);
void scifort_FAMILY_METHOD_elementwise_f64(size_t n, const double *x,
    const double *a, const double *b, const double *loc, const double *scale,
    double *out, int *status);
```

Three- and four-shape families add parameters in the table's order. Quantiles
use lower-tail probability `q` for PPF and upper-tail `q` for ISF in place of
the observation. All real scalars and elements are binary64. C bulk calls use
uniform shape/location/scale parameters; elementwise calls require equally
long vectors and do not broadcast.

All arrays are contiguous, caller-owned vectors; output must not overlap an
input. There is no row/column-major distinction for these vectors. The status
pointer is always required. Pointer bulk calls accept NULL buffers only for
empty calls; explicit-shape elementwise arrays require valid aligned buffers,
including empty calls. Empty calls write no elements. Lengths must fit the
compiler's default-integer indexing range, currently up to 2147483647 in the
reviewed builds; rejected lengths return status 1 without array access.

Status 0 accepts the calling contract, including native numerical NaNs for
invalid parameter tuples or probabilities. Individual invalid rows remain
NaN while valid rows are evaluated. NULL nonempty bulk buffers and rejected
lengths return status 1 without modifying output.

The 480 available symbols reuse 60 existing PDF/CDF/PPF scalars and add 420
symbols. FPM retains existing definitions. Standalone Python libraries use
generated compatibility supplements without duplicate scalar definitions.

## Python

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
p = api.f.cdf([0.5, 1.0, 2.0], dfn=2.0, dfd=3.0)
q = api.truncnorm.ppf([0.1, 0.9], a=-1.0, b=2.0)
out = np.empty((2, 3))
api.gengamma.sf([0.5, 1.0, 2.0], a=[[1.0], [2.0]], c=-1.0, out=out)
```

Observations, every shape parameter, location and scale broadcast under NumPy
rules. All-scalar inputs return a float; arrays keep the broadcast shape.
Optional `out` must be writable, aligned, contiguous binary64, have exactly
the broadcast shape, and not overlap an input. Strided/read-only inputs,
nonnative-endian arrays and empty dimensions are supported. Complex/textual
inputs, incompatible shapes and invalid output buffers are rejected before C.

## Native array review and provenance

The 160 public probability methods have scalar dummy arguments. Review of
all 20 native modules, including private helpers, found no assumed-shape
array dummies requiring additional constraints. Generated elementwise C
procedures use explicit shapes; native public signatures remain unchanged.
The bridges, policies and interface tests are original MIT forwarding code.
Existing [numerical provenance](../CODE_PROVENANCE.md) and third-party notices
apply. No new numerical implementation or dependency is imported.
