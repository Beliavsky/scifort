# Remaining single-shape continuous probability interfaces

These 29 families complete the single-shape continuous probability interfaces.
Each exposes `pdf`, `logpdf`, `cdf`, `sf`, `logcdf`, `logsf`, `ppf` and `isf`
in scalar, bulk and elementwise C forms and through Python broadcasting.

| Family | Python shape parameter | Valid shape | Native source |
| --- | --- | --- | --- |
| `gompertz` | `c` | finite, positive | [gompertz.f90](../src/stats/gompertz.f90) |
| `invweibull` | `c` | finite, positive | [invweibull.f90](../src/stats/invweibull.f90) |
| `genhalflogistic` | `c` | finite, positive | [genhalflogistic.f90](../src/stats/genhalflogistic.f90) |
| `exponpow` | `b` | finite, positive | [exponpow.f90](../src/stats/exponpow.f90) |
| `weibull_max` | `c` | finite, positive | [weibull_max.f90](../src/stats/weibull_max.f90) |
| `rdist` | `c` | finite, positive | [rdist.f90](../src/stats/rdist.f90) |
| `skewcauchy` | `a` | strictly between -1 and 1 | [skewcauchy.f90](../src/stats/skewcauchy.f90) |
| `dgamma` | `a` | finite, positive | [dgamma.f90](../src/stats/dgamma.f90) |
| `laplace_asymmetric` | `kappa` | finite, positive | [laplace_asymmetric.f90](../src/stats/laplace_asymmetric.f90) |
| `foldnorm` | `c` | finite, nonnegative | [foldnorm.f90](../src/stats/foldnorm.f90) |
| `foldcauchy` | `c` | finite, nonnegative | [foldcauchy.f90](../src/stats/foldcauchy.f90) |
| `recipinvgauss` | `mu` | finite, positive | [recipinvgauss.f90](../src/stats/recipinvgauss.f90) |
| `exponnorm` | `K` | finite, positive | [exponnorm.f90](../src/stats/exponnorm.f90) |
| `wrapcauchy` | `c` | strictly between 0 and 1 | [wrapcauchy.f90](../src/stats/wrapcauchy.f90) |
| `genextreme` | `c` | finite; negative and zero permitted | [genextreme.f90](../src/stats/genextreme.f90) |
| `kappa3` | `a` | finite, positive | [kappa3.f90](../src/stats/kappa3.f90) |
| `halfgennorm` | `beta` | finite, positive | [halfgennorm.f90](../src/stats/halfgennorm.f90) |
| `argus` | `chi` | finite, positive | [argus.f90](../src/stats/argus.f90) |
| `erlang` | `a` | finite, positive | [erlang.f90](../src/stats/erlang.f90) |
| `pearson3` | `skew` | finite; negative and zero permitted | [pearson3.f90](../src/stats/pearson3.f90) |
| `rel_breitwigner` | `rho` | finite, positive | [rel_breitwigner.f90](../src/stats/rel_breitwigner.f90) |
| `skewnorm` | `a` | finite; negative and zero permitted | [skewnorm.f90](../src/stats/skewnorm.f90) |
| `tukeylambda` | `lam` | finite; negative and zero permitted | [tukeylambda.f90](../src/stats/tukeylambda.f90) |
| `rice` | `b` | finite, nonnegative | [rice.f90](../src/stats/rice.f90) |
| `vonmises` | `kappa` | finite, nonnegative | [vonmises.f90](../src/stats/vonmises.f90) |
| `vonmises_line` | `kappa` | finite, nonnegative | [vonmises_line.f90](../src/stats/vonmises_line.f90) |
| `irwinhall` | `n` | positive integer-valued binary64 count | [irwinhall.f90](../src/stats/irwinhall.f90) |
| `ksone` | `n` | positive integer-valued binary64 count | [ksone.f90](../src/stats/ksone.f90) |
| `kstwo` | `n` | positive integer-valued binary64 count | [kstwo.f90](../src/stats/kstwo.f90) |

The shape is required. Python location defaults to zero and scale to one;
both must be finite and scale positive. C requires all parameters. These
interfaces retain the native parameterizations, support and numerical limits.
Erlang accepts any positive finite `a`, including noninteger values, like its
existing gamma-based implementation. Count parameters are passed as binary64
but must represent supported positive integers; they are not rounded.

Reciprocal inverse Gaussian exposes `mu` in C/Python while the native Fortran
argument remains `mu_shape`. Exponentially modified normal probability methods expose SciPy's
capital `K` in Python, with lowercase `k` in Fortran/C. These spelling choices
preserve parameter order and existing scalar binary64 calling conventions.

## Circular behavior and compatibility

`vonmises` has a periodic density and an unwrapped CDF:
`cdf(x + 2*pi) = cdf(x) + 1` at unit scale. Consequently CDF values can lie
outside `[0,1]`, survival values can be negative, and log tails return NaN
when their argument is negative. Its endpoint quantiles use the principal
branch `[-pi,pi]`, shifted and scaled; they differ from SciPy's generic
infinite endpoint quantiles. Infinite observations retain the existing finite
CDF sentinels `-huge(binary64)` and `huge(binary64)`; PDF/log-PDF are NaN.
The corresponding SF and log tails follow those native sentinels. Use finite
angles for circular calculations.

`vonmises_line` instead has finite support
`[loc - pi*scale, loc + pi*scale]` and ordinary CDF/SF endpoint limits.
Wrapped Cauchy retains its existing strict `0 < c < 1` shape contract.

Additional reviewed differences from the installed SciPy 1.15.3:

- Inverse-Weibull log-PDF/log-CDF remain finite in reviewed deep lower tails
  where SciPy underflows. Tests use the defining log-density and `-z**(-c)`.
- Pearson III endpoint quantiles return the finite support boundary
  `loc - 2*scale/skew` on its bounded side for nonzero skew. SciPy's generic
  endpoint handling returns infinity there.
- Generalized half-logistic density has an infinite upper-endpoint limit for
  `c > 1`, where SciPy can return NaN. Its lower CDF is exactly zero and
  log-CDF negative infinity; an endpoint cancellation bug is corrected here.
- KSone retains its established zero density at the lower endpoint for `n > 1`
  and mean of one-sided densities at an interior knot. SciPy returns density
  one at zero and can choose one side at the first knot. The CDF is continuous;
  these point-density conventions do not change interval probabilities.

## Calling and memory contracts

The [single-shape calling contract](single_shape_probability.md#calling-and-memory-contracts)
applies unchanged: scalar parameters for bulk calls, equally long contiguous
caller-owned arrays for elementwise calls, and no C broadcasting. Include
[scifort.h](../include/scifort.h). Output must not overlap any input. A valid
status pointer is always required. Pointer bulk calls check NULL buffers for
nonempty calls; explicit-shape elementwise calls require valid buffers.
Empty calls write no elements. Lengths outside the supported default-integer
index range return status 1 before array access.

Status 0 accepts the calling contract, including native numerical NaNs for
invalid shapes, locations, scales and probabilities. Individual invalid rows
remain NaN. Numerical behavior is consistent across all three C forms.

These 696 available symbols reuse 87 established PDF/CDF/PPF scalars and add
609 symbols. FPM retains existing definitions; the standalone Python library
uses generated compatibility supplements without duplicate definitions.

## Python examples

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
p = api.exponnorm.cdf([0.0, 1.0, 2.0], K=2.0)
q = api.recipinvgauss.isf([0.01, 0.1], mu=2.0)
out = np.empty((2, 3))
api.genextreme.sf([0.0, 1.0, 2.0], c=[[-0.2], [0.2]], out=out)
```

Observations, shapes, locations and scales broadcast by NumPy rules. Scalar
inputs return a float; arrays retain the broadcast shape. Optional `out` must
be writable, aligned, contiguous binary64, have the exact broadcast shape and
not overlap an input. Strided/read-only inputs, nonnative-endian arrays and
empty dimensions are supported. Complex/textual inputs and incompatible
shapes are rejected before C is called.

## Shape review and provenance

All 232 public probability methods use scalar dummy arguments. Review of
all 29 native modules found no assumed-shape array dummies needing additional
shape constraints. Generated elementwise C procedures use explicit shapes;
native signatures are retained. The bridges and Python parameter adapter are
original MIT forwarding code. Existing
[numerical provenance](../CODE_PROVENANCE.md) and third-party notices apply;
no new numerical implementation or dependency is imported. A localized native
endpoint guard avoids roundoff in generalized half-logistic lower tails.
