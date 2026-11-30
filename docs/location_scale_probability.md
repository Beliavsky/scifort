# Continuous probability interfaces with location and scale

The following 20 additional continuous families expose all eight probability
methods through C and Python. These supplement the original 11 continuous
probability groups and the discrete probability groups.

| Family | Native implementation |
| --- | --- |
| `uniform` | [uniform.f90](../src/stats/uniform.f90) |
| `rayleigh` | [rayleigh.f90](../src/stats/rayleigh.f90) |
| `gumbel_r` | [gumbel_r.f90](../src/stats/gumbel_r.f90) |
| `gumbel_l` | [gumbel_l.f90](../src/stats/gumbel_l.f90) |
| `arcsine` | [arcsine.f90](../src/stats/arcsine.f90) |
| `halfnorm` | [halfnorm.f90](../src/stats/halfnorm.f90) |
| `halfcauchy` | [halfcauchy.f90](../src/stats/halfcauchy.f90) |
| `maxwell` | [maxwell.f90](../src/stats/maxwell.f90) |
| `cosine` | [cosine.f90](../src/stats/cosine.f90) |
| `semicircular` | [semicircular.f90](../src/stats/semicircular.f90) |
| `anglit` | [anglit.f90](../src/stats/anglit.f90) |
| `moyal` | [moyal.f90](../src/stats/moyal.f90) |
| `hypsecant` | [hypsecant.f90](../src/stats/hypsecant.f90) |
| `halflogistic` | [halflogistic.f90](../src/stats/halflogistic.f90) |
| `levy` | [levy.f90](../src/stats/levy.f90) |
| `wald` | [wald.f90](../src/stats/wald.f90) |
| `levy_l` | [levy_l.f90](../src/stats/levy_l.f90) |
| `gibrat` | [gibrat.f90](../src/stats/gibrat.f90) |
| `kstwobign` | [kstwobign.f90](../src/stats/kstwobign.f90) |
| `landau` | [landau.f90](../src/stats/landau.f90) |

Each family supplies `pdf`, `logpdf`, `cdf`, `sf`, `logcdf`, `logsf`, `ppf`
and `isf`. The native parameterization is preserved: `loc` is the location
and `scale` is finite and positive. Full support, endpoint and accuracy
contracts remain in the linked native implementations and their tests.
Landau's existing quadrature and quantile accuracy is unchanged; adding an
interface does not supply a new approximation or tighter accuracy guarantee.

## C calling forms

Include [scifort.h](../include/scifort.h). Replace `FAMILY` and `METHOD` in
these names with a row and method above:

```c
double scifort_FAMILY_METHOD_f64(double x, double loc, double scale);
void scifort_FAMILY_METHOD_vec_f64(size_t n, const double *x,
    double loc, double scale, double *out, int *status);
void scifort_FAMILY_METHOD_elementwise_f64(size_t n, const double *x,
    const double *loc, const double *scale, double *out, int *status);
```

For `ppf`/`isf`, the first input is a probability `q` in `[0,1]`. All other
methods take an observation `x`. Location and scale are required C arguments.
The bulk form uses one parameter pair for every observation. The elementwise
form uses equally long observation, location and scale buffers; C does not
perform broadcasting. Arrays contain contiguous binary64 values. All buffers
are caller-owned and output must not overlap any input. For these vectors,
there is no row/column-major distinction.

`n` must fit the compiler's default integer indexing range (currently
`0 <= n <= 2147483647` for the reviewed builds). Oversized lengths return
status 1 before accessing buffers. Bulk calls reject NULL input or output
buffers when `n > 0`; both can be NULL when `n == 0`. Elementwise buffers
must be valid for their declared extents; there is no NULL-pointer validation
for nonempty explicit-shape adapters. `status` must always be a valid pointer.
Empty calls return success and write no elements.

Status 0 means the calling contract was accepted. Numerical errors, including
invalid probabilities or invalid location/scale values, retain the native
NaN result with status 0, including individual invalid rows in an elementwise
call. Status is not a substitute for inspecting numerical results. Positive
and negative infinity observations are passed through to the native API.

The 480 available entry points reuse 60 established scalar symbols and add
420 symbols. The standalone Python library generates supplements for those
60 symbols; FPM continues to use their existing definitions without duplicates.

## Python

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
p = api.rayleigh.cdf([0.5, 1.0, 2.0])
q = api.gumbel_r.ppf([0.1, 0.5, 0.9], loc=2.0, scale=1.5)
out = np.empty((2, 3))
api.maxwell.sf([0.5, 1.0, 2.0], scale=[[1.0], [2.0]], out=out)
```

All methods default to `loc=0.0`, `scale=1.0`. Observations and parameters
broadcast using NumPy's shape rules. Scalar inputs return a Python float;
array results are binary64 with the broadcast shape. Empty dimensions are
permitted. Read-only, strided and nonnative-endian inputs are converted as
needed. An optional `out` must have the exact broadcast shape, be writable,
aligned, contiguous binary64, and not overlap any input. Complex and textual
inputs, incompatible shapes and invalid output buffers are rejected before
calling C. Keep the `Scifort` owner alive while using its methods.

## Native shape review

The 160 public probability methods use scalar dummy arguments. The reviewed
20 native modules contain one assumed-shape array dummy: Landau's private
polynomial helper. Its coefficient vector now documents `n >= 1`, shape `(n)`
and dummy bounds `0:n-1`, as required by its initial last-coefficient access.
No native public signature is changed by this batch.

The interface checks also exposed two existing positive-infinity endpoint
bugs. Rayleigh's log density now returns negative infinity, and the asymptotic
Kolmogorov density/log density return zero/negative infinity. These guards also
handle standardized observations that overflow to positive infinity. Invalid
parameters and NaN inputs still return NaN; finite numerical formulas are
unchanged. Ordinary likelihoods inherit these corrected density limits.
Arcsine's inverse survival function also uses its reflected lower-tail sine
formula when the probability exceeds one half. This avoids cancellation that
could round small positive quantiles to the lower support endpoint.

SciPy 1.15.3 returns NaN for some infinite Gumbel, Maxwell, Moyal and Landau
density inputs. Tests use the mathematical zero-density limit in those cases.
For arcsine quantiles near the upper endpoint, a binary64 step in the quantile
can represent a much larger relative change in its tiny survival probability.
Tail round-trip checks therefore bracket the requested probability using
nearby representable quantiles, rather than promising impossible relative
probability precision at that endpoint.
Arcsine's existing CDF/SF formulas can also lose absolute accuracy when their
result is near one (about `1e-11` in the reviewed extreme cases). Tail checks
evaluate the smaller complementary probability directly; this interface batch
does not replace those native CDF/SF formulas.
