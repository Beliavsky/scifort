# Single-shape continuous probability interfaces

These 20 families expose all eight probability methods in C and Python:
`pdf`, `logpdf`, `cdf`, `sf`, `logcdf`, `logsf`, `ppf` and `isf`.

| Family | Shape parameter | Valid shape | Native source |
| --- | --- | --- | --- |
| `pareto` | `b` | finite, positive | [pareto.f90](../src/stats/pareto.f90) |
| `powerlaw` | `a` | finite, positive | [powerlaw.f90](../src/stats/powerlaw.f90) |
| `triang` | `c` | `[0,1]` | [triang.f90](../src/stats/triang.f90) |
| `genpareto` | `c` | finite; negative and zero permitted | [genpareto.f90](../src/stats/genpareto.f90) |
| `lomax` | `c` | finite, positive | [lomax.f90](../src/stats/lomax.f90) |
| `chi` | `df` | finite, positive | [chi.f90](../src/stats/chi.f90) |
| `invgamma` | `a` | finite, positive | [invgamma.f90](../src/stats/invgamma.f90) |
| `invgauss` | `mu` | finite, positive | [invgauss.f90](../src/stats/invgauss.f90) |
| `loglaplace` | `c` | finite, positive | [loglaplace.f90](../src/stats/loglaplace.f90) |
| `bradford` | `c` | finite, positive | [bradford.f90](../src/stats/bradford.f90) |
| `truncexpon` | `b` | finite, positive | [truncexpon.f90](../src/stats/truncexpon.f90) |
| `fisk` | `c` | finite, positive | [fisk.f90](../src/stats/fisk.f90) |
| `dweibull` | `c` | finite, positive | [dweibull.f90](../src/stats/dweibull.f90) |
| `alpha` | `a` | finite, positive | [alpha.f90](../src/stats/alpha.f90) |
| `fatiguelife` | `c` | finite, positive | [fatiguelife.f90](../src/stats/fatiguelife.f90) |
| `genlogistic` | `c` | finite, positive | [genlogistic.f90](../src/stats/genlogistic.f90) |
| `gennorm` | `beta` | finite, positive | [gennorm.f90](../src/stats/gennorm.f90) |
| `nakagami` | `nu` | finite, positive | [nakagami.f90](../src/stats/nakagami.f90) |
| `powernorm` | `c` | finite, positive | [powernorm.f90](../src/stats/powernorm.f90) |
| `loggamma` | `c` | finite, positive | [loggamma.f90](../src/stats/loggamma.f90) |

The shape argument is required. Location defaults to zero and scale defaults
to one in Python; both must be finite and scale must be positive. All three
parameters are required in C. Native mathematical meanings, support, endpoints
and accuracy limitations apply. Negative generalized-Pareto shapes imply a
finite upper support endpoint; zero shape gives the exponential distribution.
Triangular modes at either support endpoint are valid. Nakagami permits every
positive `nu`, including values below one half, following the existing API.

SciFort retains the right-hand density limit for `powerlaw` at its lower
support endpoint: when `0 < a < 1`, both PDF and log-PDF return positive
infinity. The installed SciPy 1.15.3 instead returns zero/negative infinity
there. This existing intentional difference is preserved. Density checks at
infinite observations use mathematical limits when SciPy produces NaN.
For alpha, fatigue-life and inverse gamma, native `logcdf` can remain finite
when the ordinary CDF underflows to zero. The reviewed deep-tail cases are
checked against normal-tail or closed-form identities; SciPy 1.15.3's
distribution `logcdf` may instead underflow to negative infinity there.

Inverse Gaussian uses SciPy's `mu` spelling in C/Python bridges. The native
Fortran procedure retains `mu_shape`, and the parameter order and binary64
calling convention of existing scalar C symbols are preserved. This spelling
change does not change its parameterization or interpret `mu` as a location.

## Calling and memory contracts

Replace `FAMILY`, `METHOD` and `shape` below with a table row and method:

```c
double scifort_FAMILY_METHOD_f64(double x, double shape, double loc, double scale);
void scifort_FAMILY_METHOD_vec_f64(size_t n, const double *x,
    double shape, double loc, double scale, double *out, int *status);
void scifort_FAMILY_METHOD_elementwise_f64(size_t n, const double *x,
    const double *shape, const double *loc, const double *scale,
    double *out, int *status);
```

Include [scifort.h](../include/scifort.h). For quantiles, the first input is
`q`: a lower-tail probability for `ppf`, an upper-tail probability for `isf`.
The scalar input is an observation for the other methods. All real arguments
and output elements are binary64. Bulk calls use one shape/location/scale
triple for all observations; elementwise calls use equally long input arrays.
C does not perform broadcasting. Arrays are contiguous, caller-owned vectors;
output must not overlap any input. There is no row/column-major distinction
for these vectors.

`n` must fit the compiler's default integer indexing range, currently
`0 <= n <= 2147483647` for the reviewed builds. Oversized lengths return
status 1 before accessing arrays. Bulk calls reject NULL input/output buffers
when `n > 0` and accept both as NULL when `n == 0`. Nonempty explicit-shape
elementwise arrays must be valid; these adapters do not check NULL pointers.
`status` must always be a valid pointer. Empty calls return success without
writing elements.

Status 0 means the calling contract was accepted, including native numerical
NaNs for invalid parameters or probabilities. Individual invalid elementwise
rows retain NaN while valid rows are evaluated. No extra bulk-only numerical
filter is imposed. Native NaN/infinity/support limits pass through all forms.

These 480 available symbols preserve 60 existing scalars and add 420 symbols.
FPM uses the existing scalar definitions; standalone Python DLLs generate
compatibility supplements for those symbols without duplicate definitions.

## Python

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
p = api.invgauss.cdf([0.5, 1.0, 2.0], mu=2.0)
q = api.genpareto.isf([0.01, 0.1], c=-0.25)
out = np.empty((2, 3))
api.pareto.sf([1.0, 2.0, 3.0], b=[[1.0], [2.0]], out=out)
```

Observations, shapes, locations and scales broadcast under NumPy's shape rules.
All-scalar inputs return a float; arrays return binary64 with the broadcast
shape. Empty dimensions, read-only/strided inputs and nonnative-endian arrays
are supported. Optional `out` must have the exact broadcast shape, be writable,
aligned and contiguous binary64, and not overlap an input. Complex/textual
inputs, incompatible shapes and invalid output buffers are rejected before C
is called. Keep the library owner alive while using its methods.

## Shape review and provenance

All 160 public probability methods use scalar dummy arguments. A review of
the complete 20 native modules found no assumed-shape array dummies requiring
additional constraints. Generated C elementwise procedures use explicit
shapes; native public signatures are retained. The bridges are original MIT
forwarding code, with existing [numerical provenance](../CODE_PROVENANCE.md)
and third-party notices retained. No new numerical implementation or dependency
is imported.
