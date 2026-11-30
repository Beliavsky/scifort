# Remaining continuous probability interfaces

These nine families complete C/Python probability coverage for the 109 native
continuous families. Each exposes `pdf`, `logpdf`, `cdf`, `sf`, `logcdf`,
`logsf`, `ppf` and `isf` through scalar, bulk and elementwise C calls and
Python broadcasting. Shape parameters are required, in the order shown.

| Family | Shape parameters in order | Native shape contract | Native source |
| --- | --- | --- | --- |
| `ncx2` | `df`, `nc` | finite `df > 0`, `nc >= 0` | [ncx2.f90](../src/stats/ncx2.f90) |
| `ncf` | `dfn`, `dfd`, `nc` | finite `dfn > 0`, `dfd > 0`, `nc >= 0` | [ncf.f90](../src/stats/ncf.f90) |
| `nct` | `df`, `nc` | `df > 0`, including positive infinity; finite signed `nc` | [nct.f90](../src/stats/nct.f90) |
| `geninvgauss` | `p`, `b` | finite signed `p`, finite `b > 0` | [geninvgauss.f90](../src/stats/geninvgauss.f90) |
| `norminvgauss` | `a`, `b` | finite `a > 0`, `abs(b) < a` | [norminvgauss.f90](../src/stats/norminvgauss.f90) |
| `genhyperbolic` | `p`, `a`, `b` | finite shapes, `a > 0`; `abs(b) < a` for `p >= 0`, `abs(b) <= a` for `p < 0` | [genhyperbolic.f90](../src/stats/genhyperbolic.f90) |
| `gausshyper` | `a`, `b`, `c`, `z` | finite `a > 0`, `b > 0`, signed `c`, `z > -1` | [gausshyper.f90](../src/stats/gausshyper.f90) |
| `levy_stable` | `alpha`, `beta` | finite `0 < alpha <= 2`, `-1 <= beta <= 1`; S1 parameterization | [levy_stable.f90](../src/stats/levy_stable.f90) |
| `studentized_range` | `k`, `df` | finite `k > 1`, `df > 0`; real-valued `k` is permitted | [studentized_range.f90](../src/stats/studentized_range.f90) |

Location and scale follow the shapes. Python defaults to `loc=0`, `scale=1`;
C requires both. Location must be finite and scale finite and positive.
Quantiles use argument `q`, leaving generalized inverse Gaussian and
generalized hyperbolic shape `p` unambiguous.

## Parameterization and numerical limits

The interfaces forward to existing native implementations and preserve their
accuracy limits. Coverage of methods does not imply arbitrary tail accuracy.

- Noncentral t accepts infinite positive `df`, giving a normal distribution
  with mean `loc + scale*nc` and standard deviation `scale`.
- Generalized hyperbolic accepts the boundary `abs(b) = a` only for negative
  `p`. Normal inverse Gaussian requires the strict inequality throughout.
  The installed SciPy 1.15.3 boundary quantile raises an error; focused tests
  use independent quadrature of the defining normal/inverse-gamma mixture.
- Levy stable uses S1. At `alpha = 1`, changing scale also introduces a shift
  `2*beta*scale*log(scale)/pi`: the standardized observation is
  `(x - loc - shift)/scale`, and a standardized quantile becomes
  `loc + shift + scale*q`. Other alpha values use the ordinary affine rule.
  Existing quadrature and quantile accuracy limits remain applicable.
- Studentized range requires finite degrees of freedom. At `df >= 100000`
  the native API uses the asymptotic normal-range distribution; positive
  infinity is invalid. Its survival function subtracts the computed CDF
  from one, so very small upper tails and their logarithms can lose accuracy
  or underflow to zero/negative infinity. These wrappers do not change that
  numerical limitation.

SciPy 1.15.3 also returns a negative `ncf.sf` at zero noncentrality in the
reviewed cases. Tests use the central-F identity for that parameter value;
native noncentral-F behavior remains unchanged.

Other reviewed differences from that installed SciPy version are:

- Native noncentral chi-square/F densities retain the right-hand limit at
  zero. For degrees of freedom below two this is positive infinity. At two,
  it is `exp(-nc/2)/2` for standardized chi-square and `exp(-nc/2)` for
  standardized F. Tests use these limits of the Poisson-mixture density.
- Normal-inverse-Gaussian vector SF can repeat its first finite value when
  infinities/NaN are present. References use independent scalar SciPy calls.
- Stable S1 PDF/CDF apply the scale-dependent shift in installed SciPy, but
  its log-density, other tails and quantiles do not consistently apply it.
  References explicitly transform the unit-scale methods by the S1 rule
  above; direct scaled PDF/CDF are checked as well.

## Calling and memory contracts

The [multiple-shape calling contracts](multi_shape_probability.md#c-calling-and-memory-contracts)
also apply here: bulk calls have uniform parameters, elementwise C calls
require equal vector lengths, and Python broadcasts every input. Output
buffers are contiguous caller-owned binary64 storage and must not overlap
inputs. Python additionally supports strided/read-only inputs, endian
conversion and empty broadcast shapes.

Status zero means the calling contract was accepted; numerical invalidity
retains native NaNs, independently for each element. Rejected lengths and
nonempty NULL bulk buffers return status one without output access. The
status pointer is required; explicit-shape elementwise buffers must be valid
even for an empty call.

The 216 available C symbols reuse 27 existing PDF/CDF/PPF scalars and add
189 symbols. Standalone Python libraries supply generated compatibility
definitions; FPM keeps the existing scalar definitions without duplicates.

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
p = api.nct.cdf([0.5, 1.0], df=5.0, nc=1.0)
q = api.geninvgauss.ppf([0.1, 0.9], p=-0.5, b=2.0)
p = api.levy_stable.sf([0.5, 1.0], alpha=1.0, beta=0.3, scale=1.7)
```

## Native array review and provenance

The 72 public probability methods have scalar dummy arguments. Review of
all nine modules, including private helpers, found assumed-shape dummies
only in Levy stable's `add_point` and `sort_points`. Their declarations now
document the buffer extent and active-prefix constraints, including empty
and full buffers. No executable numerical code or public signature changed.
Generated elementwise wrappers use explicit shapes without redundant shape
annotations in their declaration comments.

Bridges, policies and interface tests are original MIT forwarding code.
Existing [numerical provenance](../CODE_PROVENANCE.md) and third-party notices,
including Levy stable's BSD notices, remain applicable. No numerical
implementation or dependency is imported.
