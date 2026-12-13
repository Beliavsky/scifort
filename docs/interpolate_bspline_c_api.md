# Owned B-splines from C and Python

These 39 generated entry points expose all native scalar/multichannel B-spline
constructors and methods, dense design matrices and PPoly conversion. The
numerical providers remain [interpolate_bspline.f90](../src/interpolate_bspline.f90)
and the conversion procedures in [interpolate.f90](../src/interpolate.f90).
The generator's reviewed ownership, optional-argument, automatic-result and
capacity policies produce the transport; no B-spline special case is embedded
in the reusable tool.

## Python example

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
x = np.linspace(0., 2., 9)
with lib.interpolate.make_interp_spline(x, x*x) as fit:
    assert np.allclose(fit([.5, 1.5]), [.25, 2.25])
    with fit.derivative() as derivative:
        assert np.allclose(derivative([.5, 1.5]), [1., 3.])
    with fit.insert_knot(.8) as refined:
        assert np.allclose(refined(x), x*x)
    with fit.to_ppoly() as power:
        assert np.allclose(power(x), x*x)
```

The factories are:

- `bspline(t, c, k, extrapolate=None, periodic=None)`: explicit complete knots,
  coefficients and degree. Extra coefficient rows are ignored and not retained.
- `make_interp_spline(x, y, **options)`: interpolation, optional `k`, `bc_type`,
  complete `knots` and `extrapolate`. Boundary names are `not-a-knot`, `natural`,
  `clamped` and `periodic`; natural/clamped require degree three. Degrees 0..15
  follow the native restrictions, including degree-dependent sample counts.
- `make_lsq_spline(x, y, t, **options)`: complete-knot weighted least squares,
  degrees 0..15, optional `w`, `k`, `extrapolate` and `method="qr"`.
- `lsq_univariate_spline(x, y, t, **options)`: interior knots, degrees 1..5,
  optional positive weights `w`, degree `k`, two-element `bbox` and `extrapolate`.
- `interpolated_univariate_spline(x, y, **options)`: native exact interpolating
  counterpart, degrees 1..5, optional `k` and `extrapolate`.
- `bspline_design_matrix(x, t, k, extrapolate=None)`: a dense NumPy matrix;
  SciPy returns a sparse matrix for this operation.

Knots, coefficients and ordinates are real binary64. Complex B-splines are not
provided by the native module. Coefficients have shape `(coefficient, ...)`,
and sample ordinates `(sample, ...)`. The facade flattens trailing data-channel
dimensions in Fortran order, then restores them after evaluation at arbitrary
query shapes. The coefficient/sample axis is always first; an `axis` option is
not implemented. Empty query batches are valid. Returned `t` and `c` arrays are
copies; `k` is the polynomial degree. Python rejects negative evaluation orders,
while raw native derivative-value calls retain their NaN behavior.

`BSpline` objects provide evaluation with `nu`, integration, owned `derivative`
and `antiderivative` transforms, owned knot insertion and `to_ppoly`. Native
scalar derivatives require orders 0..k; antiderivatives accept orders 0..20.
The native multichannel type has no owned calculus methods. The facade invokes
the existing scalar transforms for each channel and constructs a shared-basis
multichannel owner; it does not implement coefficient recurrences in Python.
Native insertion rejects multiplicity above k+1, preserving the original fit.

Extrapolation and periodic defaults are native defaults. In particular, periodic
interpolation wraps evaluation when `extrapolate` is absent/true and returns NaN
outside the base span when explicitly false. Antiderivatives of periodic fits
are not periodic and do not extrapolate. The Python PPoly conversion trims
exterior knot intervals to the B-spline base span so periodic evaluation keeps
the original period. Raw native conversions retain the full knot vector.
Conversion Taylor coefficients are independent of the source's extrapolation
and periodic evaluation flags; the source object is preserved.

Use context management or `close()`. Owners retain their data independently of
input arrays; repeated close is harmless. Calls after close, copying and pickling
are rejected. Python serializes calls sharing a native handle. C callers must
coordinate concurrent use and keep every handle alive for each call.

## Generated groups and C contracts

| Group | New entry points | Contracts |
| --- | ---: | --- |
| Shared polynomial ownership | 4 | [Owner lifecycle](interpolate_polynomial_ownership_shapes.md) |
| B-spline constructors/design matrix | 11 | [Construction](interpolate_bspline_shapes.md) |
| Scalar B-spline methods | 12 | [Scalar methods](interpolate_bspline_scalar_shapes.md) |
| Multichannel B-spline methods | 10 | [Channel methods](interpolate_bspline_channels_shapes.md) |
| B-spline to PPoly | 2 | [Conversions](interpolate_bspline_conversion_shapes.md) |

Headers use `include/scifort_generated_<group>.h`. The shared owner group is
`interpolate_polynomial_ownership`; new lifecycle methods are
`bspline_scalar_create/destroy` and `bspline_channels_create/destroy`. Other group
names are `interpolate_bspline`, `interpolate_bspline_scalar`,
`interpolate_bspline_channels` and `interpolate_bspline_conversion`. The raw
interpolating-univariate constructor names are shortened to
`interpolated_scalar/channels` so exported Fortran identifiers fit the standard
63-character limit. Python convenience names retain their full spelling.

Opaque values use the shared registry's exact native box types. Do not copy,
dereference or release handles with the wrong destructor. Owned destinations
must differ from inputs; failed constructors/transforms preserve destinations.
Integer lengths/degrees use C `int`, optional arguments have zero/one presence
flags, and arrays use contiguous column-major binary64 storage. Array pointers
must be valid and non-NULL even for empty buffers, and nonempty buffers must not
overlap. No Fortran descriptor, derived-type layout or character string crosses C.

Scalar-owner vector evaluations have exactly the query length. Allocated
multichannel results, getters and design matrices use explicit capacities and
`used_values*` extent outputs. Status 9 reports insufficient capacity. Status 1
means invalid input/fit, 2 means a singular fit, and 8 means allocation failure
in transport. Native value functions without a status retain NaNs with successful
transport status zero. Consult the generated header for error-buffer behavior.

The [polynomial guide](interpolate_polynomial_c_api.md) describes the destination
PPoly/BPoly interfaces. Custom real-root callbacks remain separate interface work.
