# Cubic and piecewise-polynomial C and Python interfaces

These 109 generated entry points expose six native owner types: scalar and
multichannel real cubic interpolators, plus real/complex PPoly and BPoly objects.
Numerical implementations remain in [interpolate.f90](../src/interpolate.f90)
and [interpolate_piecewise.f90](../src/interpolate_piecewise.f90).

## Python

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
x = np.array([0., 1., 2.])
with lib.interpolate.cubic_spline(x, x*x) as fit:
    assert np.allclose(fit([.5, 1.5]), [.25, 2.25])
    with fit.derivative() as derivative:
        assert np.allclose(derivative([.5, 1.5]), [1., 3.])

# Descending powers: each interval represents 2*t + 3 in local coordinates.
with lib.interpolate.ppoly([[2., 2.], [3., 5.]], x) as power:
    assert np.allclose(power([.5, 1.5]), [4., 6.])
    with power.to_bernstein() as bernstein:
        assert np.allclose(bernstein([.5, 1.5]), [4., 6.])
```

`lib.interpolate` supplies `cubic_spline`, `pchip_interpolator`,
`akima1d_interpolator`, `cubic_hermite_spline`, `pchip_interpolate`, `ppoly`,
`bpoly` and `bpoly_from_derivatives`. Cubic objects expose copied `x` and `c`,
evaluation with a derivative order, integration, conversion to an owned PPoly,
and owned derivatives/antiderivatives. PPoly/BPoly additionally expose `extend`
and basis conversion. Every owner supports `close()` and context management;
input arrays can be released after construction. Copying and pickling owners
are rejected. Calls after close fail; repeated close is harmless.

Polynomial coefficients have shape `(degree+1, intervals, ...)`. PPoly uses
descending powers; BPoly uses increasing Bernstein basis indices. Trailing
dimensions describe data channels and are restored after evaluation at arbitrary
query shapes. CubicSpline accepts data `(knots, ...)`; native PCHIP, Akima and
Hermite constructors accept vector ordinates only. Cubic fits are real; PPoly
and BPoly accept real or complex coefficients. Empty query batches are valid.
Returned coefficient and knot arrays are copies.

Cubic boundary names are `not-a-knot`, `natural`, `clamped`, `periodic`, `first`
and `second`, subject to the native endpoint rules. `bc_type` selects shared
conditions; `bc_left`/`bc_right` override individual endpoints. Derivative values
use `left_value`/`right_value` for scalar fits and `left_values`/`right_values`
for multichannel fits. Akima accepts `method="akima"` or `method="makima"`.
Native extrapolation defaults remain authoritative; optional `extrapolate`
overrides are forwarded only when supplied. Polynomial `periodic=True` enables
periodic evaluation. These keyword conventions intentionally follow the native
SciFort options rather than reproducing SciPy's complete Python constructor API.

`bpoly_from_derivatives(x, rows)` takes a list of per-knot arrays whose first
axis contains the value, first derivative, and so on. Trailing channel shapes
must agree; derivative counts may differ by knot. Optional `order` or per-interval
`orders` select the native construction degree. This constructor is real only.

PPoly `roots` and `solve` use the native real-root backend. For multichannel
objects, `channel` is a zero-based flattened channel index in Fortran order.
The raw generated methods are explicitly named `roots_native` and `solve_native`.
Complex polynomial roots are unsupported. Custom root-solver callbacks require
further interface work. Owned B-splines and `ppoly_from_spline` conversions are
covered by the [B-spline interfaces](interpolate_bspline_c_api.md).

## C buffers and generated groups

The groups are `interpolate_polynomial_ownership`, `interpolate_cubic`,
`interpolate_cubic_scalar`, `interpolate_cubic_channels`,
`interpolate_ppoly_real`, `interpolate_ppoly_complex`,
`interpolate_bpoly_real` and `interpolate_bpoly_complex`. Their headers are
`include/scifort_generated_<group>.h`; the
[aggregate header](../include/scifort_generated.h) includes them.

| Reviewed group | Entry points | Generated transport contracts |
| --- | ---: | --- |
| Polynomial owner lifecycle | 12 | [Shared ownership](interpolate_polynomial_ownership_shapes.md) |
| Cubic construction and conversion | 9 | [Constructors](interpolate_cubic_shapes.md) |
| Scalar cubic methods | 8 | [Scalar](interpolate_cubic_scalar_shapes.md) |
| Multichannel cubic methods | 7 | [Channels](interpolate_cubic_channels_shapes.md) |
| Real PPoly | 20 | [Power basis](interpolate_ppoly_real_shapes.md) |
| Complex PPoly | 17 | [Complex power basis](interpolate_ppoly_complex_shapes.md) |
| Real BPoly | 19 | [Bernstein basis](interpolate_bpoly_real_shapes.md) |
| Complex BPoly | 17 | [Complex Bernstein basis](interpolate_bpoly_complex_shapes.md) |

Create the reviewed opaque owner before construction, and destroy it exactly
once with its matching destructor. Do not copy or dereference C handles.
Constructors and owned transforms preserve destinations on failure; extension
commits a private native copy only after successful completion. Handles must be
live and have the correct type. C callers coordinate concurrent access themselves;
Python owner operations use runtime locks, including capacity probe/retry pairs.

Array storage is contiguous and column-major, with valid non-NULL pointers even
for zero-length buffers. Nonempty buffers must not overlap. Complex arrays and
scalars use interleaved real/imaginary binary64 components, avoiding compiler
complex ABI conventions. Optional scalar arguments use a presence flag of zero
or one. Integer extents use the declared C `int` range.

Allocated native results use capacities `n_values1`, etc., and report required
extents as `used_values1`, etc. An undersized result buffer returns transport
status 9. Python facades handle probes internally. Scalar cubic array results
have exactly the query-vector length and use the reviewed automatic-result
generator policy instead of a capacity protocol.

Status zero means successful transport/native completion; invalid fits or
owned transforms return 1, allocation failure returns 8, and transport/capacity
failure returns 9. Native value functions without a status retain their NaN
semantics, including inappropriate scalar-channel conveniences for multichannel
polynomials. A zero status therefore does not imply a finite numerical value.
Consult each generated header for its output-preservation contract.

## Validation scope

The focused tests compare cubic and real/complex polynomial values, calculus,
basis conversions, boundary conditions and extension against installed SciPy
as a black-box reference. They also exercise ownership, capacity errors, invalid
shapes, extreme derivative orders, threads, C11/C++11 clients and the existing
native polynomial tests. Run `test_polynomial_c_api.py` with the normal Python
test environment; the build fixture records the compiler and flags in its
build directory. No numerical implementation is imported from SciPy.
