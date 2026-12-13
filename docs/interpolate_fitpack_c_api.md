# FITPACK tuples and fitting from C and Python

These 35 generated entry points cover scalar and parametric FITPACK tuple
construction, copied components, fitting, evaluation, scalar calculus and explicit
continuation state. They also expose `make_splrep` and `make_splprep`, which return
the existing owned [B-spline objects](interpolate_bspline_c_api.md).
The numerical implementation remains
[interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) and its
existing fitting kernels. Python performs shape, option and lifetime handling.

## Python

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
x = np.linspace(0., 4., 41)
y = np.sin(x)
with lib.interpolate.splrep(x, y, k=3, s=0) as fit:
    values = fit([.5, 1.5])
    t, c, k = fit.as_tuple()  # Independent copies of native tuple components.
    integral = fit.integrate(0., 4.)
    with fit.derivative() as derivative:
        slopes = derivative([.5, 1.5])

# Reconstruct a caller-supplied scalar tuple through the generated constructor.
with lib.interpolate.fitpack_tck(t, c, k) as copied:
    values = lib.interpolate.splev([.5, 1.5], copied)

# The state option is a SciFort extension: history is caller-owned and explicit.
with lib.interpolate.fitpack_continuation() as history:
    with lib.interpolate.splrep(x, y, s=.1, state=history):
        pass
    with lib.interpolate.splrep(x, y, s=.01, task=1, state=history) as continued:
        values = continued(x)
    history.reset()

coordinates = np.column_stack((np.cos(x), np.sin(x)))
with lib.interpolate.splprep(coordinates, s=0) as curve:
    parameters = curve.parameters
    values = curve(parameters)

curve, parameters = lib.interpolate.make_splprep(coordinates, s=0)
with curve:
    values = curve(parameters)
```

Owned `FitpackTCK`, `FitpackContinuation` and `BSpline` objects support context
managers and repeated `close()`. Calls after close, copying and pickling are
rejected. Inputs are copied into native storage. Getters return independent
copies, with no pointer into a native component exposed to Python.

`FitpackTCK` exposes `t`, `c`, `k`, `as_tuple()`, evaluation and `to_bspline()`.
Parametric tuples additionally expose `parameters`; scalar tuples additionally
provide `integrate(a,b)`, `derivative(n=None)`, `antiderivative(n=None)` and
`derivatives(x)` (all derivative orders at one in-domain coordinate). The
procedural conveniences `splev`, `splint`, `splder`, `splantider` and `spalde`
accept these owned tuple objects. Raw generated groups expose every native
overload, including scalar-query, validity, channel-count and coefficient-count
methods.

Scalar `splrep` coefficients retain native padding, normally to the knot count.
Parametric coefficients have shape `(coefficient_count, ...)` without padding.
Coordinates use `(samples, ...)`, with samples first; trailing channel dimensions
flatten in Fortran order. Parametric evaluation restores the query shape followed
by those channel dimensions. Scalar queries and empty query batches are valid.
This differs from SciPy's legacy `splprep` sequence of coordinate vectors.
The native `splprep` result is one owned object containing both tuple and
parameter sites, rather than SciPy's `(tck, u)` pair. `make_splprep` returns
`(BSpline, parameters)`.

`fitpack_tck(t,c,k,parameters=...)` accepts one-dimensional scalar coefficients
or parametric coefficients with trailing channel axes. Parametric construction
requires the original increasing parameter sites. The generated constructor
copies every public component, validates the complete native tuple, and commits
the destination only on success. Scalar tuple validity permits degree zero and
degrees above five when their knot/coefficient layout is valid; the fitting
procedures accept degrees one through five. Unused scalar coefficient padding
does not affect native validity. The early degree check also safely rejects
impossible large degrees without overflowing integer arithmetic.

## Fitting options and compatibility

Absent weights are one, and absent parameter sites use normalized chord lengths.
Both legacy fits default to `s=0` in SciFort. Pass `s` explicitly when comparing
with SciPy's legacy defaults. Positive `w` values multiply residuals, so the
constraint is the sum of squared weighted residuals. `s=0` interpolates;
`task=-1` performs fixed-knot least squares. Scalar legacy `splrep` takes interior
knots; nonperiodic legacy `splprep` takes a complete endpoint-padded knot vector.
Native periodic fixed-knot fits take interior knots. Modern `make_splrep` and
`make_splprep` use full knots for positive `s`; their supplied `t` and `nest` options
are mutually exclusive. At `s=0` their weights, knots and `nest` must be absent.

Optional legacy `per=True` fits use the final site as a period endpoint and ignore
the final ordinate/coordinate row and weight. Modern `bc_type="periodic"` is a
**SciFort extension** option and requires matching endpoint observations. Native
modern interpolation at `s=0` wraps evaluation for degree greater than one;
positive-`s` fits use ordinary B-spline extrapolation. The facade preserves these
flags through owned calculus and PPoly conversion.

Legacy `ext` is an integer policy: 0 extrapolates, 1 returns zero outside the base
interval, 2 rejects an outside query, and 3 evaluates at the clipped boundary
coordinate. Native policy 3 clips queries for every derivative order. SciPy
1.15.3 instead extrapolates positive-order derivatives under `ext=3`; this
documented native behavior is preserved. Queries must be finite, and legacy
derivative orders must lie between zero and the stored degree.

State is a **SciFort extension** option to `splrep`/`splprep`. A newly created or
reset state is invalid until a successful task-0 fit. Task 1 requires a matching
prior fit: observations, sites, weights, degree, domain, scalar/parametric mode
and periodic choice must match the native continuation rules. Task -1 forbids
state. Separate generated stateless entries omit the optional native object
entirely; stateful entries require a real history handle. Native failure
preserves both the previous destination and history. There is no hidden global
fitting cache.

## C and generated contracts

Use the shared
[ownership header](../include/scifort_generated_interpolate_polynomial_ownership.h)
to create and destroy `tck_scalar`, `tck_parametric` and `tck_state` handles.
Fitting and result methods are in
[interpolate_fitpack.h](../include/scifort_generated_interpolate_fitpack.h),
[scalar tuple methods](../include/scifort_generated_interpolate_tck_scalar.h),
[parametric tuple methods](../include/scifort_generated_interpolate_tck_parametric.h)
and [continuation methods](../include/scifort_generated_interpolate_tck_state.h).
Existing polynomial and B-spline handle identities and C symbols are preserved.

Array arguments are contiguous column-major binary64 buffers, with explicit
extents and no unsupported overlap. Provide valid pointers, including for empty
ordinary arrays, and valid scalar output pointers. Presence flags distinguish
absence from supplied zeros; header enums describe modern boundary strings.
Opaque handles must be live and belong to the configured type/library.
Destruction invalidates every alias. Constructor inputs and public-component
getters copy data; no native allocatable descriptor or allocator crosses C.

Status 0 means success; native statuses are 1 invalid input, 2 unsupported request,
3 numerical failure and 4 outside-domain rejection. Allocation failure is 8;
transport, handle and capacity errors use 9. Read ordinary outputs only on success.
Capacity queries additionally report their required `used_*` extents under
status 9. `make_splprep` always returns selected parameter sites in a caller-owned
capacity buffer; insufficient capacity preserves the owning spline destination.
Retrying with sufficient capacity may repeat fitting. Stateful tuple fits publish
their destination and history together only after native completion succeeds.

Policies under [bindings/cabi_config](../bindings/cabi_config) select exact
providers, ownership identities, component constructors/getters, optional-state
absence/promotion and parameter-output capacities. See the
[generator documentation](../tools/cabi_generator/README.md) and generated
[fitting shape contracts](interpolate_fitpack_shapes.md),
[scalar contracts](interpolate_tck_scalar_shapes.md),
[parametric contracts](interpolate_tck_parametric_shapes.md) and
[state contracts](interpolate_tck_state_shapes.md).
