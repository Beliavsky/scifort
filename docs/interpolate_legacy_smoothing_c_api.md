# Legacy interpolation, smoothing and root callbacks from C and Python

The 22 generated entry points add real/complex legacy interpolation, natural
cubic smoothing splines and optional custom real-polynomial root solvers.
They use the existing numerical providers in
[interpolate_legacy.f90](../src/interpolate_legacy.f90),
[interpolate_smoothing.f90](../src/interpolate_smoothing.f90) and
[interpolate_piecewise.f90](../src/interpolate_piecewise.f90).
No interpolation algorithm is implemented in Python.

## Python

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
x = np.linspace(0., 3., 19)
y = np.sin(x)
with lib.interpolate.interp1d(x, y, kind="cubic") as fit:
    values = fit([.5, 1.5])

fit, penalty = lib.interpolate.make_smoothing_spline(
    x, y, lam=.02, return_penalty=True)
with fit:
    values = fit([.5, 1.5])
    with fit.derivative() as slope:
        derivatives = slope([.5, 1.5])

def real_roots(coefficients, lower, upper):
    roots = np.roots(coefficients)
    selected = (np.abs(roots.imag) < 1e-12)
    selected &= (roots.real >= lower) & (roots.real <= upper)
    return np.sort(roots.real[selected])

with lib.interpolate.ppoly([[1.], [-.5]], [0., 1.]) as polynomial:
    assert np.allclose(polynomial.roots(root_solver=real_roots), [.5])
```

Observations use shape `(nodes, ...)`, with the observation axis first.
Trailing channel dimensions flatten in Fortran order and are restored after
evaluation. Query arrays may have arbitrary shape, including empty extents.
Use a context manager or `close()` for owned objects. Construction copies the
inputs; failed construction preserves an existing raw destination. Use after
close, copying and pickling are rejected.

`interp1d` accepts real or complex observations and the nine native modes:
`linear`, `nearest`, `nearest-up`, `previous`, `next`, `zero`, `slinear`,
`quadratic` and `cubic`. Nodes/data must be finite, nodes distinct, with at
least two nodes (three for quadratic, four for cubic). Nodes are sorted unless
`assume_sorted=True`, which requires increasing input. `bounds_error` defaults
to true unless extrapolating. Set `bounds_error=False` for NaN fills or supply
`fill_value`, `fill_below` and `fill_above`; `extrapolate=True` selects native
endpoint extrapolation. `bounds_error=True` and extrapolation are incompatible.
These native options differ from SciPy's string-valued `fill_value="extrapolate"`
and tuple-valued asymmetric fills. Invalid/nonfinite queries raise `ValueError`;
raw group calls expose the native status instead. The fixed observation axis
also differs from SciPy's legacy default last axis.

`make_smoothing_spline` accepts finite real observations, at least five strictly
increasing nodes, optional finite positive weights `w`, and finite `lam >= 0`.
Weights are not squared. An absent penalty selects native generalized cross
validation independently for each data channel. `return_penalty=True` returns
`(fit, selected_penalty)`, with the penalty shaped like the trailing data axes
(a scalar for scalar observations). This return option is a **SciFort extension**.
The result is an owned `PPoly`; SciPy returns a `BSpline`. Evaluation and calculus
use the ordinary [piecewise-polynomial interface](interpolate_polynomial_c_api.md).

`PPoly.roots(..., root_solver=callback)` and `solve(y, ..., root_solver=callback)`
add a **SciFort extension** to these shared methods. The callback receives an
owned read-only vector of descending segment coefficients and inclusive local
coordinate bounds; return a one-dimensional numeric real vector of roots.
The native solver handles segment offsets, ordering, jumps, repeated roots and
identically zero intervals. Omitting the callback retains the existing native
backend. Complex polynomial roots remain unsupported by these real-root methods.
Callbacks may raise Python exceptions, which are rethrown after native return.
The private native snapshot remains valid if a callback closes or mutates the
original polynomial. The facade uses the native accumulation-buffer bound for
one call, avoiding a callback-invoking capacity probe/retry.

## C contracts and generated configuration

Headers are
[constructors](../include/scifort_generated_interpolate_legacy.h),
[real methods](../include/scifort_generated_interpolate_legacy_real.h),
[complex methods](../include/scifort_generated_interpolate_legacy_complex.h),
[smoothing](../include/scifort_generated_interpolate_smoothing.h) and
[root callbacks](../include/scifort_generated_interpolate_piecewise_callbacks.h).
Use the shared
[ownership header](../include/scifort_generated_interpolate_polynomial_ownership.h)
to create/destroy opaque destinations. These handles contain only reviewed
native values/allocatable components. Destruction invalidates all aliases.
Arrays are column-major binary64; complex values use interleaved real/imaginary
pairs. Caller buffers must have the declared extents, valid storage and no
unsupported aliasing. Presence flags distinguish omitted options from supplied
zeros. Character modes use the header's integer enum.

Legacy vector/matrix evaluations use capacity extents and returned `used_values*`
extents; status 9 reports insufficient capacity. Native status 1 rejects invalid
input; legacy status 2 means out-of-bounds, smoothing status 2 a singular solve.
Ownership allocation failures report 8. Ordinary transport/callback errors
report 9. Smoothing always returns `selected_lam` in a caller-owned scalar/vector;
read this side buffer only after status zero. The vector extent equals the
observation channel count. Failed smoothing preserves the owned destination.

The root callback ABI is:

```c
int solver(int n, const double *coefficients, double lower, double upper,
           int *count, const double **values, void *context);
```

Return zero with a nonnegative C-int count and contiguous borrowed result
storage. Nonempty results require a valid pointer; empty results may use NULL.
Keep result storage alive through the enclosing call. The adapter immediately
copies it into native allocated storage and never frees it. Negative counts,
nonempty NULL pointers and nonzero callback status fail the call, preserve
ordinary output buffers, and skip later foreign callbacks. Context side effects
cannot be rolled back. The input coefficient pointer is borrowed/read-only and
must not be retained. Raw C callers choose their root capacity before the call;
retries invoke callbacks again, so retain the source handle if retrying.

The owning/forwarding and C policies live under
[bindings/cabi_config](../bindings/cabi_config), including the reviewed
[snapshot callback policy](../bindings/cabi_config/forwarding/interpolate_piecewise_callbacks.json)
and [smoothing side-output policy](../bindings/cabi_config/forwarding/interpolate_smoothing.json).
The generic transport is documented in the
[generator README](../tools/cabi_generator/README.md).
Generated shape pages link each wrapper's dimension requirements to its policy.
