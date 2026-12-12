# Generated relative-extrema and FIR-design interfaces

All nine public numerical entry points in three providers are exposed through
generated C/Python interfaces:

| Python group | Methods | Native provider |
| --- | ---: | --- |
| `signal_relative_extrema` | 6 | [Relative extrema](../src/signal_relative_extrema.f90): three index functions and three arbitrary-rank mask methods |
| `signal_fir2d` | 2 | [2D FIR](../src/signal_fir2d.f90): scalar/vector first-axis cutoffs |
| `signal_remez` | 1 | [Remez](../src/signal_remez.f90): equiripple coefficients, iteration count and grid ripple |

The corresponding [forwarding configurations](../bindings/cabi_config/forwarding/signal_relative_extrema.json),
[FIR configuration](../bindings/cabi_config/forwarding/signal_fir2d.json) and
[Remez configuration](../bindings/cabi_config/forwarding/signal_remez.json) generate
the Fortran bridges. C policies generate adapters, headers, raw Python methods
and shape guides. The project-specific Python layer is
[_extrema_design.py](../bindings/python/scifort/_extrema_design.py).

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
x = np.array([[0., 2., 0.], [1., 0., 3.]])
coordinates = api.signal.argrelmax(x, axis=1)
mask = api.signal.argrelextrema_mask(x, np.greater_equal, axis=-1, mode="wrap")
h = api.signal.firwin_2d([7, 9], "hamming", 0.2, window2="hann")
taps, iterations, ripple = api.signal.remez(
    17, [0., 0.3, 0.4, 1.], [1., 0.], fs=2., return_info=True)
```

`argrelmax`, `argrelmin` and `argrelextrema` return tuples of zero-based
`numpy.intp` coordinate arrays, following SciPy conventions. Input ranks 1 through
15, positive/negative Python axes, empty extents, array views and non-native byte
order are supported. The default axis is zero; `order>=1` and `mode` is `clip`
or `wrap`. Real NaN/infinity values retain the native comparison behavior.
The three `_mask` conveniences return boolean arrays with the input shape and
are **SciFort extensions**.

Custom predicates have scalar signature `comparator(a, b)` and must return a
Python or NumPy boolean scalar in the convenience layer. They must be pure:
no mutation of inputs or external state. The native pure procedure contract is
preserved. Python exceptions retain their identity and are re-raised before
caller-owned output arrays are published. Calls support reentry and independent
concurrent invocations. Raw calls use a numeric decision callback as described
below.

`firwin_2d` accepts a two-element positive integer `hsize`, a named `window` and
scalar/vector `fc`. Window tuples `(name, parameter)` are also accepted.
Separable designs support independent `window2`, `fc2`, `fs2`, `pass_zero2`,
`scale2` and window parameters. First-axis `fs` defaults to 2, and `fs2`
defaults to `fs`; passband selectors are native strings such as `lowpass` or `bandpass`.
Per-axis cutoffs/rates and ellipse options are **SciFort extensions**.

Separable output shape is `(hsize[0], hsize[1])`. Radial design with
`circular=True` returns `(hsize[1], hsize[0])`, preserving the native/SciPy
meshgrid convention. Radial designs accept positive `ellipse_axes` and rotation
`ellipse_angle` in radians; independent second-axis cutoffs, rates, passband and
scaling options are rejected there. Each requested extent is at most 100,000
and their product at most 20,000,000; the convenience checks these limits before
requesting output storage.

`remez` follows SciPy's parameter names, including `type` (`bandpass`, `hilbert`
or `differentiator`). Native defaults are `fs=1`, `maxiter=25` and
`grid_density=16`. There are two band edges and one optional positive weight per
desired gain. `return_info=True` is a **SciFort extension** returning
`(taps, iterations, ripple)`; the default returns only taps. SciFort's independent
exchange algorithm need not produce bitwise-identical SciPy coefficients. The
existing native test suite defines ordinary coefficient tolerances and separate
dense-grid ripple bounds for difficult designs.

## Low-level buffer and callback contracts

Use the generated [extrema header](../include/scifort_generated_signal_relative_extrema.h),
[2D FIR header](../include/scifort_generated_signal_fir2d.h) and
[Remez header](../include/scifort_generated_signal_remez.h). Arrays are contiguous
and column-major, with valid non-NULL buffers even for empty arrays. Array buffers
must not overlap. Raw/native array axes are one-based or negative and default to
the first axis. Shape vectors and flat lengths must agree; only ranks 1 through
15 are accepted by the mask methods.

Native index functions are one-dimensional. Their C/Python raw outputs use a
capacity `n_value1` with `value_used1` reporting the valid one-based index prefix.
Input length is sufficient capacity. Undersized capacity returns 9 and reports
the required length. Mask outputs use flat C integer buffers (`0=false`,
`1=true`); default Fortran logical representation and descriptors never cross the
C boundary. The bridge initializes its fresh logical output to false. Native
failure can publish those false flags; Python callback exceptions preserve
caller-supplied buffers through invocation-local staging. The native Fortran
mask API retains its original unchanged-on-error behavior.

C predicates use the pure numeric scalar protocol:

```c
double comparator(double a, double b, void *context);
```

Return `1.0` for true or `0.0` for false. The native adapter recognizes exactly
`1.0` as true; other numeric values map to false. There is no C callback failure
status channel for this pure protocol. Context is borrowed/read-only and may be
NULL; callbacks must not mutate inputs, context or global/external state.

FIR/Remez coefficient results use exact caller-supplied dimensions. Native Remez
optional diagnostics are always returned by the raw interface, under
`iterations` and `ripple`; the native selector is named `filter_type` there.
Status 0 is success, 1 invalid native input, 2 Remez nonconvergence, 8 logical
staging allocation failure, and 9 a reviewed transport/shape error. Convenience
methods raise `ValueError` for nonzero statuses; raw calls retain status and
diagnostics for inspection.

## Validation

[Focused tests](../bindings/python/tests/test_extrema_design_c_api.py) cover all
nine methods, all mask ranks/axes, empty arrays, scalar/custom predicates, result
capacities, callback errors, reentry/concurrency, 2D outer-product identities,
Remez reference/diagnostic cases, strict C11/C++11 clients and six native
regression programs. Checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`;
optimized builds use `-O3`, with Fortran 2018 and implicit-interface errors.
Initial validation uses GNU Fortran 17.0.0 20261129 (experimental) on Windows.

After regenerating production artifacts, run from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_extrema_design_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_extrema_design_c_api -v
```
