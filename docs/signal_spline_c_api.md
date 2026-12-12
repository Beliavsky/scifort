# Generated signal-spline interfaces

All 36 public numerical procedures/overloads in three native providers have
generated C/Python interfaces:

| Python group | Methods | Coverage |
| --- | ---: | --- |
| `signal_spline` | 12 | Real/complex cubic/quadratic 1D coefficients and scalar/vector evaluation |
| `signal_spline2d` | 8 | Real/complex 2D coefficients, smoothing filters and two symmetric-IIR helpers |
| `signal_spline2d_eval` | 16 | Real/complex cubic/quadratic scalar/vector/matrix evaluation and independent-axis grids |

The native providers are [1D splines](../src/signal_spline.f90),
[2D splines](../src/signal_spline2d.f90) and
[2D evaluation](../src/signal_spline2d_eval.f90). Their reviewed forwarding
configurations are [1D](../bindings/cabi_config/forwarding/signal_spline.json),
[2D](../bindings/cabi_config/forwarding/signal_spline2d.json) and
[evaluation](../bindings/cabi_config/forwarding/signal_spline2d_eval.json).
The Python conventions live in
[_signal_splines.py](../bindings/python/scifort/_signal_splines.py).
Numerical recurrences and existing SciPy BSD notices are retained.

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
x = np.sin(np.arange(35.0) / 3.0)
c = api.signal.cspline1d(x)
y = api.signal.cspline1d_eval(c, np.linspace(-2.0, 38.0, 101))
image = np.sin(np.arange(77.0)[:, None] / 7.0) + np.cos(np.arange(83.0)[None, :] / 8.0)
coeff = api.signal.cspline2d(image)
values = api.signal.cspline2d_eval(coeff, [0.0, 1.5, 20.0], 3.25)
grid = api.signal.cspline2d_grid(coeff, [0.0, 1.5, 20.0], [2.0, 3.25])
```

Thirteen conveniences expose `cspline1d`, `qspline1d`, their `_eval` methods,
`cspline2d`, `qspline2d`, `spline_filter`, the four 2D `_eval`/`_grid` methods,
and `symmetric_iir1`/`symmetric_iir2`. Real/complex coefficient and evaluation
overloads are selected from the coefficient/input dtype. Queries are real.
Sequences, views and non-native byte order are accepted. Results own their data.

| Coordinate convention | Native Fortran / raw C and Python | Python convenience |
| --- | --- | --- |
| 1D evaluation | Physical knot coordinates; `dx=1`, `x0=0` by default | Same physical coordinates; no index offset |
| 2D paired/grid evaluation | One-based row and column coordinates | Zero-based row and column coordinates; adds one before the native call |

1D evaluation accepts scalar queries or query arrays of ranks 1 through 15;
array queries are flattened for one native call and reshaped afterward. Spacing
may be negative but must be finite and nonzero; the origin must be finite.
Empty queries are permitted with a nonempty valid coefficient vector.

2D paired queries broadcast row/column arrays, use scalar/vector/matrix native
overloads as appropriate, and reshape higher-rank query arrays after one vector
call. Grid methods require independent row/column vectors and return shape
`(len(rows), len(cols))`; either query axis may be empty. Coefficient matrices
must have positive extents. Evaluation reflects outside coordinates with the
native whole-sample mirror convention. The four named 2D evaluation/grid
conveniences are **SciFort extensions**, compared against SciPy's
`ndimage.map_coordinates` with `prefilter=False` and `mode='mirror'`.

## Smoothing and helper contracts

1D coefficient inputs must be nonempty and finite. Quadratic `lamb` must be zero.
Positive cubic smoothing requires at least three samples and `lamb>1/144`;
the native implementation also rejects an unstable derived pole. Zero means
interpolation. These are existing native limitations.

2D coefficient inputs must have positive extents and finite values. Quadratic
smoothing likewise requires zero. Cubic strengths through `1/144` use the native
interpolation branch; strengths above it require both extents at least two.
`precision=None` preserves the native `1e-6` boundary stopping tolerance. Finite
precision values outside `(0,1)` select that default. `spline_filter` defaults
to `lmbda=5`. One-pixel interpolation axes are supported.

Existing 2D boundary truncation gives different reference tolerances from 1D
interpolation. Tests retain the native suite's ordinary absolute bounds of
`3e-6` for 2D coefficients and `3e-5` for smoothing filters; scalar/vector
evaluation uses tighter floating-point tolerances. These interfaces do not
replace or retune the native recurrences.

The public `symmetric_iir1` and `symmetric_iir2` conveniences are **SciFort
extensions** exposing the native low-level helpers. Both return complex vectors,
including for real input, and require explicit `eps`. Generated guards enforce:

| Helper | Signal length | Scalar domain |
| --- | ---: | --- |
| `symmetric_iir1(signal, r, gain, eps)` | At least 1 | Finite `r`, `gain`, `eps`; `abs(r)<1` |
| `symmetric_iir2(signal, r, omega, eps)` | At least 2 | Finite `r`, `omega`, `eps`; `0<abs(r)<1`; `sin(omega)` nonzero |

A finite nonpositive `eps` disables early truncation and uses all available
samples; it is intentionally permitted. The original native helpers have no
status argument and assume their indexing/scalar preconditions. The bridges
check those preconditions before native execution, without changing valid-call
arithmetic or native signatures. Nonfinite signal elements follow the native
helper's arithmetic propagation behavior.

## C and raw Python buffers

Use the generated [1D header](../include/scifort_generated_signal_spline.h),
[2D header](../include/scifort_generated_signal_spline2d.h) and
[evaluation header](../include/scifort_generated_signal_spline2d_eval.h).
All array buffers are contiguous and column-major. Complex scalars/arrays use
interleaved real/imaginary double pairs. Every buffer/pointer, including an empty
buffer or absent optional scalar placeholder, must be valid and non-NULL.
Input/output buffers must not overlap.

Allocated results use exact dimensions (`n_value1`, `n_value2`). Coefficient and
filter results retain their input shape; paired evaluation retains its query
shape; grid results use independent query-axis lengths. Scalar results use
ordinary output pointers. Native defaults are preserved through optional
presence flags. The raw method names select the native overload explicitly.

Status 0 means success, 1 a native validation failure, and 9 a reviewed
transport/precondition/shape failure. Only successful results are meaningful.
Complex C outputs publish only on success, preserving caller buffers on errors.
Conveniences raise `ValueError` on nonzero status; raw methods return status and
outputs for inspection.

## Validation

[Interface tests](../bindings/python/tests/test_signal_spline_c_api.py) exercise
all 36 numerical methods, 13 conveniences, SciPy coefficient/evaluation/IIR
references, complex linearity, coordinates, broadcasting, empty queries, invalid
inputs, exact buffers, protected outputs and concurrent calls. Strict C11/C++11
clients and the three native spline plus two spatial dependency regression
programs run against the affected dependency closure. The reviewed spline and
separable-filter procedures are recursive to support independent concurrent calls.

Checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use
`-O3`, both with Fortran 2018 and implicit-interface errors. Initial validation
uses GNU Fortran 17.0.0 20261129 (experimental) on Windows.

After regenerating production artifacts, run from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_signal_spline_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_signal_spline_c_api -v
```
