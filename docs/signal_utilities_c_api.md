# Resampling and signal utilities through C and Python

The reusable generator creates 86 explicit-shape C entry points, their native
forwarding adapters and low-level Python methods from reviewed SciFort
configuration. Numerical calculations remain in the existing native providers.
The handwritten Python facade supplies Python axes, array layouts and return
conventions.

| Generated group | Methods | Native operations |
| --- | ---: | --- |
| `signal_multirate` | 39 | Fixed-rank upfirdn, polyphase resampling and decimation |
| `signal_fourier_rate` | 8 | Fixed-rank Fourier resampling and window callbacks |
| `signal_analytic` | 3 | Fixed-rank Hilbert transforms |
| `signal_analytic_nd` | 2 | Arbitrary-rank one-axis and two-axis Hilbert transforms |
| `signal_detrending` | 6 | Real and complex detrending |
| `signal_polynomial` | 13 | Savitzky-Golay coefficients, filtering and irregular fits |
| `signal_rate_nd` | 15 | Arbitrary-rank resampling and decimation |

## Python use

After loading a built library with `scifort.Scifort`, use `api.signal`:

```python
import numpy as np

x = np.sin(np.arange(64.) * .1)
filtered = api.signal.upfirdn([.25, .5, .25], x, up=2, down=3)
polyphase = api.signal.resample_poly(x, 2, 3)
periodic, times = api.signal.resample(x, 48, t=[0., .1])
decimated = api.signal.decimate(x, 3, n=8, ftype="fir")
analytic = api.signal.hilbert(x)
trend_removed = api.signal.detrend(x)
smoothed = api.signal.savgol_filter(x, 9, 3)
weights = api.signal.savgol_coeffs(9, 3)
```

Numeric inputs are copied to binary64 transport buffers as necessary; byte
order and strided views are supported. Array axes use Python's zero-based,
negative-axis convention. `resample` and `resample_poly` default to axis 0;
filtering, decimation, Hilbert and detrending default to the last axis.
Detrending supports ranks 1 through 3. The other array facade methods support
ranks 1 through 15, subject to their native dimension constraints.

`resample` returns an array when `t` is absent and `(array, output_times)` when
`t` is supplied. At least two real time coordinates are required; native code
uses the first two to determine sample spacing. A named window can be a string
or a tuple such as `("kaiser", 4.)`. Array windows supply FFT-bin weights to
`resample` and FIR taps to `resample_poly`. Real-input Fourier resampling requires
real weights; complex-input resampling also accepts complex weights.

A callable Fourier window receives an independent, read-only vector of FFT
frequencies and returns weights with the same shape. The callback is retained
only for that call. Native code evaluates it once before processing the batch.
Python exceptions are deferred until native cleanup and reraised with their
identity preserved. Reentrant calls are supported by the adapter protocol;
callback-owned context is never stored in a module variable.

`hilbert` requires real input. `hilbert2` requires rank at least two and defaults
to the last two axes. Its native two-axis transform suppresses even-length
Nyquist bins, whereas installed SciPy 1.15.3 retains them. This existing SciFort
behavior is preserved; do not expect agreement for those bins. Single-axis
Hilbert transforms follow their existing separate Nyquist convention.

Savitzky-Golay `pos` uses a zero-based integer sample position. Explicit fractional
positions cannot be requested through the native integer position argument. Detrending accepts
`linear`/`l` and `constant`/`c`; breakpoints are zero-based sample boundaries.
Its `overwrite_data` hint does not grant native code permission to modify input
storage owned by the caller.

The following are **SciFort extensions**:

- Complex Savitzky-Golay filtering and irregular local-polynomial fits.
- `savgol_irregular(x, y, window_length, polyorder, weights=..., query=...)` for
  real observation coordinates, optional real weights and optional real queries.
- Custom `taps`, `sos` or paired `b`/`a` decimation coefficients; these forms are
  alternatives and exclude designed-filter options. Complex FIR taps can be
  supplied through `resample_poly`; the custom decimation FIR form is real.
- Batched `hilbert2(..., axes=(a, b))` with arbitrary distinct axes.

## C memory and error contracts

Include the relevant `include/scifort_generated_signal_*.h` headers, or the
aggregate `include/scifort_generated.h`. Fixed-rank functions receive explicit
extents. ND functions receive flattened arrays and integer extent vectors.
Storage is contiguous and column-major. Complex values use adjacent real and
imaginary doubles. Arrays and scalar output pointers must be valid and non-NULL,
including zero-size array buffers. Nonempty buffers must not overlap.

Optional arguments use presence flags; character options use reviewed integer
enums. Absent arguments retain native defaults. The generated headers and
configuration give each symbol's exact argument order and enum catalogue.
The Python layer converts axes and booleans; the C boundary uses native
one-based axes and interoperable integer flags.

Status 0 means success. Native invalid-input errors normally use status 1;
transport validation uses status 9, allocated-output capacity failures use 11,
and foreign callback failure uses 8. Inspect the particular generated contract
before using an output after failure. Callback failures protect caller buffers;
complex staging and retained allocated outputs are published only after their
success checks. Caller storage remains caller-owned throughout each call.

Generated shape records:
[multirate](signal_multirate_shapes.md),
[Fourier resampling](signal_fourier_rate_shapes.md),
[Hilbert](signal_analytic_shapes.md),
[ND Hilbert](signal_analytic_nd_shapes.md),
[detrending](signal_detrending_shapes.md),
[polynomial filters](signal_polynomial_shapes.md), and
[ND resampling](signal_rate_nd_shapes.md).

## Generation and focused checks

CMD commands from the repository root:

```text
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_signal_interfaces.py --check
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_signal_utilities_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_signal_utilities_c_api -v
```

The focused tests exercise all 86 raw methods, Python rank/axis/layout rules,
windows, timestamps, callback errors and reentry, custom coefficients, irregular
polynomials, empty buffers, native regressions and strict C11/C++11 clients.
The concurrent test intentionally combines decimation and polynomial filtering.
Passing individual methods does not establish that combined threaded behavior.
