# Generated wavelet and ridge-peak interfaces

All 12 public numerical procedures/overloads in
[signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) have generated C/Python
interfaces. The two abstract callback interfaces are transport contracts, rather
than numerical entry points. Native formulas and ridge detection remain in the
Fortran provider, with their existing SciPy BSD attribution.

| Raw Python methods in `signal_cwt_peaks` | Count |
| --- | ---: |
| `ricker_wavelet`, `morlet2_wavelet` | 2 |
| `cwt_ricker`, `cwt_wavelet` | 2 |
| `cwt_morlet2_real`, `cwt_morlet2_complex` | 2 |
| `cwt_complex_wavelet_real`, `cwt_complex_wavelet_complex` | 2 |
| `find_peaks_cwt`, `find_peaks_cwt_magnitude` | 2 |
| `find_peaks_cwt_complex_real`, `find_peaks_cwt_complex_complex` | 2 |

The [forwarding configuration](../bindings/cabi_config/forwarding/signal_cwt_peaks.json)
and [C policy](../bindings/cabi_config/signal_cwt_peaks.json) generate the bridges,
adapters, [header](../include/scifort_generated_signal_cwt_peaks.h), shape guide
and raw Python methods. The project-specific Python conventions are in
[_wavelets.py](../bindings/python/scifort/_wavelets.py).

## Python conveniences

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
x = np.sin(np.arange(127.0) / 5.0)
widths = np.arange(1.0, 10.0)
coefficients = api.signal.cwt_ricker(x, widths)
complex_coefficients = api.signal.cwt_morlet2(x, widths, omega0=5.0)
peaks = api.signal.find_peaks_cwt(x, widths)
custom = api.signal.cwt_wavelet(x, widths, api.signal.ricker_wavelet)
```

Nine conveniences expose the two sample functions, four transform functions
and three peak finders. Complex transforms and peak finders choose the real or
complex input overload automatically. Coefficient matrices have shape
`(len(widths), len(x))`. Peak results are sorted zero-based `numpy.intp` arrays.
Inputs accept sequences, array views and non-native byte order. Empty signals
and widths, nonpositive widths and nonfinite numerical inputs are rejected by
the native methods; conveniences raise `ValueError` on nonzero status.

`ricker_wavelet(points, width)` and `morlet2_wavelet(points, width)` preserve
fractional `points` and return `ceiling(points)` samples. Points and widths must
be finite and positive. The native standalone Morlet sampler fixes `omega0=5`;
`cwt_morlet2` accepts an optional center frequency.

Custom kernels have Python signature `wavelet(points, width)` and must return a
finite vector of exactly `ceiling(points)` entries. `points` can be fractional;
rounding it before calculating sample coordinates changes the native contract.
The real CWT requires real kernel values. Complex CWT uses the conjugate of the
time-reversed kernel. Callback exceptions retain their identity; wrong result
shapes are rejected. Calls are synchronous and support reentry and independent
concurrent invocations.

`find_peaks_cwt` accepts optional `max_distances`, `gap_thresh`, `min_length`,
`min_snr`, `noise_perc`, `window_size` and a real `wavelet` callback. A supplied
`max_distances` needs at least one entry per width; extra entries are ignored.
The complex finder also accepts `omega0` and a complex callback.
`find_peaks_cwt_complex` and `find_peaks_cwt_magnitude` are **SciFort extensions**:
ridge maxima and percentile noise are computed from complex coefficient
magnitudes. The latter accepts an existing `(len(widths), n)` coefficient matrix.

Even-width kernels can give nearly tied neighboring ridge maxima for symmetric
signals. Existing native regressions permit a one-bin shift for those cases.
Exact SciPy index comparisons use off-grid peak centers to avoid that ambiguity.

## C and raw Python contracts

All array buffers use contiguous column-major storage. Complex values use
interleaved real/imaginary doubles. Every buffer, including empty buffers, scalar
placeholders and output pointers, must be valid and non-NULL. Buffers must not
overlap. There is no global mutable callback or numerical state.

The C custom-wavelet callback uses the standard paired-array signature:

```c
int wavelet(int n_inputs, const double *inputs,
            int n_output, double *output, void *context);
```

Here `n_inputs=2`, `inputs[0]=points`, `inputs[1]=width`, and
`n_output=ceiling(points)`. Complex output uses `2*n_output` doubles.
Return 0 on success; a nonzero callback result produces status 8. Context is
borrowed for the call; C callbacks must not retain borrowed array pointers.
Raw Python callbacks receive a read-only two-element input vector and return the
result vector. The conveniences unpack the two scalar arguments.

Sample/CWT outputs use exact result dimensions. Peak outputs use capacity
`n_value1` and report their valid prefix length as `value_used1`. A capacity of
`len(x)` is sufficient for peak methods; a magnitude matrix uses its column
count. Insufficient capacity returns 9 and reports the required length without
copying a result prefix. Native failures return 1 and leave the used length zero.
Complex C output buffers publish only on success. Raw sample functions preserve
the native empty-result convention for invalid parameters; the conveniences
validate their scalar parameters before requesting output storage.

## Validation

[Interface tests](../bindings/python/tests/test_wavelet_c_api.py) cover every
numerical entry point, fractional sample counts, direct convolution and SciPy
peak references, optional inputs, capacities, protected outputs, callback errors,
reentry, concurrency and strict C11/C++11 clients. The five existing native
wavelet regression programs run against the affected library dependency closure.
Checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use
`-O3`, both with Fortran 2018 and implicit-interface errors. Initial validation
uses GNU Fortran 17.0.0 20261129 (experimental) on Windows.

After regenerating production artifacts, run from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_wavelet_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_wavelet_c_api -v
```

Relative-extrema interfaces remain a separate pending batch, including pure
comparison callbacks and logical masks of ranks 1 through 15.
