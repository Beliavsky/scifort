# One-dimensional spectral interfaces

For array axes and inversion, see the
[multidimensional spectral and inverse interfaces](signal_nd_inverse_c_api.md).

The generated `signal_spectral_real` group exposes `periodogram`, `welch`, `csd`,
`coherence`, `stft` and `spectrogram`. `signal_spectral_complex` adds the six
complex-input methods and real/complex and complex/real CSD/coherence overloads:
16 C symbols and generated Python methods altogether. They call existing native
functions; the generator contains no spectral formula or numerical defaults.

The [forwarding recipes](../bindings/cabi_config/signal_bridges.json) generate
explicit-shape Fortran adapters, C declarations and Python transports. Native
allocated records stay inside Fortran. The generated shape contracts are
[real](signal_spectral_real_shapes.md) and [complex](signal_spectral_complex_shapes.md).

## Python

```python
from scifort import Scifort
api = Scifort("scifort.dll")
frequencies, power = api.signal.welch(samples, fs=1000.0, nperseg=256)
frequencies, times, values = api.signal.stft(samples, nperseg=128)
```

The six methods select real/complex/mixed native overloads from input dtypes.
Inputs are one-dimensional; arrays are converted to binary64 real or complex.
Output matrices have shape `(frequency, time)`. The Python layer sizes result
buffers, checks native status and returns trimmed independent arrays. Raw groups
remain available for callers needing explicit capacities and used sizes.

`None` retains native optional absence, including default window, detrending,
scaling, averaging and segment choices. `stft(boundary=None)` explicitly disables
extension; its Python default is `"zeros"`. `detrend=False` selects `"none"`.
A callable receives a writable segment copy and may return a replacement or
mutate it and return `None`. Exceptions are re-raised after the foreign call.
Callbacks are synchronous and never retained. Concurrent calls use independent
state; user callback state must itself be safe to share.

Windows accept names, explicit sample vectors, or tuples containing a name and
up to two native scalar parameters. General-cosine tuples take a coefficient
vector. `window_parameter`, `window_parameter2`, `window_coefficients` and
`window_values` are **SciFort extension** keywords following native conventions.
For less common multi-parameter windows, supply explicit samples. A data window
excludes a supplied named window or its parameters. Its length fixes the segment
length; a supplied `nperseg` must agree. Periodogram windows instead cover the
retained input after any `nfft` truncation.

SciFort's native endpoint, validation-order and status behavior is authoritative.
Complex spectra are two-sided. Mixed coherence promotes the real signal to
complex, yielding a common full frequency grid; SciPy 1.15.3 fails for some mixed
coherence calls because its auto-spectra have different bin counts. Unequal
coherence input lengths need compatible auto/cross frequency grids: native
procedures now return invalid-input status rather than indexing incompatible
arrays. An explicit common `nperseg` can make unequal lengths valid.

## C buffers and errors

See the individual generated headers under `include/`. Every array uses contiguous
column-major caller-owned memory, with nonoverlapping valid non-null buffers
even for zero extents. Complex arrays use interleaved real/imaginary doubles.
Presence flags distinguish absence from present empty arrays and enum values.
Absent values are ignored. Callbacks use separate borrowed input/output buffers
and a borrowed context pointer; no Fortran descriptor or record layout crosses C.

On native success, used sizes are reported before every field capacity is
validated. Insufficient capacity returns status 9; native errors retain their
status; foreign callback failure maps to 10. Real record data are zeroed on native
or capacity errors, while complex output publication follows the generated
transactional contract (preserved on error). Invalid transport arguments and
callback failure preserve ordinary caller outputs. Inspect status before using
data or used sizes; only capacity errors promise required extents. Oversized
successful buffers are zero-padded.

## Focused validation

From CMD with the compiler on `PATH`:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_signal_spectral_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_signal_spectral_c_api -v
```

The fixture compiles the affected native closure, compares all 16 methods with
direct native calls and SciPy references, compiles C11/C++11 clients for every
symbol, tests callbacks/defaults/capacities, and runs dependent native spectral
regressions. Checked flags include `-O0 -g -fcheck=all -fbacktrace -ftrapv`;
optimized flags use `-O3`. This focused check does not replace a full `fpm test`
before release or merge.

The initial consuming validation used GNU Fortran/GCC/G++ 17.0.0
20261129 (experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 on Windows.
Both profiles passed all 16 direct-native comparisons, the corresponding SciPy
comparisons, C11/C++11 clients, capacity/default/callback checks, seven existing
dependent native programs and the new coherence-grid regression. Additional
focused checks in both profiles cover complex callbacks, empty results, strided
and non-native-endian inputs, and caller-input protection on callback errors.
The existing window constructor/factory integration also passed its focused
checked regression. No full native `fpm test` was run for this bounded batch;
it remains required before release or merge.

The full generator regression suite passed all 268 tests for the interface
implementation committed in `e2ce266` and consumed by `0c12cc8`:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools\cabi_generator\tests -v
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_signal_interfaces.py --check --timing
```

The freshness check verified all 2,579 pipeline artifacts. Source fingerprints
confirmed both compiled closures and the full generator run covered their final
source files. All 576 existing individual C headers and 4,860 existing generated
Python signatures were preserved.
