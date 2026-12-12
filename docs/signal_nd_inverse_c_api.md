# Multidimensional spectra, inverse STFT and overlap checks

Six reviewed groups add 26 generated C/Python methods. They call the original
native procedures; no transform or estimator is implemented in the interface
layer. The [forwarding recipes](../bindings/cabi_config/signal_bridges.json)
and [generator protocols](../tools/cabi_generator/README.md) keep project policy
separate from the reusable tool.

| Group | Methods | Native scope |
| --- | ---: | --- |
| `signal_spectral_nd_real` | 4 | Real periodogram, Welch, CSD and coherence |
| `signal_spectral_nd_complex` | 8 | Complex/mixed periodogram, Welch, CSD and coherence |
| `signal_timefreq_nd` | 6 | Real/complex STFT and real/complex spectrogram outputs |
| `signal_inverse_stft` | 2 | Allocated real/complex inverse results and completion codes |
| `signal_overlap_checks` | 4 | Named-window and explicit-window COLA/NOLA checks |
| `signal_inverse_stft_nd` | 2 | Real/complex reconstruction with configurable transform axes |

The generated shape contracts are [real spectra](signal_spectral_nd_real_shapes.md),
[complex spectra](signal_spectral_nd_complex_shapes.md),
[time-frequency transforms](signal_timefreq_nd_shapes.md),
[inverse results](signal_inverse_stft_shapes.md),
[overlap checks](signal_overlap_checks_shapes.md) and
[multidimensional inversion](signal_inverse_stft_nd_shapes.md).

## Python

```python
import numpy as np
from scifort import Scifort

api = Scifort("scifort.dll")
samples = np.tile(np.sin(0.2 * np.arange(64)), (3, 1))
frequencies, power = api.signal.welch(samples, nperseg=16, axis=1)
frequencies, times, values = api.signal.stft(samples, nperseg=16, axis=1)
sample_times, reconstructed = api.signal.istft(values, nperseg=16)
assert np.allclose(reconstructed, samples)
assert api.signal.check_NOLA("hann", 16, 8)
```

`periodogram`, `welch`, `csd`, `coherence`, `stft` and `spectrogram` now accept
multidimensional inputs and a keyword-only `axis=-1`. Python axes are zero-based
and may be negative. Spectra replace the selected signal axis with frequency.
STFT/spectrogram append a final frame axis. Spectra support ranks 1 through 15;
time-frequency inputs support ranks 1 through 14, producing rank at most 15.
The existing one-dimensional methods and raw symbols remain available.

Real, complex and mixed overloads are selected from input dtypes. Numeric arrays
are converted to binary64 real/complex, including strided and non-native-endian
inputs. Pairwise methods require equal rank and equal extents outside the signal
axis; NumPy broadcasting is not provided. Native multidimensional calls require
positive extents. Existing one-dimensional empty-result conventions are retained.
Complex spectra are always two-sided, including mixed-input methods.

Names, window tuples, explicit window vectors, optional defaults and callable
detrending follow the [one-dimensional interface](signal_spectral_c_api.md).
Callbacks operate on individual unwindowed segments. They receive writable
copies and may return a replacement or mutate the copy and return `None`.
Native procedures and generated adapters use invocation-local state for nested
and concurrent calls. User callback state must itself be safe to share.

## Inversion and axes

`istft(zxx, ..., input_onesided=True, time_axis=-1, freq_axis=-2)` accepts ranks
2 through 15. Its output removes the frame axis and replaces frequency with
samples, preserving the other native axis positions. This inverts the forward
layout, including a signal axis other than the last. The returned time vector
always describes the reconstructed sample axis and has its length.

This axis layout intentionally follows the existing native Fortran contract.
SciPy 1.15.3 puts samples at the removed frame-axis position; its legacy `istft`
also constructs times from the first output dimension, which can have the wrong
length for multidimensional output. Reference tests explicitly move the SciPy
sample axis and independently construct sample times before comparing results.

For complex, two-sided STFT output, pass `input_onesided=False`. Real output is
selected for one-sided input and complex output for two-sided input.
`complex_output=True` is a **SciFort extension** exposing the native complex
result even for one-sided input. `input_onesided=None` preserves native absence;
the selected real/complex overload then supplies its own default. `boundary=None`
preserves the native default of removing center extensions. Inverse window
samples must match the selected/inferred synthesis length; they do not infer
`nperseg`. Odd transforms and zero-length scalar reconstruction follow the native
length rules documented on the Fortran procedures.

`check_cola`/`check_nola` and the `check_COLA`/`check_NOLA` aliases accept named,
tuple and explicit-vector windows. `tol=None` preserves the native tolerance.
Invalid parameters raise `ValueError`; a valid but unsatisfied condition returns
`False`.

## Native warnings and raw results

The scalar inverse functions can return usable samples with native status 2
(incomplete overlap normalization). Their generated forwarding entry returns
call status zero, publishes the original `native_status` separately, and checks
the allocated results before copying them. Python emits `RuntimeWarning` and
returns those samples. A completed call with `native_status == 0` is the ordinary
case. Read native completion metadata only when final call status is zero.

Multidimensional native inversion commits data only after every channel succeeds.
Its native status 2 therefore remains a call error and Python raises `ValueError`;
no partial channel collection is returned. This distinction is reviewed in each
consuming recipe rather than embedded in the generator.

Raw groups expose explicit shape vectors, flat buffers and output lengths.
Shape vectors and data use Fortran column-major order; C complex values are
interleaved real/imaginary doubles. Rank dispatch creates descriptors only within
Fortran. Inout result buffers are explicitly initialized to zero before native
validation, and allocated coordinate outputs are always requested. Coordinates
and scalar inverse outputs require exact lengths; mismatches return status 11.
Invalid rank/product transport returns 9 and foreign callback failure maps to 10.
Other native errors retain their codes. Check status before reading data after
an error; ordinary real buffers can contain initialized or computed native data,
while allocated buffers are copied only after all allocated shapes validate.
Complex outputs retain their documented success-only publication contract.

All C buffers must be valid, non-null and nonoverlapping, even for zero extents.
Callbacks and borrowed contexts remain valid until return and are never retained.
See individual generated headers for the precise argument and error contracts.

## Validation

From CMD, with GNU compilers on `PATH`:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_signal_nd_inverse_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_signal_nd_inverse_c_api -v
```

Both profiles passed with GNU Fortran/GCC/G++ 17.0.0 20261129 experimental,
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 on Windows. Checks cover all 26 direct
native comparisons, all C11/C++11 symbols, spectral SciPy references, inverse
axis permutations, odd transforms, rank limits, callbacks/reentry/concurrency,
warning codes and invalid shapes. The existing nine-test one-dimensional
interface fixture also passed in checked mode. Native dummy-argument descriptions
were improved afterward without changing executable statements; the numerical
tests were not repeated solely for those comment edits.

The expanded reusable generator suite passed all 273 tests. This focused batch
does not replace the full native `fpm test` required before release or merge;
that full native run was not performed here.
