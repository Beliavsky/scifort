# Owned ShortTimeFFT interfaces

The `signal_short_time_fft` configuration generates 182 C/Python methods calling
the existing `scifort_signal_short_time_fft` provider. Signal ranks 1 through 14,
inverse coefficient ranks 2 through 15, and public plan component queries are
covered. Callable detrending supports signal ranks 1 through 3.

| Methods | Count |
| --- | ---: |
| Owner creation and destruction | 2 |
| Named, real/complex, dual and equal-dual initialization | 7 |
| Support ranges, coordinates, spacing, invertibility and plotting extent | 15 |
| Real/complex STFT and inverse STFT | 4 |
| Built-in and callable real/complex detrending | 4 |
| Real/complex power and four cross-spectrogram forms | 6 |
| Multidimensional real/complex transforms and built-in detrending | 52 |
| Multidimensional callable detrending | 4 |
| Multidimensional inverse transforms | 26 |
| Multidimensional power and cross-spectrograms | 52 |
| Public component getters | 10 |
| Total | 182 |

## Python

```python
import numpy as np
from scifort import Scifort

api = Scifort("build/scifort.dll")  # substitute the built library path
x = np.sin(np.arange(100) * 0.1)
with api.signal.short_time_fft_from_window("hann", 16, 8, 100.0) as plan:
    coefficients = plan.stft(x)
    reconstructed = plan.istft(coefficients, k1=len(x))
    frequencies = plan.f
    times = plan.t(len(x))
```

`short_time_fft(window, hop, fs, **options)` accepts a real/complex window vector.
`short_time_fft_from_dual(dual_window, hop, fs, **options)` constructs from a
synthesis window. `short_time_fft_equal_dual(desired_window, hop, fs, **options)`
uses the native tight-window construction. The named-window factory accepts
native `parameter`, `parameter2` and `symmetric` options. Create parameterized
vectors with `api.signal.get_window` when that is more convenient.

Native defaults are `mfft=len(window)`, `fft_mode="onesided"`,
`scale_to="none"`, and `phase_shift=0`. Named windows default to periodic.
Window length must be positive, `1 <= hop <= len(window)`, `fs` finite and
positive, and `mfft >= len(window)`. An explicit dual matches the analysis window
length. Modes are `onesided`, `onesided2X`, `twosided` and `centered`;
`onesided2X` requires magnitude or PSD scaling. Complex windows with nonzero
imaginary parts require a two-sided mode. Native numerical validity and
invertibility checks remain authoritative.

The object exposes `p_min`, `f_pts`, `f`, `delta_t`, `delta_f`, `invertible`,
`k_min`, `lower_border_end`, plus `p_max(n)`, `p_num(n)`, `p_range(n, p0, p1)`,
`k_max(n)`, `upper_border_begin(n)`, `nearest_k_p(k, left)`, `t(n, ...)` and
`extent(n, ...)`. Indices and half-open sample/slice intervals are zero-based.
Native scalar support queries retain their sentinel behavior for rejected
lengths; status-returning range/coordinate methods raise `ValueError` on failure.

`stft` replaces the selected sample axis with frequencies and appends a slice
axis. For a vector this gives a complex `(frequency,slice)` array. Python
`axis` defaults to -1 and accepts zero-based positive or negative indices.
`spectrogram(x)` returns
squared magnitudes; `spectrogram(x,y)` returns `Sx * conjg(Sy)` for equal-length
inputs with identical shapes, including mixed real/complex signals. The Python cross-spectrogram
facade copies paired inputs so shared views such as `spectrogram(x,x)` are valid.
Raw interfaces retain their disjoint-buffer contract.

`stft_detrend(x, detrend)` accepts `none`, `constant`, `linear`, or a callable.
A callable receives an independent read-only unwindowed slice and returns an
equally sized transformed vector. The facade sizes all output arrays using
native range/frequency queries before entering callbacks, so a successful
transform invokes the callback once per slice per batch channel. A native snapshot protects the
outer transform if a callback reenters the same plan or closes it. Python
exceptions propagate after native cleanup, with their original identity.

`istft` uses real output for one-sided modes and complex output for two-sided
modes. Set `k1` to the original sample length to discard extension samples.
Without `k1`, the native coefficient-support endpoint determines the result
length. Coefficients must have the configured frequency count and at least one
slice. `f_axis` and `t_axis` default to -2 and -1 and must be distinct. The
inverse removes the slice axis and replaces the frequency axis with samples.
The current initializer rejects noninvertible windows with status 2; the Python
factory raises `ValueError`. `invertible` is also available as a native query.

Use a context manager or `close()` to release ownership. Repeated close is
harmless. Copying and pickling ownership are rejected. Calls requiring native
access reject closed objects. `p_min` is cached
configuration metadata. Independent plans can run concurrently; facade operations
on one plan are serialized. The raw generated group remains available as
`api.signal_short_time_fft`, with native receiver `self` named `plan` in Python.

Properties `win` and `dual_win` return independent complex128 window copies.
`dual_win` raises `ValueError` for a noninvertible plan. Other component getters
expose `hop`, `mfft`, `fs`, `fft_mode`, `scaling`, `phase_shift` and `status`.
`scaling` returns `None`, `magnitude` or `psd`, or `unitary` for the native
equal-dual construction. The `unitary` equal-dual option is a SciFort extension.
`status` is a SciFort extension reporting the native initialization status.
No getter exposes a view of native storage.

## C ownership, buffers and completion

Include [the generated header](../include/scifort_generated_signal_short_time_fft.h)
or the aggregate header. C symbols have prefix `scifort_signal_short_time_fft_`.
Create returns an owning opaque pointer; initialize it before numerical use.
Destroy accepts a pointer to that slot, frees the allocation and nulls the slot.
Repeated null destruction succeeds. Handles must belong to the matching factory
and loaded library; callers must synchronize their access and lifetime.

Initializers stage a native value and commit only when its public status reports
success. Rejected reinitialization preserves the previous C-owned configuration;
the native in-place initializer may instead invalidate its argument. Read-only
callback methods use independent snapshots and never commit them. Their original
owner must remain live until snapshot copying completes. Synchronous callback
mutation/destruction is supported; unsynchronized destruction from another
thread is outside the contract. Intrinsic allocatable copying was reviewed for
the exact native type, whose storage consists of values and allocated windows.

Arrays use column-major layout with explicit C `int` extents and caller-owned
storage. Complex buffers contain consecutive real/imaginary double pairs, with
the component axis leading logical axes. Native descriptors and type layouts
are never exposed. All buffer pointers, including empty-buffer dummy storage,
must be valid/non-null and disjoint. Do not retain callback buffer pointers.

Transform records and allocated inverse/cross outputs have per-axis capacities
and used sizes. On insufficient capacity, status 9 returns required extents
without committing a mutable native value. Successful data occupies the leading
used rectangle; extra capacity is zero-padded. Discard failed result data: ordinary
real outputs can be cleared on failure, while complex results are unpublished.
Raw capacity queries may execute callbacks and a retry may execute them again;
determine capacities first when callback side effects must occur once.

Array component getters use the same capacity/used-size convention. An
unallocated dual-window component returns status 0 and used size 0 through the
raw getter. Character component getters return integer codes: FFT modes
`onesided`, `onesided2X`, `twosided`, `centered` map to 0 through 3; scaling
`none`, `magnitude`, `psd`, `unitary` maps to 0 through 3. Only the equal-dual
initializer accepts `unitary`. Raw multidimensional
axis arguments use native one-based indices; Python converts its indices.

Coordinate function results require exact output shapes: two entries for border
pairs, four for plotting bounds, `frequency_count()` for frequencies and
`last-first` from `p_range()` for times. A mismatched function-result buffer returns
9; these function methods do not provide used-size metadata.

Call status 0 denotes native completion, 1 native invalid input, and 2 native
noninvertibility. Generated allocation checks use 8; invalid handles, shapes,
capacities, flags or character enum selections use 9. Callback transport failure
uses 10. Python maps failed native operations to `ValueError` and propagates
original callback exceptions. Checked owner/snapshot allocation failures do not
constitute a promise of recovery from every native/compiler allocation failure.

## Generation and focused validation

The [forwarding recipe](../bindings/cabi_config/forwarding/signal_short_time_fft.json)
and [C policy](../bindings/cabi_config/signal_short_time_fft.json) contain project
choices; generator implementation remains project-independent. Native dummy
array constraints are documented on the reviewed one-dimensional and
multidimensional call paths, including private helpers.
The [generated shape reference](signal_short_time_fft_shapes.md) records C extents
and scalar conversions.

CMD commands from the repository root:

```text
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_signal_interfaces.py --check
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_short_time_fft_c_api test_short_time_fft_nd_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_short_time_fft_c_api test_short_time_fft_nd_c_api -v
```

Focused checks cover all 182 raw methods, SciPy comparisons, every constructor,
coordinate helpers, inverse round trips, callback count/reentry/closure/errors,
independent threads, native regression programs, and strict C11/C++11 clients.
The generator's independent snapshot fixtures also test C callback destruction,
mutation, nested calls, protected output buffers and rejected lifetime policies.
