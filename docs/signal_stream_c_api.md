# Streaming STFT, spectrogram and inverse STFT interfaces

Four reviewed configuration groups generate 36 C/Python methods. They forward
to the existing native `stft_stream`, `istft_stream`, `stft_stream_multi` and
`istft_stream_multi` types. No transform implementation is duplicated.

| Group | Methods | Native state |
| --- | ---: | --- |
| `signal_forward_stream` | 11 | Single-channel STFT and PSD spectrogram |
| `signal_inverse_stream` | 7 | Single-channel inverse STFT |
| `signal_forward_stream_multi` | 11 | Fixed-channel STFT and PSD spectrogram |
| `signal_inverse_stream_multi` | 7 | Fixed-channel inverse STFT |

Each group has create/destroy, initialize, push and finish methods. Forward
groups also expose spectrogram initialization/push/finish and a frequency-grid
query. Real/complex methods select the native overload explicitly.

## Python

```python
import numpy as np
from scifort import Scifort

api = Scifort("build/scifort.dll")  # use your built library path
x = np.sin(np.arange(256) * 0.1)
with api.signal.stft_stream(32, noverlap=16) as stream:
    frequencies = stream.frequencies
    t1, z1 = stream.push(x[:93])
    t2, z2 = stream.push(x[93:])
    t3, z3 = stream.finish()
times = np.concatenate((t1, t2, t3))
spectra = np.concatenate((z1, z2, z3), axis=-1)
```

`spectrogram_stream` uses the same chunk interface and returns PSD power.
`istft_stream(nfreq, ...)` accepts one frequency frame per `push(frame)` and
returns `(times, samples)`; `finish()` returns the remaining samples.
The forward `frequencies` property returns an independent copy.

Pass `nchannels` for rank-two chunks/frames. `axis` selects samples in forward
chunks, frequency in inverse frames, and samples in inverse output. Forward
output replaces the sample axis with frequency and appends frame as the final
axis. For example, default `axis=-1` accepts `(channel,sample)` chunks and
returns `(channel,frequency,frame)` results. Native/C buffers use the layouts
in the table below. Arbitrary additional batch dimensions are not supported by
these fixed-channel streaming methods.

`input_complex=True` configures complex forward chunks; real chunks are
accepted by that mode through numeric conversion. A real-input stream rejects
complex chunks. Inverse `input_onesided=True` defaults to real output; select
`complex_output=True` to retain the complex transport. Two-sided inverse input
requires complex output.

The stream owns its native allocation. Use a context manager or `close()`;
repeated close is harmless. Calling push/finish on a closed stream raises
`ValueError`. Finish consumes the native finalization step once; subsequent
push/finish calls fail. Independent streams can run concurrently. Operations
and capacity retries on the same Python stream are serialized by its lock.
Raw C callers must synchronize each object's operations and lifetime.

## Native configuration and defaults

Forward streams require positive `nperseg` before receiving data. Native STFT
defaults are sample rate 1, periodic Hann, half-window overlap, no detrending,
zero boundary extension, final padding and spectrum scaling. Native PSD
spectrogram defaults use periodic Tukey alpha 0.25, overlap `nperseg/8`, constant
detrending and density scaling. Forward `nfft` defaults to `nperseg`.
Complex input always uses two-sided output. Empty forward chunks are permitted.

Pass a named `window`, an explicit vector as `window`, or `window_values`.
Explicit samples must match the effective window length and exclude a named
window. Parameterized window tuples are not accepted directly: create their
samples with `api.signal.get_window` first. The omitted spectrogram window and
an explicitly named Tukey window follow the native defaults: the latter has
the ordinary factory alpha 0.5. Detrending accepts the built-in strings
`none`, `constant` and `linear`; callbacks are not exposed by this interface.

Inverse initialization infers transform/window sizes from `nfreq` and
`input_onesided`, unless explicitly overridden by `nperseg`/`nfft`. The default
synthesis window is periodic Hann, with half-window overlap, boundary trimming
and spectrum scaling. Match the forward configuration deliberately. Boundary
trimming does not recover an arbitrary original sample length after forward
padding; trim the final result when the original length is known.

## C buffers, ownership and status

Include the aggregate [header](../include/scifort_generated.h) or the four
individual `scifort_generated_signal_*stream*.h` headers. Factory output is an
opaque pointer owned by the caller; destroy releases it and clears its slot.
Repeated null destruction succeeds. Each live handle must come from its matching
factory in the same loaded library. Forged, freed and incorrectly typed C
pointers are outside the contract; Python checks ownership type and lifetime.
Do not copy a pointer to create a second owner. No native descriptors or type
layouts cross the C boundary.

| Buffer | Single channel | Multiple channels |
| --- | --- | --- |
| Forward input | `(sample)` | `(sample,channel)` |
| Forward values/power | `(frequency,frame)` | `(frequency,channel,frame)` |
| Inverse frame | `(frequency)` | `(frequency,channel)` |
| Inverse samples | `(sample)` | `(sample,channel)` |
| Times/frequencies | One coordinate vector | Shared coordinate vector |

All logical extents are explicit C `int` values; multidimensional arrays are
column-major. Complex buffers transport interleaved real/imaginary binary64
components, with the component axis leading the logical axes. Use valid
nonnull buffers, including dummy storage for empty arrays, and disjoint input,
output and metadata buffers. The caller is responsible for storage matching
the declared capacities and for keeping it alive throughout the call.

Each result axis has a capacity input and a used-size output. Status 9 denotes
invalid handle/shape/capacity. On insufficient capacity, all required result
sizes are reported, no native state is committed and input can be retried with
larger buffers. Every axis matters, including frequency in a zero-frame result.
On success, copy the leading rectangle described by the used sizes; excess
capacity is zero-padded. Ordinary real outputs may be cleared on failure;
complex data remains unpublished on failure. Do not consume failed result
data. Python performs capacity retries and returns trimmed independent arrays.

Mutable calls use an invocation-local copy of the reviewed native value and
commit only after native completion and all capacity checks. These types and
their nested FFT plans use intrinsic allocatable value semantics; their exact
providers are recorded in the forwarding recipes. Status 8 reports allocation
failures explicitly checked by the generated owner/trial allocation. Native
intrinsic assignment/allocation retains the original compiler/runtime behavior;
this interface does not promise recovery from every possible allocation failure.

Native inverse status 2 means data was produced with incomplete overlap
normalization. The bridge reports call status 0 plus `native_status=2`, commits
state and publishes samples. Python emits `RuntimeWarning` and returns those
samples. Other native failures do not commit state. Call status 0 is a transport
completion contract, not a proof that synthesis parameters are invertible.

## Generation and focused validation

The reviewed recipes live in `bindings/cabi_config/forwarding/`. Regeneration
uses the reusable generator's owned-value and allocated-output-capacity
protocols. Python convenience classes live in the SciFort integration layer.

CMD commands from the repository root:

```text
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_signal_interfaces.py --check
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_signal_stream_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_signal_stream_c_api -v
```

The focused fixture checks all 36 raw methods, direct native calls, SciPy
references, chunk/axis/type handling, ownership, invalid input, retries,
concurrent independent streams and inverse warning progress. Strict C11/C++11
clients check public declarations and owner lifecycle. The generic generator's
independent tests cover transactional nested allocations, native-error rollback,
capacity padding, handle aliases and transport rejection policies.

The [owned ShortTimeFFT interfaces](short_time_fft_c_api.md) use reviewed
type-bound method inspection, owned forwarding and public component getters.
