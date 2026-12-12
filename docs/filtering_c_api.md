# Digital filtering through C and Python

Five reviewed configuration groups generate 82 C entry points and matching raw
Python methods. Numerical algorithms stay in the native modules; the reusable
generator supplies forwarding, dimensions, optional-array dispatch, transport
and output publication.

| Group | Entry points | Native functionality |
| --- | ---: | --- |
| `signal_filter` | 36 | `lfilter`, `lfilter_nd`, `lfilter_zi`, `lfiltic` |
| `signal_sos_filter` | 12 | `sosfilt`, `sosfilt_nd`, `sosfilt_zi` |
| `signal_filtfilt` | 14 | `filtfilt`, `sosfiltfilt`, SOS Gustafsson validation |
| `signal_gust_filter` | 8 | Transfer-function and SOS Gustafsson filtering |
| `signal_filt_nd` | 12 | Rank-independent forward/backward filtering |

The groups include native real, complex and mixed overloads. Generated headers
are under [include](../include), forwarding recipes under
[bindings/cabi_config/forwarding](../bindings/cabi_config/forwarding), and C/Python
configuration under [bindings/cabi_config](../bindings/cabi_config).

## Python conventions

After loading a built library with `scifort.Scifort`, use `api.signal`:

```python
import numpy as np

b, a = [.2, .1], [1., -.4]
x = np.sin(np.arange(64.) * .1)
y = api.signal.lfilter(b, a, x)
y, final_state = api.signal.lfilter(b, a, x, zi=[.125])
y, final_state = api.signal.lfilter(b, a, x, return_state=True)
steady_state = api.signal.lfilter_zi(b, a)
history_state = api.signal.lfiltic(b, a, y=[.3], x=[.2])
zero_phase = api.signal.filtfilt(b, a, x, padtype=None)
gustafsson = api.signal.filtfilt(b, a, x, method='gust', irlen=12)
```

Axes are zero based and accept negative indices; the default is the last axis.
Inputs have ranks 1 through 15. Real data use binary64 and complex data use
complex binary64. Inputs are copied into disjoint native buffers, including
noncontiguous views, shared views and arrays with nonnative byte order.

For `lfilter`, let `ns = max(len(a),len(b))-1`. Initial and final states have
the signal shape with the filtered extent replaced by `ns`. Zero-delay filters
have an empty state extent. Initial states may broadcast along other signal
axes, while their rank and delay extent must match. Signal extents may be zero.
`lfiltic` histories are newest first; omitted or short histories supply zeros.

For `sosfilt`, coefficients have shape `(nsections,6)`, `nsections >= 1`, and
column 3 (the denominator's leading coefficient in Python indexing) equals one.
Natural states have shape `(nsections,*x.shape)` with the filtered extent,
now at `axis+1`, replaced by two. The Python facade accepts that shape even
when the natural state has rank 16; transport uses a packed vector. Section
and delay extents must match; other signal axes may broadcast.

With `return_state=None`, supplying `zi` returns `(samples,final_state)` and
omitting it returns samples. The `return_state` option is a **SciFort extension**
that requests or suppresses final states independently of initial-state presence.
It accepts only boolean values or None.

`filtfilt` and `sosfiltfilt` accept `padtype='odd'`, `'even'`, `'constant'`, or
None (no padding), plus `padlen`. Padding requires a filtered extent greater
than the chosen padding width. Gustafsson filtering requires at least one
sample and permits a positive `irlen` truncation length. Other extents may be
zero, but native parameter validation still runs. For `sosfiltfilt`, `method`
and `irlen` are **SciFort extensions**; SciPy's SOS interface has no Gustafsson
option. Complex Gustafsson checks use the independent SciFort linear-system
reference because SciPy's real observability construction is unsuitable for
complex coefficients.

## Raw C and generated Python contract

The raw generated methods preserve native argument order, optional presence and
one-based axes. An absent raw `padtype` selects the native default (odd), unlike
the facade's explicit `padtype=None`, which selects no padding.

Native assumed-rank arrays become flat caller-owned buffers plus integer shape
vectors. Signal and output ranks must agree and be in 1..15; output extents must
match the signal exactly. Each present lfilter state has the signal rank and
the required state extents. Reviewed SOS ND adapters require rank-one packed
state buffers in column-major order. Their logical layout is the natural SOS
state shape described above. Each shape vector has one entry per buffer rank;
its product equals the corresponding data-buffer length.

Optional states use separate `has_zi` and `want_zf` flags (zero or one). Absent
state metadata are not interpreted or used to construct native pointers, but
all explicit lengths and buffer-validity rules still apply. Generated Python
methods derive `has_zi` from `zi=None`; `want_zf` defaults to zero. Supplied
output buffers must have the exact configured extents.

Legacy array-result methods transport an allocated native result into an
exact-size caller buffer. Their allocated `zf` arguments are required C outputs;
use ND adapters to omit final-state computation. No allocated object, native
descriptor, Fortran logical or native character representation crosses C.
Complex buffers contain consecutive real/imaginary double pairs, with arrays
ordered column first. Nonempty buffers must be valid and disjoint, including
metadata and status storage. The status pointer is always required. Callers
synchronize any output buffers they share between threads.

Status 0 is success. Native nonzero completion reports invalid numerical input,
missing steady states or numerical failure as documented by each provider.
Status 9 reports adapter rank, shape, dimension or enum errors; 11 reports
allocated/optional-output transport failure. Discard ordinary output data after
failure. Optional outputs are published only on success and remain unchanged
on native failure. Generated adapters and reviewed native buffer views have
no shared mutable state.

Generated shape records:
[direct-form](signal_filter_shapes.md), [SOS](signal_sos_filter_shapes.md),
[forward/backward](signal_filtfilt_shapes.md), [Gustafsson](signal_gust_filter_shapes.md),
and [ND forward/backward](signal_filt_nd_shapes.md).

## Generation and focused checks

CMD commands from the repository root:

```text
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_signal_interfaces.py --check
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_filtering_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_filtering_c_api -v
```

These tests cover all 82 raw methods, ND state-presence combinations at all
supported ranks, Python axes/layouts/state returns, Gustafsson truncation,
invalid inputs, empty and zero-delay cases, concurrent calls, a direct native
optional-state regression, and strict C11/C++11 clients. The independent
references use SciPy filtering and least-squares solves. This focused scope
does not establish correctness for unrelated signal procedures or all SciFort.
