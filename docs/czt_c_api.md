# Generated chirp-Z and zoom-FFT interfaces

The [native CZT provider](../src/signal_czt.f90) and
[multidimensional provider](../src/signal_czt_nd.f90) expose all 36 public
numerical entry points through generated C adapters and Python raw methods.
Four additional methods create and destroy caller-owned plans.

| Python group | Methods | Coverage |
| --- | ---: | --- |
| `czt_plan_ownership` | 4 | Create/destroy CZT and zoom-FFT plans |
| `signal_czt` | 26 | Real/complex one-shot transforms, point grids, plan initialization, queries and vector/matrix transforms |
| `signal_czt_nd` | 10 | Real/complex transforms of ranks 1 through 15, with or without a reusable plan |

These wrappers and headers are generated from the reviewed
[forwarding configurations](../bindings/cabi_config/forwarding/signal_czt.json),
[ND configuration](../bindings/cabi_config/forwarding/signal_czt_nd.json) and
[shared ownership registry](../bindings/cabi_config/forwarding/czt_plan_ownership.json).
Python array conventions and plan conveniences live in
[_czt.py](../bindings/python/scifort/_czt.py).

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
x = np.arange(15.0).reshape(3, 5)
y = api.signal.czt(x, m=9, axis=-1)
z = api.signal.zoom_fft(x, [0.2, 0.8], m=9, fs=2.0, endpoint=True)
with api.signal.prepare_czt(5, m=9) as plan:
    repeated = plan(x)
    points = plan.points()
with api.signal.prepare_zoom_fft(5, [0.2, 0.8], m=9) as plan:
    zoomed = plan(x)
    frequencies = plan.frequencies()
```

`api.signal.czt_points(m, w=None, a=None)` returns the evaluation points.
Python axes are zero-based and accept negative indices; the default is the last
axis. Inputs are converted to binary64 real or complex arrays. Array views,
non-native byte order and ordinary Python sequences are accepted. Other extents
may be empty; the transformed extent and output length must be positive.
Native input/output transform lengths are limited to 2,000,000.

`CZTPlan` and `ZoomFFTPlan` expose `initialize`, `transform`/`__call__`,
`is_valid`, `input_length`, `output_length`, `closed`, `close` and context-manager
cleanup. CZT plans provide `points()`; zoom plans provide `frequencies()`.
An initialized plan fixes the selected input and output lengths. Reinitializing
through the ABI uses a trial copy and commits only on success, preserving the
previous usable plan on failure. This value-copy policy adds initialization
memory and copying costs. Transforms do not mutate the plan. Python handles
serialize access to each plan; independent plans can run concurrently.

## Low-level contracts

The generated headers are
[ownership](../include/scifort_generated_czt_plan_ownership.h),
[vector/matrix](../include/scifort_generated_signal_czt.h) and
[ND](../include/scifort_generated_signal_czt_nd.h). All arrays use contiguous
column-major storage, with interleaved real/imaginary double pairs for complex
values. Buffers, including empty buffers and scalar placeholders, must be valid
and non-NULL. Do not alias input/output buffers. Every owning handle must be
released exactly once with its matching destructor; never copy or dereference
its opaque representation. Synchronize C calls with destruction/reinitialization.

Native matrix plan methods use axes 1 or 2, defaulting to 1. Native ND methods
use one-based positive or negative axes, defaulting to the last axis. ND calls
take input/output extent vectors and flat buffers; vector lengths are ranks
1 through 15 and products must match buffer lengths. Unselected extents must
match. These conventions differ deliberately from the Python convenience axes.

Allocated function results use exact caller-supplied result dimensions, rather
than capacity-and-used-length buffers. For example, a vector transform with
`m=9` requires `n_value1=9`. ND outputs use `n_y=product(y_shape)`.
Status 0 indicates success; native statuses 1 and 2 indicate invalid input and
nonfinite numerical results. Reviewed transport/shape failures return 9 and
plan trial allocation failures return 8. Complex output buffers are published
only on success. Python raw calls return status/results; conveniences raise
`ValueError` for nonzero status.

No numerical algorithm is replaced by this interface work. Existing numerical
provenance remains in [CODE_PROVENANCE.md](../CODE_PROVENANCE.md).

## Validation

[Focused tests](../bindings/python/tests/test_czt_c_api.py) exercise every raw
numerical entry point, ranks 1 through 15, SciPy comparisons, views and byte
order, empty batch dimensions, errors, ownership, failed reinitialization,
concurrency, strict C11/C++11 clients and the three existing native regression
programs. Checked and optimized builds use only the affected dependency closure.

After regenerating the production artifacts, run these focused tests from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_czt_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_czt_c_api -v
```

The checked configuration uses `-O0 -g -fcheck=all -fbacktrace -ftrapv`; the
optimized configuration uses `-O3`. Both use Fortran 2018 and reject implicit
interfaces. The initial validation used GNU Fortran 17.0.0 20261129
(experimental) on Windows. This focused validation does not replace the full
suite required before a merge or release.

The next signal batch is relative-extrema and wavelet-peak interfaces, including
their callback contracts; those are not part of this CZT batch.
