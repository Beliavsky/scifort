# Generated convolution and correlation interfaces

Four reviewed configurations generate 55 C/Python methods without copying the
native numerical implementations.

| Group | Methods | Coverage |
| --- | ---: | --- |
| `signal_convolution` | 13 | Vector convolution/correlation, lags and method selection, all real/complex combinations |
| `signal_convolution2d` | 8 | Two-dimensional convolution/correlation and boundary handling |
| `signal_fftconvolution` | 25 | Allocated rank-1/2/3 FFT results, vector overlap-add, rank-1 through rank-15 FFT/overlap-add, packed kernel |
| `signal_convolution_nd` | 9 | Rank-1 through rank-15 direct/FFT convolution/correlation and output shapes |

## Python

```python
import numpy as np
from scifort import Scifort

api = Scifort("build/scifort.dll")  # substitute the built library path
x = np.arange(12.0).reshape(3, 4)
kernel = np.array([[0.25, 0.5], [0.5, 0.25]])
y = api.signal.convolve(x, kernel, mode="same", method="direct")
z = api.signal.fftconvolve(x, kernel, mode="full", axes=(0, 1))
```

The `api.signal` facade provides `convolve`, `correlate`, `fftconvolve`,
`oaconvolve`, `convolve2d`, `correlate2d`, `correlation_lags` and
`choose_conv_method`. Omitted options preserve native defaults: full mode,
automatic direct/FFT selection, all axes, zero-filled boundaries and no method
timing. Inputs are converted to binary64 real or complex arrays. Operand ranks
must match; ordinary convolution/FFT/overlap-add supports ranks 1 through 15.
Two-dimensional boundary methods require matrices. Method selection currently
requires vectors; its native cost estimates need not match SciPy's estimates.
With `measure=True`, it returns `(method, {"direct": seconds, "fft": seconds})`,
using native CPU timings, rather than Python wall-clock timings.

Modes are `full`, `same` and `valid`. Valid mode requires one operand to dominate
the other on all convolved axes. FFT/overlap-add `axes` accepts an integer or an
iterable of distinct zero-based axes, including negative indices; an explicit
empty selection is rejected. Unselected axes broadcast only equal or singleton
extents. Matrix boundary choices are `fill`, `wrap` and `symm`. Matrix correlation
retains its native/SciPy even-kernel centering, which differs from vector
correlation's same-mode centering.

Copies at the Python boundary permit overlapping input views, including `x,x`.
Noncontiguous and nonnative-endian inputs are accepted. Raw C buffers retain
their disjoint-storage requirement. Invalid calls raise `ValueError` or
`TypeError`; native FFT and rank-independent paths reject nonfinite operands.
Vector direct methods can instead propagate nonfinite values. Integer arrays
are converted to binary64, so this interface does not promise exact large-integer
convolution. It does not add integer-preserving or arbitrary-precision kernels.

The raw groups remain available as `api.signal_convolution`,
`api.signal_convolution2d`, `api.signal_fftconvolution` and
`api.signal_convolution_nd`. They expose every configured native variant,
including native one-based axis lists, explicit shape-vector methods and the
low-level packed FFT kernel. These are useful when caller buffers or a specific
native overload are required.

## C contracts

Include the individual generated headers, or
[the aggregate header](../include/scifort_generated.h). Symbols use each group's
`scifort_<group>_` prefix. Real elements are doubles; complex elements are
consecutive real/imaginary double pairs. Arrays use column-major layout, with
the complex-component axis leading logical axes. C dimensions, extents, flags
and status codes are interoperable integers. No Fortran descriptor or allocated
native array crosses the ABI. Buffers must be valid, non-null and disjoint,
including dummy storage for zero-length calls.

Allocated function results are copied into exact-size caller buffers. The
`convolution_shape_nd` method returns the required extent vector for a mode and
optional axis selection. Packed rank-dispatch methods take separate native
input/output extent vectors and flattened data buffers; ranks must match and be
in 1..15. Buffer lengths must equal the corresponding extent products. Native
input validation remains authoritative after transport validation.
Shape queries require each full-convolution extent `n_j+m_j-1` to fit a signed
C integer, even when requesting same or valid mode. A representable final extent
is accepted when only the intermediate `n_j+m_j` would overflow.

Native `choose_conv_method` results are converted to integer codes: `direct=0`,
`fft=1`. Unknown labels produce status 9. Its optional native timing output is
always requested by C; any nonnegative buffer length is permitted, with up to
the first two entries receiving measured CPU seconds. Other entries stay -1.
Python's facade requests two entries. Presence flags preserve optional inputs;
an absent enum/array's payload is ignored.

Status 0 denotes success and native status 1 invalid numerical input. Status 9
denotes transport, shape or enum errors. The packed allocated FFT kernel uses
11 for output allocation/extent transport errors. Discard result data on failure:
real staging outputs may be cleared, and complex C outputs are published only on
success. Raw rank-dispatch outputs stage zero initial data; their failure-buffer
behavior therefore differs from the unchanged-on-error native `intent(inout)`
arguments. Generated transports add no shared mutable state; callers synchronize
any shared output buffers.

## Generation, shape documentation and checks

The four [forwarding recipes](../bindings/cabi_config/forwarding) and consuming
C/Python policies contain provider names, enum choices and numerical completion
rules. The reusable generator contains no convolution catalogue. Native public
and private constrained array arguments have readable shape comments; reviewed
call paths are declared recursive. Existing numerical algorithms are preserved.
Local buffer pointers are nullified in executable statements: declaration
initialization would give those descriptors implicit saved storage, even in a
recursive procedure. Independent concurrent calls therefore retain independent
buffer associations.

Generated dimensions and conversions are recorded in
[vector shapes](signal_convolution_shapes.md),
[matrix shapes](signal_convolution2d_shapes.md),
[FFT shapes](signal_fftconvolution_shapes.md) and
[rank-dispatch shapes](signal_convolution_nd_shapes.md).

CMD commands from the repository root:

```text
build\cabi-generator-venv\Scripts\python.exe bindings\cabi_config\generate_signal_interfaces.py --check
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_convolution_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_convolution_c_api -v
```

Focused checks exercise all 55 raw methods, all supported ranks and operand
types, direct/FFT choices, mode/boundary/axis handling, shared views, invalid
inputs, concurrent independent calls, direct Fortran optional-axis regressions,
and strict C11/C++11 clients. Tests compare against installed SciPy and native
explicit-axis calls. They do not imply complete coverage of unrelated signal
procedures or all of SciFort.
