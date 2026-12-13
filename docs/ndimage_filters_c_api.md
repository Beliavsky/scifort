# Image-filter C and Python interfaces

The 71 numerical overloads in [scifort_ndimage](../src/ndimage.f90) have
generator-produced explicit-shape forwarding procedures, C adapters, headers and
raw Python methods. Four multi-result overloads expose both grid and flat output
forms, giving 75 foreign entry points. Numerical calculations remain in Fortran.

| Raw group | Entries | Operations | Buffer shapes |
| --- | ---: | --- | --- |
| `ndimage_filters` | 19 | Uniform, correlation/convolution, Sobel, Prewitt, Laplace and one-dimensional extrema | [Shapes](ndimage_filters_shapes.md) |
| `ndimage_gaussian` | 10 | Real/complex Gaussian filters and real gradient/Laplace summaries | [Shapes](ndimage_gaussian_shapes.md) |
| `ndimage_fourier` | 8 | Gaussian, uniform, shift and ellipsoid frequency-domain multipliers | [Shapes](ndimage_fourier_shapes.md) |
| `ndimage_order` | 10 | Minimum, maximum, median, rank and percentile filters | [Shapes](ndimage_order_shapes.md) |
| `ndimage_grey` | 8 | Non-flat grayscale morphology, gradients, Laplace and top hats | [Shapes](ndimage_grey_shapes.md) |
| `ndimage_generic` | 8 | Neighborhood, line and axis-derivative callbacks | [Shapes](ndimage_generic_shapes.md) |
| `ndimage_vectorized` | 12 | Batched real/complex and mixed-type callbacks, including multiple results | [Shapes](ndimage_vectorized_shapes.md) |

Recipes under `bindings/cabi_config/forwarding/` and the corresponding C/Python
policies regenerate these interfaces with the
[interface generator](../tools/cabi_generator/README.md). The generator owns rank,
optional-argument and callback transport. SciFort's
[Python conveniences](../bindings/python/scifort/_ndimage_filters.py) own NumPy
conventions. See also [spline transforms](nd_spline_c_api.md) and
[regions, binary morphology and distances](ndimage_c_api.md).

## Python

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
image = np.arange(30.0).reshape(5, 6)
smooth = api.ndimage.gaussian_filter(image, sigma=(0.8, 1.2))
edges = api.ndimage.sobel(image, axis=1)
local_median = api.ndimage.median_filter(image, size=3)
shifted_spectrum = api.ndimage.fourier_shift(np.fft.fftn(image), (0.25, -0.5))
local_mean = api.ndimage.generic_filter(image, np.mean, size=3)
batched_mean = api.ndimage.vectorized_filter(image, np.mean, size=3, batch_size=32)
```

Inputs can be NumPy views or arrays with non-native byte order. Real and complex
numeric methods use binary64 and complex binary64 respectively. Image ranks are
1 through 15, with positive extents and a total size fitting a default integer.
Axes are zero-based in conveniences; raw interfaces use one-based axes and
Fortran storage order. Parameter vectors follow the selected axes' supplied
order. Modes can be a common string or a vector for the selected axes where the
native method supports it. Present stencils override `size` in conveniences.

The native Gaussian summaries, Sobel/Prewitt/Laplace, order filters and grayscale
morphology are real-only. General correlation/convolution, uniform and Gaussian
filters support complex data. Fourier methods receive an already transformed
array; `n` and `axis` describe the packed real-transform axis when `n >= 0`.
No FFT is performed by these multipliers.

Conveniences implement the native argument surface rather than every SciPy
keyword: for example, multidimensional convolution has no origin parameter,
uniform filtering has no multidimensional origin, and return dtype/output-buffer
keywords are absent. The native minimum/maximum overloads reject `axes` together
with a footprint or origin; conveniences dispatch those combinations to the
native rank filter instead. Nonzero completion status raises `ValueError`.

Complex generic callbacks and per-axis modes for nonseparable kernels or
footprints are **SciFort extensions** of the corresponding SciPy interfaces.

## Callbacks and batched results

Callbacks are synchronous, borrowed for one call, and may reenter the library.
Inputs exposed to Python callbacks are read-only copies. Callback exceptions
retain their original Python identity. There is no retained global callback or
hidden numerical implementation in Python.

`generic_filter` calls a scalar-valued function on a neighborhood vector.
`generic_filter1d` calls `function(input_line, output_line, ...)`; it may fill the
output in place and return `None`, or return a replacement vector. Both accept
`extra_arguments` and `extra_keywords`. Derivative callbacks receive
`function(input_array, axis, output_array, mode, cval, ...)`, with the same
in-place/returned-array convention. Complex gradient magnitude follows the
native contract `sqrt(sum(derivative**2))`, using the principal complex square
root without conjugation.

Vectorized callbacks receive `function(windows, axis=0)` with shape
`(neighbors, batch_pixels)`. Neighbor order is C order within each compact
footprint; batch pixels follow Fortran image order. `batch_size` limits pixels
per callback, subject to the native window-buffer cap. Set `complex_output`
explicitly to select a mixed real-to-complex or complex-to-real result.
`vectorized_filter_multi(..., channels=k)` expects a `(k,batch_pixels)` callback result.
Its default output is `(*pixel_shape,k)`; `flat_output=True` returns
`(pixel_count,k)`. Rank-15 input uses the flat native representation and can be
reshaped into a rank-16 NumPy result. `mode='valid'` reduces selected extents to
`input_extent-window_width+1`; it requires zero origins and no mixed mode vector.

## C buffers and failures

Include the appropriate `include/scifort_generated_ndimage_*.h` header, or the
aggregate header. Shape vectors and explicit flat lengths describe caller-owned
column-major buffers. Complex buffers use the generated interleaved real/imaginary
representation. Integer footprint buffers encode false/true as 0/1. Scalar and
vector mode enums use the codes below, also recorded for scalar modes in the
generated shape guides. Optional flags are exactly 0 or 1; ignored
buffers must still meet their documented pointer-validity requirements. Input
and output buffers must not overlap.

| Code | Mode |
| ---: | --- |
| 0 | `reflect` |
| 1 | `grid-mirror` |
| 2 | `mirror` |
| 3 | `nearest` |
| 4 | `wrap` |
| 5 | `grid-wrap` |
| 6 | `constant` |
| 7 | `grid-constant` |
| 8 | `valid` (vectorized methods only) |

The public C surface exposes no Fortran descriptors or native logical values.
Independent stencil rank and coupled footprint/structure rank are reconstructed
inside private Fortran helpers. Status 9 denotes transport/shape/enum errors,
8 allocation or foreign callback failure, and native 1/2 denote invalid input or
a resource limit. Outputs are copied back only after success; callbacks with a
foreign failure status stop subsequent callback invocations. Callers must supply
valid memory even when a numerical call would otherwise be rejected.

Native resource caps, support for empty selected axes, origin bounds and
method-specific finite-value rules remain authoritative in source documentation.
For selected nonseparable grayscale stencils, origins are mapped to ascending
axes and dilation applies its even-width parity shift. Each stage actually used
is validated, so a single erosion is not rejected by an unused dilation stage.

Focused checks live in
[test_ndimage_filters_c_api.py](../bindings/python/tests/test_ndimage_filters_c_api.py)
and `test/test_ndimage*.f90`. The interface tests exercise every new entry,
SciPy/independent references, Python callbacks and strict C11/C++11 clients.

With the generated production artifacts current, run the focused interface
checks from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_ndimage_filters_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_ndimage_filters_c_api -v
```

The shared fixture builds only the dependency closure of these groups and its
quadrature fixture. Checked Fortran uses `-O0 -g -fcheck=all -fbacktrace -ftrapv`;
optimized Fortran uses `-O3`. Both include `-std=f2018 -fimplicit-none
-Werror=implicit-interface`. C/C++ clients use their respective `c11`/`c++11`
standards with `-pedantic-errors -Wall -Wextra -Werror`.
