# N-dimensional spline interfaces

All 65 public numerical overloads in
[`signal_spline_nd.f90`](../src/signal_spline_nd.f90) have generated C and
Python interfaces. The generator emits the explicit-shape Fortran forwarding
procedures, `bind(c)` adapters, headers, shape documentation and raw Python
methods. SciFort supplies configuration, Python conventions and a small
[tensor-coordinate serializer](../src/c_api/spline_nd_tensor_transport.f90).
The serializer constructs native coordinate records; interpolation stays native.

| Raw Python group | Numerical methods | Purpose |
| --- | ---: | --- |
| `spline_nd` | 27 | Filters, coefficients, coordinate queries, geometric/affine transforms, shifts, zooms, rotations and output-shape queries |
| `spline_nd_plan` | 36 | Prepare reusable plans; evaluate points, grids, transforms, coordinate gradients/Hessians and affine-parameter derivatives |
| `spline_nd_tensor` | 2 | Real/complex tensor-product coordinate queries |
| `spline_nd_ownership` | 0 | Two additional lifecycle methods create and destroy plans |

The generated contracts are linked here:
[stateless](spline_nd_shapes.md), [plans](spline_nd_plan_shapes.md),
[tensor grids](spline_nd_tensor_shapes.md), [ownership](spline_nd_ownership_shapes.md).
Native behavior is described in [the spline overview](signal_spline_nd.md).

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
image = np.sin(np.arange(42.0).reshape(6, 7) / 4)
filtered = api.ndimage.spline_filter(image, order=3)
shifted = api.ndimage.shift(image, [0.25, -0.3])
zoomed = api.ndimage.zoom(image, [0.7, 1.2])
rotated = api.ndimage.rotate(image, 17)
coordinates = np.array([[1.2, 2.3], [1.4, 2.2]])
samples = api.ndimage.map_coordinates(image, coordinates)

with api.ndimage.plan(image, order=3) as plan:
    result = plan.evaluate(coordinates, derivatives=2)
    values, gradient, hessian = result
    tensor = plan.tensor_grid(([1.2, 2.3], [1.4, 2.2, 3.3]))
    transformed = plan.affine(np.eye(2), [0.2, 0.3], (3, 4))
```

Python axes and coordinate queries are zero-based. The facade translates point,
grid, tensor and callback coordinates to the native one-based convention.
Affine matrices, offsets, shifts and displacement magnitudes already use
zero-based geometry in the native API and are passed through.
Real and complex inputs use binary64 components. NumPy views and non-native byte
order are accepted; returned arrays own their data. Nonzero native or transport
status raises `ValueError`; raw generated methods retain status and output fields.
Callback exceptions propagate through the existing exception frame.

`map_coordinates` accepts coordinates with a leading source-dimension axis and
arbitrary query shape, including an empty query or a single scalar query.
`map_coordinates_grid` uses native grid dispatch. Geometric callbacks receive a
zero-based tuple and return one source-coordinate vector. A plan's
`geometric(..., batch=True)` callback receives integer coordinates of shape
`(output_rank, batch_count)` and returns real coordinates of shape
`(source_rank, batch_count)`. Both callback forms run synchronously.

## Reusable plans and SciFort extensions

Reusable spline plans, analytic coordinate/parameter derivatives, displacement
methods and tensor-grid evaluation are SciFort extensions. A plan owns its native
coefficients. Use a context manager or `close()`; calls on a closed owner fail.
Independent owners can be used concurrently. Callback-based plan methods use a
snapshot so nested read calls can safely evaluate the same plan. Concurrent
mutation of the same plan is outside the contract.

`rebuild` replaces an existing plan only on success. This transactional foreign
interface preserves the previous plan after invalid preparation; native
`prepare_spline_plan_nd` resets its destination on failure. Python shape and dtype
metadata also update only on success.

`evaluate(..., derivatives=1/2)` and `evaluate_grid` return named results with
`values`, `gradient` and optionally `hessian`. Derivative axes precede query axes:
`(d, *query_shape)` and `(d, d, *query_shape)`.

`affine(matrix, offset, output_shape, derivatives=1/2)` takes a `(d,q)` matrix,
where `d` is source rank and `q` is output rank. Parameter derivatives have shapes:

| Result | Shape |
| --- | --- |
| `dmatrix` | `(d, q, *output_shape)` |
| `doffset` | `(d, *output_shape)` |
| `hmatrix` | `(d, q, d, q, *output_shape)` |
| `hcross` | `(d, q, d, *output_shape)` |
| `hoffset` | `(d, d, *output_shape)` |

`displacement` accepts a flat `(d, product(output_shape))` field in Fortran point
order. `displacement_grid` accepts `(d, *output_shape)`. Optional affine `matrix`
and `offset` must appear together; without them source/output ranks must agree.
Their derivatives are coordinate derivatives at the displaced positions, with
the same leading axes as `evaluate`. `tensor_grid` accepts one nonempty vector
per source axis and avoids constructing a full coordinate mesh.

## C buffers, limits and compatibility

Headers are `include/scifort_generated_spline_nd*.h`. Required buffers are
contiguous column-major storage and must not overlap. Shape vectors are C-int
extents in Fortran axis order. Native assumed-rank descriptors remain internal
to Fortran. Complex buffers contain interleaved real/imaginary doubles; complex
outputs are committed only on success. All C pointers, including empty buffers
and output/status pointers, must be valid as specified in each header.

The raw C/Python coordinate convention is one-based. Optional scalar/array
presence flags distinguish absent inputs from explicit values. Boundary modes
are `mirror`, `constant`, `reflect`, `grid-mirror`, `nearest`, `wrap`, `grid-wrap`
and `grid-constant`. Scalar-coordinate conventions and aliases stay in Python.
Raw tensor calls supply positive axis lengths plus concatenated coordinate
vectors; the length sum must equal the coordinate-buffer size.

Native ranks are 1 through 15. Grid-coordinate and grid-gradient methods require
room for an additional leading axis, and grid Hessians require two: output ranks
are at most 14 and 13 respectively. High rank does not remove the native resource
limits: evaluation uses at most 2,000,000 basis terms, padded data at most
8,000,000 elements, geometric coordinates at most 4,000,000 elements, and explicit
batch sizes are 1 through 8192 (default 256). Resource limits return native status
2. Invalid native inputs return 1; transport/shape errors return 9;
allocation/callback failures return 8. Only successful numerical outputs should
be consumed.

The stateless Python names follow SciPy conventions for the supported forms.
Affine matrices currently use the full square form for stateless transforms;
SciPy's diagonal and homogeneous matrix conveniences are not implemented here.
Output-shape queries preserve native ties-to-even zoom rounding. Native spline
orders, endpoint behavior and resource limits remain authoritative; this layer
does not promise full `scipy.ndimage` API parity.

## Validation

The focused suite exercises all 65 numerical methods through generated symbols,
real/complex SciPy references, closed-form coordinate and affine derivatives,
independent input/output ranks, empty queries, tensor serialization, protected
complex outputs, failed rebuilds, callback errors/reentry and independent-owner
concurrency. C11/C++11 clients exercise lifecycle, interpolation and callbacks.
Thirteen existing native spline regression programs cover the affected provider
and its spline dependency. Umbrella imports in focused test copies are narrowed
to their actual providers to keep compilation bounded.

Run the tests after generating the production interfaces:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_nd_spline_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_nd_spline_c_api -v
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use
`-O3`. Both require Fortran 2018, explicit interfaces and implicit-none checking.
Local validation used GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 on Windows. Eleven focused test
groups passed in each profile. After full production generation, nine Python
integration groups passed again in each profile using the production classes;
the unchanged native programs and C/C++ clients were not rerun in that step.
The rank sweep includes all 225 geometric source/output rank pairs and all
210 supported coordinate-grid rank pairs. This is focused dependency testing;
it does not replace the full suite required before a release or merge.
