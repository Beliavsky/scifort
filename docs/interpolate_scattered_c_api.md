# Scattered interpolation and triangulation from C and Python

The interfaces forward native SciFort nearest-neighbor, linear simplicial and
Clough-Tocher interpolation. Both real and complex observations support scalar
channels or multiple channels. The numerical implementations remain in
[interpolate_scattered.f90](../src/interpolate_scattered.f90),
[interpolate_clough_tocher.f90](../src/interpolate_clough_tocher.f90), and the
griddata dispatch in [interpolate.f90](../src/interpolate.f90).

## Python fits

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
points = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
values = 2. + points[:, 0] - 3. * points[:, 1]
with lib.interpolate.linear_nd_interpolator(points, values) as fit:
    assert np.allclose(fit([[.25, .5], [.75, .25]]), [.75, 2.])
    triangles = fit.simplices  # copied rows, zero-based site indices

with lib.interpolate.clough_tocher_2d_interpolator(points, values, tol=1e-10) as fit:
    print(fit.converged, fit.construction_status)
    predictions = fit([[.25, .5]])

predictions = lib.interpolate.griddata(points, values, [[.25, .5]], method="cubic")
triangles = lib.interpolate.delaunay(points)
```

Factories are `nearest_nd_interpolator`, `linear_nd_interpolator`, and
`clough_tocher_2d_interpolator`. They return `NearestNDInterpolator`,
`LinearNDInterpolator`, and `CloughTocher2DInterpolator` objects. RBF fits use
the [same shape and lifetime conventions](interpolate_rbf_c_api.md).

Sites have shape `(n,d)`, and data has shape `(n,...)`. The facade flattens
trailing data-channel dimensions in Fortran order, then restores them when
evaluating queries of shape `(...,d)`. A single query vector returns the data
channel shape. Empty query batches are permitted. The final query dimension
must match the fit. Generated flat groups also provide vector- and matrix-data
constructors, a selected-channel scalar `value` method, and one-/many-point
evaluation methods.

Fits retain native storage independently of input arrays. Use a context manager
or `close()`; calls after close are rejected, and repeated close is harmless.
Copying and pickling are rejected. Returned arrays and simplices are copies.
The generated runtime serializes calls and destruction through per-owner locks;
independent objects can execute concurrently. C clients provide their own
synchronization and must never fabricate, duplicate or reuse destroyed handles.

`rescale=True` normalizes coordinate ranges before fitting and querying.
Nearest-neighbor distance is then measured in those normalized coordinates.
Nearest interpolation supports any positive coordinate dimension. Linear
interpolation supports automatic native triangulation in dimensions 2 through 5;
4D/5D native triangulation is limited to 160 sites. Clough-Tocher is planar only,
with at least three sites and positive finite `tol` (default `1e-6`) and positive
`maxiter` (default 400). Native linear/cubic requirements concerning distinct,
nondegenerate sites remain applicable. Outside the covered hull, linear and
cubic use `fill_value`, defaulting to native NaN; nearest always selects a site.
Clough-Tocher requires finite ordinates. Nearest/linear retain native propagation
of nonfinite ordinates rather than adding a facade-wide rejection rule.

## Supplied simplices and dimension limits

`linear_nd_interpolator(..., simplices=cells)` accepts zero-based simplex rows of
shape `(s,d+1)`, `s >= 1`. The facade checks integer indices in `0..n-1`, converts
them to the native one-based column layout, and passes the tessellation to the
native constructor. This permits any `d >= 2` with `n >= d+1`, including
dimensions above the automatic triangulator's limit. The caller must provide
a valid, nondegenerate tessellation covering the intended domain. SciFort does
not infer missing cells or guarantee a global tessellation-validity audit.
The copied `simplices` property on linear/cubic fits returns zero-based rows.
The flat C interface instead takes and returns one-based vertex columns.

`lib.interpolate.delaunay(points)` uses native `delaunay_nd`, including its
2D/3D dispatch. The flat triangulation group exposes `delaunay_2d`,
`delaunay_3d`, and `delaunay_nd` separately. Direct planar calls reject fewer
than three sites, wrong coordinate counts and nonfinite coordinates with native
invalid-input status rather than entering geometry code with invalid buffers.

## Completion diagnostics and errors

Clough-Tocher construction can return native code 3 with a valid interpolator
when gradient iteration reaches its limit. Its generated constructor reports
call status 0, publishes the valid owner and separately returns `native_code=3`.
Python objects expose `construction_status=3` and `converged=False`. They remain
usable. Invalid inputs and degenerate fits do not replace an existing owner.

The cubic-enabled griddata group similarly separates native completion from
transport status. The `griddata` facade returns the usable numeric result and
emits `RuntimeWarning` if its native completion is 3. Flat callers can inspect
`native_code` instead. This diagnostic is meaningful after completed native
execution; rejected transport calls do not establish a native completion.

Other call statuses are 1 invalid native request/fit, 2 degenerate geometry,
8 allocation/ownership failure and 9 rejected transport or insufficient
capacity. The facade raises `ValueError` for unsuccessful calls. Integer
dimension limits, native parameter defaults, geometry tolerances and algorithmic
limitations are retained. This is an interface to the native library, with its
documented compatibility limits; it does not replace geometry with SciPy/Qhull.

## C entry points and buffers

| Generated group | Operations |
| --- | --- |
| `interpolate_nearest_real`, `interpolate_nearest_complex` | 8 each: two constructors, validity/dimension/channel queries, scalar value, one-/many-point evaluation |
| `interpolate_linear_real`, `interpolate_linear_complex` | 9 each: nearest-style operations plus copied simplices, with optional supplied tessellation |
| `interpolate_clough_real`, `interpolate_clough_complex` | 9 each: two constructors, validity/convergence/channel queries, scalar value, one-/many-point evaluation, copied simplices |
| `interpolate_griddata` | Real/complex, vector/matrix griddata for nearest or linear |
| `interpolate_griddata_cubic` | The same four overloads, adding cubic and separate native completion |
| `interpolate_delaunay` | Native 2D, 3D and rank-generic 2D-5D triangulation |

These are 63 additional entry points. Shared create/destroy operations come from
the existing `interpolate_scattered_ownership` group. The aggregate
[generated header](../include/scifort_generated.h) includes the group headers.
Each group has a reviewed configuration under `bindings/cabi_config/`, a
forwarding configuration under its `forwarding/` subdirectory, and a generated
`docs/<group>_shapes.md` review. Edit configuration and regenerate the interfaces;
do not hand-edit generated Fortran or Python transport code.

Arrays use contiguous column-major layout. Complex data consists of interleaved
binary64 real/imaginary components in `double *` buffers. No Fortran descriptors,
derived-type layouts or compiler-specific complex calling conventions cross C.
All array pointers must be valid and non-NULL, including empty buffers. Scalar
output pointers must also be valid. Output storage must not alias input buffers
or other outputs. Optional flags are 0 absent / 1 present. Griddata method codes
are linear=0, nearest=1, and cubic=2 in the cubic-enabled group.

Variable-size results report required `used_*` extents. If caller capacity is
insufficient, status 9 reports those extents and preserves numeric result
storage. Allocate enough storage and retry. Python fit evaluation knows channel
and query extents and supplies capacity directly. Variable simplex counts use
the query/retry protocol, which recomputes the deterministic result on retry.

## Validation

The focused tests are
[test_scattered_c_api.py](../bindings/python/tests/test_scattered_c_api.py), with
the RBF facade regressions retained in
[test_rbf_c_api.py](../bindings/python/tests/test_rbf_c_api.py). They exercise all
63 entry points, native/SciPy comparisons, supplied higher-dimensional cells,
nonconverged usable fits, invalid inputs, capacity queries, lifecycle and
concurrency, strict C11/C++11 calling conventions, and existing native scattered,
Clough-Tocher and Delaunay programs.

Windows validation used GNU Fortran 16.2.0 and GNU Fortran
17.0.0 20261129 (experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
The combined 17-group scattered/RBF suite passed with checked gfortran 16 and
17 builds and an optimized gfortran 16 build. Additional checks exercise valid
dimension/convergence queries and supplied-simplex vector constructors in all
three profiles. Ten original interpolation/KD-tree programs also passed in
checked and optimized gfortran 16 builds.

All nine forwarding configurations reproduce their generated sources, and the
unified pipeline check passes for 3,067 artifacts. The final generated Python
module and build plan also pass the combined checked gfortran 16 suite. The
shared ownership-review optimization has 15 passing generator regression groups,
including checked/optimized native, C, C++ and Python fixtures.

Checked flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were
`-O3`. Both used `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C/C++ clients used `-std=c11`/`-std=c++11 -pedantic-errors -Wall -Wextra -Werror`.
The generated-interface dependency closure contains 62 native/adapter sources;
unrelated numerical modules were not tested. Array-temporary diagnostics in
checked builds are nonfatal and come from existing geometry call sites.

To reproduce the selected tests from the repository root in CMD, select the
desired compiler through `PATH` and run:

```cmd
set FC=gfortran
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test_scattered_c_api.py -v
python -m unittest discover -s bindings\python\tests -p test_rbf_c_api.py -v
```

Set `SCIFORT_QUADRATURE_CHECKED=0` for the optimized fixture or `1` for the
default checked fixture. The variable's historical name comes from the shared
focused-build fixture. Full native-suite validation was not repeated for this
bounded change; the final merge check remains `fpm test`.
