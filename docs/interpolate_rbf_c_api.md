# Owned real and complex RBF interpolation

The reviewed generator configurations expose both native RBF types through
explicit-array C adapters and generated Python groups. Numerical calculations
remain in [interpolate_rbf.f90](../src/interpolate_rbf.f90). See the
[native guide](interpolate_rbf_interp1d.md) for kernels, defaults and limitations.

## Python

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
sites = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
data = 2. + sites[:, 0] - 3. * sites[:, 1]
with lib.interpolate.rbf_interpolator(sites, data) as fit:
    values = fit([[.25, .5], [.75, .25]])
    assert np.allclose(values, [.75, 2.])
```

Sites have shape `(n,m)` with `n >= 1` observations and `m >= 1` coordinates.
Data has shape `(n,...)`, with at least one channel. The facade flattens the
trailing data dimensions in Fortran order and restores them on output. Query
arrays have shape `(...,m)`; results have the query batch shape followed by the
data channel shape. A query vector returns only the channel shape. Empty query
batches are supported. Real and complex data select separate native owners.

Constructor options are `kernel`, `epsilon`, `degree`, `smoothing`,
`smoothing_values`, and `neighbors`. Per-site smoothing has shape `(n,)` and
cannot accompany scalar smoothing. All eleven native kernels are available;
`matern1_2`, `matern3_2`, and `matern5_2` are **SciFort extensions**. Native
polynomial degrees are limited to -1 through 5, with bounded monomial storage.
Nonhomogeneous kernels require positive finite `epsilon`. Native numerical
limitations and statuses are preserved. The facade raises `ValueError` on
nonzero status; it does not implement SciPy's general broadcasting API.

Fits own independent native storage. Explicit close and context managers release
it; finalization is a fallback. Copying and pickling are rejected. Generated
handle locks serialize calls and destruction for each object. Independent fits
can execute concurrently. Returned arrays are copies.

## Generated groups and C contract

| Group | Entry points |
| --- | --- |
| `interpolate_rbf_real` | `from_vector`, `from_matrix`, `valid`, `get_dimensions`, `get_channels`, `value`, `evaluate_one`, `evaluate_many` |
| `interpolate_rbf_complex` | The same operations with complex observations/results |
| `interpolate_scattered_ownership` | Create/destroy pairs for real/complex RBF, nearest, linear and Clough-Tocher owners |

Only the RBF methods are wired in this increment; factories for the remaining
interpolator types prepare ownership for their subsequent method interfaces.

C clients include the [real](../include/scifort_generated_interpolate_rbf_real.h),
[complex](../include/scifort_generated_interpolate_rbf_complex.h), and
[ownership](../include/scifort_generated_interpolate_scattered_ownership.h)
headers. Create a handle before construction; constructor calls replace its
native value only after successful completion. Failed construction preserves
the previous fit. Destruction clears the caller's handle slot and accepts an
already-null slot. C callers must not fabricate, duplicate, or reuse destroyed
handles and must synchronize access and destruction themselves.

Arrays are contiguous and column-major. Complex buffers contain interleaved
real/imaginary binary64 components; the headers use `double *`, without exposing
a compiler-specific complex calling convention. All pointers, including empty
array buffers and output scalars, must be valid. Output buffers must not overlap
inputs or each other. Native channel numbers in `value` are one-based.

Evaluation buffers may exceed the required extents. Insufficient capacity returns
status 9 and reports `used_values1` (and `used_values2` for matrices), permitting
a caller to allocate and retry. Numeric result storage is unchanged on capacity
failure. The flat Python groups expose these sizes in `ArrayResult.outputs`.
The facade knows the result shape and supplies capacity directly.

Call statuses are 0 success, 1 invalid native request/fit, 2 singular system,
8 allocation/ownership failure, and 9 rejected transport or short capacity.
An invalid uninitialized owner fails evaluation through the reviewed validity
precondition. See the generated [real shape review](interpolate_rbf_real_shapes.md)
and [complex shape review](interpolate_rbf_complex_shapes.md).

The C kernel enumeration is: thin_plate_spline=0, linear=1, cubic=2, quintic=3,
multiquadric=4, inverse_multiquadric=5, inverse_quadratic=6, gaussian=7,
matern1_2=8, matern3_2=9, matern5_2=10. Presence flags preserve absent native
defaults. Generated Python methods accept these kernel names as strings.

## Reproduction and validation

Regenerate forwarding bridges from the reviewed JSON configurations with
`tools/cabi_generator/forward_bridges.py`, then run the unified pipeline. Generated
Fortran adapters and Python groups are outputs; edit their configurations instead.
No RBF-specific implementation is added to the generator.

The focused tests are in
[test_rbf_c_api.py](../bindings/python/tests/test_rbf_c_api.py). They cover every
RBF entry point, all ownership factories, real/complex SciPy references, analytic
affine reproduction for extension kernels, global/local fits, smoothing, layouts,
empty queries, short capacities, invalid requests, transactional failed fits,
cleanup, concurrency, strict C11/C++11 clients, and the original native RBF test
program.

Validation on Windows used GNU Fortran 16.2.0 and GNU Fortran
17.0.0 20261129 (experimental). The selected suite passed with checked gfortran
16 and 17 builds and an optimized gfortran 16 build. Checked flags were
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were `-O3`. Both used
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. C/C++ clients used
`-std=c11`/`-std=c++11 -pedantic-errors -Wall -Wextra -Werror`.

From the repository root in CMD, select the desired compiler through `PATH`
and run:

```cmd
set FC=gfortran
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test_rbf_c_api.py -v
```

Set `SCIFORT_QUADRATURE_CHECKED=0` to select the optimized fixture, or `1` for
the default checked fixture. The environment variable's historical name comes
from the shared focused-build fixture. These tests build the dependency closure
of the selected interfaces; they do not run unrelated numerical modules.
The full native suite was not rerun for this bounded adapter/documentation and
RBF reentrancy change. The final full-suite merge check remains `fpm test`.
