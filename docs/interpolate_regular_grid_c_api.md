# Regular-grid C and Python interfaces

The generated interfaces expose the native rectilinear interpolators for real
and complex data, including scalar and channel-valued samples. Numerical
formulas and native method selection are unchanged. The native source is
[`src/interpolate_regular_grid.f90`](../src/interpolate_regular_grid.f90);
its existing mathematical references remain in [provenance](../CODE_PROVENANCE.md).

## Coverage

| Group | Entries | Operations |
| --- | ---: | --- |
| `interpolate_grid_axis` | 2 | Copy a public coordinate record and retrieve its copied coordinates |
| `interpolate_regular_grid_real` | 8 | Construction, validity, dimension/channel counts, single-point and batch evaluation, scalar batches and all-channel queries |
| `interpolate_regular_grid_complex` | 8 | The same operations for complex data |
| `interpolate_interpn` | 2 | Real/complex temporary construction and evaluation |
| Shared interpolation ownership | 6 | Create/release axis, real-grid and complex-grid owners |
| Total | 26 | Generated C and Python entry points |

Valid grids have one through six axes. Every coordinate vector is allocated,
nonempty, finite and strictly increasing or decreasing. The cell product must
fit a default Fortran integer. Values have rank `d` or `d+1`, with extents
`(n_1,...,n_d)` matching the coordinate lengths and an optional positive trailing
channel extent. Runtime dispatch accepts ranks one through seven without exposing
Fortran array descriptors. Native constrained arrays, including private helpers,
have readable dimensions, capacity relationships and procedure descriptions.

## Methods and controls

| Method | C enum | Requirements |
| --- | ---: | --- |
| `linear` | 0 | At least one point per axis |
| `nearest` | 1 | At least one point per axis |
| `pchip` | 2 | Real finite data; at least four points per axis |
| `slinear` | 3 | Finite data; at least two points per axis |
| `cubic` | 4 | Finite data; at least four points per axis |
| `quintic` | 5 | Finite data; at least six points per axis |

Absent `method` selects native linear interpolation. Query-time method overrides
do not modify the retained plan. Spline overrides prepare a temporary coefficient
fit when needed. Optional `nu` is a vector of `d` nonnegative partial-derivative
orders and requires a spline method. Its absence is distinct from a present
empty vector or a present vector of zero orders.

`bounds_error` defaults to true. When false, out-of-domain queries use
`fill_value`, whose native default is NaN. Explicit `extrapolate=true` selects
edge-cell extrapolation instead. Presence flags for method, bounds handling,
fill values, extrapolation and derivative vectors remain independent.
The Python facade's omitted/None fill value selects the native NaN default;
use `extrapolate=True` for extrapolation. This differs from SciPy's `fill_value=None`
convention. Native NaN queries return NaN with algorithm status zero, including
when bounds checking is enabled. Other numerical endpoint and tie behavior is
inherited from the native routines.

## Status, buffers and ownership

Protocol status zero means that results were transferred. Also inspect
`native_code`: 0 is success, 1 invalid input, 2 out of bounds and 3 a singular
spline setup. Batch results retain successful rows and NaNs at failed rows;
the native code reports the first failure. Invalid construction preserves the
destination and returns protocol 1; its native code is readable. Transport
allocation failure is protocol 8. Invalid handles, shapes and insufficient
capacities use protocol 9; do not read numerical outputs on those failures.
Capacity failures publish the required result extents for retrying.

Axis records are copied data. `from_values` explicitly uses the generic
data-only record constructor: copying empty or nonfinite coordinates succeeds,
and the grid constructor performs numerical validation. The axis getter returns
empty coordinates for an unfilled record. Create every opaque owner before use,
keep borrowed axis handles alive during calls, and release each owner once.
Construction copies coordinates and sampled data, so axis handles and input
buffers may be released afterward. A destination must differ from every input
handle. C callers synchronize shared handles; Python uses deterministic locks.

Buffers use column-major ordering. Complex values use the generated adjacent
real/imaginary binary64 representation; logical controls use integer flags.
Point matrices have shape `(q,d)` and native result matrices `(q,c)`. Scalar
output queries require a single-channel grid. All-channel point queries return `(c)`, and
scalar-batch methods return `(q)`. Getters copy into caller-owned storage.
Nonempty buffers must not overlap. Consult the generated headers for exact
prototypes and explicit lengths; no native record or allocator ownership crosses C.

## Python

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
axes = [np.linspace(-1, 1, 7), np.linspace(0, 2, 8)]
x, y = np.meshgrid(*axes, indexing="ij")
with lib.interpolate.regular_grid_interpolator(axes, x*x+y, method="cubic") as fit:
    values = fit([[0.2, 0.7], [0.5, 1.3]])
    derivative = fit([[0.2, 0.7]], nu=[1, 0])
    partial, native_code = fit([[0.2, 0.7], [3.0, 0.7]], return_status=True)
```

Use the [Python guide](../bindings/python/README.md) for library loading.
Real or complex sample dtype selects the corresponding native model. The final
query extent must equal `d`; results preserve leading query dimensions and an
explicit trailing sample-channel extent, including a length-one channel axis.
The model supports context management and `close()`, copied inputs and concurrent
reads. Copying or pickling a native owner is rejected.

`lib.interpolate.interpn(axes, values, x, **controls)` calls the native temporary
grid convenience. By default numerical failures raise `ValueError`.
`return_status=True` returns `(values, native_code)` and retains partial results.
If temporary construction fails, the native result has shape `(q,0)`; this empty
channel matrix is retained rather than inventing successful sampled values.

## Generation and tests

All array packing, native snapshots, function dispatch, capacities and C adapters
come from the project-independent generator. SciFort names, method enums, native
status meanings and Python query reshaping remain in the consuming policies and
facade. Existing symbols and buffer contracts are retained.

```bat
python tools/cabi_generator/forward_ownership.py bindings/cabi_config/forwarding/interpolate_polynomial_ownership.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/interpolate_grid_axis.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/interpolate_regular_grid_real.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/interpolate_regular_grid_complex.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/interpolate_interpn.json
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --timing
```

Append `--check` for read-only regeneration checks. Ownership and forwarding
sources are checked separately from the complete C/Python pipeline.
`bindings/python/tests/test_regular_grid_c_api.py` covers methods, dimensions,
channels, layouts, analytic/SciPy references, derivative presence, bounds and
partial results, invalid construction rollback, copied records, capacities,
lifetimes, strict C/C++ clients and all three native regular-grid programs.

The focused compiled checks passed with GNU Fortran 16.2.0 (MinGW-UCRT r3),
both checked and optimized, and GNU Fortran 17.0.0 20261129 (experimental), checked.
The checked flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized checks
used `-O3`. All runs also used `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Eight related AAA groups passed against the extended shared-owner registry.
The normal package test command is:

```bat
set "PATH=C:\gcc16\mingw64\bin;%PATH%"
set "FC=C:\gcc16\mingw64\bin\gfortran.exe"
set "GRID_BUILD_LABEL=regular-grid16-c-api"
set "PYTHONPATH=%CD%\bindings\python;%CD%\bindings\python\tests"
python -m unittest test_regular_grid_c_api -v
```

Use `set "SCIFORT_QUADRATURE_CHECKED=0"` for the optimized fixture; omit it or
set it to 1 for runtime checks. The GNU 17 run selects `C:\equation\bin` for
both PATH and FC and uses `GRID_BUILD_LABEL=regular-grid17-c-api`.
The combined grid/AAA dependency build contains 54 sources. Source comparison
verified unchanged numerical expressions in all 33 native regular-grid
procedures after accounting for the six explicitly named getter results.
The full FPM suite was not rerun locally for this bounded interface batch;
cross-platform full-suite validation remains for CI on these changes.
All eight groups also passed through the regenerated package's normal import
path in the same three compiler modes, using its 48-source dependency closure.

Compatibility checks preserve 699 existing generated classes, all 34 prior
shared-owner specifications and their C prototypes. The build plan retains
existing source order, flags and external inputs; only the shared ownership
module gains dependencies. All 1,753 source hashes match the plan.
Separate regeneration checks cover the 20-type ownership registry and all four
new forwarding modules.
The final read-only pipeline check verified all 3,223 artifacts with zero cache
misses or parses.
