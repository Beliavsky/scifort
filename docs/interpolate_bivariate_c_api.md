# Bivariate and spherical splines from C and Python

These 30 generated entry points expose the existing dependency-free native
[bivariate FITPACK evaluator](../src/interpolate_fitpack_bivariate.f90) and
[spherical spline provider](../src/interpolate_sphere.f90). Numerical work stays
in Fortran. The generator supplies ownership, copied records, argument transport
and caller-owned output buffers; Python supplies broadcasting and object lifetimes.

| Group | Entries | Coverage |
| --- | ---: | --- |
| `interpolate_tck_bivariate` | 14 | Copied tuple construction, five field getters, rectangular fitting, validity, scalar/grid/paired evaluation, integration, mixed derivatives and knot insertion |
| `interpolate_sphere` | 12 | Scattered smoothing, fixed-knot least squares, rectangular fitting, validity, three evaluation forms, knots, coefficients, rank, model dimension and residual |
| Shared interpolation ownership | 4 | Create/destroy for bivariate tuples and spherical fits |

The reviewed policies are in
[forwarding configuration](../bindings/cabi_config/forwarding/interpolate_tck_bivariate.json),
[sphere forwarding configuration](../bindings/cabi_config/forwarding/interpolate_sphere.json)
and the [shared ownership registry](../bindings/cabi_config/forwarding/interpolate_polynomial_ownership.json).
The C and Python wrappers are generated from these policies; they are not
separate handwritten implementations of the numerical procedures.

## Python examples

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
x = np.linspace(0., 2., 7)
y = np.linspace(-1., 1., 8)
z = x[:, None]**2 + 3*y[None, :]**2

with lib.interpolate.rect_bivariate_spline(x, y, z) as fit:
    grid = fit([.2, .8], [-.4, .3])       # Shape (2,2).
    paired = fit.ev(np.array([[.2], [.8]]), np.array([[-.4, .3]]))
    area = fit.integral(0., 2., -1., 1.)
    tx, ty, c, kx, ky = fit.as_tuple()    # Independent copies.
    with fit.partial_derivative(1, 0) as derivative:
        slopes = derivative.ev([.2, .8], .3)
    with fit.insert_knot(1, .65) as refined:
        values = refined.ev([.2, .8], .3)

with lib.interpolate.bivariate_tck(tx, ty, c, kx, ky) as copied:
    value = lib.interpolate.bisplev_points(.2, .3, copied)

u = np.arange(1, 7)*np.pi/7
v = -.7 + np.arange(8)*2*np.pi/8
t = u/np.pi
r = np.broadcast_to((1+2*t*t*(3-2*t))[:, None], (6, 8))
with lib.interpolate.rect_sphere_bivariate_spline(
        u, v, r, pole_continuity=True, pole_values=[1., 3.],
        pole_exact=True, pole_flat=True) as fit:
    value = fit.ev(.91, .3 + 4*np.pi)    # Periodic longitude wrapping.
    slope = fit.ev(.91, .3, dx=1)        # Colatitude derivative, per radian.
    residual = fit.get_residual()
    knots = fit.get_knots()
    coefficients = fit.get_coeffs()
```

`BivariateTCK` and `SphereSpline` support context managers and repeated `close()`.
Calls after close, copying and pickling are rejected. The default `grid=True`
evaluates independent scalar/vector coordinates and always returns a matrix of
shape `(size(x),size(y))`. `ev` or `grid=False` broadcasts paired coordinates,
restores their broadcast shape and returns a float for a scalar pair. This
explicit grid convention differs from the dimension squeezing of SciPy's
legacy `bisplev`. Input grid vectors may be in arbitrary order for evaluation.
Empty queries are permitted. An empty bivariate grid completes without scalar
validation; spherical empty grids still validate the fit and derivative options.
Getters return copies; they do not expose native
component addresses. The object layer copies shared coordinate/component inputs
as needed. Raw Python groups conservatively reject overlapping input buffers;
pass independent copies when calling those groups directly.

Bivariate tuples expose `tx`, `ty`, `c`, `kx`, `ky`, `as_tuple()`, `get_knots()`
and `get_coeffs()`. Degrees are 1 through 5. Coefficients are flattened with y
varying fastest: `c((ix-1)*ny+iy)` in one-based Fortran notation, where
`nx = size(tx)-kx-1` and `ny = size(ty)-ky-1`. At least `nx*ny` coefficients are
required. Extra coefficient padding is retained but ignored by numerical work,
even when padding contains nonfinite values. Active coefficients must be finite.
The native validator rejects an impossible coefficient count without overflowing
the default integer product.

Rectangular fitting takes finite strictly increasing `x(n)` and `y(m)`, finite
`z(n,m)`, `n >= kx+1`, `m >= ky+1`, and degrees defaulting to 3. It is exact
interpolation; this entry has no smoothing parameter. Observations vary fastest
along x in Fortran storage. Evaluation clips out-of-domain bivariate coordinates
to the closest boundary. Derivative orders satisfy `0 <= dx < kx` and
`0 <= dy < ky`. Integration clips the rectangle to the domain, returns zero
for a disjoint rectangle, and preserves the orientation of each pair of bounds.

Knot insertion uses native axes `1=x`, `2=y` (a SciFort extension). Its default
multiplicity is 1; zero produces a copy. The final knot multiplicity cannot
exceed the degree plus one. Mixed derivative construction returns an independent
owner whose degrees remain at least one.

## Spherical fits and diagnostics

The Python factories are `rect_sphere_bivariate_spline(u,v,r,...)`,
`lsq_sphere_bivariate_spline(theta,phi,r,tt,tp,...)`, and
`smooth_sphere_bivariate_spline(theta,phi,r,...)`. All angles and angular
derivatives use radians. The query `dx` axis is colatitude and `dy` is longitude;
native derivative orders are 0 through 2. Longitudes are wrapped periodically
using the fit's stored origin. Colatitudes must remain in `[0,pi]`.

- Rectangular fits require increasing `u(mu)` in `(0,pi)`, increasing `v(mv)`,
  `mu,mv >= 4`, and finite `r(mu,mv)`. `v(1)` is in `[-pi,pi)` and the longitude
  span is less than `2*pi`. `s` defaults to zero. Each present pole option has
  two entries, north then south. Python also accepts scalar boolean flags and
  applies them to both poles. `pole_continuity`, `pole_exact` and `pole_flat`
  default false; flatness requires continuity. NaN pole values mean unspecified.
- Scattered fits require paired finite `theta(m)`, `phi(m)`, `r(m)`, `m >= 2`,
  and optional finite positive residual weights `w(m)`. Input order is arbitrary;
  observation longitudes are in `[0,2*pi]`. Weights default to one.
- Fixed-knot fits take strictly increasing interior `tt(nt)` in `(0,pi)` and
  `tp(np)` in `(0,2*pi)`. Empty `tt` is valid; `np >= 3`. Native limits include
  `np+1 <= 256`, `6+(np+1)*nt <= 256`, and bounded design work.
- Smooth fits take a nonnegative weighted residual target `s`, default zero,
  a squared rank threshold `eps` in `(0,1)`, default `1e-16`, and optional
  latitude/longitude knot capacities `ntest`, `npest`, both at least 8. Each
  omitted capacity defaults to `8+int(sqrt(real(m/2,dp)))` independently.

Native spherical work arrays are limited to two million entries. Refer to the
[native rectangular](interpolate_rect_sphere.md),
[rectangular smoothing](interpolate_rect_sphere.md#adaptive-smoothing),
[scattered smoothing](interpolate_smooth_sphere.md) and
[fixed-knot](interpolate_sphere.md) guides for numerical and compatibility limits.
General scattered planar smoothing/fixed-knot fitting remains in the separate
[optional FITPACK backend](interpolate_fitpack_bivariate.md#optional-fitpack-200-fitting);
it is not bundled into these dependency-free entry points.

Spherical objects expose `rank`, `degrees_of_freedom`, `residual`, `native_code`,
`get_residual()`, `get_knots()` and `get_coeffs()`. Coefficients are copied at the
physical observation scale, with longitude varying fastest. Rank `-1` means the
banded fitting path did not estimate a numerical rank. The residual is
`sum((w*(r-fitted))**2)` for scattered data.

Native completion code 2 can contain a valid rank-deficient scattered fit.
Generated calls preserve it in `native_code`, return call status zero and publish
the valid owner. Python emits a `RuntimeWarning` and retains the object with its
rank and model dimension. Other native errors preserve the destination. Query
errors do not replace a fit.

## C contracts

Include [the aggregate header](../include/scifort_generated.h) or the individual
[bivariate](../include/scifort_generated_interpolate_tck_bivariate.h),
[sphere](../include/scifort_generated_interpolate_sphere.h) and
[ownership](../include/scifort_generated_interpolate_polynomial_ownership.h)
headers. Create a live destination with its matching factory, fill it through
a fitting/constructor entry and release it with the matching destroy entry.
Transforms require a destination distinct from every input owner. Values and
allocated fields are staged and committed only after native success and tuple
validity. Existing C symbols and owner types are preserved.

Use binary64 real buffers, C `int` lengths/statuses, column-major matrices and
opaque handles from the matching live factory. Numeric buffers must be valid for
their declared extents. Outputs must not alias inputs or other outputs;
read-only inputs may share storage. No Fortran descriptors cross C.
Treat handles as opaque: arbitrary nonnull pointers are not checked for ownership
or dynamic type. The caller is responsible for validity and concurrent lifetime.

Optional pole flags cross C as integer arrays encoded `0=false`, `1=true`, with
separate presence flags. They are decoded into invocation-local native logical
arrays. Each of the four optional pole arrays retains independent absence;
present empty arrays are distinct from absence and fail the native length check.
Python raw groups accept encoded integer arrays or `None`.

Allocated numeric results use explicit capacities and `used_*` counts. Insufficient
capacity returns status 9 with required counts; those counts may be read to
allocate and retry. Numeric result buffers are readable only after status zero;
only their reported used prefixes contain results. Fits and transforms leave
existing destination values unchanged on any error. Calls requiring an owner
reject null handles with status 9. Invalid presence flags, bad integer encodings
and capacity errors also use 9; native invalid inputs
use 1, singular rectangular fits use 2, numerical failures use 3, native storage
limits use 4 and transport allocations use 8. Read `native_code` only when the
final call status is zero.

Buffer layouts and generated dimension annotations are listed in
[bivariate shape documentation](interpolate_tck_bivariate_shapes.md) and
[sphere shape documentation](interpolate_sphere_shapes.md). The native source
comments state mathematical shape relationships; transport extents do not
silently replace those requirements.

## Verification

[Focused Python integration tests](../bindings/python/tests/test_bivariate_c_api.py)
exercise the generated C ABI, native regression programs, independent SciPy
evaluations, all optional pole-presence combinations, rank-warning publication,
copied tuple storage, overflow rejection, capacities and strict C11/C++11 clients.
The [generic optional logical tests](../tools/cabi_generator/tests/test_forward_optional_logical_inputs.py)
cover ranks 1/3/15, absent/null and empty-present inputs, invalid encodings,
native failures, output preservation, concurrency and checked/optimized function
and subroutine clients.

Local Windows validation used Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3:

| Compiler/profile | Scope |
| --- | --- |
| GNU Fortran 16.2.0, checked | All 13 new test groups, including seven native programs; 31 existing polynomial/B-spline/FITPACK groups |
| GNU Fortran 16.2.0, optimized | Same native and existing regression scope, with focused follow-ups for new boundary cases and final Python buffer handling |
| GNU Fortran 17.0.0 20261129 experimental, checked | New interfaces, seven native programs, C11/C++11 clients and focused boundary checks |

Checked flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized used `-O3`.
All builds used `-std=f2018 -fimplicit-none -Werror=implicit-interface -fPIC`.
C and C++ clients used `-pedantic-errors -Wall -Wextra -Werror` with `-std=c11`
and `-std=c++11`. The normal generated package passed all 13 groups with this
command from the repository root in CMD (select the installed compiler path):

```bat
set "PATH=C:\gcc16\mingw64\bin;%PATH%"
set "FC=C:\gcc16\mingw64\bin\gfortran.exe"
set "PYTHONPATH=%CD%\bindings\python;%CD%\bindings\python\tests"
python -m unittest test_bivariate_c_api -v
```

The generic logical-array fixtures also passed checked and optimized C/C++/Python
clients with both compiler versions, including optional ranks 1, 3 and 15.
The successful focused generator commands were:

```bat
set "CALLBACK_COMPILER_BIN=C:\gcc16\mingw64\bin"
set "PYTHONPATH=%CD%\build\callback-compiler-runtime;%CD%\tools\cabi_generator;%CD%\tools\cabi_generator\tests"
build\cabi-generator-venv\Scripts\python.exe -m unittest test_forward_optional_logical_inputs -v
build\cabi-generator-venv\Scripts\python.exe -m unittest test_forward_optional_logical_inputs test_forward_logical_inputs -v
```

The local Windows fixture environment supplied `sitecustomize.py` in
`build/callback-compiler-runtime`; it registers `CALLBACK_COMPILER_BIN` with
`os.add_dll_directory` for child Python clients. The commands were repeated
with the selected compiler directory. Existing runtime-rank logical-input
regressions also passed in the broader generator checks.

Before refreshing C/Python artifacts after editing these forwarding policies,
regenerate the shared ownership module and the two bridge sources:

```bat
python tools/cabi_generator/forward_ownership.py bindings/cabi_config/forwarding/interpolate_polynomial_ownership.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/interpolate_tck_bivariate.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/interpolate_sphere.json
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --timing
```

Append `--check` to verify these generated files without writing. Ownership and
forwarding checks are separate from the unified C/Python/build-plan pipeline.
The focused scope covers the native coefficient-count guard, its bivariate and
spherical dependents, the shared owner registry and both language paths. The full
FPM suite was not rerun locally for this bounded batch. Linux/macOS validation
remains for CI. Documentation-only bridge edits were checked for identical
Fortran syntax trees and unchanged generated Python behavior.

The final read-only pipeline check verified all 3,195 artifacts with zero cache
misses or parses. All 1,739 build-source hashes matched. The plan retains the
ordering, flags and external inputs of its 1,735 existing sources and adds four
adapter sources; its only existing dependency change is the shared interpolation
owner. Compatibility checks preserved 694 existing generated classes, all 26
existing ownership specifications and C prototypes, and the existing API
registrations. The two new groups and four lifecycle functions are additions.
