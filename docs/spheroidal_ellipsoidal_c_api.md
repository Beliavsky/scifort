# Spheroidal and ellipsoidal C and Python interfaces

These 36 interfaces call existing native numerical routines through checked
Fortran bridges, explicit-shape C adapters and NumPy/ctypes classes. Neither
the numerical bodies nor the reusable generator implementation changes.

| Python group | Methods | Interfaces |
| --- | --- | ---: |
| `spheroidal_values` | Scalar and `_array` forms of `pro_cv`, `obl_cv` | 4 |
| `spheroidal_values` | Scalar and `_array` forms of `pro_ang1`, `obl_ang1`, and their `_cv` variants | 8 |
| `spheroidal_values` | Scalar and `_array` forms of `pro_rad1`, `pro_rad2`, `obl_rad1`, `obl_rad2`, and their `_cv` variants | 16 |
| `spheroidal_values` | `pro_cv_seq`, `obl_cv_seq` | 2 |
| `ellipsoidal_values` | Scalar and `_array` forms of `ellip_harm`, `ellip_harm_2`, `ellip_normal` | 6 |

## Values and derivatives

Scalar methods return an `ArrayResult` with scalar NumPy outputs. Bulk methods
pair equally sized one-dimensional inputs; they do not broadcast. Empty bulk
inputs are valid. Characteristic and ellipsoidal methods return `value`;
spheroidal angular/radial methods return `value` and `derivative`, where the
derivative is with respect to the coordinate `x`.

Spheroidal argument order is `(m,n,c)` for characteristic values and
`(m,n,c,x)` for ordinary angular/radial calls. Supplied-characteristic calls
use `(m,n,c,cv,x)` and pass the caller's `cv` through to the native method.
Bulk `_cv_array` calls pair a characteristic-value array with the other inputs.

Native mathematical domains require integer `m >= 0`, `n >= m` and finite
real `c`. Characteristic and angular functions accept either sign of `c`;
angular functions require `abs(x) < 1`. First-kind radial functions require
`c >= 0`; second-kind radial functions require `c > 0`. Prolate radial
coordinates require `x > 1`; oblate coordinates require `x >= 0`.
Invalid mathematical parameters retain native NaN behavior. At `c=0`,
characteristic values are `n*(n+1)` and angular values use the native phase-free
Ferrers normalization. Native radial zero-parameter conventions are retained.

The native spheroidal eigensolver's adaptive matrix-size limit of 256 and
convergence limitations remain in force. Integer transport limits are not
claims of numerical accuracy or practical resource availability at high orders.

Ellipsoidal argument order is `(h2,k2,n,p,s)` for the first and second kind,
and `(h2,k2,n,p)` for normalization. Native domains require finite
`0 < h2 < k2`, `n >= 0`, and `1 <= p <= 2*n+1`. First-kind `s` is real;
second-kind evaluation requires finite `abs(s) >= sqrt(k2)` and retains native
parity conventions. `ellip_harm` also accepts integer `signm` and `signn`,
each `-1` or `1`. They are uniform scalars even in `_array` calls, and default
to one in Python. Passing zero retains the native NaN result. The C adapter
requires both signs explicitly. No new numerical approximation is introduced.

## Characteristic-value sequences

The SciFort helper computes `count = max(0,n-m+1)` in Python integer arithmetic:

```python
result = api.spheroidal_sequences.pro_cv_seq(1, 4, 2.0)
values = result.outputs['values']  # degrees 1, 2, 3, 4
```

`obl_cv_seq` follows the same convention. An existing NumPy output can be
provided as `out={'values': buffer}`. The helper requires `m >= 0` and the
integer transport limits below; a valid `n < m` produces an empty sequence.
The raw `api.spheroidal_values.pro_cv_seq` and `obl_cv_seq` require callers
to supply the correct `count` (default one). The C ABI always supplies `count`.
Successful native sequences contain degrees `m..n`, in ascending degree order,
with a Fortran lower bound of one.

Native allocation stays inside Fortran. The adapter validates successful
allocation and exact length before publishing any value. A count mismatch
returns status 3 and preserves the caller buffer. Native errors also preserve
that buffer, even when the native allocation contains partial results.

## Status, integers and memory

| Status | Meaning |
| ---: | --- |
| 0 | Valid transport call; numerical NaNs/infinities remain possible |
| 1 | Invalid dimension, unsafe integer, bridge shape, or native sequence parameters |
| 2 | Native sequence numerical failure |
| 3 | Successful native sequence allocation has the wrong shape or is absent |

Spheroidal `m,n` and ellipsoidal `n` must lie in `-32766..32766` at the ABI.
Ellipsoidal `p` must lie in `-65533..65533`; sign controls lie in `-1..1`.
These guards run before native integer arithmetic. Mathematical validity is
checked by the native routines. The sequence helper further requires
`m` in `0..32766`; it rejects boolean and noninteger orders.

C uses `double` values, interoperable integer orders, explicit lengths and
caller-owned buffers. Buffers must be valid and non-null, including zero-length
calls; inputs and outputs must not overlap. No Fortran descriptor, allocation
ownership, logical value or derived type crosses the ABI. Python validates
shapes, output dtype, writeability and overlap. Floating outputs are binary64;
integer inputs must be representable in the C integer type. Output storage must
have the exact requested shape.

- [Spheroidal shape contracts](spheroidal_values_shapes.md)
- [Ellipsoidal shape contracts](ellipsoidal_values_shapes.md)
- [Spheroidal C header](../include/scifort_generated_spheroidal_values.h)
- [Ellipsoidal C header](../include/scifort_generated_ellipsoidal_values.h)
- [Sequence sizing helper](../bindings/python/scifort/spheroidal_sequences.py)

Native sequence, coefficient, Ferrers and eigensolver array comments now state
dimensions, empty extents and allocation behavior. Ellipsoidal private routines
document their class-dependent coefficient lengths. Native declarations and
executable statements are unchanged after stripping comments. Existing
ellipsoidal BSD-2-Clause notices and numerical provenance are retained; the
new transport is original MIT code.

## Validation

Seven integration tests pass in checked and optimized Windows builds. They
cover all 36 native/C paths, C11/C++11 clients, scalar/bulk agreement, supplied
characteristic values, angular finite differences, radial Wronskians, degree
ranges, buffer reuse and preservation, all ellipsoidal classes and signs,
empty inputs, invalid parameters and unsafe integers. Five existing native
regression programs run with their assertions unchanged: spheroidal
characteristic, angular, radial first/second kind and ellipsoidal harmonics.
The focused harness replaces only their umbrella-module imports with direct
imports of the tested modules and the shared kind.

References use installed SciPy 1.15.3. SciPy emitted roundoff-related integration
warnings for some ellipsoidal reference values; the comparisons passed. Native
Wronskian checks cover selected radial boundary cases where installed SciPy
values are less reliable.

Compiler: Equation gfortran/gcc/g++ 17.0.0 20260510 (experimental), Python
3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Debug flags are
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Exact local CMD commands:

```bat
set SCIFORT_SPHEROIDAL_PYTHON=%CD%\build\spheroidal-work\python\_generated.py
set SCIFORT_SPHEROIDAL_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_spheroidal_ellipsoidal_c_api.py -v
set SCIFORT_SPHEROIDAL_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_spheroidal_ellipsoidal_c_api.py -v
set SCIFORT_SPHEROIDAL_PYTHON=
set SCIFORT_SPHEROIDAL_BASELINE=
```

Those paths describe the local run. The harness compiles the changed native
modules, spherical-Bessel dependency, bridges and adapters against unchanged
cached dependencies. Without overrides it uses the normal binding build helper.
The focused metadata and runtime match the repository's generated bindings.
Final generated consistency checks cover 1096 artifacts:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The scoped audit reports 36 configured interfaces and zero source-inspection
errors; six unresolved exports are native status constants. ASCII, Fortran
columns, local documentation links, retained notices and the final diff are
checked. Full `fpm test` and the unchanged generator unit suite were not rerun:
native numerical bodies and reusable generator implementation are unchanged.
Linux/macOS checks were not performed. The historical whole-project inventory
is not refreshed.
