# Elliptic-function interfaces

Twenty-seven generated interfaces expose existing Legendre, Carlson and Jacobi
routines through real scalar, real paired-array and complex paired-array calls.
Four project-owned bridges validate native array shapes. Numerical algorithm
bodies and the reusable generator implementation are unchanged.

| Python group | Scalar methods | Bulk methods | Outputs |
| --- | --- | --- | --- |
| `api.legendre_elliptic_values` | `ellipk(m)`, `ellipe(m)`, `ellipkm1(p)`, `ellipkinc(phi,m)`, `ellipeinc(phi,m)` | Same names with `_array` | `value` |
| `api.carlson_elliptic_values` | `elliprc(x,y)`, `elliprf(x,y,z)`, `elliprd(x,y,z)`, `elliprg(x,y,z)`, `elliprj(x,y,z,p)` | Same names with `_array` | `value` |
| `api.complex_carlson_values` | Use length-one arrays | `elliprc_array`, `elliprf_array`, `elliprd_array`, `elliprg_array`, `elliprj_array` with the same argument ordering | `value` |
| `api.jacobi_elliptic_values` | `ellipj(u,m)` | `ellipj_array(u,m)` | `sn`, `cn`, `dn`, `ph` |

All return `ArrayResult(status, outputs)` and accept keyword-only `out=`.
Scalar outputs are zero-dimensional NumPy float64 arrays. Real bulk outputs
are float64 and complex outputs complex128. All bulk inputs are paired rank-one
arrays with the same length `count >= 0`, including empty arrays. These low-level
groups do not broadcast scalar parameters over arrays; repeat a parameter
explicitly when needed.

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
m = np.array([0., 0.5, 0.99])
result = api.legendre_elliptic_values.ellipk_array(m)
assert result.status == 0
complete_first_kind = result.outputs["value"]

result = api.jacobi_elliptic_values.ellipj_array([0., 0.5, 20.], [0., 0.5, 0.5])
assert result.status == 0
sn, cn, dn, amplitude = [result.outputs[key] for key in ("sn", "cn", "dn", "ph")]

result = api.complex_carlson_values.elliprf_array([1.+0.2j], [2.-0.4j], [3.+0.1j])
assert result.status == 0
```

## Parameters, periods and native domains

Legendre uses the parameter m, not the modulus k: m=k squared. `ellipk` and
`ellipe` return complete first-/second-kind integrals K(m), E(m). `ellipkm1(p)`
returns K(1-p), taking the complementary parameter directly so a small p need
not be lost in forming 1-m. Its real domain is p>=0. Real K/E and incomplete
integrals require m<=1; finite negative parameters are supported. Incomplete
`ellipkinc(phi,m)` and `ellipeinc(phi,m)` use amplitude phi in radians and retain
its periods. At m=1, K is infinite while E=1; invalid real parameters produce
native NaNs with call status 0.

Jacobi requires finite real u and m in [0,1]. It returns sn(u|m), cn(u|m),
dn(u|m) and the unwrapped amplitude am(u|m) in radians. The amplitude retains
period information rather than being reduced to asin(sn). At m=0 the outputs
are sin(u), cos(u), 1 and u; at m=1 they use the native hyperbolic limits.
Numerically invalid parameters produce NaN in all four outputs with status 0.

Carlson forms retain native argument ordering, domains and special values:

| Form | Real-domain convention | Homogeneity under positive common scale a |
| --- | --- | --- |
| RC(x,y) | x>=0 and y nonzero; negative y uses Cauchy principal value | a**(-1/2) |
| RF(x,y,z) | Nonnegative symmetric arguments; two zero arguments give infinity | a**(-1/2) |
| RD(x,y,z) | Nonnegative x/y, positive z for finite ordinary values; native singular limits retained | a**(-3/2) |
| RG(x,y,z) | Nonnegative symmetric arguments; all zero gives zero | a**(1/2) |
| RJ(x,y,z,p) | Nonnegative symmetric arguments and nonzero p; negative p uses Cauchy principal value | a**(-3/2) |

Complex Carlson routines use native principal-root conventions and reject exact
negative-real cuts in the symmetric arguments with complex NaNs. RC retains
its negative-real-y principal-value continuation. Complex RJ retains its reviewed
sufficient-domain restrictions: real nonnegative symmetric arguments or a
conjugate pair with a real nonnegative third argument permit an off-cut nonzero
pole; otherwise the symmetric arguments require nonnegative real parts and the
pole positive real part. Generic complex negative-real poles are rejected;
when all arguments are real, the native real RJ principal value is used.
Approaches with nonzero imaginary parts can differ from exact real-cut calls.
No broader complex domain is introduced by the ABI.

Numerical NaNs, infinities and singular-limit values are transported unchanged
with status 0. The scalar and bulk interfaces inherit native numerical accuracy
and compatibility limitations; no new approximation or endpoint convention is
introduced during wrapping.

## Shapes, C storage and caller buffers

| Group | Generated header | Reviewed native shape report |
| --- | --- | --- |
| Legendre | [header](../include/scifort_generated_legendre_elliptic_values.h) | [shapes](legendre_elliptic_values_shapes.md) |
| Real Carlson | [header](../include/scifort_generated_carlson_elliptic_values.h) | [shapes](carlson_elliptic_values_shapes.md) |
| Complex Carlson | [header](../include/scifort_generated_complex_carlson_values.h) | [shapes](complex_carlson_values_shapes.md) |
| Jacobi | [header](../include/scifort_generated_jacobi_elliptic_values.h) | [shapes](jacobi_elliptic_values_shapes.md) |

C receives an explicit nonnegative count for bulk calls, followed by input
buffers, output buffers and an integer status pointer. Real storage uses one
double per element. Every complex buffer uses interleaved doubles with physical
Fortran shape `(2,count)`: real then imaginary for each element. No compiler
complex representation or Fortran descriptor crosses the ABI. All pointers must
be valid and nonnull even for empty/rejected calls. Arrays must be contiguous,
all buffers disjoint, and ownership remains with the caller.

```c
#include "scifort_generated_jacobi_elliptic_values.h"
double u[2] = {0.5, 2.0}, m[2] = {0.5, 0.5};
double sn[2], cn[2], dn[2], ph[2];
int status;
scifort_ellipj_array_f64(2, u, m, sn, cn, dn, ph, &status);
```

Status 0 means a valid call, including numerical NaNs/infinities. Status 1 means
an invalid count, with outputs unchanged. Native bridges additionally return 1
for unequal assumed-shape input/output lengths before numerical evaluation.
Empty calls return status 0 without evaluating numerical elements. Complex
outputs are copied from temporary native arrays only on call success.

Python validates ranks and equal lengths before C. Supplied `out=` maps output
names to exact-shaped arrays of the required dtype; arrays must be writable,
aligned, contiguous, native-endian and disjoint from input and other output
storage. Jacobi permits separate buffers for any subset of its four outputs;
remaining outputs are allocated automatically. Real native calls retain their
existing output semantics, while complex packing remains internal to the wrapper.

## Validation

Tests compare all 27 native/C calls on ordinary and special values, verify
complex components and four-output Jacobi ordering, exercise negative/empty
counts and native output-shape failures, and check C11/C++11 clients. Python
checks SciPy ordinary values, near-singular Legendre parameters, real principal
values, complex conjugates/cut approaches, Carlson homogeneity over scales
1e-100 and 1e100, Jacobi identities/amplitude periods and caller-buffer validation.
Four existing native regression programs run with their numerical assertions
unchanged: Legendre, real Carlson, complex Carlson and Jacobi elliptic.

Local Windows validation used Equation gfortran/gcc/g++ 17.0.0 20260510
(experimental), Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5.
All seven integration tests passed in both debug and optimized builds, including
four existing native regression programs. Debug flags were
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were `-O3`. Both used
`-std=f2018 -fimplicit-none -Werror=implicit-interface`.

The local integration harness rebuilt the three relevant numerical sources,
four bridges and four adapters against cached unchanged dependency DLLs.
Focused Python metadata and runtime matched the final generated repository
bindings. Exact local CMD settings and commands were:

```bat
set SCIFORT_ELLIPTIC_PYTHON=%CD%\build\elliptic-work\python\_generated.py
set SCIFORT_ELLIPTIC_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_elliptic_values_c_api.py -v
set SCIFORT_ELLIPTIC_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_elliptic_values_c_api.py -v
set SCIFORT_ELLIPTIC_PYTHON=
set SCIFORT_ELLIPTIC_BASELINE=
```

Those cache paths describe this local run. Without the overrides, the same test
uses the normal complete binding-library build helper;
`SCIFORT_ELLIPTIC_CHECKED=0` selects its optimized build.
The reviewed pipeline consistency check passed for all 1056 artifacts:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

A batch-scoped audit of four bridges, three numerical modules and four adapters
found no source-inspection errors. The whole-project API inventory was not
regenerated. ASCII, Fortran line lengths, documentation links, source notices,
the diff and native executable-body equality were checked. Full `fpm test`,
the unchanged generator unit suite and Linux/macOS checks were not run: numerical
bodies and generator implementation are unchanged, with affected numerical and
integration paths covered above.
