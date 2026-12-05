# Airy values and Bessel derivative interfaces

Seventeen generated C/Python interfaces call existing native numerical routines.
Three small SciFort bridge modules adapt elemental scalar APIs to checked paired
arrays. The reusable generator implementation is unchanged; numerical source
changes add procedure summaries only.

| Python group | Methods | Result names |
| --- | --- | --- |
| `api.airy_values` | `airye(x)`, `airye_array(x)` | `eai`, `eaip`, `ebi`, `ebip` |
| `api.airy_values` | `itairy(x)`, `itairy_array(x)` | `apt`, `bpt`, `ant`, `bnt` |
| `api.airy_values` | `complex_airye_array(z)` | `eai`, `eaip`, `ebi`, `ebip` |
| `api.bessel_derivatives` | `jvp(v,x,n=1)`, `yvp(v,x,n=1)`, `ivp(v,x,n=1)`, `kvp(v,x,n=1)` | `value` |
| `api.bessel_derivatives` | `jvp_array(v,x,n=1)`, `yvp_array(v,x,n=1)`, `ivp_array(v,x,n=1)`, `kvp_array(v,x,n=1)` | `value` |
| `api.complex_bessel_derivatives` | `jvp_array(v,z,n=1)`, `yvp_array(v,z,n=1)`, `ivp_array(v,z,n=1)`, `kvp_array(v,z,n=1)` | `value` |

All methods return `ArrayResult(status, outputs)`. Scalar outputs are zero-dimensional
NumPy arrays. Bulk inputs have rank one and equal length `count >= 0`; outputs
have the same length. Derivative orders `v` are paired with the corresponding
argument, while the integer derivative order `n` applies to the whole call.
These low-level groups do not broadcast scalars across array inputs. To apply
one Bessel order to many arguments, pass an explicitly repeated order array.
A single complex value can be passed as a length-one array. Empty arrays are valid.

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
scaled = api.airy_values.airye_array([0., 2., 100.])
assert scaled.status == 0
ai_scaled = scaled.outputs["eai"]

x = np.array([0.5, 2., 4.])
result = api.bessel_derivatives.jvp_array(np.full(x.shape, 0.), x, n=2)
assert result.status == 0
second_derivatives = result.outputs["value"]

result = api.complex_bessel_derivatives.kvp_array([0., 1.], [1.+1j, 2.-1j])
assert result.status == 0
```

## Numerical conventions

For real `airye`, let `zeta = 2*x*sqrt(x)/3` when `x >= 0`. Ai and its derivative
are multiplied by `exp(zeta)`, Bi and its derivative by `exp(-zeta)`. Negative
real arguments yield NaN for scaled Ai/Ai-prime and unscaled real Bi/Bi-prime.
For complex arguments, `zeta = 2*z*sqrt(z)/3` uses the principal square root;
Ai/Ai-prime are scaled by `exp(zeta)`, Bi/Bi-prime by
`exp(-abs(real(zeta)))`. Nonfinite Airy arguments yield native NaNs.

`itairy` returns integrals from zero to the signed upper limit `x` of Ai(t),
Bi(t), Ai(-t) and Bi(-t), respectively. Negative limits reverse orientation.
Infinite limits retain native analytic limits, including infinite Bi integrals.
The existing signed-limit native behavior is preserved.

Bessel `jvp`, `yvp`, `ivp` and `kvp` differentiate J, Y, I and K with respect to
the argument, holding the real Bessel order `v` fixed. `n=0` returns the function
itself and omitted Python `n` means 1. Negative derivative orders produce native
NaNs with call status 0. Real-domain restrictions and complex principal-branch
behavior are inherited from the native functions, including singular endpoints.
No new numerical approximation or accuracy guarantee is introduced.

The ABI rejects derivative order 2147483647 to avoid native default-integer loop
counter overflow. Other C-int orders are transported exactly. This arithmetic
limit is not a practical performance guarantee for very large derivative orders.

## Buffer and C contracts

Generated headers and reviewed shape reports:

| Group | Header | Shape report |
| --- | --- | --- |
| Airy | [header](../include/scifort_generated_airy_values.h) | [shapes](airy_values_shapes.md) |
| Real derivatives | [header](../include/scifort_generated_bessel_derivatives.h) | [shapes](bessel_derivatives_shapes.md) |
| Complex derivatives | [header](../include/scifort_generated_complex_bessel_derivatives.h) | [shapes](complex_bessel_derivatives_shapes.md) |

C supplies a nonnegative `count` for each bulk call, followed by inputs, outputs
and an integer status pointer. Arrays have exactly `count` elements. Scalars are
passed by value, outputs and status by pointer. For example:

```c
#include "scifort_generated_bessel_derivatives.h"
double orders[2] = {0.0, 1.0}, x[2] = {1.0, 2.0}, values[2];
int status;
scifort_jvp_array_f64(2, orders, x, 1, values, &status);
```

Complex arguments and results use interleaved double pairs with physical Fortran
shape `(2,count)`: real first, imaginary second. No C complex type or Fortran
descriptor is exposed. Python handles packing and returns complex128 arrays.
Real outputs are float64. All pointers must be valid and nonnull even for rejected
or empty calls, and buffers must be disjoint. The caller owns all memory.

Status 0 means a valid call, including numerical NaNs/infinities; status 1 means
an invalid extent or rejected derivative counter, with output buffers unchanged.
The native bridge also returns 1 for mismatched assumed-shape arrays before
numerical evaluation. Python validates shapes, integer ranges and `out=` buffers
before calling C. It rejects aliased, wrongly shaped, wrongly typed, read-only,
or unaligned output storage. Supplied `out=` arrays must be contiguous
and native-endian. Complex transport copies through local Fortran arrays.

## Validation

Focused tests exercise all 17 native/C comparisons, C11/C++11 clients, scalar/bulk
agreement, empty arrays, shape and integer failures, caller buffers, complex
packing, numerical NaNs/infinities and existing Airy/Bessel regression programs.
SciPy references cover scaled Airy values and Bessel derivatives. Airy integrals
are checked by independent adaptive quadrature of SciPy Airy values: at x=5,
SciPy 1.15.3 `itairy` loses about 2e-5 in the positive Ai integral, while quadrature
and the existing native implementation agree.

Validated on Windows with Equation gfortran/gcc/g++ 17.0.0 20260510
(experimental), Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5.
Both the debug and optimized runs passed six integration tests, including four
existing native regression programs with unchanged assertions. Debug flags were
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were `-O3`. Both used
`-std=f2018 -fimplicit-none -Werror=implicit-interface`.

The local tests rebuilt the eight required numerical source files, three bridges
and three generated adapters against cached unchanged dependency DLLs. The
focused Python target's metadata is checked against the generated repository
bindings. Exact local CMD settings and commands:

```bat
set SCIFORT_VALUES_PYTHON=%CD%\build\values-work\python\_generated.py
set SCIFORT_VALUES_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_special_values_c_api.py -v
set SCIFORT_VALUES_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_special_values_c_api.py -v
set SCIFORT_VALUES_PYTHON=
set SCIFORT_VALUES_BASELINE=
```

These cache paths describe this local run. Without the overrides, the same test
builds the complete current binding library using the normal build helper;
`SCIFORT_VALUES_CHECKED=0` selects its optimized build. The generator pipeline
is checked with:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

No full `fpm test` or generator unit-suite rerun was needed for this bounded
batch: numerical bodies and generator implementation are unchanged. Focused
native/C/Python paths, generated artifacts, local links, ASCII and Fortran line
lengths were checked. Linux/macOS validation and a new whole-project API inventory
were not run.

The final pipeline consistency check passed for all 1016 artifacts. A focused
audit of the three bridge modules, three numerical modules and three generated
adapters completed without source-inspection errors. The whole-project inventory
was not regenerated; observed internal call reachability does not imply a
separate reviewed ABI for every native dependency.
