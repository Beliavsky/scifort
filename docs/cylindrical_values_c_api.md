# Complex Bessel and Hankel value interfaces

Twenty-one generated bulk interfaces call existing numerical APIs through three
project-owned bridges. The reusable generator implementation and native numerical
bodies are unchanged. Scalar arguments can be supplied as length-one arrays.

| Python group | Methods | Arguments |
| --- | --- | --- |
| `api.complex_bessel_values` | `jn_array`, `jv_array`, `jve_array`, `yv_array`, `yve_array`, `iv_array`, `ive_array`, `kv_array`, `kve_array` | `(v, z, *, out=None)` |
| `api.hankel_values` | `hankel1_array`, `hankel1e_array`, `hankel2_array`, `hankel2e_array` | `(v, x, *, out=None)` |
| `api.hankel_values` | `h1vp_array`, `h2vp_array` | `(v, x, n=1, *, out=None)` |
| `api.complex_hankel_values` | `hankel1_array`, `hankel1e_array`, `hankel2_array`, `hankel2e_array` | `(v, z, *, out=None)` |
| `api.complex_hankel_values` | `h1vp_array`, `h2vp_array` | `(v, z, n=1, *, out=None)` |

Every method returns `ArrayResult(status, outputs)` with one complex128 output
named `value`. Real Bessel/Hankel orders `v` and arguments are paired rank-one
arrays with the same length `count >= 0`; output has that length. The derivative
order `n` is a scalar shared by the entire batch. Empty calls are supported.
These low-level groups do not broadcast scalar orders over argument arrays;
construct an explicitly repeated order array when needed.

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
z = np.array([2.+1j, 0.5-3j, -2.+1j])
v = np.array([0., -0.5, 2.3])
result = api.complex_bessel_values.kve_array(v, z)
assert result.status == 0
scaled_k = result.outputs["value"]

out = np.empty(z.shape, dtype=np.complex128)
result = api.complex_hankel_values.h1vp_array(v, z, n=2, out={"value": out})
assert result.status == 0
assert result.outputs["value"] is out
```

## Scaling and derivatives

| Method | Native value |
| --- | --- |
| `jn_array` | Alias of J_v(z), including real noninteger orders |
| `jv_array`, `yv_array`, `iv_array`, `kv_array` | J_v(z), Y_v(z), I_v(z), K_v(z) |
| `jve_array`, `yve_array` | exp(-abs(Im(z))) times J_v(z), Y_v(z) |
| `ive_array` | exp(-abs(Re(z))) times I_v(z) |
| `kve_array` | exp(z) times K_v(z) |
| `hankel1_array`, `hankel2_array` | H1_v(z), H2_v(z), or their real-argument values |
| `hankel1e_array`, `hankel2e_array` | exp(-i*z) times H1_v(z), exp(+i*z) times H2_v(z) |
| `h1vp_array`, `h2vp_array` | nth argument derivatives of H1_v and H2_v |

Scaled methods call the native scaled routines directly; they do not form large
unscaled values and multiply afterward. Tests include scaled arguments with real
or imaginary part 800. Native accuracy and supported numerical regimes remain
those of the existing Fortran routines; this transport adds no approximation.

Derivative order `n` defaults to 1 in Python; `n=0` returns the corresponding
unscaled function. Negative derivative orders retain native complex NaNs with
call status 0. The ABI rejects 2147483647 before numerical work to prevent native
default-integer loop counter overflow. Other C-int orders are transported
exactly; very large positive orders can still be expensive.

## Branches and special values

Native complex functions use their existing branch conventions, with continuation
on either side of the negative-real cut. Hankel complex calls with exactly zero
imaginary part dispatch to the real-argument native routine. Both signs of zero
imaginary part use that real-axis convention, including on the negative axis;
use nonzero imaginary arguments to select an approach from below or above.

Numerical NaNs, infinities and singular-point results are preserved with call
status 0. Examples at zero argument include J_0=I_0=1, positive-order J/I=0,
Y_0 having a negative infinite real component, and `yve`, `kv`, `kve` returning
complex NaNs. Native H1 at zero is complex NaN; native H2 at zero and order zero
has a NaN real component and positive infinite imaginary component. Scaled Hankel
values at zero are complex NaNs. Nonfinite orders or arguments produce native
complex NaNs. These conventions are retained, including differences between
scaled and unscaled endpoints; no SciPy parity at every singular point is claimed.

## Buffer and C contracts

| Group | Header | Reviewed shape report |
| --- | --- | --- |
| Complex Bessel | [header](../include/scifort_generated_complex_bessel_values.h) | [shapes](complex_bessel_values_shapes.md) |
| Real-argument Hankel | [header](../include/scifort_generated_hankel_values.h) | [shapes](hankel_values_shapes.md) |
| Complex-argument Hankel | [header](../include/scifort_generated_complex_hankel_values.h) | [shapes](complex_hankel_values_shapes.md) |

C receives `count`, paired inputs, an optional derivative-order scalar, output
storage and a status pointer. Complex storage is interleaved doubles with physical
Fortran shape `(2,count)`: real then imaginary for each element. Real-argument
Hankel inputs use one double per argument, but their outputs are still complex.
No Fortran descriptor or native C complex representation crosses the boundary.
All pointers must be valid and nonnull, even for empty or rejected calls. Buffers
must be contiguous and disjoint; ownership remains with the caller.

```c
#include "scifort_generated_complex_bessel_values.h"
double orders[2] = {0.0, 1.0};
double z[4] = {1.0, 1.0, 2.0, -1.0};
double values[4];
int status;
scifort_complex_kve_array_f64(2, orders, z, values, &status);
```

Status 1 rejects negative extents or the unsafe derivative counter and preserves
output buffers; status 0 means a valid call, including numerical special values.
Native bridges also reject unequal assumed-shape array lengths before evaluation.
Complex output components are copied into C buffers only after call success.
Python validates ranks, equal lengths, integer ranges and supplied outputs before
calling C. `out={"value": array}` requires writable, aligned, contiguous,
native-endian complex128 storage of the exact length, disjoint from inputs.

## Validation

Focused tests check all 21 native/C interfaces on ordinary and special values,
interleaved components, empty and rejected calls, native shape guards and sentinel
preservation. C11/C++11 clients check independent identities and invalid-call
behavior. Python tests compare SciPy values, branch approaches, scaling identities,
derivative orders/defaults, large scaled arguments and caller-owned buffers.
Three existing native regression programs run with their assertions unchanged:
`test_special_bessel_complex`, `test_special_hankel` and
`test_special_hankel_complex`.

Local Windows validation used Equation gfortran/gcc/g++ 17.0.0 20260510
(experimental), Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5.
All seven integration tests passed in both debug and optimized builds. Debug flags
were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were `-O3`. Both
used `-std=f2018 -fimplicit-none -Werror=implicit-interface`.

The local test rebuilt the seven relevant numerical sources, three bridges and
three adapters against cached unchanged dependency DLLs. Focused Python metadata
was checked against the generated repository bindings. Exact local CMD settings
and commands were:

```bat
set SCIFORT_CYLINDRICAL_PYTHON=%CD%\build\cylindrical-work\python\_generated.py
set SCIFORT_CYLINDRICAL_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_cylindrical_values_c_api.py -v
set SCIFORT_CYLINDRICAL_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_cylindrical_values_c_api.py -v
set SCIFORT_CYLINDRICAL_PYTHON=
set SCIFORT_CYLINDRICAL_BASELINE=
```

Those cache paths describe this local run. Without the overrides, the same test
uses the normal complete binding-library build helper;
`SCIFORT_CYLINDRICAL_CHECKED=0` selects its optimized build.

The generated pipeline consistency command passed for all 1028 artifacts:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

A focused audit of the three bridges, two numerical modules and three generated
adapters found no source-inspection errors. Its policy scope was this batch only;
other configured interfaces were not counted as reviewed by that audit. The
whole-project inventory was not regenerated. ASCII, Fortran line lengths,
documentation links, native executable-body equality and the final diff were
checked. Full `fpm test`, the unchanged generator unit suite and Linux/macOS
checks were not run: this bounded batch changed transport and source comments,
with affected numerical and integration paths covered above.
