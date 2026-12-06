# Spherical and Riccati-Bessel interfaces

Fourteen generated interfaces expose existing native functions through real scalar,
real paired-array, complex paired-array and Riccati result calls. Numerical bodies
are unchanged. The generator adds an opt-in constant offset for scalar-derived
sizes, so Riccati highest order n keeps its native meaning while Python allocates
exactly n+1 elements.

| Python group | Methods | Parameters | Outputs |
| --- | --- | --- | --- |
| `api.spherical_bessel_values` | `spherical_jn`, `spherical_yn`, `spherical_in`, `spherical_kn` | `(n, x, derivative=False)` | `value` |
| `api.spherical_bessel_values` | `spherical_jn_array`, `spherical_yn_array`, `spherical_in_array`, `spherical_kn_array` | `(n, x, derivative=False)` | `value` |
| `api.complex_spherical_bessel_values` | `spherical_jn_array`, `spherical_yn_array`, `spherical_in_array`, `spherical_kn_array` | `(n, z, derivative=False)` | `value` |
| `api.riccati_bessel` | `riccati_jn`, `riccati_yn` | `(n, x)` | `values`, `derivatives` |

All return `ArrayResult(status, outputs)` and accept keyword-only `out=`. Scalar
outputs are zero-dimensional float64 arrays. Bulk real outputs are float64 and
complex outputs complex128. The Boolean derivative option selects the first
argument derivative, holding order fixed; it defaults to false. It is one flag
for the whole call. Python requires a Boolean rather than an integer flag.

Bulk order inputs `n` and arguments are paired rank-one arrays with equal length
`count >= 0`; no scalar broadcasting is performed. Order inputs must contain
integers, with values representable as C int. For empty order inputs use
`np.empty(0, dtype=np.intc)` rather than an untyped empty list. Complex scalar
arguments can be passed in length-one arrays.

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
orders = np.array([0, 1, 3], dtype=np.intc)
result = api.spherical_bessel_values.spherical_jn_array(orders, [0.5, 2., 4.], derivative=True)
assert result.status == 0
first_derivatives = result.outputs["value"]

result = api.complex_spherical_bessel_values.spherical_kn_array(orders, [1.+1j, 2.-1j, -2.+1j])
assert result.status == 0

result = api.riccati_bessel.riccati_jn(3, 2.)
assert result.status == 0
assert result.outputs["values"].shape == (4,)
order_zero = result.outputs["values"][0]
```

## Native numerical conventions

The methods evaluate spherical j_n, y_n, i_n and k_n or their first derivatives.
Native real-axis parity and continuation rules are preserved, including negative
arguments. In particular, the real k_n continuation satisfies
`k_n(-a) = -pi*i_n(a) + (-1)**(n+1)*k_n(a)` for positive a. Complex functions use
the existing underlying cylindrical-function branches away from the real axis;
for exactly real nonzero arguments they delegate to native real functions.

Numerical invalid values retain native results with call status 0. Negative
spherical orders return NaN. At zero, j_0=i_0=1; higher nonnegative-order j/i
values vanish, and the first derivative for order one is 1/3. Native real y and
k have infinite zero-point values/derivatives; their complex zero-point calls
return complex NaN. Native real j/y return zero at infinite real arguments,
while complex APIs reject nonfinite arguments with complex NaNs. These real/
complex differences are preserved, without claiming SciPy parity at every endpoint.
No new numerical approximation or accuracy guarantee is introduced by the ABI.

All interfaces reject orders above 1073741823 as a call-level error. This
conservative common bound keeps native integer expressions such as n+k+1 safe
when k approaches n, as well as smaller series offsets. It is an arithmetic
bound, not a practical runtime or allocation guarantee for large orders.
Native Fortran signatures and numerical bodies keep their existing behavior.

## Riccati results and allocation

`riccati_jn(n,x)` returns x*j_k(x) and its first derivative for every order
k=0 through n; `riccati_yn` returns x*y_k(x) and its derivative. The native
allocatables have bounds 0:n. C and Python storage retain the same order:
array element zero in Python (first storage element in C) represents order zero.
Only the array values cross the ABI, not Fortran descriptors or ownership.

Riccati n must be nonnegative and x finite. Output length is exactly n+1; there
is no separate Python length argument or size query. Each C call supplies an
explicit `count` and requires `count-1 == n`, checked safely before allocation.
At x=0, Riccati j values are zero and derivatives are [1,0,...]; Riccati y values
are [-1,-infinity,...] and derivatives [0,+infinity,...].

Native allocations remain inside Fortran. After success, both allocation states
and shapes are validated before either caller buffer is copied. Native errors
leave both caller buffers unchanged. Missing/wrong-sized allocations on native
success produce status 3, also preserving both buffers. Allocation failures
without a returned native status are not converted into recoverable errors.

## C and buffer contracts

| Group | Generated header | Reviewed native shapes |
| --- | --- | --- |
| Real spherical | [header](../include/scifort_generated_spherical_bessel_values.h) | [shapes](spherical_bessel_values_shapes.md) |
| Complex spherical | [header](../include/scifort_generated_complex_spherical_bessel_values.h) | [shapes](complex_spherical_bessel_values_shapes.md) |
| Riccati | [header](../include/scifort_generated_riccati_bessel.h) | [shapes](riccati_bessel_shapes.md) |

C uses interoperable integer order arrays, explicit lengths, double buffers and
integer status. Derivative flags are C int values 0 or 1; no Fortran logical
layout is exposed. Complex values use interleaved real/imaginary doubles with
physical Fortran shape `(2,count)`. Real buffers have one double per element.
All pointers must be valid and nonnull, including empty or rejected calls;
arrays must be contiguous and buffers disjoint. Callers own their storage.

```c
#include "scifort_generated_riccati_bessel.h"
double values[4], derivatives[4];
int status;
scifort_riccati_jn_f64(4, 3, 2.0, values, derivatives, &status);
```

Status 0 means a valid call, including numerical NaNs/infinities. Status 1 means
an invalid length, derivative flag, unsafe order, Riccati count/order mismatch,
or nonfinite Riccati argument. Output buffers are unchanged on call-level errors.
Native spherical bridges additionally reject mismatched assumed-shape arrays
before evaluation. Status 3 is reserved for a violated Riccati allocation/shape
contract after native success.

Python validates order types/ranges, flags, ranks and shapes before C. Supplied
`out=` arrays must have the exact output shape and dtype, and be writable,
aligned, contiguous, native-endian and disjoint from inputs and other outputs.
Automatic Riccati result allocation checks computed n+1 against the C integer
extent range before allocating; it never wraps a C integer addition.

## Validation

Independent generator fixtures test the affine dimension policy, malformed rules,
zero-based allocations, failure preservation and INT_MIN/INT_MAX rejection in
debug and optimized compiled C/Python clients. Existing string dimension policies
are retained and tested. Integration tests cover all 14 native/C entry points,
real scalar/bulk agreement, derivative flags, integer arrays, empty calls,
ordinary SciPy values, complex branches/turning regions, native endpoints,
Riccati lengths/lower bounds and supplied buffers. C11/C++11 clients verify
zero-point spherical identities, order-zero Riccati sin/cos identities and guards.
Three existing native regression programs run with their numerical assertions
unchanged: real spherical, complex spherical and Riccati-Bessel.

Local Windows validation used Equation gfortran/gcc/g++ 17.0.0 20260510
(experimental), Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5.
The full generator suite passed 166 tests. Both debug and optimized integration
runs passed six tests, including the three existing native regression programs.
Debug flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were
`-O3`. Both used `-std=f2018 -fimplicit-none -Werror=implicit-interface`.

The local integration harness rebuilt the nine relevant numerical source files,
two bridges and three adapters against cached unchanged dependency DLLs. The
focused Python metadata and runtime matched the final generated repository
bindings. Exact local CMD settings and commands:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
set SCIFORT_SPHERICAL_PYTHON=%CD%\build\spherical-work\python\_generated.py
set SCIFORT_SPHERICAL_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_spherical_values_c_api.py -v
set SCIFORT_SPHERICAL_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_spherical_values_c_api.py -v
set SCIFORT_SPHERICAL_PYTHON=
set SCIFORT_SPHERICAL_BASELINE=
```

Those cache paths describe this local run. Without the overrides, the same test
uses the normal complete binding-library build helper;
`SCIFORT_SPHERICAL_CHECKED=0` selects its optimized build. The reviewed pipeline
regenerated 1040 artifacts, checked with:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

A batch-scoped audit inspected both bridges, both numerical modules and three
adapters without source-inspection errors. The whole-project API inventory was
not regenerated. ASCII, Fortran line lengths, documentation links, the diff and
native executable-body equality were checked. The full `fpm test` driver and
Linux/macOS checks were not run: numerical algorithm bodies are unchanged, and
the shared generator change is covered by its full suite plus affected native/
C/Python integration paths.
