# Airy and Bessel zero interfaces

Fourteen generated entry points expose existing native zero routines through
explicit-shape C buffers and NumPy arrays. Numerical algorithms are unchanged.
Native allocation happens inside Fortran; adapters validate all results before
copying them into caller-owned buffers.

| Python group | Methods | Outputs |
| --- | --- | --- |
| `api.airy_zeros` | `ai_zeros(nt)`, `bi_zeros(nt)` | Function roots, derivative roots and two companion arrays |
| `api.bessel_zeros` | `jn_zeros(n,nt)`, `jnp_zeros(n,nt)`, `yn_zeros(n,nt)`, `ynp_zeros(n,nt)` | Positive roots |
| `api.bessel_zeros` | `jnyn_zeros(n,nt)` | Four positive-root families |
| `api.bessel_zeros` | `jnjnp_zeros(nt)` | Merged J/J-prime roots, orders, serials and kind tags |
| `api.bessel_zeros` | `y0_zeros(nt)`, `y1_zeros(nt)`, `y1p_zeros(nt)` | Real roots and companions |
| `api.complex_bessel_zeros` | `y0_zeros(nt)`, `y1_zeros(nt)`, `y1p_zeros(nt)` | Upper-half-plane complex roots and companions |

All methods return `ArrayResult(status, outputs)`. Python derives each array
length from the integer `nt`; there is no extra dimension argument or size query.
Optional `out=` maps output names to exactly sized, writable, aligned,
native-endian NumPy arrays. Buffers must be contiguous and disjoint. Real
outputs use float64, complex outputs complex128 and merged-root metadata C-int
arrays (int32 on supported Windows/Linux platforms).

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
result = api.airy_zeros.ai_zeros(5)
assert result.status == 0
roots = result.outputs["a"]
derivative_roots = result.outputs["ap"]

result = api.bessel_zeros.jn_zeros(2, 5)
assert result.status == 0
roots = result.outputs["zeros"]

result = api.complex_bessel_zeros.y0_zeros(3)
assert result.status == 0
complex_roots = result.outputs["zeros"]
```

## Native conventions

Ai/Bi root arrays are negative and ordered from the root closest to zero toward
more negative roots. `a`/`b` are function roots and `ap`/`bp` derivative roots.
`ai`/`bi` are function values at derivative roots; `aip`/`bip` are derivative
values at function roots.

Real ordered Bessel routines use the absolute value of an integer order.
`jn_zeros`, `jnp_zeros`, `yn_zeros` and `ynp_zeros` return strictly positive
roots. The merged `jnjnp_zeros` convention includes J0-prime's zero at zero.
Its outputs are `zeros`, `orders`, `serials`, `kinds`; serials are one-based
except for that zero, which uses zero. A kind tag of zero selects J, one J-prime.

`y0_zeros` returns actual derivatives Y0-prime = -Y1 as `derivatives`.
SciPy's companion array contains Y1, so its sign is opposite. This is an
intentional native compatibility difference preserved for both real and complex
interfaces. `y1_zeros` returns actual Y1-prime as `derivatives`; `y1p_zeros`
returns Y1 at derivative roots as `values`. Complex roots retain native ordering,
including the first positive-real-part exceptional Y1-prime root.

## Exact-size C contract

Headers are generated separately for
[Airy](../include/scifort_generated_airy_zeros.h),
[real Bessel](../include/scifort_generated_bessel_zeros.h) and
[complex Bessel](../include/scifort_generated_complex_bessel_zeros.h).
For example:

```c
double roots[5];
int status;
scifort_jn_zeros_f64(5, 2, 5, roots, &status);
/* nz=5 is the buffer extent, n=2 the order, nt=5 the requested count. */
```

C supplies a separate `nz` buffer extent, which must equal `nt`. Both are C
`int`. A mismatch is rejected before native allocation or numerical work.
All buffers and the status pointer must be valid and nonnull, even when a call
will be rejected. Arrays must not overlap. Exact-sized buffers are required;
this interface does not return a used-length prefix in a spare-capacity buffer.

Complex buffers contain double pairs in physical Fortran shape `(2,nz)`:
real(root1), imaginary(root1), real(root2), imaginary(root2), and so on.
Python handles this packing and returns complex128 arrays. Fortran allocatables
and descriptors never cross the C boundary, and no C-side free operation is
needed. The caller owns its buffers throughout.

| Status | Meaning and result-buffer behavior |
| ---: | --- |
| 0 | Success; all selected arrays have been copied |
| 1 | Invalid count/order constraint or extent mismatch; arrays unchanged |
| 2 | Native numerical failure; partial native allocations are discarded and caller arrays unchanged |
| 3 | Native success violated allocation/shape contract; arrays unchanged |

Every selected allocation and shape is checked before any selected result array
is copied. Native runtime allocation errors without a returned status are not
converted to status 3. Python validates shapes, integer ranges and supplied
buffers before calling C; validation errors raise exceptions. For a returned
nonzero status, user-supplied buffers retain their contents; automatically
allocated Python outputs retain their initial NaNs or integer zeros.

## Counts and limits

Counts must be positive. Merged J/J-prime results are limited to 1200 and complex
Y families to 1000, following native limits. Other real Bessel count arguments
are limited to 268433000 by this ABI, a conservative guard against overflow in
the native default-integer scan budget for any C-int order. Airy counts are
limited to 2147483646 to avoid terminal DO-counter overflow. These are arithmetic
limits, not promises that allocations or computations of those sizes are
practical. Native Fortran numerical routines retain their existing interfaces.

Reviewed native contracts are generated for
[Airy](airy_zeros_shapes.md), [real Bessel](bessel_zeros_shapes.md) and
[complex Bessel](complex_bessel_zeros_shapes.md).

## Local validation

Validated on Windows with Equation gfortran/gcc/g++ 17.0.0 20260510
(experimental), Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5.
The generator suite passed 165 tests. After the final metadata update, the
two allocatable-output tests passed again. Each debug and optimized integration
run passed six tests, including all 14 native/C comparisons, C11 and C++11
clients, SciPy comparisons, buffer validation and four existing native regression
programs. Debug flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized
flags were `-O3`. Both used
`-std=f2018 -fimplicit-none -Werror=implicit-interface`.

Generator commands run from the repository root:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_allocatable_outputs.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The local integration runs rebuilt the nine affected numerical source files and
three adapters against cached unchanged dependency DLLs. A focused Python policy
generated the three new groups; the test verifies their metadata agrees with
the checked-in bindings. The exact local CMD settings and commands were:

```bat
set SCIFORT_ZEROS_PYTHON=%CD%\build\zeros-work\python\_generated.py
set SCIFORT_ZEROS_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_special_zeros_c_api.py -v
set SCIFORT_ZEROS_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_special_zeros_c_api.py -v
set SCIFORT_ZEROS_PYTHON=
set SCIFORT_ZEROS_BASELINE=
```

Those cache paths describe this local run. Without these environment overrides,
the same test builds the current complete binding library through the normal
build helper; `SCIFORT_ZEROS_CHECKED=0` selects its optimized build.

A focused source audit inspected both native modules and all three adapters
without source errors. The historical whole-project inventory was not refreshed.
The full `fpm test` driver and Linux/macOS checks were not run: native numerical
changes were limited to documentation, and executable changes were covered by
the generator suite and affected integration paths.
