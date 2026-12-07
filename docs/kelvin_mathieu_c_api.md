# Kelvin and Mathieu C and Python interfaces

This batch exposes 45 existing native operations through explicit-shape Fortran
adapters, C headers and NumPy/ctypes classes. Numerical bodies and the reusable
generator implementation are unchanged.

| Python group | Methods | Interfaces |
| --- | --- | ---: |
| `kelvin_values` | Scalar and `_array` forms of `ber`, `bei`, `ker`, `kei`, `berp`, `beip`, `kerp`, `keip` | 16 |
| `kelvin_values` | `kelvin`, `kelvin_array`: combined complex values and derivatives | 2 |
| `kelvin_values` | Eight individual `*_zeros` routines and `kelvin_zeros` | 9 |
| `mathieu_values` | Scalar and `_array` forms of `mathieu_a`, `mathieu_b` | 4 |
| `mathieu_values` | Scalar and `_array` forms of `mathieu_cem`, `mathieu_sem`, `mathieu_modcem1`, `mathieu_modcem2`, `mathieu_modsem1`, `mathieu_modsem2` | 12 |
| `mathieu_values` | `mathieu_even_coef`, `mathieu_odd_coef` | 2 |

## Kelvin values and zeros

Individual value methods return an `ArrayResult` containing `value`. Bulk
methods accept a real vector `x` and return a vector of the same length.
Scalar results are scalar NumPy arrays. Empty bulk inputs are valid.

Combined methods return four complex arrays: `be = ber+i*bei`,
`ke = ker+i*kei`, `bep = ber'+i*bei'`, and `kep = ker'+i*kei'`.
The scalar combined call returns length-one arrays; its `one` output extent
defaults to one and must equal one. The bulk combined call returns arrays of
shape `(count,)`, where `count = len(x)`.

K-family values require nonnegative arguments. Negative arguments produce
native K-family NaNs, while B-family values retain their even/odd parity.
At zero, `ber=1`, `bei=0`, `ker=+infinity`, `kei=-pi/4`, and
`kerp=-infinity`. Nonfinite numerical input behavior is inherited from the
native routines; call status zero can therefore accompany NaNs or infinities.

All zero methods accept `nt` in `1..200`. They return the first `nt`
**strictly positive** roots, in increasing order, excluding any zero at the
origin. An individual method returns `zeros` with shape `(nt,)`.
The combined method returns `berz`, `beiz`, `kerz`, `keiz`, `berpz`, `beipz`,
`kerpz`, and `keipz`, each with shape `(nt,)`, in that order.

The C ABI supplies an explicit `count` in addition to `nt` and requires exact
equality before native execution. Python derives `count` from `nt`.
Native allocations remain within Fortran. All selected allocations must be
present, correctly sized and successful before any zero buffer is published.
This includes all eight arrays of `kelvin_zeros`; a failure preserves all eight
caller buffers even if the native procedure produced partial results.

## Mathieu values and coordinates

`mathieu_a(m,q)` and `mathieu_b(m,q)` return characteristic values.
The even family requires `m >= 0`; the odd family requires `m >= 1`.
Negative `q` transformations and native invalid-parameter NaNs are retained.

The angular and modified/radial methods return `value` and `derivative`:

| Methods | Input coordinate | Returned derivative |
| --- | --- | --- |
| `mathieu_cem`, `mathieu_sem` | Angular `x` in **degrees** | With respect to the **radian** angle |
| `mathieu_modcem1`, `mathieu_modcem2`, `mathieu_modsem1`, `mathieu_modsem2` | Native radial `x` in radians | With respect to `x` |

The radial methods require positive `q`; zero or negative `q` returns native
NaNs. Scalar methods accept integer `m` and real `q`/`x`. Bulk methods require
equally sized integer order and real parameter/coordinate arrays and return
vectors of the same length. Inputs are paired, without broadcasting.

This ABI bounds integer orders to `-1073741823..1073741823` and finite
parameters to `abs(q) <= 13456`. These are transport guards; they do not promise
numerical support for every order within those bounds. The native eigensolver
uses at most 256 Fourier terms and may report failure or return NaN for
unsupported combinations.

The parameter bound follows the native sizing condition
`ceiling(2*sqrt(abs(q)))+24 <= 256`. It rejects larger finite inputs before
the native real-to-integer sizing conversion. Nonfinite `q` is passed to native
validation, which returns numerical NaNs or an invalid coefficient status.
Bulk bridges validate the entire input batch before evaluating elements, so
an unsafe order/parameter does not partially overwrite output buffers.

## Fourier coefficient capacity and indexing

`mathieu_even_coef` and `mathieu_odd_coef` require nonnegative finite `q`.
Their results contain a real `coeff` buffer and scalar integer `n_coeff`.
Python exposes keyword `capacity`, defaulting to 256. C passes it explicitly.

On success, `coeff[:int(n_coeff)]` is the complete native coefficient sequence.
Remaining buffer capacity is zero-filled. The native result length is

```text
k = max(32, m/2 + 25, ceiling(2*sqrt(q)) + 24)
```

where `m/2` means integer division for nonnegative orders. A successful native
solve requires `k <= 256`. These shapes and their dimension definitions are
also documented beside the native public and private coefficient arguments.
Native lower bounds are one; Python index zero contains the first harmonic.

| Family and order parity | Harmonic for coefficient index `j`, starting at zero |
| --- | --- |
| Even coefficients, even `m` | `cos(2*j*theta)` |
| Even coefficients, odd `m` | `cos((2*j+1)*theta)` |
| Odd coefficients, odd `m` | `sin((2*j+1)*theta)` |
| Odd coefficients, even `m` | `sin((2*j+2)*theta)` |

For even-order cosine series, normalization is
`2*coeff[0]**2 + sum(coeff[1:]**2) = 1`; other parity classes have unit sum
of squared coefficients. Coefficients follow the native sign convention.

An undersized buffer returns status three, preserves `coeff`, and reports the
required length in `n_coeff`. `capacity=0` is a valid sizing query with that
status. A native failure preserves `coeff` and sets `n_coeff=0`. C-level invalid
extent/order guards return before the bridge, so `n_coeff` need not be changed
in those cases; consume it only according to the returned status.

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
zeros = api.kelvin_values.kelvin_zeros(3)
assert zeros.status == 0

result = api.mathieu_values.mathieu_even_coef(2, 1.0)
assert result.status == 0
coeff = result.outputs["coeff"][:int(result.outputs["n_coeff"])]

out = np.empty(len(coeff))
same = api.mathieu_values.mathieu_even_coef(
    2, 1.0, capacity=len(out), out={"coeff": out})
assert same.status == 0 and same.outputs["coeff"] is out
```

The integration tests exercise the same calls, output ownership and exact-size
buffers against the local compiled interfaces.

## Layout, memory and status

Arrays use contiguous column-major caller-owned storage. Complex elements are
binary64 real/imaginary pairs, represented physically as `(2,count)` or
`(2,one)` in Fortran. No Fortran descriptors or allocation ownership cross C.
All C pointers must be valid and non-null, including for empty arrays.
Output buffers must be disjoint from inputs and other outputs.

Python converts inputs as needed and validates exact output shapes,
binary64/complex128 or C-int dtype, native byte order, alignment, writeability,
contiguity and aliasing. All methods return an `ArrayResult` with `status`.

- `0`: valid call; native numerical NaN/infinity results remain possible.
- `1`: invalid native request, extent, unsafe order/parameter, or bridge shape.
- `2`: native root-search or Mathieu numerical failure.
- `3`: incorrect native zero allocation shape, or insufficient coefficient
  capacity. The latter reports the required coefficient length.

Complex results and staged zero results are published only on success.
Coefficient storage is filled only after successful native computation and
capacity validation.

## Sources and generated contracts

- [Native Kelvin implementation](../src/special/kelvin.f90)
- [Native Mathieu implementation](../src/special/mathieu.f90)
- [Kelvin bridge](../src/c_api/kelvin_values_bridge.f90)
- [Mathieu bridge](../src/c_api/mathieu_values_bridge.f90)
- [Kelvin shape contracts](kelvin_values_shapes.md)
- [Mathieu shape contracts](mathieu_values_shapes.md)
- [Kelvin C header](../include/scifort_generated_kelvin_values.h)
- [Mathieu C header](../include/scifort_generated_mathieu_values.h)

The native Kelvin root arrays, private empty-output helper, public Mathieu
coefficient arrays and private eigensolver coefficient output now document
their allocation shapes. Their declarations and executable statements are
unchanged after stripping comments.

## Validation

Six integration tests pass in checked and optimized builds. They cover all 45
native/C paths, C11/C++11 clients, every Kelvin component and zero family,
scaled root residuals, Mathieu characteristic/angular/radial values and
coordinate derivatives, Fourier coefficient references, normalization and
reconstruction, variable used lengths, exact/oversized/undersized buffers,
capacity queries, empty inputs, nonfinite inputs and rejected integer sizing.
The existing Kelvin, angular Mathieu and radial Mathieu regression programs
run with their assertions unchanged.

References use installed SciPy 1.15.3. At Kelvin `x=10`, SciPy's installed
values differ from independent 70-digit DLMF Bessel-identity values by up to
about `9.3e-10` relatively, so that point uses a `2e-9` SciPy-comparison
tolerance. Separate committed high-precision references retain checks against
the mathematical values. mpmath 1.3.0 was used locally for the 70-digit check;
it is not a new runtime/test dependency.

Local Windows compiler: Equation gfortran/gcc/g++ 17.0.0 20260510 (experimental),
Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3, fparser 0.2.5. Debug flags:
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags: `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.

Exact local CMD integration commands:

```bat
set SCIFORT_KELVIN_MATHIEU_PYTHON=%CD%\build\kelvin-mathieu-work\python\_generated.py
set SCIFORT_KELVIN_MATHIEU_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_kelvin_mathieu_c_api.py -v
set SCIFORT_KELVIN_MATHIEU_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_kelvin_mathieu_c_api.py -v
set SCIFORT_KELVIN_MATHIEU_PYTHON=
set SCIFORT_KELVIN_MATHIEU_BASELINE=
```

These paths describe the local run. The focused harness compiles both native
modules, their Bessel dependency, both bridges and both adapters against
unchanged cached linalg and other dependencies. Without the overrides, it uses
the normal binding-library build helper. Focused Python metadata and runtime
match the generated repository bindings. Final consistency checks cover 1088
artifacts:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The numerical bodies and generator implementation are unchanged, so full
`fpm test` and the unchanged generator unit suite were not rerun. Linux/macOS
checks were not performed. A scoped source/ABI audit, ASCII, Fortran columns,
local documentation links, notices and the final diff are checked. The
historical whole-project inventory is not refreshed.

The final scoped audit reports 45 configured interfaces and zero source-
inspection errors. Its seven unresolved exports are native status/count
constants, rather than missing procedure inspections.
