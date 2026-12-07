# Complex elementary and Spence C/Python interfaces

Sixteen interfaces expose existing native complex elementary functions and
real/complex Spence values through reviewed bridges, explicit-shape C adapters
and NumPy/ctypes classes. The numerical kernels and reusable generator are
unchanged.

| Python group | Single-point methods and corresponding `_array` methods | Interfaces |
| --- | --- | ---: |
| `complex_elementary_values` | `ndtr`, `log_ndtr`, `expm1`, `log1p`, `xlogy`, `xlog1py` | 12 |
| `complex_spence_values` | `spence` | 2 |
| `spence_values` | Real `spence` | 2 |

## Shapes and Python calls

Complex single-point methods take rank-one arrays of length one. Complex bulk
methods take rank-one arrays of any length, including zero. The two logarithm
product methods pair equally sized `x` and `y` arrays without broadcasting.
Real numeric inputs are promoted to complex128, so mixed real/complex calls
need no separate C entry points. Each call returns `ArrayResult` with a status
and named `value` output.

```python
import scifort

api = scifort.API("path/to/scifort.dll")
tail = api.complex_elementary_values.log_ndtr([-40 + 0.1j])
products = api.complex_elementary_values.xlogy_array([2., 2. + 3j], [1. + 2j, 4.])
complex_values = api.complex_spence_values.spence_array([1. - 1j, -2. + 0j])
real_value = api.spence_values.spence(0.5)
```

Complex results have the same rank-one shape as their inputs. Real Spence's
single-point method accepts a scalar and returns a scalar `value`; its bulk
method returns a float64 array. Real Spence requires finite nonnegative input
for a finite result. Negative and nonfinite real inputs give native NaN with
status zero. The existing scalar native APIs remain unchanged.

The native numerical modules have no assumed-shape dummy arrays requiring new
shape annotations. Every new bridge array documents its required shape,
dimension relationship, permitted empty extent and exact single-point length.
Generated explicit-shape declarations omit redundant shape comments, and
procedures inherit module imports and implicit typing rules.

- [Complex elementary bridge shapes](complex_elementary_values_shapes.md)
- [Complex Spence bridge shapes](complex_spence_values_shapes.md)
- [Real Spence bridge shapes](spence_values_shapes.md)

## Elementary definitions and branches

| Method | Native definition and convention |
| --- | --- |
| `ndtr(z)` | Analytic normal CDF, `erfc(-z/sqrt(2))/2`; the exact real axis uses the existing normal kernel |
| `log_ndtr(z)` | Native principal logarithm of the complex normal CDF, with stable scaled left-tail and near-one paths |
| `expm1(z)` | `exp(z)-1`, retaining the native stable Cartesian evaluation near zero |
| `log1p(z)` | Principal `log(1+z)`, retaining small increments and the cut from `-1` toward negative infinity |
| `xlogy(x,y)` | `x*log(y)`, with native zero-multiplier and NaN handling |
| `xlog1py(x,y)` | `x*log(1+y)`, using the native complex `log1p` path and zero-multiplier rules |

`log1p(complex(-2,+0.0))` has imaginary part `+pi`, and the negative-zero
side has imaginary part `-pi`. At `z=-1` the real component is negative
infinity and the imaginary component retains its input zero. Finite supported
real-axis inputs to the four unary elementary methods retain imaginary signed
zero. Use `complex(real_part,-0.0)` explicitly when choosing the lower side.

For the two logarithm products, NaN in either input takes precedence and gives
complex NaN, including a zero multiplier paired with a NaN logarithm input.
Otherwise a zero multiplier gives exactly complex zero, including logarithm
inputs zero, negative one or infinity. Nonzero multipliers retain native
complex logarithm and multiplication behavior at singular/nonfinite inputs;
the wrappers do not normalize the resulting components.

The normal CDF logarithm can remain finite when the CDF underflows, for example
at `-40+0.1j`, and can retain tiny values when the CDF rounds to one, as at
`10+0.1j`. The wrappers call the existing stable kernels directly. Complex CDF
values are analytic values and need not lie between zero and one.

Selected native nonfinite rules are preserved:

| Input | Native result |
| --- | --- |
| `ndtr(+/-infinity + i*y)`, finite `y` | One or zero respectively, imaginary part zero |
| `ndtr(0 + i*infinity)` | `(1/2, +infinity)` |
| `log_ndtr(+infinity + i*y)`, finite `y` | Negative zero in both components |
| `log_ndtr(-infinity + i*y)`, finite `y` | `(-infinity, NaN)` |
| `log_ndtr` with nonfinite imaginary component | Complex NaN |
| `expm1(-infinity + i*y)`, finite nonzero `y` | `-1+0j` |
| `expm1` with nonfinite imaginary component | Complex NaN |
| `log1p(0 + i*infinity)` | `(+infinity, pi/2)` |

NaN components take precedence in the unary functions. Other nonfinite
directions, overflow signs, underflow and accuracy limits retain native
behavior. There are no additional ABI real-range bounds in this batch.

## Spence and the dilogarithm convention

Spence evaluates `Li_2(1-z)`, rather than `Li_2(z)`. Real values include
`spence(0)=pi*pi/6`, `spence(1)=0` and `spence(2)=-pi*pi/12`.
The complex overload extends the existing real implementation with its native
principal branch and a negative-real-axis cut:

- At finite negative real `x`, positive imaginary zero selects the upper cut
  limit, with imaginary part `-pi*log(1-x)`; negative zero selects its conjugate.
- At nonnegative exact-real input, the complex overload dispatches to the real
  kernel and sets imaginary zero positive for `x<=1`, negative for `x>1`,
  independently of the input imaginary-zero sign.
- Nonfinite complex components give complex NaN. Large finite inputs retain
  the native scaled reciprocal and logarithmic paths; the focused checks
  include the finite complex input `1e300+1e300j`.

The batch adds public Spence transport, without exposing private dilogarithm
helpers or changing any coefficients, series or numerical stopping rules.

## ABI memory and status contracts

C symbols use `scifort_complex_METHOD_f64` and
`scifort_complex_METHOD_array_f64` for complex operations. Real Spence uses
`scifort_spence_f64` and `scifort_spence_array_f64`.
Complex arrays use interleaved doubles, real first, equivalent to physical
Fortran shape `(2,one)` or `(2,count)`. Single-point complex extents must equal
one, and bulk extents may be zero. No compiler complex layout, allocatable
result or assumed-shape descriptor crosses the C boundary.

Status zero means valid transport, including native numerical NaNs/infinities.
Status one means an invalid extent or bridge shape. Negative C extents are
rejected before bridge execution. Complex outputs are staged and published
only on status zero, preserving caller-owned buffers on shape errors.
C callers supply contiguous, nonoverlapping buffers and valid non-null array
and scalar-output pointers, including empty bulk calls.

Python `out={"value": buffer}` accepts writable native-endian complex128 arrays
of the exact output shape for complex methods, and float64 for real Spence.
Input/output overlap, incorrect shape/dtype and read-only outputs are rejected.
A successful call returns the same caller-owned buffer object.

## Validation and reference differences

Nine focused tests pass in checked and optimized builds. They cover all 16
native/C entry points, C11/C++11 clients, scalar/bulk agreement, ordinary and
tiny values, far tails, branch cuts, signed zero, NaN/infinity behavior,
zero-multiplier priority, mathematical identities, derivatives, empty calls,
invalid dimensions and caller-owned buffers. Three existing native regressions
retain their assertions: complex elementary, complex Spence and real zeta/Spence.
A test-only module selects the existing umbrella overloads verbatim so the
regressions do not require unrelated umbrella modules to be rebuilt.

Installed SciPy 1.15.3 differs from the high-precision defining value of
`log_ndtr(30-30j)` by about `3.8e-12` relatively. The test uses an independent
mpmath 1.3.0 reference, evaluated at 90 decimal digits for exact input `30-30i`:

```python
import mpmath as mp
mp.mp.dps = 90
z = mp.mpc(30, -30)
reference = mp.log(mp.erfc(-z / mp.sqrt(2)) / 2)
```

The rounded reference is
`0.0061956829373940715 - 0.0070346816811749734j`. The tested native result
differs by about `2.3e-13` relatively in the checked build. This preserves the
native kernel while avoiding use of the less accurate installed SciPy value
as the oracle. The runtime tests store the reference and do not require mpmath.

Compiler: Equation gfortran/gcc/g++ 17.0.0 20261129 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Checked flags:
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags: `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Exact local CMD commands:

```bat
set SCIFORT_ELEMENTARY_SPENCE_PYTHON=%CD%\build\elementary-spence-work\python\_generated.py
set SCIFORT_ELEMENTARY_SPENCE_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_elementary_spence_c_api.py -v
set SCIFORT_ELEMENTARY_SPENCE_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_elementary_spence_c_api.py -v
set SCIFORT_ELEMENTARY_SPENCE_PYTHON=
set SCIFORT_ELEMENTARY_SPENCE_BASELINE=
```

The focused builds recompile Faddeeva, complex elementary, Spence, the new
bridges/adapters and clients with the compiler above. Unchanged dependencies,
including normal and the real zeta regression dependency, use cached DLLs built
with gfortran 17.0.0 20260510. Without overrides the harness uses the normal
binding-library build helper and repository-generated Python classes. Local
policy files and scripts under `build/` are work products; maintained manifests
and the focused test harness are checked in.

The numerical sources and reusable generator implementation are unchanged, so
the bounded integration uses focused tests. Full `fpm test` and the unchanged
generator unit suite are not rerun. Linux/macOS checks are not performed.
The final generated-artifact check covers 1164 pipeline artifacts:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The scoped audit finds 16 configured bridge interfaces and all seven native
exports reachable from C, with no remaining candidates, unresolved exports or
source-inspection errors. Source ASCII, Fortran column limits, local links,
notices and the final diff are checked. The historical whole-project API
inventory is not refreshed.
