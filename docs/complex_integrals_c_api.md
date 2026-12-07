# Complex error, Fresnel and integral C/Python interfaces

Twenty-eight interfaces expose 14 existing native operations through reviewed
bridges, generated explicit-shape C adapters and NumPy/ctypes classes. Native
numerical algorithms and the reusable generator implementation are unchanged.

| Python group | Single-point methods and matching `_array` methods | Interfaces |
| --- | --- | ---: |
| `complex_error_values` | `wofz`, `erf`, `erfc`, `erfcx`, `erfi`, `dawsn`, `fresnel`, `modfresnelp`, `modfresnelm`, `voigt_profile` | 20 |
| `complex_exponential_values` | `exp1`, `expi` | 4 |
| `complex_sine_values` | `sici`, `shichi` | 4 |

The generated C names are `scifort_complex_METHOD_f64` and
`scifort_complex_METHOD_array_f64`, including the real-input modified Fresnel
and Voigt methods. The suffix describes the binary64 components.

## Arguments, results and shapes

Complex single-point inputs are one-dimensional arrays of length one. Results
are `ArrayResult` objects with status and named output arrays:

```python
import scifort

api = scifort.API("path/to/scifort.dll")
single = api.complex_error_values.wofz([0.5 + 0.25j])
paired = api.complex_exponential_values.exp1_array([0.5 + 0.25j, -1 + 0.5j])
pair = api.complex_sine_values.sici([1 + 0.5j])
si, ci = pair.outputs["si"], pair.outputs["ci"]
```

`wofz`, error functions, Dawson and exponential integrals return `value`.
The paired-output methods use these keys and ordering:

| Method | Inputs | Outputs |
| --- | --- | --- |
| `fresnel` | Complex `z` | `s`, `c` (Fresnel sine, cosine) |
| `modfresnelp` | Real `x` | `fp`, `kp` (positive-phase tail, scaled tail) |
| `modfresnelm` | Real `x` | `fm`, `km` (negative-phase tail, scaled tail) |
| `sici` | Complex `z` | `si`, `ci` |
| `shichi` | Complex `z` | `shi`, `chi` |
| `voigt_profile` | Real `x`, `sigma`, `gamma` | Real `value` |

The modified Fresnel single-point methods accept scalar real `x` and return
length-one complex arrays. Their advanced `one` keyword defaults to one and
must equal one. The Voigt single-point method takes three real scalars and
returns a scalar value. Its `_array` method pairs all three arrays, including
the widths. All bulk inputs must be equally sized rank-one arrays; empty
inputs are valid, and these methods do not broadcast parameters.

For example, `api.complex_error_values.modfresnelp(1.0)` returns the positive
modified Fresnel pair, while
`api.complex_error_values.voigt_profile_array([0., 1.], [1., 1.], [.5, .5])`
evaluates two profiles. Complex input accepts real numeric arrays and converts
them to complex128; use explicit complex values to retain signed imaginary zero.

The three underlying native modules use scalar arguments, with elemental
procedures where applicable; they have no assumed-shape dummy arrays requiring
new shape annotations. Every new bridge array documents its shape and extent
relationship, including exact single-point size and permitted empty bulk calls.
Generated explicit-shape declarations omit redundant shape comments.

- [Error/Fresnel bridge shapes](complex_error_values_shapes.md)
- [Exponential-integral bridge shapes](complex_exponential_values_shapes.md)
- [Sine-integral bridge shapes](complex_sine_values_shapes.md)

## Numerical conventions

`wofz(z)=exp(-z*z)*erfc(-i*z)`,
`erfcx(z)=exp(z*z)*erfc(z)` and `erfi(z)=-i*erf(i*z)` retain the native scaled
evaluation paths. The wrappers do not replace them with cancellation-prone
formulas. Complex Fresnel values retain the native entire-function convention.

The integral wrappers preserve existing branch choices, including exact-axis
behavior that can differ from a one-sided off-axis limit:

| Case | Native behavior retained at the ABI |
| --- | --- |
| `exp1(-a + 0j)`, `a>0` | Imaginary part `-pi` |
| `exp1(complex(-a,-0.0))`, `a>0` | Imaginary part `+pi` |
| `expi(-a +/- 0j)`, `a>0` | Real principal value; imaginary part negative zero |
| `exp1(0j)` | Positive-infinite real part, zero imaginary part |
| `expi(0j)` | Negative-infinite real part, negative-zero imaginary part |
| `sici`/`shichi` at negative finite real `z`, either sign of imaginary zero | `ci`/`chi` imaginary part `+pi` |
| `sici(0j)`/`shichi(0j)` | Sine component zero; cosine component `(-infinity, NaN)` |
| `sici(+infinity + 0j)` | `si=pi/2`, `ci=0` |
| `sici(-infinity + 0j)` | `si=-pi/2`, `ci=i*pi` |
| `shichi(+/-infinity + 0j)` | Signed-infinite `shi`, positive-infinite `chi`, imaginary parts zero |

Complex E1/Ei reject nonfinite components with complex NaN, including exact-axis
infinities. Complex sine/hyperbolic integrals retain the special exact-real-axis
infinity rules above; nonfinite off-axis points give complex NaNs.
NaN input components propagate native numerical NaNs. Faddeeva has dedicated
infinity limits, including zero on the positive imaginary axis at infinity.

Modified Fresnel F is the integral of `exp(+/-i*t*t)` from real `x` to positive
infinity; K is the native scaled companion. Negative-phase values are the
conjugates of positive-phase values. The negative-lower-limit F branch follows
the mathematical integral definition, including
`Fp(-x)+Fp(x)=sqrt(pi/2)*(1+i)`; installed SciPy 1.15.3 differs there. The
existing compensated large-phase calculation is retained and checked against
the stored high-precision native regression. Nonfinite `x`, or finite
`abs(x)>sqrt(huge(binary64))`, gives complex NaNs.

Voigt retains the native signed-width convention, including negative `sigma`
and `gamma`. For `sigma=0` it reduces to the native Cauchy formula; both widths
zero give positive infinity at the origin and zero elsewhere. NaN parameters
give NaN. Native overflow, underflow, large-argument accuracy limits and
endpoint behavior are unchanged; status zero does not imply a finite result.

## Memory and status contracts

Status zero means valid transport, including mathematical NaNs/infinities.
Status one means an invalid extent or bridge shape. Single-point complex
transport requires exactly one element; the C negative-extent checks run
before bridge execution. Complex output arrays are staged and published only
on status zero, so invalid calls preserve caller-owned complex buffers.

C complex arrays are interleaved double pairs, real component first, equivalent
to Fortran physical shape `(2,count)` or `(2,one)`. No compiler complex layout,
descriptor or allocation is exposed. C callers supply contiguous,
nonoverlapping buffers and valid non-null pointers, including empty arrays and
scalar status outputs. Python accepts writable native-endian complex128 output
arrays of the exact shape; Voigt outputs use float64. Output/input overlap,
overlapping outputs, wrong dtypes/shapes and read-only buffers are rejected.

## Validation

The eight focused integration tests cover all 28 native/C paths, C11/C++11
clients, reference values, scalar/bulk agreement, defining identities,
finite-difference derivatives, branch cuts, signed zero, nonfinite endpoints,
empty calls, invalid dimensions and caller-owned buffers. Six existing native
regressions retain their original assertions: complex error, complex Fresnel,
complex exponential integrals, complex sine integrals, Faddeeva and modified
Fresnel. A test-only overload module recreates the required umbrella imports
so unrelated modules need not be rebuilt.

Compiler: Equation gfortran/gcc/g++ 17.0.0 20261129 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Checked flags:
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags: `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Exact local CMD commands:

```bat
set SCIFORT_COMPLEX_INTEGRALS_PYTHON=%CD%\build\complex-integrals-work\python\_generated.py
set SCIFORT_COMPLEX_INTEGRALS_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_complex_integrals_c_api.py -v
set SCIFORT_COMPLEX_INTEGRALS_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_complex_integrals_c_api.py -v
set SCIFORT_COMPLEX_INTEGRALS_PYTHON=
set SCIFORT_COMPLEX_INTEGRALS_BASELINE=
```

The local focused builds compile all three tested complex modules, their real
exponential-integral dependency, bridges, adapters and clients with the compiler
above. Unchanged dependencies use cached DLLs built with gfortran 17.0.0
20260510. Without overrides, the harness uses the normal binding-library build
helper and repository-generated Python bindings. The focused policy and scripts
under `build/` are local work products; the checked-in manifests and test harness
are the maintained configuration.

Native source files and generator implementation are unchanged; the bounded
integration checks cover the affected paths. Full `fpm test` and the unchanged
generator unit suite are not rerun. Linux/macOS checks are not performed.

Generated artifacts are checked with:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The consistency check covers 1140 pipeline artifacts. The scoped audit finds
28 configured interfaces and all 14 native operations reachable from C, with
zero remaining candidates, unresolved exports or source-inspection errors.
Source ASCII, Fortran line lengths, local documentation links and the final
diff are checked. The historical whole-project API inventory is not refreshed.
