# Bessel integrals, complex zeros and number-sequence interfaces

Sixteen C/Python interfaces expose existing native routines through checked
bridges and generated explicit-shape adapters. The numerical implementations
and reusable generator are unchanged.

| Python group | Methods | Interfaces |
| --- | --- | ---: |
| `bessel_integrals` | Scalar and `_array` forms of `itj0y0`, `it2j0y0`, `iti0k0`, `it2i0k0` | 8 |
| `complex_zeros` | `erf_zeros`, `fresnels_zeros`, `fresnelc_zeros`, `fresnel_zeros` | 4 |
| `integer_sequences` | `bernoulli`, `euler`, scalar and `_array` forms of `stirling2` | 4 |

## Bessel integral pairs

Each method accepts real `x` and returns an `ArrayResult` containing the two
named outputs below. Scalar results are scalar NumPy arrays. `_array` calls
accept a one-dimensional binary64 input and return equally sized arrays;
empty inputs are valid. No broadcasting is performed.

| Method | First output | Second output |
| --- | --- | --- |
| `itj0y0` | `ij0 = integral_0^x J0(t) dt` | `iy0 = integral_0^x Y0(t) dt` |
| `it2j0y0` | `ij0 = integral_0^x (1-J0(t))/t dt` | `iy0 = integral_x^infinity Y0(t)/t dt` |
| `iti0k0` | `ii0 = integral_0^x I0(t) dt` | `ik0 = integral_0^x K0(t) dt` |
| `it2i0k0` | `ii0 = integral_0^x (I0(t)-1)/t dt` | `ik0 = integral_x^infinity K0(t)/t dt` |

For negative finite `x`, the ordinary J/I integrals are odd, the related
`it2...` J/I integrals are even, and Y/K outputs are NaN. At zero, both ordinary
integrals vanish; `it2j0y0` returns `(0,-infinity)` and `it2i0k0` returns
`(0,+infinity)`. At positive infinity the pairs are respectively `(1,0)`,
`(+infinity,0)`, `(+infinity,pi/2)` and `(+infinity,0)`.
Negative-infinity behavior follows the same native parity/domain conventions.
NaN inputs propagate to both outputs. These numerical NaNs/infinities retain
valid-call status zero. Existing series, quadrature and asymptotic limits,
including possible overflow at large finite modified-Bessel arguments, remain.

## First-quadrant complex zeros

`erf_zeros(nt)` returns `zeros`, excluding the zero at the origin.
`fresnels_zeros(nt)` and `fresnelc_zeros(nt)` return the nonzero first-quadrant
zeros of Fresnel S and C, respectively. `fresnel_zeros(nt)` returns both arrays
as `zeros_sine` and `zeros_cosine`, in that order. Each successful array has
shape `(nt,)`, with positive real/imaginary components and increasing magnitude.
Counts must lie in `1..32766` at the ABI. This upper bound protects native
integer arithmetic; it is not an accuracy or convergence guarantee.

Python returns complex128 arrays. C uses interleaved binary64 components:
element `j` occupies doubles `2*j` (real) and `2*j+1` (imaginary), with a
Fortran adapter declaration `real(c_double) :: zeros(2,count)`.
No compiler-dependent complex representation or descriptor crosses the ABI.

The C `count` must equal `nt`; Python derives it automatically. Native
allocations stay inside Fortran. Every allocated output is validated before
any array is copied. A native numerical failure preserves the caller's output
buffers even if the native arrays contain partial results. For the combined
Fresnel call this guarantee covers **both** outputs together.

## Bernoulli, Euler and Stirling numbers

These methods return number sequences, not probability distributions.
`api.integer_sequences.bernoulli(n)` and `euler(n)` return `values` with
shape `(n+1,)`, representing native indices `0..n`. Native Fortran arrays
retain their lower bound of zero; Python element zero and the first C element
both represent native index zero. The ABI accepts `n` in `0..32766`.
C supplies `count == n+1`; Python computes the length before allocation.

Bernoulli numbers use `B_0=1`, `B_1=-1/2`, and zero odd terms above index one.
Euler/secant numbers use `E_0=1`, `E_2=-1`, `E_4=5`, and zero odd terms.
Outputs are binary64 approximations, even when the mathematical sequence is
integer-valued. Native overflow produces signed infinity with status zero;
the native high-order Euler path and its existing accuracy limits are retained.

`stirling2(n,k)` returns scalar `value`; `stirling2_array(n,k)` pairs equally
sized integer vectors and returns `value` with the same shape. Empty integer
vectors are valid; use `np.empty(0,dtype=np.intc)` since bare empty lists infer
a floating dtype. Inputs must contain integers, not floats or booleans.
Native conventions include `S(0,0)=1`, and zero for negative indices, `k>n`,
or `k=0<n`; these cases have status zero. ABI bounds are `-32766..32766` for
both indices. Binary64 rounding and positive-infinity overflow are preserved;
this interface does not expose arbitrary-precision integer arithmetic.

```python
pair = api.bessel_integrals.it2i0k0_array([0.1, 1.0, 10.0])
roots = api.complex_zeros.fresnel_zeros(5)
bernoulli_numbers = api.integer_sequences.bernoulli(20).outputs['values']
stirling = api.integer_sequences.stirling2_array([0, 10, 5], [0, 3, 6])
```

## Buffers and statuses

Python accepts caller-owned outputs, for example
`out={'values': buffer}` or
`out={'zeros_sine': s_buffer, 'zeros_cosine': c_buffer}`. Arrays must have the
exact shape, native-endian binary64/complex128 dtype, writable contiguous
storage, and no overlap with inputs or other outputs. C requires valid,
non-null pointers even for zero-length bulk calls, explicit lengths and
nonoverlapping buffers. Existing C symbol names remain unchanged.

| Status | Meaning |
| ---: | --- |
| 0 | Valid transport/native call; documented numerical NaNs/infinities are possible |
| 1 | Invalid count, shape, integer range or native sequence request |
| 2 | Native complex-zero iteration failure |
| 3 | Successful native sequence allocation is absent or has the wrong shape |

Extent and integer guards run before native calls and preserve outputs. All
allocated-result buffers are preserved on native or allocation-validation
errors. Negative or zero root requests are invalid, rather than empty success.
Integer safety bounds do not promise practical resource use at their maximum;
Stirling evaluation retains the native dynamic-programming cost.

- [Bessel integral shape contracts](bessel_integrals_shapes.md)
- [Complex zero shape contracts](complex_zeros_shapes.md)
- [Number-sequence shape contracts](integer_sequences_shapes.md)
- [Bessel integral C header](../include/scifort_generated_bessel_integrals.h)
- [Complex zero C header](../include/scifort_generated_complex_zeros.h)
- [Number-sequence C header](../include/scifort_generated_integer_sequences.h)

Native number arrays and public/private zero-result arrays now document shapes,
lower bounds, invalid outputs and partial results. Bessel-integral native
routines have no assumed-shape dummy arguments and require no source edit.
Declarations and executable statements are unchanged after removing comments.
The new MIT bridges retain the existing numerical provenance and all dependency
notices, including the existing BSD zeta and Bessel dependencies.

## Validation

Seven focused integration tests pass in checked and optimized builds. They
cover all 16 native/C paths, scalar/bulk
agreement, SciPy reference values, Bessel derivative identities, endpoints,
NaN/infinity behavior, parity, complex-zero component layout/order/residuals,
Bernoulli/Euler indexing and overflow, an independent exact-integer Stirling
recurrence, caller buffers and invalid requests. C11/C++11 clients exercise
interleaved complex components, count mismatches, invalid counts, unsafe
integers and buffer preservation. Four native regression programs run with
unchanged assertions: Bessel integrals, integer sequences, Fresnel zeros and
the existing combined Bessel-misc/erf-zero regression. Only their umbrella
imports are replaced in ignored build copies with direct module imports.

Compiler: Equation gfortran/gcc/g++ 17.0.0 20261129 (experimental), Python
3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Debug flags are
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Public SciPy APIs and references already present in the native regression
programs are numerical cross-checks; no implementation source is copied.

Exact local CMD commands:

```bat
set SCIFORT_INTEGRAL_SEQUENCE_PYTHON=%CD%\build\integral-sequence-work\python\_generated.py
set SCIFORT_INTEGRAL_SEQUENCE_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_integral_sequence_c_api.py -v
set SCIFORT_INTEGRAL_SEQUENCE_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_integral_sequence_c_api.py -v
set SCIFORT_INTEGRAL_SEQUENCE_PYTHON=
set SCIFORT_INTEGRAL_SEQUENCE_BASELINE=
```

These describe the local focused build. It rebuilds the affected native modules,
direct dependencies and regression dependencies, bridges and adapters against
unchanged cached dependency DLLs built with gfortran 17.0.0 20260510. Without
overrides the harness uses the normal binding build helper. Generated metadata
and runtime are compared with the repository bindings. The final regeneration
consistency command is:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Full `fpm test` and the unchanged generator unit suite are not rerun for this
bounded transport integration: numerical bodies and reusable generator source
are unchanged. Linux/macOS checks are not performed. A scoped API audit, ASCII,
Fortran line lengths, local links, notices and the final diff are checked.
The historical whole-project inventory is not refreshed.

The scoped audit reports 16 configured interfaces, zero remaining candidates
and zero source-inspection errors. Its eight unresolved exports are native
status constants. The final generated pipeline covers 1116 artifacts.
