# Struve, Wright Bessel and Lambda C and Python interfaces

Seventeen interfaces expose existing native routines through checked bridges,
generated explicit-shape C adapters and NumPy/ctypes classes. Numerical bodies
and the reusable generator implementation are unchanged.

| Python group | Methods | Interfaces |
| --- | --- | ---: |
| `struve_values` | Scalar and `_array` forms of `struve`, `modstruve`, `itstruve0`, `it2struve0`, `itmodstruve0` | 10 |
| `wright_bessel_values` | Scalar and `_array` forms of `wright_bessel`, `log_wright_bessel` | 4 |
| `bessel_misc_values` | Scalar and `_array` forms of `besselpoly`, plus raw `lmbda` | 3 |

Scalar methods return `ArrayResult` with scalar NumPy output `value`.
`_array` methods pair equally sized one-dimensional inputs, without
broadcasting; empty inputs are valid. Native binary64 precision, mathematical
domains, NaN/overflow behavior and existing accuracy limits are retained within
the reviewed ABI bounds below.

## Struve values and integrals

`struve(v,x)` and `modstruve(v,x)` evaluate real Struve H and modified Struve L.
Negative `x` requires integer order; invalid/nonfinite parameters return native
NaN with status zero. Half-integer identities and native zero-argument limits
are preserved. For integer `v`, negative arguments use parity `(-1)^(v+1)`.

The order-zero integral helpers accept scalar `x`:

| Method | Definition | Negative-argument relation |
| --- | --- | --- |
| `itstruve0(x)` | `integral_0^x H_0(t) dt` | Even |
| `it2struve0(x)` | `integral_x^infinity H_0(t)/t dt` | `f(-x)=pi-f(x)` |
| `itmodstruve0(x)` | `integral_0^x L_0(t) dt` | Even |

At zero the first and third helpers return zero; `it2struve0(0)=pi/2`.
These native helpers return NaN at either infinity or NaN input; the wrappers
preserve that behavior. Large finite values retain native quadrature,
asymptotic and overflow limitations.

## Wright's generalized Bessel function

`wright_bessel(a,b,x)` uses the native definition
`Phi(a,b;x) = sum_{k>=0} x^k/(k!*Gamma(a*k+b))` for finite nonnegative
`a,b` and nonnegative `x`. `log_wright_bessel` evaluates its logarithm directly,
including values whose exponential overflows. At `x=0`, the value is
`1/Gamma(b)`; `b=0` gives zero and logarithm negative infinity.
For `a=0,b>0`, the logarithm is `x-log(Gamma(b))`; `a=b=0` at finite `x`
gives zero and logarithm negative infinity. Positive-infinite `x` retains the
native positive-infinity result. Negative parameters, nonfinite `a,b`, and NaNs
retain native NaN behavior with valid-call status zero.

The existing log-domain summation and very-large-mode saddle approximation are
unchanged. This batch introduces no new accuracy claim for large parameters.

## Weighted Bessel integrals and Lambda sequences

`besselpoly(a,lmb,nu)` returns the native weighted integral
`integral_0^1 t^lmb * J_nu(2*a*t) dt`. It requires finite real parameters and
`a>=0`. Native endpoint convergence rules, negative-integer order identities,
divergent-integral signed infinities and invalid-parameter NaNs are preserved.
The native endpoint-subtraction and quadrature implementation is unchanged.

Use the SciFort helper for automatic Lambda output lengths:

```python
result = api.lambda_sequences.lmbda(2.3, 2.0)
values = result.outputs['values']
derivatives = result.outputs['derivatives']
```

For finite `v` in `0..100000`, successful arrays have shape `(int(v)+1,)`,
including a single entry at `v=0`. Entry `k` in Python/C represents order
`frac(v)+k`, for `k=0..int(v)`. Native Fortran arrays have lower bound one.
The mathematical convention is
`Lambda_order(x)=0F1(;order+1;-x*x/4)`. Values are even in `x`, derivatives
with respect to `x` are odd, and at `x=0` all values are one and all derivatives
are zero. Native `x` must be finite; very large finite arguments can still
produce numerical NaNs with status zero.

Both arrays accept caller-owned storage via
`out={'values': value_buffer, 'derivatives': derivative_buffer}`.
The raw `api.bessel_misc_values.lmbda(v,x,*,count=1,out=None)` leaves length
selection to the caller. C also supplies `count` explicitly. Both native
allocations are validated before either buffer is copied. A successful native
allocation with the wrong count returns status 3 and preserves both buffers;
native errors likewise preserve them, including invalid/nonfinite requests.
The helper validates `v` before allocation and keeps this project-specific
real-order sizing rule outside the reusable generator.

## ABI bounds and memory contracts

The bridges guard real inputs before native integer conversions or quadrature
sizing. Finite Struve orders require `abs(v)<=32766`; finite arguments to the
three Struve integral helpers require `abs(x)<=1e6`. Finite positive Bessel-poly
scale requires `a<=1e6`, and finite orders require `abs(nu)<=32766`.
These are explicit SciFort ABI safety policies, not inferred generator rules.
They do not restrict the native Fortran API, promise accuracy at the bounds,
or guarantee practical running time. Ordinary invalid/nonfinite parameters
retain native semantics; in particular, these finite-range guards do not
replace native NaN handling of infinities.

An ABI real-range violation returns status 1 and sets scalar `value` to NaN.
If any element of a bulk call violates these bounds, the whole result vector
is NaN and no native element evaluation occurs. C's negative-extent guard runs
before bridge execution and preserves outputs. Direct native bridge shape
errors return status 1 with NaN output values.

| Status | Meaning |
| ---: | --- |
| 0 | Valid transport/native call; numerical NaNs/infinities remain possible |
| 1 | Invalid shape, unsafe ABI real range, or invalid native Lambda request |
| 3 | Successful Lambda result allocation is absent or has the wrong shape |

Python output buffers must have exact shapes, writable native-endian binary64
storage and no overlap with inputs or other outputs. C requires contiguous,
nonoverlapping caller-owned buffers, valid non-null scalar output pointers,
and valid non-null array pointers even for empty bulk calls. Allocations,
logical representations and Fortran descriptors remain inside Fortran.

- [Struve shape contracts](struve_values_shapes.md)
- [Wright Bessel shape contracts](wright_bessel_values_shapes.md)
- [Bessel-misc shape contracts](bessel_misc_values_shapes.md)
- [Struve C header](../include/scifort_generated_struve_values.h)
- [Wright Bessel C header](../include/scifort_generated_wright_bessel_values.h)
- [Bessel-misc C header](../include/scifort_generated_bessel_misc_values.h)
- [Lambda Python sizing helper](../bindings/python/scifort/lambda_sequences.py)

Native Lambda documentation now describes shapes, lower bounds, fractional
starting orders, the order limit and empty invalid outputs. Struve and Wright
Bessel native routines have no assumed-shape dummies requiring shape edits.
Native declarations and executable statements are unchanged after stripping
comments. Existing numerical provenance and dependency notices are retained.

## Validation and compatibility observations

Seven focused integration tests pass in checked and optimized builds. They
exercise all 17 native/C paths, ordinary and empty paired arrays,
Struve half-integer identities/parity, integral derivatives and symmetries,
Wright logarithms and Bessel identities, Bessel-poly endpoint convergence,
Lambda fractional orders and coordinate derivatives, caller buffers, real-range
guards, NaN/infinity behavior and allocation validation/count mismatches.
Independent C11/C++11 clients check identities, invalid extents, native call
paths and buffer preservation. Three existing native regression
programs run with unchanged assertions: Struve, Wright Bessel and the combined
Bessel-misc/erf-zero regression. Only their umbrella imports are replaced in
ignored build copies by direct module imports.

Installed SciPy 1.15.3 has reference differences at selected points:

- `besselpoly(10,1,2)` differs by about `1.15e-8` relatively from the existing
  high-precision native regression reference. This point keeps the stored
  mathematical reference; ordinary points are cross-checked with SciPy.
- At negative `x`, installed `lmbda` can return the derivative sign associated
  with positive `x`. SciFort retains the derivative with respect to signed `x`,
  checked by finite differences and the defining hypergeometric identity.
- At `x=0` with positive integer `v`, installed `lmbda` returns zeros for some
  higher-order values and a nonzero derivative entry. SciFort retains the
  defining values of one and derivatives of zero. Ordinary positive arguments
  agree in the tested cases. These are preserved native behaviors, not new
  numerical changes in this batch.

Compiler: Equation gfortran/gcc/g++ 17.0.0 20261129 (experimental), Python
3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Debug flags are
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
No SciPy implementation source is copied; the high-precision integral
references are already present in the native regression programs.

Exact local CMD integration commands:

```bat
set SCIFORT_STRUVE_WRIGHT_PYTHON=%CD%\build\struve-wright-work\python\_generated.py
set SCIFORT_STRUVE_WRIGHT_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_struve_wright_c_api.py -v
set SCIFORT_STRUVE_WRIGHT_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_struve_wright_c_api.py -v
set SCIFORT_STRUVE_WRIGHT_PYTHON=
set SCIFORT_STRUVE_WRIGHT_BASELINE=
```

These paths describe the local focused build. It rebuilds the tested native
modules, gamma-combinatorics/Bessel/hypergeometric and regression dependencies,
bridges and adapters against unchanged cached dependencies. The cached DLLs
were built with gfortran 17.0.0 20260510; modules and clients are rebuilt with
the 20261129 compiler above. Without overrides the harness uses the normal
binding-library build helper. Focused Python metadata/runtime are compared
with the repository bindings. Regeneration is checked with:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The scoped audit finds all 17 configured interfaces, zero remaining candidates,
zero source-inspection errors and two unresolved native status constants.
ASCII, Fortran columns, local links, notices and the final diff are checked.
Full `fpm test` and the unchanged generator unit suite are not rerun for this
bounded integration: numerical bodies and generator source are unchanged.
Linux/macOS checks are not performed. The historical whole-project inventory
is not refreshed.

The final generated-artifact consistency check covers 1128 pipeline artifacts.
