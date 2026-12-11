# Principal matrix functions and compiled native limits

Six numerical manifests expose 15 existing real/complex overloads; four
constant manifests expose five compiled native limits. All adapters are generated.
They call native algorithms or read native parameters directly.

| Native API | Overloads |
| --- | ---: |
| `sqrtm`, `sqrtm_real`, `signm` | 5 |
| `logm`, `logm_real`, `fractional_matrix_power`, `fractional_matrix_power_real` | 6 |
| `expm_cond` | 2 |
| `dense_inverse`, `dense_complex_schur` backend helpers | 2 |

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[2., .1], [0., 3.]])
root = api.linalg.sqrtm(a)
logarithm = api.linalg.logm(a, return_info=True)
quarter = api.linalg.fractional_matrix_power(a, .25)
sign = api.linalg.signm(a)
condition = api.linalg.expm_cond(a, return_info=True)
root_limit = api.matrix_limits.matrix_function_max_order()
```

Native `sqrtm`, `logm` and fractional powers return **complex arrays even for
real input**. This preserves the native principal-branch result and differs from
SciPy's conditional real/complex result dtype. Real negative diagonal spectra use
the native positive-imaginary branch. No claim is made that every branch-cut or
near-singular case matches SciPy's numerical backend.

The methods `sqrtm_real`, `logm_real` and `fractional_matrix_power_real` are
**SciFort extensions** accepting real matrices and requiring a numerically real
principal result. They raise on genuinely complex results; they do not select
alternative real branches. For example, `sqrtm(-I)` returns `i*I`, while
`sqrtm_real(-I)` fails.

Principal root, logarithm, sign and power APIs require finite square matrices of
order `1..40`. The logarithm rejects zero/singular inputs. Fractional powers retain
the native integer-power and zero-exponent paths, including `0**0=I` for a zero
matrix. The matrix sign uses scaled Newton iteration: zero matrices return zero
with zero iterations/residual, but other imaginary-axis spectra may fail. Native
nonconvergence remains a reported error rather than a substituted algorithm.

`return_info=True` is a **SciFort extension** returning native metadata:

| Method | Result |
| --- | --- |
| `sqrtm`, `sqrtm_real`, `logm_real` | `MatrixResidualResult(x,residual)` |
| `signm` | `MatrixSignResult(x,iterations,residual)` |
| `logm` | `MatrixLogResult(x,residual,square_roots,terms)` |
| `expm_cond` | `ExpmConditionResult(value,iterations)` |

`signm` accepts native `tol`/`max_iter`; `logm` accepts `tol`/`max_sqrt`/`max_terms`;
`expm_cond` accepts `tol`/`max_iterations`. These controls are **SciFort extensions**.
None means absence, preserving native defaults. Native logarithm limits are
`tol>0`, `0<=max_sqrt<=50`, `max_terms>=1`; defaults are `8*epsilon`, 32 and 80.
The sign defaults are tolerance `1e-11` and 100 iterations. SciPy's display,
block-size and backend-selection options are not exposed. These APIs accept a
single matrix, without implicit batch dimensions or broadcasting.

`expm_cond` estimates the relative **Frobenius** condition number of the exponential,
not the spectral condition number of the input matrix. It supports orders `1..48`;
the default native Ritz tolerance is `1e-9` and iteration limit is 80, further
bounded by `n*n`. Zero input has condition zero. Its native method and scalar-shift
normalization remain unchanged.

The public helper methods `dense_inverse` and `dense_complex_schur` are **SciFort
extensions** exposing existing backend procedures. They promote input to complex.
The inverse helper requires nonsingular square order `n>=1`; the Schur helper
allows `n=0` and returns `(t,z)` satisfying `a=z@t@z.conj().T`. Unlike the principal
functions, these helpers have no native order-40 guard. Raw Schur inputs/outputs
must already have matching square shapes; the native helper itself does not
validate shapes. The generated geometry checks protect the Python path and define
the C buffer contract.

## Compiled native limits

`api.matrix_limits` contains zero-argument generated getters:

| Getter | Current compiled value |
| --- | ---: |
| `matrix_function_max_order()` | 40 |
| `logm_max_order()` | 40 |
| `expm_frechet_max_order()` | 48 |
| `polar_max_min_dimension()` | 64 |
| `polar_max_max_dimension()` | 256 |

C symbols are `scifort_<native-parameter-name>_i32`, each taking `int *value` and
`int *status`. Status is zero. Both pointers must be valid, nonnull and
nonoverlapping. Python returns int. Values come from the compiled Fortran
parameters; there are no copied numeric limits in Python. Rebuilding the native
module and its dependent getter objects updates values without regenerating Python.
Getters use pure recursive adapters and introduce no mutable module state.

The reusable policy also supports configured-kind scalar real/complex parameters
and explicitly mapped logical parameters. Mutable variables, arrays, strings,
explicit integer kinds and imported reexports remain unsupported by this initial
constant policy. Independent fixtures check compiled expressions and recompiled
values without evaluating Fortran initializers in the generator.

## Raw transport, failures and compatibility

The [aggregate C header](../include/scifort_generated.h) includes the ten new
headers. Numeric methods use contiguous, nonoverlapping column-major arrays of
shape `(n,n)`. All pointers remain valid/nonnull, including zero-extent buffers.
Complex values use interleaved real/imaginary double components. No native
descriptor or Fortran logical representation crosses C. C logical inputs use
`0=false`, `1=true`; Python requires bool.

Raw complex `sqrtm` and fractional powers expose the native `real_input` branch
hint. The facade selects real or complex native overloads from input dtype.
Required native optional residual, iteration, root-count and term-count outputs
are always requested through C. Raw failures retain this native metadata.
Complex output buffers publish only on success and remain unchanged on failure;
real outputs retain native behavior. Adapter extent/flag errors return status 9
before output writes. Other statuses are native `linalg_status_*` values.
The facade raises `numpy.linalg.LinAlgError` on native failure and
`TypeError`/`ValueError` on Python validation errors.

Generated shape tables cover [real matrix functions](matrix_functions_real_shapes.md),
[complex matrix functions/helpers](matrix_functions_complex_shapes.md),
[real logarithms/powers](logarithm_real_shapes.md),
[complex logarithms/powers](logarithm_complex_shapes.md),
[real condition estimates](expm_condition_real_shapes.md),
[complex condition estimates](expm_condition_complex_shapes.md), and the
[polar](polar_limits_shapes.md), [Frechet](frechet_limits_shapes.md),
[matrix-function](matrix_function_limits_shapes.md) and
[logarithm](logarithm_limits_shapes.md) parameter getters.

## Validation

Eleven focused test methods were verified in checked and optimized builds on
December 11, 2026, with GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. Final focused checks covered raw
logical validation and zero-sign behavior in both profiles. Numerical
implementation is unchanged.

Tests cover all 15 numerical overloads and five getters with native/C comparisons
and strict C11/C++11 clients, independent references, branch examples, real-only
failures, matrix identities, invalid options, caps, failure canaries and metadata.
Three original native matrix-function/logarithm/condition programs retain their
assertions. The focused source plan contains 45 sources. Numerical-method reentry
and other platforms were not validated here.
All 239 generator tests passed, including the new constant and coverage regressions.
All 1,539 pipeline artifacts passed freshness checking. The production source plan
contains 996 sources; static review preserved 308 existing individual C headers
and 4,410 generated Python method signatures. The Python example was executed.

The source audit preserves executable statements, imports, signatures and expanded
declarations across all three numerical modules. The full final-state `fpm test`
remains required before merge or release.

Run focused profiles in CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_matrix_analysis_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_matrix_analysis_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. Strict clients use
`-std=c11`/`-std=c++11 -Wall -Wextra -Werror`.
