# Polynomial coefficient and quadrature C and Python interfaces

Thirty interfaces expose existing orthogonal-polynomial routines: 15 coefficient
constructors and 15 Gaussian-quadrature families. The numerical bodies and the
reusable generator implementation are unchanged. Existing evaluator interfaces
remain available in `api.polynomial_values` and `api.complex_polynomial_values`.

## Families and conventions

For each family below, `api.polynomial_coefficients.<family>` returns
`coefficients` and `api.polynomial_quadrature.roots_<family>` returns `nodes`,
`weights` and scalar `mu`. Quadrature nodes are ascending; weights correspond
to those nodes, and `mu` is the native integral of the weight function.

| Family | Extra parameters | Quadrature interval | Weight |
| --- | --- | --- | --- |
| `legendre` | None | `[-1,1]` | `1` |
| `jacobi` | finite `alpha,beta > -1` | `[-1,1]` | `(1-x)^alpha*(1+x)^beta` |
| `gegenbauer` | finite `alpha > -1/2` | `[-1,1]` | `(1-x*x)^(alpha-1/2)` |
| `laguerre` | None | `[0,infinity)` | `exp(-x)` |
| `genlaguerre` | finite `alpha > -1` | `[0,infinity)` | `x^alpha*exp(-x)` |
| `hermite` | None | Real line | `exp(-x*x)` |
| `hermitenorm` | None | Real line | `exp(-x*x/2)` |
| `chebyt` | None | `[-1,1]` | `1/sqrt(1-x*x)` |
| `chebyu` | None | `[-1,1]` | `sqrt(1-x*x)` |
| `chebyc` | None | `[-2,2]` | `1/sqrt(1-(x/2)^2)` |
| `chebys` | None | `[-2,2]` | `sqrt(1-(x/2)^2)` |
| `sh_legendre` | None | `[0,1]` | `1` |
| `sh_jacobi` | finite `p,q`, `q > 0`, `p-q > -1` | `[0,1]` | `(1-x)^(p-q)*x^(q-1)` |
| `sh_chebyt` | None | `[0,1]` | `1/sqrt(x-x*x)` |
| `sh_chebyu` | None | `[0,1]` | `sqrt(x-x*x)` |

Parameter order follows the native/SciPy family: `n`, then any parameters in
the table. Coefficient constructors additionally accept `monic`, an integer
flag with Python default zero. Zero preserves native family normalization;
one requests leading coefficient one. Python requires integer flags, rather
than booleans. The native Fortran API continues to use an optional logical.
The C ABI always receives the flag explicitly.

Coefficient arrays have shape `(n+1,)`, including the constant term and any
zero coefficients, in **descending powers**. Degree zero returns one
coefficient; `chebyc(0)` retains its native value two. The shifted-Jacobi
normalization is the native shifted-family normalization. For Gegenbauer
`alpha=0`, nonmonic positive-degree coefficients are zero; the native monic
constructor uses the finite limiting normalization, agreeing with monic
Chebyshev T coefficients. This native limit can differ from SciPy's behavior
at the degenerate parameter.

Quadrature arrays have shape `(n,)`; the order must be positive. The native
Fortran short root aliases remain available there. Foreign interfaces expose
the canonical `roots_...` names. These are single-polynomial/single-rule
calls; polynomial evaluation on many points uses the existing bulk evaluators.

## Lengths, memory and errors

```python
coeff = api.polynomial_coefficients.jacobi(4, 0.2, 0.4, monic=1)
descending = coeff.outputs['coefficients']
rule = api.polynomial_quadrature.roots_legendre(5)
nodes, weights = rule.outputs['nodes'], rule.outputs['weights']
total_weight = rule.outputs['mu']
```

Python computes output lengths from `n` before allocation. Caller-owned arrays
can be supplied with `out={'coefficients': buffer}` or
`out={'nodes': x_buffer, 'weights': w_buffer}`. They must have exact shapes,
binary64 dtype and writable, nonoverlapping storage. Scalar `mu` is returned
by the wrapper; Python does not accept it in `out`.

C callers supply an explicit `count` before the native arguments:
`count == n+1` for coefficients and `count == n` for quadrature. Counts must
be positive. A mismatch returns status 1 before native execution and preserves
all outputs. All pointers must be valid and non-null; memory must be contiguous
and inputs/outputs must not overlap. Allocations and Fortran descriptors remain
inside Fortran. The adapters validate every successful allocated result before
copying any result array into caller memory.

| Status | Meaning |
| ---: | --- |
| 0 | Successful native call; native floating-point limitations remain possible |
| 1 | Invalid degree/order, count, flag or mathematical parameters |
| 2 | Native quadrature eigensolver failure |
| 3 | A successful native allocation is absent or has the wrong shape |

Array output buffers are preserved on any failure. Extent, integer and flag
guards preserve all outputs, including C's scalar `mu`. Once native quadrature
execution begins, `mu` follows native semantics: it is NaN on invalid native
parameters and may already contain the total weight on numerical failure.
Status 3 guarantees array-buffer preservation, not restoration of scalar `mu`.

The ABI accepts coefficient degrees `0..32766` and quadrature orders
`1..32766`. The upper bound protects existing default-integer products,
increments and matrix extents. It is not a guarantee of numerical accuracy,
memory availability or practical execution time at that order. Dense Jacobi
eigensolvers and coefficient recurrences retain their existing cost and
convergence behavior. Extreme parameters/degrees can overflow coefficients,
normalization constants or weights. Existing native monic behavior, including
its zero result when the leading coefficient is zero/nonfinite, is preserved.
No new numerical algorithm or error estimate is added here.

- [Coefficient shape contracts](polynomial_coefficients_shapes.md)
- [Quadrature shape contracts](polynomial_quadrature_shapes.md)
- [Coefficient C header](../include/scifort_generated_polynomial_coefficients.h)
- [Quadrature C header](../include/scifort_generated_polynomial_quadrature.h)
- [Native constructors](../src/special/orthogonal_constructors.f90)
- [Native quadrature](../src/special/orthogonal_roots.f90)

Native documentation covers successful/invalid result lengths, recurrence
input/output lengths, coefficient transformations, eigensolver input capacities
and paired node/weight constraints. Declarations and executable statements are
unchanged after stripping comments. The original MIT numerical provenance and
dependency notices remain applicable.

## Validation

Six integration tests pass in checked and optimized builds. They cover all 30
native/C paths, every family with ordinary
and monic normalization, degree zero, one-node rules, near-domain-boundary
parameters, invalid/nonfinite parameters, integer/flag guards, exact output
lengths, buffer reuse and preservation, dtype/writeability/overlap checks,
root residuals and quadrature exactness through degree `2*n-1` for selected
families. Independent C11/C++11 clients check low-degree identities and errors.
Three existing native regression programs run with unchanged assertions:
constructors, quadrature and orthogonal aliases. Their umbrella imports are
replaced only in ignored build copies with the relevant direct module imports.

The local checks use Equation gfortran/gcc/g++ 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Reference comparisons
use public SciPy coefficient/root APIs, without copying implementation source.
Debug flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.

Exact local CMD integration commands:

```bat
set SCIFORT_ORTHOGONAL_PYTHON=%CD%\build\orthogonal-work\python\_generated.py
set SCIFORT_ORTHOGONAL_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_orthogonal_construction_c_api.py -v
set SCIFORT_ORTHOGONAL_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_orthogonal_construction_c_api.py -v
set SCIFORT_ORTHOGONAL_PYTHON=
set SCIFORT_ORTHOGONAL_BASELINE=
```

These paths describe the local focused build, which compiles both changed
native modules, the unchanged evaluator dependency, both bridges and adapters
against unchanged cached dependencies. Without overrides the harness uses the
normal binding build helper. The cached dependency DLLs were built with
gfortran 17.0.0 20260510; the tested modules and clients are rebuilt with the
20261129 compiler listed above. Focused Python metadata/runtime are compared with
the generated repository bindings. Regeneration is checked with:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The native numerical bodies and generator implementation are unchanged, so
full `fpm test` and the unchanged generator unit suite are not rerun for this
bounded integration. Linux/macOS checks are not performed. A scoped API audit,
ASCII, Fortran line lengths, local links, notices and the final diff are checked.
The historical whole-project inventory is not refreshed.

The scoped audit finds all 30 configured interfaces with zero source-inspection
errors. Its 15 remaining candidates are native short-name generic aliases of
the canonical quadrature procedures; three unresolved exports are status
constants. They are not additional unwrapped numerical families.

The final consistency check covers 1104 generated pipeline artifacts.
