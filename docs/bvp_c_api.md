# Boundary-value solver interfaces

Real and complex `solve_bvp` use generated C and Python interfaces to the existing
native adaptive Lobatto collocation solver. The [real bridge](../src/c_api/bvp_bridge.f90)
and [complex bridge](../src/c_api/complex_bvp_bridge.f90) own native result objects
and forward callbacks; they contain no integration algorithm. Their
[real](../bindings/cabi_config/bvp.json) and
[complex](../bindings/cabi_config/complex_bvp.json) manifests generate explicit-shape
adapters, C declarations, raw Python methods and shape reports.

## Python

```python
import numpy as np
from scifort import Scifort

api = Scifort()
x = np.linspace(0, 1, 5)
with api.integrate.solve_bvp(lambda x, y: y,
                             lambda ya, yb: ya - 1,
                             x, np.ones((1, 5)), tol=1e-7) as result:
    assert result.success, result.message
    assert np.allclose(result.sol([.2, .7])[0], np.exp([.2, .7]), rtol=1e-6)
```

The facade follows SciPy's `solve_bvp(fun,bc,x,y,p=None,S=None,fun_jac=None,`
`bc_jac=None,tol=1e-3,max_nodes=1000,verbose=0,bc_tol=None)` argument order.
Only `verbose=0` is supported. Complex `y` selects the complex solver; complex
values supplied to a real-state problem are rejected rather than discarded.
Parameter and singular-term arrays follow the selected state category. Complex
equations and boundary conditions must meet the native solver's differentiability
requirements; no alternate real/imaginary finite-difference solver is substituted.

`x` has shape `(m,)`, `y` has shape `(n,m)`, `p` has shape `(k,)` when supplied
and `S` has shape `(n,n)` when supplied. Valid problems have `n>=1`, `m>=2`,
`k>=0`, increasing finite mesh coordinates, finite guesses, positive tolerances
and sufficient mesh budget. Candidate arrays reach native validation: numerical
or parameter failures remain owned results with `success=False` and the native
status/message. Python type/rank, callback and transport errors raise exceptions.

Callbacks use the following forms. Omit `p` from their argument lists when the
initial parameter guess was absent; explicitly passing `p=[]` retains that argument.
Each input is an independent read-only copy, safe to retain after returning.
During midpoint evaluations the coordinate count may be one even though an initial
mesh requires at least two nodes. An empty parameter axis is valid.

| Callback | Inputs when parameters are supplied | Return shapes |
| --- | --- | --- |
| `fun` | `x(q)`, `y(n,q)`, `p(k)` | `(n,q)` |
| `bc` | `ya(n)`, `yb(n)`, `p(k)` | `(n+k,)` |
| `fun_jac` | `x(q)`, `y(n,q)`, `p(k)` | `(n,n,q)`, `(n,k,q)` |
| `bc_jac` | `ya(n)`, `yb(n)`, `p(k)` | `(n+k,n)`, `(n+k,n)`, `(n+k,k)` |

With parameters absent, `fun_jac` returns only its state derivative array and
`bc_jac` returns its two endpoint derivative arrays. The facade supplies the
zero-length parameter derivative arrays. Jacobian callbacks must return exactly
the requested shapes; output broadcasting is unavailable. All returned arrays
are validated and converted before any callback output is published. Original
Python exceptions are preserved through native cleanup.

`BVPResult` copies `x`, `y`, `yp`, `p`, `rms_residuals`, native status, success,
message and iteration count. Absent parameters give `p=None`; supplied empty
parameters give an empty array. Native `nfev`, `njev`, effective `tol` and
`bc_residuals` are **SciFort extensions**. `sol` is available only when the native
solver retained a valid dense solution, including suitable unsuccessful results.
`sol(x,nu=0,extrapolate=True)` evaluates native cubics; coordinates may be scalar,
empty, unsorted or repeated. Derivative orders above three give zero. Negative
orders, nonfinite coordinates and disabled extrapolation outside the mesh fail.
Its optional `extrapolate` argument is a **SciFort extension** to this callable.

Use `close()` or a context manager. Copied arrays remain valid after release;
retained interpolation requires a live owner. Closing is idempotent. Result
ownership cannot be copied or pickled. Editing copied `y` does not change the
native interpolant.

## C contracts

Each row exists with `P=bvp` and `P=complex_bvp`. The raw Python groups expose
the methods in the second column.

| C symbol | Raw method | Operation |
| --- | --- | --- |
| `scifort_P_solve_f64` | `solve` | Construct an owned result from native callbacks and candidate arrays |
| `scifort_P_info_f64` | `info` | Query numerical diagnostics and exact buffer lengths |
| `scifort_P_arrays_f64` | `arrays` | Copy mesh, states, derivatives, parameters and residuals |
| `scifort_P_message_f64` | `message` | Copy message bytes as portable integer ASCII codes |
| `scifort_P_dense_f64` | `dense` | Evaluate retained native cubics or their derivatives |
| `scifort_P_destroy_f64` | `destroy` | Release a result and null its owning slot |

Use the [real header](../include/scifort_generated_bvp.h) and
[complex header](../include/scifort_generated_complex_bvp.h) for exact ordering.
The [real](bvp_shapes.md) and [complex](complex_bvp_shapes.md) reports describe
array declarations and reviewed dimension annotations.

Callbacks use the reusable generator's `arrays_to_arrays` protocol, with one
explicit C int per logical axis followed by each buffer pointer and a borrowed
context after the last array. Every input pointer is read-only for the synchronous
call. Complex values use explicit consecutive real/imaginary binary64 pairs;
no native complex representation or descriptor crosses the ABI. The consuming
configuration specifies each array's rank, category and intent.

Every callback pointer is required, even when a Jacobian flag disables its use;
unused callbacks are never invoked. Contexts are independent, may be null and
must outlive the call. Fill all requested outputs and return zero. Nonzero status
sets call status 8, suppresses later foreign callbacks, destroys a newly allocated
outer result and preserves existing caller output/owner slots. Never unwind an
exception through C/Fortran or return borrowed array pointers as ownership.

Arrays are contiguous column-major buffers with no aliasing. All outer buffer addresses,
including empty buffers, and scalar output pointers must be valid and nonnull.
Empty callback buffers must never be dereferenced; the Python transport permits
null callback pointers when their logical element count is zero.
`info` returns independent counts `n,m,k,d,r,b,l`. Copy buffers have shapes
`x(m)`, `y(n,m)`, `yp(n,d)`, `p(k)`, `rms(r)`, `boundary(b)` and `codes(l)`.
Unallocated native fields produce zero extents. Query the counts before copying;
raw Python callers pass them as explicit keyword dimensions. Candidate constructor
array dimensions are independent so invalid shapes can reach native validation.

Call status is 0 on transport success, 1 on copy-length mismatch, 2 on invalid
presence/boolean flags, 5 on null queries, 6 on outer result allocation failure,
8 on callback failure and 9 on adapter extent errors. Dense evaluation additionally
returns native -1 for invalid queries. The allocation status does not promise
recovery from every internal native allocation failure. Native numerical status
is separate: 0 converged, 1 mesh budget exceeded, 2 singular Jacobian, 3 boundary
tolerance not reached, -1 invalid problem, -2 numerical failure and -3 setup failure.

## Validation

The focused fixture covers adaptive real and complex solves, both Bratu branches,
unknown parameters, analytic ODE/boundary Jacobians, empty parameter presence,
singular endpoint terms, native failures, dense derivative orders, retained copies,
callback errors, lifetime, nested calls and concurrent singular-term solves.
SciPy public outputs and analytic solutions supply numerical references.
Native/C comparisons check all returned fields, work counts, messages and dense
derivatives. Strict C11/C++11 clients exercise all twelve symbols. Original native
BVP and SVD programs retain their assertions, with narrowed BVP umbrella imports
only. The QR helper is compiled solely for the original SVD regression program.

CMD commands:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_bvp_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_bvp_c_api -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_multi_array_callbacks.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
fpm test
```

Focused checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized
builds use `-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 use `-Wall -Wextra -Werror`. Shared SVD recursion declarations require
the full native suite checkpoint in addition to the focused integration tests.

Local focused validation used Windows, GNU Fortran/GCC/G++ 17.0.0 experimental
20261129, Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. All eleven BVP interface
tests passed in both profiles; the final raw-query and failure-diagnostic checks
were run as a focused follow-up after the ten-test run. Four existing real/complex
ODE, sparse-callback and sampled-quadrature integration regressions also passed.
The consuming closure contains 20 sources from the 912-source production plan.
Read-only verification checked all 1295 generated artifacts with zero cache
misses or parses. Parser comparisons confirmed unchanged native numerical
statements, imports, argument lists and expanded declarations. These local
checks do not establish Linux/macOS behavior or complete SciFort interface coverage.

All 216 generator tests are covered by the original 162 passing cases plus
53 resumed cases and the separately rerun rank-seven-through-ten compiled test
after a Windows restart interrupted discovery. The rerun passed; no failing
generator case remains. This generator checkpoint is separate from the required
full native `fpm test` checkpoint.

The post-restart full `fpm test` run passed for the native source state of commit
`1b0652f`, using GNU Fortran 17.0.0 experimental 20261129 and FPM's default debug
configuration. That completes the BVP shared-SVD recursion checkpoint; later
native implementation changes require their own appropriate validation.
