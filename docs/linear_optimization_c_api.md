# Dense linear optimization interfaces

The generated policies cover ten native procedures across seven modules:

| Family | Procedures | Native result data |
| --- | --- | --- |
| Linear least squares | `nnls`, `lsq_linear` | coefficients, residuals, KKT diagnostics |
| SLSQP/BVLS least squares | `nnls_slsqp`, `lsq_linear_slsqp` | coefficients, residuals, KKT diagnostics |
| Monotone regression | `isotonic_regression` | fitted values, block weights and boundaries |
| Linear assignment | `linear_sum_assignment` | row/column pairs and numerical status |
| Quadratic assignment | `quadratic_assignment`, `quadratic_assignment_score` | permutation, objective and iterations |
| Linear programming | `linprog` | decision variables, objective, slacks, equality residuals and iterations |
| Mixed-integer programming | `milp` | incumbent, objective, dual bound, relative gap, nodes and pivots |

Every native argument is retained. Numerical implementations, defaults, supported
methods and limitations remain those of SciFort. In particular, `lsq_linear`
supports BVLS, and the dense LP/MILP implementations use SciFort's simplex and
branch-and-bound methods. The SLSQP-backed methods call the existing native
adapters with the exact external BVLS dependency recorded in
[`external_sources.json`](../bindings/cabi_config/external_sources.json).

## Python

The facade is `api.optimize.linear`. For example:

```python
import numpy as np

a = np.array([[1.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
fit = api.optimize.linear.nnls(a, [2.0, 1.0, 1.0])
print(fit.x, fit.rnorm, fit.status, fit.success)

lp = api.optimize.linear.linprog(
    [-1.0, -1.0], a_ub=[[1.0, 2.0], [4.0, 2.0]], b_ub=[4.0, 12.0]
)
print(lp.x, lp.fun, lp.slack, lp.message)
```

Solver calls return `SolverResult` with the native numerical `status` and named
fields; the score evaluator returns its scalar objective, including the native
NaN result for invalid permutations. Optional arrays preserve absence. Present
empty arrays reach native validation. Native empty-system support and backend
differences are retained. Returned arrays are read-only copies that remain valid
after the facade closes its private result owner.

Python assignment permutations, row/column pairs, fixed/initial quadratic pairs
and isotonic block boundaries use zero-based indices. Boundary arrays still
include their terminal input-length sentinel. Index conversion checks integer
categories and C-int bounds before adding one. C and Fortran retain one-based
indices. Active-bound flags retain their native -1/0/+1 meaning. Character method
selectors accept case-insensitive strings; native optional defaults remain active
when a selector is absent.

## C contracts

The headers are `include/scifort_generated_linear_optimization_*.h`. The ownership
header defines caller-owned opaque handles for five native result types. The
results header provides all 33 numeric/logical field getters and complete trimmed
messages for the three types that have them. Create an owner, solve into it,
query/copy its fields, and destroy it. Numerical failure diagnostics are transferable
and can replace a previous result. Invalid transport or insufficient getter capacity
preserves caller buffers and existing owners.

`nnls` and `nnls_slsqp` use explicit caller-owned solution buffers. The C call status
reports transport success separately from `native_code`. Reviewed native codes
-3, -2, -1 and zero all retain their initialized or partial diagnostic outputs.
Inspect `native_code` to determine numerical success. Assignment similarly retains
native codes zero, one and two, with allocated empty pair lists on failure.

Allocated assignment outputs use explicit capacities plus returned used lengths.
Oversized successful buffers are zero-padded; inspect used lengths before reading
pairs. Result getters can be queried with zero capacity to obtain required extents;
an insufficient-capacity query returns call status 9. Adapter allocation failure
uses status 8. These call statuses are independent of native solver statuses.

C dimension arguments describe actual buffer extents. The native procedures
validate their mathematical shape relationships and option combinations. Use
column-major layout and follow the generated headers' non-NULL, live-owner and
non-aliasing requirements. No native descriptors, allocatable-array layouts,
logical representations or derived-type layouts cross C.

## Generation and checks

Ownership, forwarding, result properties, C adapters and low-level Python classes
are generated from reviewed configuration. The project-specific support module
only transfers result completion and ASCII messages; it implements no solver.
The Python facade handles index conventions, copied diagnostics and private owners.

[`test_linear_optimization_c_api.py`](../bindings/python/tests/test_linear_optimization_c_api.py)
checks direct native field snapshots, all ten procedures, numerical failures,
empty/strided/endian arrays, one-/zero-based index conversion, threads, the original
BVLS reference program and strict C11/C++11 clients.
