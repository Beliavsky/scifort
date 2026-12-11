# Complex ODE solver interfaces

Complex `solve_ivp` has generated C and Python interfaces for RK23, RK45,
DOP853 and BDF. The [bridge](../src/c_api/complex_ode_bridge.f90) forwards to
the existing native complex solvers; it contains no integration algorithm.
[Configuration](../bindings/cabi_config/complex_ode.json) drives the
explicit-shape adapters, [C declarations](../include/scifort_generated_complex_ode.h),
raw Python methods and [shape report](complex_ode_shapes.md).
The real ODE interfaces are documented [separately](ode_c_api.md).

Complex BDF also supports [state-dependent CSC Jacobians](sparse_ode_c_api.md)
through generated owned-record callbacks.

| C symbol | Raw method on `api.complex_ode` | Operation |
| --- | --- | --- |
| `scifort_complex_ode_solve_f64` | `solve` | Create an owned complex solution |
| `scifort_complex_ode_info_f64` | `info` | Query status, work counts and exact lengths |
| `scifort_complex_ode_arrays_f64` | `arrays` | Copy trajectory and flat event arrays |
| `scifort_complex_ode_message_f64` | `message` | Copy integer ASCII message codes |
| `scifort_complex_ode_dense_f64` | `dense` | Evaluate the retained native interpolant |
| `scifort_complex_ode_event_f64` | `event` | Query one native event group |
| `scifort_complex_ode_destroy_f64` | `destroy` | Release a result and null its slot |

## Python conventions

```python
import numpy as np
from scifort import Scifort

api = Scifort()
with api.integrate.solve_ivp(lambda t, y: 1j*y, (0, 1), [1+0j],
                             method="BDF", dense_output=True,
                             rtol=1e-8, atol=1e-11) as result:
    assert result.success, result.message
    assert np.allclose(result.sol(.5), [np.exp(.5j)], rtol=1e-6)
```

Complex initial-state dtype selects complex integration. Include an imaginary
component in `y0`, even if it is zero; a real initial state continues to select
the real solver. The native working precision is binary64, and Python complex
results use `complex128`. `result.y` has state columns, shape `(n,m)`.

`ODEResult` exposes native numerical status, success, message, evaluation and
step counts, copied trajectory/event arrays, and optional callable `sol`.
Numerical failures remain owned results with `success=False`; call-level
transport failures raise `ValueError`. Native status is 0 for completion, 1
for a terminating event, -1 for numerical failure, -2 for invalid arguments
and -3 for the step limit. Use `close()` or a context manager for prompt release.
Copied arrays survive closing; dense/grouped-event calls require a live owner.
Dense queries use the retained native interval, which can extend beyond the
last requested `t_eval` point. No extrapolation is added.

Supported options include omitted/empty `t_eval`, scalar/component tolerances,
`first_step`, `max_step`, `max_steps`, `args`, scalar/vector events, event
directions and occurrence limits. `max_steps` and native grouped-event methods
are SciFort extensions. Python event indices are zero-based; grouped event
states have event rows, shape `(occurrences,n)`.

BDF supports dense Jacobian callbacks, constant dense/CSC Jacobians,
Jacobian sparsity masks and vectorized finite-difference RHS calls. Python
callbacks receive `fun(t,y,*args)` with complex states; when vectorized, state
and derivative columns have shape `(n,k)`. Event functions still return real
crossing values. Complex outputs may contain real numeric values, which are
converted to complex with zero imaginary component. Return shapes must match;
there is no callback-result broadcasting.

Radau, LSODA and LSODA-specific controls are unavailable for complex states.
Legacy `odeint` remains real-valued. Complex results have empty LSODA diagnostic
arrays, `imxer=-1` and zero legacy workspace lengths; no LSODA computation is
performed. Direct backend stepper objects remain interface gaps.
Custom Python solver classes and parallel
workers are not implemented.

## C memory and callback contracts

The method enum is 0 RK23, 1 RK45, 2 DOP853, 3 BDF. A constructor takes a fresh
null owning slot. Release every published nonnull result, including native
numerical failures. Callback contexts are borrowed for the constructor call;
the result retains interpolation coefficients and snapshots, not callbacks.
All four callback pointers are required even when their option is disabled;
disabled Jacobian/vectorized/event callbacks are not invoked.

Complex storage uses consecutive binary64 real/imaginary pairs in Fortran
element order. This is explicit packing, with no assumption about native
Fortran, C99 or C++ complex representation. Logical dimensions exclude the
leading component extent of two.

| Buffer | Logical shape | C storage as Fortran dimensions |
| --- | --- | --- |
| Initial state | `(n)` | `(2,n)` |
| Constant Jacobian | `(jrow,jcol)` | `(2,jrow,jcol)` |
| CSC values | `(z)` | `(2,z)` |
| Trajectory | `(n,m)` | `(2,n,m)` |
| Flat event states | `(n,e)` | `(2,n,e)` |
| Dense/grouped query states | `(n,p)` | `(2,n,p)` |

Real time arrays and real event values use one double per element. Callback
extents count logical elements. The
[generator protocol](../tools/cabi_generator/README.md#real-and-complex-scalararray-callbacks)
defines rank-one/rank-two callback layouts, count limits and failure behavior.
Each callback returns integer zero after filling the requested output; nonzero
returns become call-level status 8. Packing allocation failure also uses 8.
Never retain borrowed buffer pointers or unwind an exception through Fortran.
Python defers and rethrows the original exception after native return and cleanup.

Tolerances use explicit extents: zero omits the option, one broadcasts, otherwise
the extent must equal `n` for native success. Presence flags distinguish omitted
and empty requested output times. Constant CSC pointers/indices are one-based
on the C/native side; Python converts SciPy CSC indices. Event-limit zero means
unlimited and explicit limits override terminal flags; use limit one to stop
at the first crossing. Python maps `terminal=True` to that limit.

Query `info` before allocating exact output buffers. Here `n` is the state
count, `m` output-time count, `e` flat event count, `k` event-function count and
`l` message length. Message codes are ASCII integers without a terminator.
Flat event indices are one-based. Group queries take a one-based event index;
invalid indices give an empty group. Pass the exact group occurrence count as
`p`. Buffers must be valid, aligned, contiguous and large enough for their
declared dimensions, including valid addresses for empty buffers. Outputs must
not overlap inputs or other outputs. Use handles only with the library and
result type that created them; Python enforces the result type.

Transport status is separate from native numerical status: 0 success, 1 native
shape mismatch, 2 invalid flag/option or unavailable dense output, 5 null handle,
6 outer result allocation failure, 8 callback/packing failure and 9 rejected
adapter extents or callback pointers. Dense queries additionally preserve native
negative query statuses. Complex output adapters preserve caller buffers on
nonzero status. Failed callbacks clean newly returned owners and preserve any
preexisting caller slot; that guarantee does not authorize overwriting a live
owner during ordinary successful construction. Null destruction is harmless.

## Validation

The focused tests cover the four methods against analytic/SciPy results,
forward/backward integration, tolerances, omitted/empty output times, scalar
and vector events, occurrence limits, grouped queries, all supported Jacobian
forms, vectorized RHS, callback errors, lifetime, nested BDF calls and independent
concurrent contexts. Exact native/C comparisons check all seven entry points,
work counts, messages, trajectories, events and interpolation for every method.
Strict C11/C++11 clients check packed components, contexts, callback failure,
preserved owner slots and null destruction/queries. The original complex IVP
program retains its assertions in a build copy with only umbrella imports narrowed.
The original sparse-LU program also checks real, shifted-complex and complex
factorization paths. Larger concurrent cases cover complex BDF, real BDF and
real Radau with constant CSC and sparsity-pattern finite-difference Jacobians.

CMD commands:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_ode_c_api test_complex_ode_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_ode_c_api test_complex_ode_c_api -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The fixture compiles a 28-source closure from the 906-source production plan.
Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 use `-Wall -Wextra -Werror`. Local compilers were GNU
Fortran/GCC/G++ 17.0.0 experimental 20261129; Python 3.13.3, NumPy 2.2.6 and
SciPy 1.15.3 supplied the Python comparisons. Other platforms are not claimed.
All 22 combined real/complex ODE tests passed in each profile, including the
original native solver programs and strict C/C++ clients. Read-only verification
checked all 1287 generated artifacts with zero cache misses or parses.

Native numerical tokens were compared with the previous source, permitting
only recursion attributes and documentation/continuation formatting changes.
Upstream notices and coefficients are unchanged. These checks cover the changed
complex solver chain and its generated transports; they do not establish
complete SciFort interface coverage or replace the full final-state suite
required before release/merge.

Checked concurrency exposed missing recursion declarations in sparse
factorization/structure/grouping utilities and complex elemental finite-value
predicates. Their numerical statements are retained. Recursive elemental
procedures are supported by Fortran 2018; see
[WG5's feature summary, section 5.26](https://wg5-fortran.org/N2151-N2200/ISO-IECJTC1-SC22-WG5_N2161_The_New_Features_of_Fortran_2018.pdf#page=47).
