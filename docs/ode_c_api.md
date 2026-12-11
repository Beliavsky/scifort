# Real ODE solver interfaces

The real `solve_ivp`, `odeint` and `odeint_tfirst` paths have generated C and
Python interfaces. The [reviewed bridge](../src/c_api/ode_bridge.f90) forwards
numerical work to the existing native solvers and owns their result objects.
It contains no integration algorithm or numerical coefficients.
[Configuration](../bindings/cabi_config/ode.json) drives the explicit-shape
Fortran adapters, [C header](../include/scifort_generated_ode.h), raw Python
methods and [shape report](ode_shapes.md).

State-dependent CSC Jacobians and their generated owned-record interfaces are
documented in [Sparse ODE Jacobian interfaces](sparse_ode_c_api.md).

| C symbol | Raw Python method on `api.ode` | Operation |
| --- | --- | --- |
| `scifort_ode_solve_f64` | `solve` | Create an owned real `solve_ivp` result |
| `scifort_ode_odeint_f64` | `odeint` | Create a native legacy result, selecting either argument order |
| `scifort_ode_info_f64` | `info` | Query numerical status, work counts and exact output lengths |
| `scifort_ode_arrays_f64` | `arrays` | Copy trajectory and flat event arrays |
| `scifort_ode_message_f64` | `message` | Copy ASCII message codes |
| `scifort_ode_diagnostics_f64` | `diagnostics` | Copy native LSODA diagnostic tables |
| `scifort_ode_dense_f64` | `dense` | Evaluate a retained native interpolant |
| `scifort_ode_event_f64` | `event` | Call the native grouped-event methods |
| `scifort_ode_destroy_f64` | `destroy` | Destroy a result and null its owning slot |

## Python entry points

```python
import numpy as np
from scifort import Scifort

api = Scifort()
with api.integrate.solve_ivp(lambda t, y: -2*y, (0, 1), [1.],
                             method="BDF", dense_output=True,
                             rtol=1e-8, atol=1e-11) as result:
    assert result.success, result.message
    assert np.allclose(result.sol(.5), [np.exp(-1)], rtol=1e-6)
```

`api.integrate.solve_ivp` returns `ODEResult`, with native `status`, `success`,
`message`, `nfev`, `njev`, `nlu`, step counts and copied `t`/`y` arrays. State
columns give `y.shape == (n,m)`. All six native methods are selectable: RK23,
RK45, DOP853, Radau, BDF and LSODA. The C `method` enum uses that order, 0..5.
Numerical/parameter failures reported by the native solver remain result
objects with `success=False`; their native messages/statuses are preserved.
Call-level transport errors raise `ValueError` in the facade. Python shape,
type and ownership errors are rejected before entering native code.

Native numerical status is 0 for ordinary completion, 1 for a terminating event,
-1 for numerical failure, -2 for invalid arguments, and -3 for the step limit.
`success` is true for successful completion or a terminating event.

Python functions use `fun(t,y,*args)`. When `vectorized=True`, the supplied
function receives state columns `(n,k)`; the facade also adapts individual RHS
requests through a single column. Tolerances accept scalars or vectors.
Constant dense Jacobians, dense/packed Jacobian callbacks, constant CSC
Jacobians, structural sparsity masks and batched finite-difference RHS calls
are supported. Constant CSC inputs are converted to one-based indices for the
native sparse-matrix constructor; native structure/finite-value validation
remains authoritative.

Valid constant dense Jacobians and masks have shape `(n,n)`; CSC column pointers
have length `n+1`. Other supplied dimensions reach native validation rather than
being silently reshaped into a different problem.

An event can be a callable or a sequence of callables, with SciPy-style
`terminal` and `direction` attributes. A positive integer `terminal` requests an
occurrence limit. A callable uses the native scalar-event path; a sequence uses
the native vector event set. Python event indices are zero-based, including
`event_indices` and the **SciFort extension** methods `event_times_for(index)`
and `event_states_for(index)`. The latter returns event rows, like `y_events`.
Invalid event indices return native empty groups rather than wrapping a
negative Python index. Raw C/Fortran event indices remain one-based.

The optional controls below are **SciFort extensions** of the Python
`solve_ivp` entry point, matching native features:

| Python option | Native control |
| --- | --- |
| `max_steps` | Accepted/rejected step-attempt limit |
| `tcrit` | LSODA critical-time sequence |
| `max_order_adams`, `max_order_bdf` | LSODA order caps |
| `print_switches`, `max_hnil` | LSODA method-switch and small-step messages |
| `output_limit` | LSODA accepted-step cap per requested output |
| `collect_output` | Collect per-output LSODA diagnostic arrays |

`first_step=None`, omitted `t_eval`, and omitted LSODA-only controls stay absent
inside Fortran. Supplying `t_eval=[]` is distinct: it requests an empty returned
trajectory while integration still runs. Presence of LSODA-only controls with
another method follows native invalid-argument behavior. `min_step`, `lband`
and `uband` retain native method-specific behavior and packed Jacobian storage
uses `lband+uband+1` rows. Native dense evaluation rejects points outside its
stored integration interval, unlike SciPy's extrapolating interpolants.

`api.integrate.odeint` returns copied state rows `(m,n)`, or `(states, info)`
with `full_output=True`. It supports `func(y,t,*args)` and `tfirst=True`, Dfun,
`col_deriv`, bandwidths, repeated/backward times, tolerance vectors, step/order
controls, critical times and native printing controls. The info dictionary
contains the native LSODA history arrays, workspace lengths, `imxer`, message
and the **SciFort extension** field `native_status`. Numerical failure warns
and returns native partial data. The **SciFort extension**
`api.integrate.odeint_result` returns an owned `ODEResult` for explicit
success/status handling without that warning. Legacy results have no retained
dense interpolant.

## Ownership and C buffers

Each nonnull constructor output is independently owned, including a valid
result describing numerical failure. Release it exactly once. Destruction
accepts a null slot and sets the caller slot to null. C callers must supply
live handles of this type and avoid dangling/foreign pointers; there is no
global registry. Python owners reject copying/pickling, wrong-library handles
and closed handles. `None` is rejected by Python's handle layer; raw C queries
on a null handle return status 5.

Use a fresh null output slot for construction: ordinary native constructor
errors may replace it with null. Generated adapter/callback errors preserve an
existing caller slot under the separate failure contract tested by the C client.

Use `close()` or a context manager. Copied arrays remain usable after closing.
`result.sol` shares the result's owner: retaining the callable keeps the owner
alive, while explicitly closing the result invalidates subsequent dense or
grouped-event calls. Per-owner locks serialize queries against close. Numerical
state and callbacks are not stored globally. Foreign callbacks are synchronous,
borrow caller context and are never retained in a returned result. Their input
arrays are read-only, with Python receiving owned copies safe to retain.

Every foreign callback returns an integer status and fills the requested vector
or matrix. The generic generator emits all four callback adapters used here;
there are no handwritten `bind(c)` solver adapters. On callback failure, generated
code destroys the staged result and preserves the caller's existing handle slot.
Python re-raises the original callback `BaseException` after native return.
Context side effects cannot be rolled back.

Constructor status is separate from the numerical result's `native_status`:

| Transport status | Meaning |
| ---: | --- |
| 0 | A result was created, or a query succeeded |
| 1 | Wrong exact output shape or fixed input shape |
| 2 | Invalid bridge flag/enum or unavailable result operation |
| 5 | Null result handle |
| 6 | Allocation of the outer owned result failed |
| 8 | Foreign callback failed; staged ownership was destroyed |
| 9 | Generated adapter validation failed |

Other dense-query statuses preserve native negative numerical status codes.
Native solver allocation, convergence, step limits and numerical limitations
are unchanged; not every allocation inside an existing solver reports a status.

All C array storage is contiguous column-major, with valid nonnull pointers
even for empty arrays. Scalar output/status pointers must also be valid.
Buffers and owner slots must not overlap. Query lengths before filling exact
buffers. The trajectory/event arrays use `(n,m)` and `(n,e)` state columns.
Messages use `message_size` integer ASCII codes, without a terminator.
Diagnostic real rows are `hu,tcur,tolsf,tsw`; integer rows are
`nst,nfe,nje,nqu,mused`. Their column count is the queried `d`, not an assumed
function of trajectory length. Output is undefined on native query shape errors
and must not be inspected. Generated extent checks and callback failures preserve
caller output storage as documented by the generated header.

Flat tolerance input length zero omits the option; length one broadcasts to the
state dimension; other lengths reach native vector validation. Array presence
flags distinguish omitted output/critical-time arrays from present-empty ones.
All callbacks must be nonnull at the raw boundary, including inactive options;
the Python facade supplies inactive placeholders. In C scalar-event mode,
the three event control arrays have length one. Explicit occurrence limits
take precedence over terminal flags, matching the native API: use limit one
to stop at the first event, and zero for unlimited occurrences.

## Scope and verification

Complex states are available through the [complex ODE interfaces](complex_ode_c_api.md).
State-dependent CSC Jacobian callbacks, direct backend stepper state objects,
and boundary-value solvers remain interface gaps.
Python solver-class objects and parallel workers are not supported. These are
remaining interface gaps, not claims of complete SciFort coverage.

The focused tests cover all six methods, scalar/vector events and occurrence
limits, omitted/empty output times, dense ownership, constant/callback/CSC
Jacobians, sparsity patterns, vectorized RHS, LSODA named controls, both legacy
argument orders, callback exceptions, nested BDF calls and independent concurrent
solver contexts. Exact native/C comparisons cover every entry point, scalar
metadata, messages, trajectories, events, dense interpolation and diagnostic
tables. Strict C11/C++11 clients check callback contexts, result retrieval,
failure-slot canaries, null queries and destruction. Six original real solver
programs keep their numerical assertions, using build copies with only umbrella
imports narrowed.

Focused CMD commands:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_ode_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_ode_c_api -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 clients use `-Wall -Wextra -Werror`. Native orchestration/backend edits
only add recursion attributes and reviewed shape documentation; numerical
statements and imported notices are retained. Tests cover the affected real
ODE dependency chain. A related integration regression exposed a pre-existing
checked-concurrency declaration issue in the Gauss-Legendre/eigensolver path.
Its declaration-only correction has focused quadrature/root coverage and
requires the full `fpm test` checkpoint for the shared linalg dependency.
The full suite remains required before release/merge.

Local validation used Windows, GNU Fortran/GCC/G++ 17.0.0 experimental
20261129, Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. All 47 focused real ODE,
nested/adaptive/sampled integration and QMC/cubature tests passed with runtime
checks. The 11 original ODE-interface tests and the added LSODA-controls test
passed with optimization; all eight sampled-quadrature/root regressions also
passed with optimization. The ODE fixture compiles a 23-source closure from the
901-source production plan. Six original real ODE programs and the original
orthogonal-root program retain their numerical assertions.

The final checks included:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_ode_c_api test_nested_integration_c_api test_adaptive_quadrature_c_api test_quadrature_c_api test_multidimensional_integration_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_ode_c_api.ODETests.test_lsoda_specific_controls_packed_jacobian_and_diagnostics -v
python -m unittest test_quadrature_c_api -v
```

Numerical/declarative token comparisons permit only the reviewed recursive
prefixes and comments/continuation formatting in the existing native files.
Metadata regeneration preserved executable Fortran tokens and C declarations;
per-procedure descriptions distinguish trajectory, dense-query and event buffers.
These results do not claim macOS/Linux coverage or completion of all SciFort
interfaces. The full-suite checkpoint is separate from these focused results.

The per-procedure description policy also passed eight focused generator tests:

```text
set PYTHONPATH=tools/cabi_generator/tests
build\cabi-generator-venv\Scripts\python.exe -m unittest test_entry_argument_docs test_shape_contracts test_array_functions.ArrayFunctionTests.test_entry_descriptions_override_manifest_defaults -v
```

Those checks cover description scope, fallback, validation, Markdown output and
unchanged executable adapters/C headers. The artifact refresh generated 1283
outputs, and comparison across 506 generated Fortran/header and bridge files
confirmed unchanged executable Fortran tokens and header bytes after the final
documentation corrections. Read-only verification checked all 1283 artifacts
with zero cache misses or parses.
