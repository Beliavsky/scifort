# Vector nonlinear solvers from C and Python

The reviewed generator policies cover `root`, `newton_krylov`, `fsolve`,
`broyden1`, `broyden2`, `anderson`, `linearmixing`, `diagbroyden` and
`excitingmixing`, retaining every option on those native procedures. The complete
dispatcher adds 87 native arguments for `root` and 68 for `newton_krylov`, including
all nine/eight callback arguments and seven/five optional array arguments.
Numerical algorithms remain in `src/optimize/root.f90` and its dependencies.

## Python

Once the generated SDK is published, use `api.optimize.vector_roots`, where
`api` is a `Scifort` shared-library instance:

```python
import numpy as np

solvers = api.optimize.vector_roots
result = solvers.fsolve(lambda x: np.array([1., 2.]) - x, [0., 0.])
print(result.success, result.x, result.message)

result = solvers.broyden1(
    lambda x: np.array([1., 2.]) - x,
    [0., 0.], alpha=1., reduction_method="simple", max_rank=2,
    tol_norm=lambda x: np.max(np.abs(x)),
)

result = solvers.root(
    lambda x: np.array([1., 2.]) - x, [0., 0.], method="krylov",
    jacobian_product=lambda x, v: -v,
    inner_m=lambda v: v,
)
```

Callbacks receive read-only NumPy point vectors and return residual vectors or
Jacobian matrices. `tol_norm` returns a real scalar. Optional callbacks default
to `None`, preserving native absence and defaults. `line_search` accepts
`"armijo"`, `"wolfe"` or `"none"`; Broyden `reduction_method` accepts
`"restart"`, `"simple"` or `"svd"`. Strings are case insensitive.

`root` supports the native hybrid, LM, Broyden 1/2, Anderson, linear/diagonal/
exciting mixing, DF-SANE and Krylov methods. Optional values retain their native
defaults; Python does not replace absent controls with guessed defaults. For
rectangular LM systems, pass `m` and return an `(m)` residual and `(m,n)` Jacobian.
All native controls remain separate named arguments. Advanced native diagonal
probing, low-rank preconditioner discovery and refresh-cost controls are SciFort
extensions; exposing them does not add new numerical implementations here.

Operator callbacks `inner_m`, `jacobian_product`, `jacobian_transpose_product` and
`inner_m_diag_rank_two_nonsymmetric_base_fun` may return a vector, meaning success,
or `(vector, boolean_success)` to report a numerical failure. The accepted-step
notification `inner_m_update(x, residual)` returns `None`. Raw generated callbacks
use an additional integer vector of length one for a logical numerical outcome;
the convenience facade performs this encoding.

A custom `inner_solver(action, preconditioner, rhs, rtol, maxiter)` returns
`(solution_vector, boolean_success)`. Its two operators are borrowed callables;
`values, success = action(vector)` invokes the native Jacobian action, and the
preconditioner uses the same convention. Their vectors have the RHS extent and
returned arrays are read-only copies. Operators expire when the callback returns,
even if retained or shallow-copied. Python serializes their calls and waits for
active operator work before expiration. An exception in a foreign Jacobian or
preconditioner invoked through a borrowed operator retains its identity at the
outer call boundary, including when caught inside the inner solver.

Each call creates a private result owner, invokes the solver once, copies every
field and closes the owner even if a callback raises. Callback exceptions retain
their original identity. Results expose `x`, `fun`, `fjac`, `r`, `qtf`, `ipvt`,
`nfev`, `njev`, `nit`, `status`, `success`, `method` and `message`. Arrays are
read-only copies, and absent native workspaces have empty extents. MINPACK
`ipvt` values retain native one-based pivot numbering. Native nonconvergence
returns its full diagnostics; `status` is the native numerical code, separate
from adapter status. Transport errors raise exceptions.

## C ownership and callbacks

The four generated headers are
`scifort_generated_vector_root_ownership.h`,
`scifort_generated_vector_root_solvers.h`,
`scifort_generated_vector_root_results.h` and
`scifort_generated_vector_root_dispatch.h`.

Create a result slot with `scifort_vector_root_result_create`, pass the handle
as the solver destination, query copied fields and release it exactly once with
`scifort_vector_root_result_destroy`. A returned numerical failure record replaces
the destination so its diagnostics remain available. Transport or callback
failure preserves its previous value. Keep the destination live and unmodified
throughout the solver call, including during callbacks. Handles must not be
forged, used after release or aliased for conflicting concurrent operations.

Callbacks are synchronous, caller-context based and return zero for success.
Residual outputs have shape `(n)`; the optional `fsolve` Jacobian has shape
`(n,n)` in column-major order. The raw norm callback fills a real output vector
of length one. A nonzero callback return maps to transport status 8, suppresses
subsequent foreign callbacks and prevents destination replacement. The native
solver may finish internal work before returning. No exception may unwind across
the C/Fortran boundary. Independent calls use invocation-local callback state.

Getter array capacities may be zero to discover required extents. Insufficient
capacity returns status 9 and the required sizes. Then allocate all dimensions
and repeat the getter; this copies an existing result and never reruns the
solver. Successful oversized buffers are zero padded. All buffers must be valid
and non-NULL, including empty buffers. Text getters use default C integer ASCII
codes, trimmed without a NUL terminator, preserving the full native message and
method without exposing Fortran character representations.

Native optional presence uses independent zero/one flags. Ignored placeholder
values do not override native defaults. The `fsolve` C adapter bounds `n` at
46340 so native `n*(n+1)` workspace arithmetic fits a signed 32-bit integer.
This is an arithmetic bound, not a promise that such a large dense problem fits
available memory. All adapter dimensions and capacities use signed C integers.
The general `root` adapter applies that bound only when the hybrid method is
selected, including its absent/blank default. It permits larger matrix-free
Krylov calls; a 50,000-variable zero-residual call is covered by integration tests.

The custom inner-solver C callback receives each borrowed operator as a standard
C function pointer plus an opaque context. Its prototype and buffer contracts are
included in the generated header. C callers must not retain or inspect those
contexts and must finish serialized operator work before returning. Native
procedure pointers, descriptors and logical layouts remain private. Malformed
operator extents or logical flags are transport failures and preserve the prior
destination; ordinary numerical false remains a returned diagnostic result.

## Generation and validation

Ownership, solver and result forwarding policies live under
`bindings/cabi_config/forwarding/vector_root_*.json`; matching C policies live
one directory above. Adapters are generated by the project-independent tool;
only the text-copy/completion helpers and Python conveniences are project code.
`root_result_returned` deliberately accepts every returned native record;
captured callback errors are checked first. This distinguishes numerical failure
diagnostics from failed foreign calls without modifying a numerical algorithm.

`test_vector_roots_c_api.py` compares every field against direct native calls
for all seven methods, with optional callbacks present and absent. It also
checks callback rollback and exception identity, failed numerical solves, invalid
shapes, nested calls, independent threads and strict C11/C++11 clients.
`test/vector_root_reference.f90` supplies the separate direct-call reference.
`test_root_dispatch_c_api.py` extends those comparisons to all ten dispatcher
methods and Newton-Krylov, including custom inner solves, nonsymmetric LM
workspaces, rectangular residuals, expired operators, nested foreign exceptions,
seven simultaneously present optional arrays, long matrix-free vectors and
independent threads.
