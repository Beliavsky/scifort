# Real sparse actions and one-norm estimation

Eight generated entries expose the native real CSR exponential actions,
analytic Krylov actions, deterministic one-norm estimator and sparse exponential
constructor. The native Fortran API remains unchanged.

```python
import numpy as np

matrix = np.array([[-1., .2], [0., .5]])
rhs = np.array([1., 2.])
with api.sparse.from_dense(matrix) as a:
    action = api.sparse.linalg.expm_multiply(a, rhs, t=.2)
    assert action.info == 0
    estimate = api.sparse.linalg.onenormest(a, t=2)
    np.testing.assert_allclose(estimate.w, matrix @ estimate.v)
    np.testing.assert_allclose(estimate.estimate, np.linalg.norm(matrix, 1))
    with api.sparse.linalg.expm(a) as exponential:
        assert exponential.shape == matrix.shape
```

`api` is a configured `scifort.Scifort` instance. Action results contain copied
`y`, the exact native `info`, and native diagnostics. A positive code on a
single action or analytic Krylov action retains its usable native approximation.
Negative native errors and transport failures raise `ValueError`.

`expm_multiply(a, b, t=...)` accepts a vector or RHS block. Supplying `start`,
`stop` and `num` together requests a time interval, with the optional native
`endpoint` convention. Interval results are published only after every requested
native action succeeds. Python places time on axis zero; raw C/Fortran buffers
place it on the last axis, with column-major storage. Empty systems and
zero-column blocks follow the native rules.

`funm_multiply(a, b, f, ...)` accepts a vector and a synchronous `f(matrix)`
callback for the requested analytic function of a square projection.
`funm_multiply_real_operator(n, b, matvec, f, ...)` additionally accepts a fixed
linear `matvec(x)` callback. Native time scaling, Arnoldi/Lanczos, trial-space
and restart controls are preserved. Callback inputs are read-only copies;
outputs must have the exact requested shapes. Exceptions are reraised after
native cleanup, with ordinary output buffers preserved. The CSR overload uses
a native value snapshot, allowing same-thread closure of its source owner during
a callback. Independent streams may run concurrently; synchronize mutation or
destruction of the same owner from different threads.

`onenormest(a, ...)` returns `estimate`, `v`, `w` and native `info`. For a nonempty
matrix, `v` has one-norm one, `w = A*v`, and `norm(w,1)` equals the estimate.
The deterministic estimate is a lower bound; full coordinate probes return the
exact induced one-norm. This method preserves SciFort's implementation rather
than promising the same probes or iteration trace as SciPy.

`expm(a, ...)` returns an independent owned CSR matrix. Close it or use a context
manager. Native Taylor actions on identity-column blocks can produce significant
fill-in; this is not SciPy's sparse Pade implementation. Native `drop_tol`,
`block_size` and `tol` options are retained. Failed calls preserve an existing
raw destination.

The C headers are
[exponential actions](../include/scifort_generated_sparse_real_expm_actions.h),
[analytic actions](../include/scifort_generated_sparse_real_funm.h),
[norm estimation](../include/scifort_generated_sparse_real_norm_estimator.h),
[sparse construction](../include/scifort_generated_sparse_real_exponential.h) and
[shared ownership](../include/scifort_generated_sparse_ownership.h).
Output extents are caller capacities; `used_*` outputs report required sizes.
Keep public buffers and scalar-output pointers valid, including empty buffers.
Status 8 reports allocation/callback failure and 9 reports invalid transport or
insufficient capacity. Read numeric data and `native_info` only after transport
success, except documented required-capacity metadata. C callback contexts are
borrowed for the call; their external side effects cannot be rolled back.

Policies under `bindings/cabi_config/` select these native contracts. The
generator adds no project-specific numerical algorithm or norm-estimation policy.
