# Complex sparse spectra and matrix actions

The generated interfaces expose 31 native spectral/action entries and two
shift-cache lifecycle exports. Numerical algorithms and defaults remain in
the native Fortran providers. Python uses `api.sparse.linalg` for complex
CSR/CSC owners and explicit matrix-free callbacks.

```python
import numpy as np

matrix = np.diag(np.array([1.+.1j, 2.+.2j, 4.-.3j, 7.+.5j]))
rhs = np.array([1.+.5j, 2.-1.j, -.2j, 3.+1.j])
with api.sparse.from_dense(matrix) as a:
    with api.sparse.linalg.shift_cache(a, 2.3+.25j) as cache:
        pairs = api.sparse.linalg.eigs(a, 2, cache=cache, ncv=4)
        assert pairs.info == 0
        np.testing.assert_allclose(matrix @ pairs.vectors,
                                   pairs.vectors * pairs.values, atol=1e-9)
    action = api.sparse.linalg.expm_multiply(a, rhs, t=.2)
    assert action.info == 0
    np.testing.assert_allclose(action.y, np.exp(.2*np.diag(matrix))*rhs)
```

`api` is a configured `scifort.Scifort` instance. Hermitian `eigsh`, general
`eigs` and `svds` accept CSR/CSC owners. Eigenpair results contain `values`,
`vectors`, `info` and native diagnostics; singular-triplet results contain
`u`, `s`, `vt`, `info` and diagnostics. `vt` is conjugate-transposed for complex
inputs. Native `which`, starting-vector, trial-space and iteration controls are
preserved. Native convergence code 1 retains usable approximate results.
Negative native errors and transport errors raise `ValueError`.

`shift_cache(a, sigma)` retains independent shifted LU factors and a source
snapshot. It remains valid after the source owner closes. A cached solve must
still supply an equivalent matrix; native snapshot checks reject changed inputs
or shifts. `cache.prepare(a, sigma)` replaces the cache only after success.
Failed preparation preserves its previous factors and `sigma`. Close caches or
use a context manager; implicit copying and pickling are rejected. The native
`valid_eigs_complex_shift_cache` query is a SciFort extension.

`eigs_operator(n, k, matvec, ...)` accepts `matvec(x) -> complex_vector`.
Shift-invert additionally requires both `sigma` and
`inverse_matvec(x) -> complex_vector`, representing `(A-sigma*I)^(-1) x`.
The callbacks must describe fixed linear operators. The native norm-estimate
option is a convergence-scaling hint; original-system residuals are checked.

`expm_multiply(a, b, t=...)` evaluates `exp(t*A) @ b`. Its matrix-free counterpart
is `expm_multiply_operator(n, b, matvec, norm_bound, ...)`, where the caller supplies
a conservative infinity-norm bound on the fixed operator. No hidden norm
estimator is used. Supplying `start`, `stop` and `num` together requests an evenly
spaced interval; `endpoint` preserves the native inclusion option. Python places
time on axis zero, matching SciPy's array convention. Raw C/Fortran buffers have
time on the final axis, with column-major storage. Vectors and RHS blocks are
supported, including empty dimensions and zero-column blocks where the native
method permits them.
Interval buffers are published only after every requested native action
succeeds; a partial time grid is not exposed as a successful approximate result.

`funm_multiply(a, b, f, ...)` and
`funm_multiply_operator(n, b, matvec, f, ...)` evaluate an analytic matrix-function
action through the native Arnoldi/Lanczos projections. `f(matrix)` must return
the requested matrix function of that square projection, with the same shape.
The optional native time scale may be complex. `SparseActionResult` contains
copied `y`, exact native `info` and diagnostics. These are the native bounded
algorithms, with their documented trial-space and restart limitations.

Python callback inputs are independent read-only copies. Results must have
the exact requested shapes. Exceptions are reraised after native cleanup, with
ordinary output buffers preserved. Native callback statuses receive zero on
successful transport and the configured callback error otherwise. Callback
context side effects cannot be rolled back. Matrix-function callbacks use an
owned matrix snapshot, allowing same-thread callback closure of the original
owner. Independent owners and callback streams can run concurrently; callers
must synchronize mutation/destruction of the same owner from different threads.

The generated C headers are
[Hermitian eigenpairs](../include/scifort_generated_sparse_complex_hermitian.h),
[general eigenpairs](../include/scifort_generated_sparse_complex_eigen.h),
[matrix-free eigenpairs](../include/scifort_generated_sparse_complex_eigen_operator.h),
[singular triplets](../include/scifort_generated_sparse_complex_svd.h),
[shift caches](../include/scifort_generated_sparse_complex_shift.h),
[exponential actions](../include/scifort_generated_sparse_complex_expm.h),
[analytic actions](../include/scifort_generated_sparse_complex_funm.h) and
[shared ownership](../include/scifort_generated_sparse_ownership.h).
Complex buffers use consecutive real/imaginary double pairs. Explicit output
extents are capacities; `used_*` outputs report required extents. Keep required
buffers and scalar-output pointers valid, including empty public buffers.
Status 8 reports allocation/callback transport failure and 9 reports invalid
transport arguments or insufficient capacity. Read numeric outputs and
`native_info` only after transport success, except documented capacity outputs.

The forwarding, shape and C policies live under `bindings/cabi_config/`.
No matrix-function algorithm, shift policy or project-specific name is embedded
in the standalone-boundary generator implementation.
