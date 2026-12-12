# Matrix-free decompositions and randomized estimators

Twelve configurations generate 20 real/complex C and Python methods: fixed and
adaptive operator ID/SVD, dense and operator spectral-norm estimates, estimates
of a matrix difference's norm, and dense/operator rank estimates. The generic
generator transports callbacks and caller-owned arrays. SciFort's small
[operator bridge](../src/c_api/operator_bridge.f90) copies native allocated
results into capacity buffers. Numerical work remains in the native modules.

The operator constructor and separate `*_operator` Python method spellings are
SciFort extensions. Seed, oversampling, verification-probe, explicit-start and
optional skeleton/error controls are SciFort extension options. Shared numerical
concepts follow the native contracts described below; this is not a claim of
SciPy interface or numerical parity.

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[1., 0., 1.], [0., 1., 1.], [1., 1., 2.]])
op = api.linalg.operator(a.shape, lambda x: a @ x,
                         lambda x: a.T @ x, dtype=a.dtype)
idx, proj, skeleton = api.linalg.interp_decomp_operator(
    op, 2, seed=17, return_skeleton=True)
u, s, v, error = api.linalg.interpolative_svd_operator(
    op, 1e-10, seed=17, return_error=True)
estimate = api.linalg.estimate_spectral_norm(op, seed=17)
rank = api.linalg.estimate_rank(op, 1e-10, seed=17)
```

## Operator and callback contract

An operator provides `shape=(m,n)`, a numeric `dtype`, `matvec(x)` implementing
A*x, and `rmatvec(y)` implementing the conjugate transpose A^H*y. Forward-only
operators suffice for rank estimation. NumPy-style real/integer/bool dtypes
select binary64 real transport; complex dtypes select binary64 complex
transport. Shape and dtype are explicit; construction never probes the user's
callbacks. SciPy `LinearOperator` objects satisfy the same protocol; SciPy is
not a runtime dependency of the facade.

Callbacks receive a borrowed read-only vector and return a numeric vector of
the requested length. Forward lengths are n to m; adjoint lengths are m to n.
Empty dimensions are permitted. Products must implement a consistent linear
operator. Wrong output shapes/types raise Python errors. Original callback
exceptions are re-raised after Fortran returns. Calls are synchronous and never
retain callbacks, buffers or contexts. Nested calls and concurrent independent
calls use separate invocation state. User callback state must itself support
the intended use.

C callbacks return integer status and take input length, input double pointer,
output length, output double pointer and borrowed context. Complex values use
interleaved real/imaginary pairs; no compiler complex representation or array
descriptor crosses C. Zero indicates a fully written successful product.
Nonzero status aborts with status 8 and suppresses later foreign callbacks.
Ordinary C outputs retain their original values on callback failure; callback
context side effects cannot be rolled back. Never unwind an exception through
Fortran. Headers specify valid non-NULL buffer and non-overlap requirements.

## ID and SVD results

`interp_decomp_operator(op,eps_or_k,...)` returns `(idx,proj)` for an integer
rank or `(k,idx,proj)` for a floating tolerance. Python indices are zero-based;
C/native indices are one-based. Coefficients have shape `(k,n-k)`. Setting
`return_skeleton=True` appends the selected original columns `(m,k)`.
For floating targets, `return_error=True` appends the sampled relative
Frobenius residual after the skeleton, if requested.

`interpolative_svd_operator(op,eps_or_k,...)` returns U `(m,k)`, s `(k)` and V
`(n,k)`, optionally followed by the sampled error for floating targets. V holds
right vectors, so reconstruction is `(u*s) @ v.conj().T`. Fixed rank must satisfy
`0<=k<=min(m,n)`. A tolerance must be finite and satisfy `0<=eps<1`.

Optional `seed=None` preserves the native local default 20261110.
`oversampling=None` preserves native extra sketch rows, default 8 and minimum 0.
Adaptive `verification_probes=None` preserves 16 independent residual probes,
minimum 1. Verification options and returned error apply only to floating
targets. The sampled relative Frobenius residual is not a certified bound or
SciPy's spectral-norm stopping criterion. Random streams, pivot choices and
selected ranks can differ from SciPy.

Raw generated groups `operator_id_real/complex` and
`operator_svd_real/complex` expose caller capacity `cap`. ID uses permutation
`idx(n)`, coefficients `proj(cap,n)` with leading `(k,n-k)` values, and optional
`skeleton(m,cap)` with leading k columns. SVD uses `u(m,cap)`, `s(cap)` and
`v(n,cap)`. Success requires `cap>=k`; spare capacity is zero. Status 9 for
insufficient capacity retains the required adaptive k and zeroes ordinary
real/integer factor buffers. Complex factor buffers preserve their previous
contents on nonzero native status, following the generator's complex-output
publication contract. Optional skeleton/error outputs publish only on success and
only when requested. Absent optional C buffers must still satisfy the valid
full-size buffer contract in the header. Native computation occurs once.
The convenience facade reserves `min(m,n)` capacity for adaptive results and
then trims them. Use the raw groups to select a smaller capacity when controlling
output storage is important; insufficient capacity returns the required k.

## Norm and rank estimates

`estimate_spectral_norm(a,its=None,seed=20261110,start=None)` accepts a dense
matrix or operator. `estimate_spectral_norm_diff(a,b,...)` also permits mixed
dense/operator inputs with matching shapes. The nonnegative integer `its`
counts complete forward/adjoint cycles followed by a final forward product;
the default is 20. `its=0` still evaluates the forward image of the normalized
start. An optional start has length n, finite values and nonzero norm for
nonempty operators. Estimates depend on convergence and are not error bounds.

`estimate_rank(a,eps,seed=20261110,oversampling=None)` accepts a dense matrix or
a forward-only operator. Finite `0<=eps<1` specifies a relative random image
residual threshold. Here `oversampling>=1` means the consecutive rejected-probe
count, default 8. It is a randomized column-space estimate, not a certified
spectral rank or a promise of SciPy-identical output.

Norm/rank C calls require a signed int64 seed, and their Python methods default
to 20261110 and reject `seed=None`. These interfaces always select native local
RNG state. Legacy native Fortran calls that omit a seed retain intrinsic RNG
behavior; that branch is not exposed through these new interfaces. All signed
int64 seeds, including both endpoints, are supported. An explicit start bypasses
random initialization for norm estimation.

Raw groups are `spectral_dense_real/complex`, `spectral_operator_real/complex`,
`rank_dense_real/complex` and `rank_operator_real/complex`. Native invalid-parameter
and nonfinite-product behavior remains authoritative; the convenience facade
raises `numpy.linalg.LinAlgError` on nonzero native status. Dense/operator norms
and rank estimates are distinct algorithms and need not agree bit for bit.

## Generation and checks

Regenerate with the repository's generator environment:

```bat
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
set PYTHONPATH=bindings\python;bindings\python\tests
python -m unittest test_matrixfree_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_matrixfree_c_api -v
```

The focused fixture compiles the production dependency closure, with checked
GNU Fortran flags by default and `-O3` when the environment variable is 0. It
exercises every generated method, direct native reference calculations,
independent NumPy comparisons, strict C11/C++11 clients, callback failures,
seed boundaries, capacities, empty shapes, reentry and concurrent calls.
The full native suite is still required on the final state before merge/release.

Local validation used Windows GNU Fortran 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. All 11 focused tests pass in both
profiles, including five dependent native regression programs. The checked
profile uses `-O0 -g -fcheck=all -fbacktrace -ftrapv`; both profiles use
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. The 32-source compiled
closure matches the final source/dependency fingerprints. All 2,531 generated
pipeline artifacts pass the freshness check. Existing individual C headers,
generated Python signatures and production dependency/option policies are
preserved. No full `fpm test` run is claimed for this interface batch.
The full generator suite passes all 252 tests, including the new native-status
callback and scalar-dimension fixtures; no generator tests were skipped.
