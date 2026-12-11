# Balancing, alignment, subspaces and analytic matrix functions

Fifteen reviewed manifests generate 17 existing native overloads: two matrix
balancing methods, four Procrustes methods, four range/null-space basis methods,
four principal-angle methods and three analytic matrix-function methods. Native
numerical algorithms are unchanged. Explicit-shape Taylor product assignments
avoid a reproduced checked gfortran 17 descriptor-overflow abort. The reusable
generator adds complex scalar
function and optional derivative transport; SciFort integration bridges express
the capacity/rank contract for native allocatable subspace results.

Generated contracts cover [real](balance_real_shapes.md)/[complex](balance_complex_shapes.md)
balancing, Procrustes [RR](procrustes_rr_shapes.md), [RC](procrustes_rc_shapes.md),
[CR](procrustes_cr_shapes.md), [CC](procrustes_cc_shapes.md),
[real](subspaces_real_shapes.md)/[complex](subspaces_complex_shapes.md) bases,
principal angles [RR](subspace_angles_rr_shapes.md), [RC](subspace_angles_rc_shapes.md),
[CR](subspace_angles_cr_shapes.md), [CC](subspace_angles_cc_shapes.md), and
[real-input complex](funm_real_complex_shapes.md), [complex](funm_complex_shapes.md)
and [real-only](funm_real_shapes.md) analytic matrix functions.

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[1., 2.], [0., 3.], [0., 0.]])
q = api.linalg.orth(a)
z = api.linalg.null_space(a)
angles = api.linalg.subspace_angles(a, np.eye(3)[:, :2])
r, scale_factor = api.linalg.orthogonal_procrustes(a, a)
balanced, transform = api.linalg.matrix_balance(a[:2])
jordan = np.eye(2) + np.diag([.1], 1)
value = api.linalg.funm(jordan, np.exp, derivative=lambda point, order: np.exp(point))
```

All methods accept one matrix/matrix pair, without implicit batching or
broadcasting. Numeric inputs are converted to binary64 real/complex storage.
The convenience layer separates overlapping read-only inputs where needed for
the raw nonaliasing contract. Native nonzero statuses raise `LinAlgError`;
detectable shape/type errors raise before native execution.

## Matrix balancing and Procrustes alignment

`matrix_balance(a,permute=True,scale=True,separate=False)` returns `(b,t)` with
`A T = T B`. Square order zero is permitted. With `separate=True`, the result is
`(b,(scale_factors,permutation))`; the Python permutation is zero-based, while C
retains native one-based indices. Construct T by assigning
`T[permutation[j],j]=scale_factors[j]`. Native scaling uses positive powers of two.
Permutation/scaling choices retain native numerical behavior rather than forcing
the same valid transformation as a different backend.

`orthogonal_procrustes(a,b,max_sweeps=None)` accepts matching `(m,n)` matrices,
including empty extents. It returns an `(n,n)` orthogonal/unitary factor R and
the nuclear norm of `A^H B`. This scale factor is not an additional dilation
applied to R. All four real/complex input combinations are supported. The native
Jacobi sweep control is a **SciFort extension**. Native finite checks always
apply; SciPy's `check_finite`/overwrite options are not exposed.

## Rank-dependent bases and principal angles

`orth(a,rcond=None)` returns an owning `(m,r)` orthonormal range basis;
`null_space(a,rcond=None)` returns an owning `(n,n-r)` orthonormal null basis.
Here `r` is native numerical rank and `m,n` are the input shape. Wide, rank-zero,
rank-deficient and empty matrices are supported. The native default relative
cutoff is `max(m,n)*epsilon(binary64)`; explicit rcond must be finite/nonnegative.
Basis vectors are not unique; compare projectors and residuals across backends.
`max_sweeps` is a **SciFort extension**. `return_info=True` is a **SciFort extension**
returning `SubspaceBasis(basis,dimension)`: dimension is rank for orth, nullity for
null_space. Returned arrays own their compact storage.

`subspace_angles(a,b)` requires shapes `(m,n)` and `(m,p)`, supports all four
real/complex input combinations, and returns descending angles in radians.
Length is the smaller numerical column-space rank. Empty/zero column spaces
return no angles. The optional rcond and max_sweeps controls are **SciFort
extensions** retaining native behavior, including stable near-zero-angle paths.

The raw bounded methods use capacity k and return count:

| Method | Caller buffer | Maximum count |
| --- | --- | --- |
| `orth_bounded` | `(m,k)` | `min(m,n)` |
| `null_space_bounded` | `(n,k)` | n |
| `subspace_angles_bounded` | `(k)` | `min(m,n,p)` |

On success the leading count columns/entries are valid and spare storage is zero.
If k is too small, status 9 reports the required count and the logical result
storage is zeroed in the native bridge. Complex C result buffers publish only on
success and thus preserve their prior contents on this failure. A raw k=0 query
performs the native computation and reports the required count; it is not a
cheap rank estimate. Python convenience methods allocate the maximum capacity
once and return a compact owning copy. Invalid native options report count zero.
Negative C extents are rejected before native execution with outputs unchanged.

## Analytic matrix functions and callbacks

`funm(a,func,derivative=None,separation_tol=None,taylor_max_order=None)` uses the
native clustered Schur-Parlett implementation for finite square orders `1..40`.
It returns complex matrices even for real input. This preserves the native
contract and differs from SciPy's conditional result dtype. `funm_real` is a
**SciFort extension** accepting real input and requiring a numerically real result.

func receives one Python complex scalar and returns a numeric scalar. The optional
derivative receives `(complex_point,integer_order)` and returns the corresponding
complex derivative. These scalar callback conventions differ from SciPy's
vectorized function convention. Actual derivative absence is preserved. Repeated
eigenvalue blocks may require derivatives; nonconvergence remains a native error.
Controls for derivatives, clustering and Taylor order are **SciFort extensions**.
Native clustering tolerance defaults to `1e-10` and must satisfy `0<tol<0.1`.
An explicit higher Taylor order must be in `1..128`; additional block-dependent
conditions are enforced by the native method.

`return_info=True` is a **SciFort extension** returning
`FunmResult(x,commutator_residual)`. This normalized commutation defect is not an
error estimate and does not replace accuracy checks. It remains defined on native
failure in the raw status-bearing interface. No SciPy display or error-estimator
option is substituted by Python.

The C scalar callbacks return int status and receive input real/imaginary doubles,
an optional C integer order, separate real/imaginary result pointers and a
borrowed context. Write both components and return zero. Nonzero callback status
maps to call status 9, suppresses later foreign callbacks and protects all outputs.
C NULL/Python None derivative means actual native absence. Required func cannot
be null. Callback/context storage covers the synchronous call and is never
retained; context may be null and may be mutated. Never unwind foreign exceptions
through Fortran. Python BaseException identity is preserved after native return,
before publishing caller outputs. Nonnumeric/nonscalar returns raise TypeError.
NaN/infinity transport is allowed; the numerical method decides acceptance.
Native same-method reentry/concurrency is not established by these integration
checks; the reusable callback transport has independent reentry/concurrency tests.

## C storage and validation

All C arrays use valid, nonnull, nonoverlapping caller-owned contiguous
column-major buffers, including empty arrays. Scalar output pointers must also
be valid. Complex arrays use interleaved real/imaginary doubles; compiler complex
return layouts and descriptors do not cross C. Native allocations remain inside
Fortran. Character/logical representations are not exposed. Balancing flags are
C ints 0 false, 1 true; other values return status 9 without output writes.
Presence flags preserve native numeric optional defaults. Capacity/pointer
validity and aliasing remain caller obligations. Failed numerical results must
not be read; other real-output failure behavior remains native.

## Validation commands

All 243 generator tests passed on the code used by this batch. Numerical
integration tests cover all 17 methods, independent reference values, projector
and similarity identities, capacity queries, callback failure buffers and native/C
agreement. The four original native programs retain their assertions, including
the mixed-cluster Taylor path that exposed the checked-build abort. Three modules
preserve all executable statements; the fourth changes only two shape-preserving
Taylor product destinations. Imports, signatures and expanded declarations are
preserved across all four modules.

All 12 focused test methods passed in checked and optimized profiles on December
11, 2026. The focused build contains 34 sources; the production plan contains
1,044. All 1,691 generated artifacts passed freshness checking. Static review
preserved 341 existing individual C headers and 4,473 generated Python signatures.
Comment cleanup preserves canonical Fortran syntax trees in 19 native/generated
files after the reviewed Taylor storage fix. The example calculations were run
with the focused compiled owner, without linking unrelated API groups.

The focused tests compile the relevant dependency closure with GNU Fortran/GCC/G++
17.0.0 20261129 (experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 on
Windows. Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. Strict
clients use `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`.

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_analytic_linalg_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_analytic_linalg_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

The full final-state `fpm test` remains required before merge or release.
