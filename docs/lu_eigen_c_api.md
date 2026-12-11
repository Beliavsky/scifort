# Rectangular LU and general eigenvalue interfaces

Eight consuming manifests generate C and Python adapters for eighteen existing
native overloads. They import the public Fortran generics directly; no numerical
factorization or eigensolver is implemented in a bridge or Python facade.

| Family | Operations | Native overloads |
| --- | --- | ---: |
| Rectangular LU | `lu`, `lu_indices`, `lu_permuted`, real/complex | 6 |
| Ordinary general eigenproblems | `eig`, `eigvals`, real/complex | 4 |
| Generalized eigenproblems | `eig`, `eigvals`, all four real/complex input pairs | 8 |

The manifests are `lu_real`, `lu_complex`, `eig_real`, `eig_complex`, and
`generalized_eig_rr`, `generalized_eig_rc`, `generalized_eig_cr`,
`generalized_eig_cc`, under `bindings/cabi_config`. Generated headers are included
by [scifort_generated.h](../include/scifort_generated.h). Existing C symbols and
the earlier `api.linalg` helper methods are preserved.

## Python conventions

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[2., 1.], [5., 3.], [1., 2.]])
p, l, u = api.linalg.lu(a)
indices, l, u = api.linalg.lu(a, p_indices=True)
pl, u = api.linalg.lu(a, permute_l=True)

a = np.array([[1., -2.], [2., 1.]])
b = np.diag([2., 1.])
w, vl, vr = api.linalg.eig(a, b, left=True, right=True)
homogeneous = api.linalg.eigvals(a, b, homogeneous_eigvals=True)
```

LU accepts rectangular, singular and empty matrices. The returned permutation
matrix satisfies `a = p @ l @ u`. Zero-based `indices` satisfy
`a = l[indices, :] @ u`; `permute_l=True` returns `(pl,u)` and takes precedence
over `p_indices`. Singular or tied pivots may yield different valid factors from
SciPy. Correctness is established by reconstruction and triangular structure.

`eig` follows the selected left/right result tuple order `(w,vl,vr)`; either
vector result may be omitted, and selecting neither returns just `w`.
`eigvals` calls the value-only native generic. Real inputs can have complex
eigenvalues and eigenvectors. Left vectors satisfy `a.conj().T @ vl = vl*w.conj()`
in ordinary problems. Eigenvalue order is unspecified and vector phases are
arbitrary. Matrix order is limited to **0 through 40**, matching the existing
native solvers. Generalized singular pencils can fail even when some entries
would individually define finite or infinite eigenvalues.

For generalized problems, homogeneous output has shape `(2,n)` with rows
`alpha,beta` and satisfies `beta * (a @ vr) = alpha * (b @ vr)`.
Zero beta with nonzero alpha represents an infinite eigenvalue. Ordinary
homogeneous output uses the native eigenvalues and a row of ones.
The generalized `method="auto"`, `"iterative"`, `"inverse"` option is a
**SciFort extension**; selecting a method for an ordinary problem is rejected.
Backend convergence limits and numerical behavior remain native contracts.

Input copies normalize layouts and byte order. Output arrays are caller-owned.
Convenience methods raise `numpy.linalg.LinAlgError` on native failure. Raw
generated groups remain available on `api` for statuses and explicit buffers.
This batch does not establish checked concurrent-call support for the general
eigensolver dependency chain; serialize these eigenvalue calls pending that review.

## C contracts

Arrays are contiguous, column-major and nonoverlapping. Complex elements use
consecutive real/imaginary doubles. All array and scalar output pointers must be
valid and nonnull, including empty and deselected buffers. No native descriptor,
character representation or Fortran logical crosses C.

LU uses `a(m,n)`, `l(m,k)`, `u(k,n)` with `k=min(m,n)`, `p(m,m)` or `perm(m)`;
`pl(m,k)` combines the permutation with L. All extents may be zero. Native
permutation indices are **one-based**, unlike the Python facade.
The `check_finite` enumeration is exactly `0=false`, `1=true`.

Eigenproblems require square `a(n,n)` and, when supplied, `b(n,n)`. Eigenvalues
and homogeneous outputs have length `n`; eigenvector buffers have shape `(n,n)`.
Presence flags for each optional output accept exactly 0 or 1. Selected optional
outputs publish only on native success; absence and failure preserve caller
buffers. Python reports those optional results as `None`. Complex required
outputs also retain the generator's existing success-only publication contract.
The generalized method enumeration is `0=auto`, `1=iterative`, `2=inverse`.

Adapter validation returns status 9 before output writes; optional-output
allocation failure returns status 6. Other statuses come from the native API.
Raw dimension and per-argument contracts are recorded in the generated
`docs/lu_*_shapes.md`, `docs/eig_*_shapes.md` and
`docs/generalized_eig_*_shapes.md` files.

## Validation and remaining batch work

`bindings/python/tests/test_lu_eigen_c_api.py` checks all eighteen overloads,
native/C exact agreement, strict C11/C++11 clients, independent SciPy references,
reconstruction, left/right residuals, all generalized input categories, optional
output selections, empty arrays, infinite eigenvalues, invalid shapes/nonfinite
values and failure canaries. Existing ordinary/generalized eigenvalue native test
programs retain their assertions.

Local checks on December 11, 2026 used GNU Fortran/GCC/G++ 17.0.0 20261129
(experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. Eight interface
tests passed together in each profile; the original LU/determinant/inverse
program also passed all 2,416 native cases in each profile. The focused library
build includes 31 dependency-ordered sources. Checked flags were
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were `-O3`, both with
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. Strict C/C++ callers
used `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`.
AST review preserved native executable statements, imports, signatures and
expanded declarations. Existing public C declarations are unchanged.

The full Fortran run begun before these generated adapters were added completed
successfully on December 11, 2026. It does not establish full-suite coverage of
this new build state. A full final-state run remains required before merge or
release. The generator's 224-test checkpoint and refreshed 1,351-artifact
freshness check also passed before the Hermitian input-array extensions.

The next part of the dense eigenvalue batch is symmetric/Hermitian `eigh` and
`eigvalsh`, including generalized definite problems and index/value selections.
That requires reusable optional numeric input-array and fixed-shape selector
support in the generator. Checked concurrent general eigensolver dependencies
also remain to be reviewed.

Run the interface tests in CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_lu_eigen_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_lu_eigen_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```
