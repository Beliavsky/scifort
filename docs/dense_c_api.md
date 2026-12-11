# Dense solves, reusable factors, determinants and inverses

Six consuming manifests generate adapters for 22 existing native overloads.
They call public generics in `scifort_linalg_dense` and `scifort_linalg_det_inv`;
the interface layer contains no substitution, elimination or Cholesky algorithm.

| Operations | Real/complex native overloads |
| --- | ---: |
| `solve_triangular`, vector/matrix right-hand sides | 4 |
| `lu_factor` | 2 |
| `lu_solve`, vector/matrix right-hand sides | 4 |
| `cholesky`, `cho_factor` | 4 |
| `cho_solve`, vector/matrix right-hand sides | 4 |
| `det`, `inv` | 4 |

Configuration is in `bindings/cabi_config/dense_real.json`, `dense_complex.json`,
`dense_real_matrix.json`, `dense_complex_matrix.json`, `det_inv_real.json` and
`det_inv_complex.json`. Generated headers are included by
[scifort_generated.h](../include/scifort_generated.h).

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[4., 1.], [1., 3.]])
b = np.array([1., 2.])
lu, piv = api.linalg.lu_factor(a)
x = api.linalg.lu_solve((lu, piv), b)
factor = api.linalg.cho_factor(a, lower=True)
y = api.linalg.cho_solve(factor, b)
upper = api.linalg.cholesky(a)
z = api.linalg.solve_triangular(upper, b, trans="T")
determinant = api.linalg.det(a.astype(complex))
inverse = api.linalg.inv(a)
```

`trans` accepts `0/1/2` or `N/T/C` (case-insensitive), for normal, transpose and
conjugate-transpose systems. The generated C enumeration is `0=N`, `1=T`, `2=C`.
`lower=False` chooses the upper triangle; `unit_diagonal=True` replaces its
diagonal arithmetically with ones. Vector and matrix right-hand sides have
shapes `(n)` and `(n,h)`; the latter permits `h=0`.

`lu_factor` returns packed unit-lower/upper factors and **zero-based row swaps**.
These are not the final row permutation returned by `lu(...,p_indices=True)`.
Each pivot satisfies `i<=piv[i]<n`. `lu_solve` converts these indices back to the
native one-based convention. Factors remain caller-owned NumPy arrays and can
be reused without hidden handles. Complex right-hand sides select complex
solves even when factors are real.

`cholesky` returns a clean triangular factor. `cho_factor` returns `(factor,lower)`
with the unused triangle zero, unlike SciPy's unspecified unused factor storage.
`cho_solve` accepts that pair. Other operations return arrays directly, except
`det`, which returns a Python float or complex scalar.

Native factorization/solve routines require nonempty square matrices. Packed LU
factorization requires nonsingular input; singular input raises `LinAlgError`,
rather than SciPy's singular-factor warning. Rectangular and singular LU
decompositions remain available through the [earlier LU interface](lu_eigen_c_api.md).
`det` and `inv` permit empty square matrices: their determinant is one and inverse
is empty. A singular determinant is zero; a singular inverse fails.

Native triangular and Cholesky routines finite-check **all** input entries,
including arithmetically unused triangles or replaced diagonals. Overwrite and
`check_finite=False` options are not exposed for these methods. `det`/`inv`
forward their native `check_finite` option; disabling its initial check does not
prevent downstream native checks from rejecting nonfinite arithmetic.

Native failures raise `numpy.linalg.LinAlgError`. Python rank, pivot and selector
validation raises `ValueError`/`TypeError`. Raw generated groups retain integer
statuses and explicit output-buffer control. Existing C symbols and earlier
Python method signatures are preserved.

## C buffers and complex scalars

Arrays are contiguous, column-major and nonoverlapping, with valid nonnull
pointers even for empty buffers. Logical options use exactly `0=false`, `1=true`.
Coefficient/factor matrices have shape `(n,n)`; pivot arrays have shape `(n)`.
Solutions match the right-hand-side shape. Native row-swap indices are one-based
and satisfy `i<=ipiv(i)<=n` for `i=1..n`.

Complex arrays use real/imaginary double pairs. A complex determinant is a
**scalar value transported through a double buffer of shape (2)**, real first,
imaginary second. The generated Fortran adapter constructs/extracts a local
native complex scalar; compiler complex layouts do not cross C.
Complex outputs publish only on status zero; failure preserves their buffers.
Required real/integer outputs retain native failure behavior. Adapter dimension
or option errors return status 9 before output writes. Other statuses are native
`linalg_status_*` values.

Python complex scalar results are `complex`. Optional caller storage for a raw
complex determinant is a writable, aligned, native-endian zero-dimensional
`complex128` array, passed as `out={"value": buffer}`. The returned value remains
a Python complex, and unsuccessful calls preserve the supplied buffer.

Per-entry geometry is generated in [real vector/factor shapes](dense_real_shapes.md),
[complex vector/factor shapes](dense_complex_shapes.md),
[real matrix solves](dense_real_matrix_shapes.md),
[complex matrix solves](dense_complex_matrix_shapes.md),
[real determinant/inverse shapes](det_inv_real_shapes.md), and
[complex determinant/inverse shapes](det_inv_complex_shapes.md).

## Reentry and validation

The 28 reached native dense/LU/determinant procedures now explicitly declare
recursion after review found no saved local numerical state. New adapters and
the earlier rectangular LU adapters opt into generated recursive declarations.
Numerical statements, imports, signatures and expanded declarations are preserved.
This also supports checked concurrent calls through these reviewed paths; it
does not establish reentry for every eigenvalue or other backend dependency.

All ten interface tests passed in both checked and optimized builds on
December 11, 2026, with GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. They cover all 22 overloads with
native/C exact comparisons and strict C11/C++11 clients, reference solutions,
factor reconstruction, all transpose modes, unit diagonals, mixed right-hand
sides, empty RHS columns, empty/singular determinants, complex scalar canaries,
invalid inputs, original native assertions and synchronized concurrent calls.

Checked flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were
`-O3`, both with `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C/C++ clients used `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`.
The focused library contains 23 sources; the production source plan contains 950.
Four affected Hermitian and LU/eigenvalue integration checks also passed in a
checked build. The Python example above was executed against the focused library.
All 1,383 generated pipeline artifacts passed the freshness check; static review
preserved 273 existing individual C headers and 4,338 generated Python signatures.
The complete generator suite passed 232 tests; the final complex-scalar shape
documentation checks also passed separately after their fixture was extended.

The shared native reentry change passed its full `fpm test` checkpoint on
December 11, 2026. That run began before these generated adapters were emitted
and before later packed-band/structured interface source changes. It does not
verify those later adapters. A full final-state run remains required before merge
or release.

Run focused tests in CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_dense_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_dense_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```
