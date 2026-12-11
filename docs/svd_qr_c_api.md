# SVD and QR interfaces

Twenty-seven native real/complex overloads have generated C and Python adapters.
They call the public Fortran generics in `scifort_linalg_svd` and
`scifort_linalg_qr`; the interface layer contains no decomposition algorithm.

| Family | Operations | Native overloads |
| --- | --- | ---: |
| SVD | `svd`, `svdvals`, `cond2`, `matrix_rank`, `pinv`, `svd_lstsq`, real `diagsvd` | 13 |
| QR | `qr`, `qr_factor`, `qr_unpack`, vector/matrix `qr_solve` and `lstsq` | 14 |

The six manifests under `bindings/cabi_config` are `svd_real`, `svd_complex`,
`qr_real`, `qr_complex`, `qr_real_matrix` and `qr_complex_matrix`. Their generated
headers are included by [scifort_generated.h](../include/scifort_generated.h).
Existing C symbols and earlier `api.linalg` helpers retain their signatures.

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)  # path to the built SciFort shared library
a = np.array([[1., 2.], [3., 5.], [7., 11.]])
u, s, vh = api.linalg.svd(a, full_matrices=False)
q, r, pivots = api.linalg.qr(a, mode="economic", pivoting=True)
fit = api.linalg.lstsq(a, np.ones(3))
factor = api.linalg.qr_factor(a, pivoting=True)
x = api.linalg.qr_solve(*factor, np.ones(3))
```

`svd` supports full/economy factors and `compute_uv=False`. `qr` supports `full`
and `economic`; with pivoting its permutation is zero-based and satisfies
`a[:, pivots] = q @ r`. Compact factors are caller-owned NumPy arrays, with
`pivots=None` when pivoting was disabled. Complex inputs select the complex
overload; a complex right-hand side also selects complex least squares.

`lstsq` intentionally returns `LeastSquaresResult(x, rank)`, rather than SciPy's
four-field tuple. The adapter does not calculate residuals or singular values
in another solve. Its `method="auto"`, `"qr"` or `"svd"` selector is a
**SciFort extension**. Native defaults remain authoritative when `cond`, `rtol`,
`tol`, `rcond` or `max_sweeps` is omitted; explicit zero remains present.
`pinv` exposes a relative cutoff and optional rank, without an absolute-cutoff
option. `matrix_rank`, `cond2`, `svd_lstsq`, `qr_factor`, `qr_unpack` and `qr_solve`
are **SciFort extensions** to this SciPy-style facade.

New convenience methods raise `numpy.linalg.LinAlgError` on native failure.
Earlier forwarded helpers retain their existing result/status behavior.
The six raw generated groups remain accessible on `api` for explicit output
buffers, selection flags and native integer statuses.

## C buffers, dimensions and errors

All buffers use contiguous column-major storage and must not overlap. Complex
values use consecutive real/imaginary double pairs, including complex outputs.
Every pointer must be valid and nonnull, including absent output buffers and
empty arrays. No Fortran descriptor, logical representation or character value
crosses the ABI.

For `a(m,n)`, SVD needs `k=min(m,n)`. Economy factors have `u(m,k)` and
`vh(k,n)`; full factors have `u(m,m)` and `vh(n,n)`. QR needs `q(m,qcols)` and
`r(qcols,n)`, with `qcols=m` or `min(m,n)`. Compact `tau` has length `min(m,n)`.
QR solves require `m>=n>=1`, `tau(n)` and a one-based permutation of length `n`.
Matrix right-hand sides have shape `(m,h)` and solutions `(n,h)`; `h=0` is
permitted. Ordinary decompositions require positive matrix dimensions.
`diagsvd` permits empty extents, with `size(s)=min(m,n)`.

Presence flags accept exactly zero or one. `has_* = 0` omits a scalar argument
from the native call, ignoring its by-value placeholder. `want_rank` and
`want_pivots` control actual native output presence. Selected optional outputs
publish only on native success; absence and failure preserve their buffers.
Python represents those absent/unsuccessful optional results as `None`.
Other output behavior follows the native procedure, including on failure.

Adapter validation errors return status 9 before changing outputs; optional
output allocation failure returns status 6. Native statuses are otherwise
preserved. The `lstsq` method enumeration is `0=auto`, `1=qr`, `2=svd`.
The generated per-family shape documents record individual argument contracts:
[real SVD](svd_real_shapes.md), [complex SVD](svd_complex_shapes.md),
[real QR](qr_real_shapes.md), [complex QR](qr_complex_shapes.md),
[real matrix solves](qr_real_matrix_shapes.md), and
[complex matrix solves](qr_complex_matrix_shapes.md).

## Validation

The focused test module is `bindings/python/tests/test_svd_qr_c_api.py`.
It covers SciPy/NumPy references, reconstruction and orthogonality, deficient
ranks and cutoffs, full/economy layouts, vector/matrix/empty right-hand sides,
complex values, optional-output canaries, invalid inputs and concurrent calls.
Independent native/C exact comparisons and strict C11/C++11 clients exercise
all 27 overloads. Existing native SVD/QR test programs retain their assertions.

The December 11, 2026 local checks used GNU Fortran/GCC/G++ 17.0.0
20261129 (experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
All twelve interface tests passed in each profile: the first ten together,
then the two external-client/native-agreement tests. Checked Fortran flags were
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags were `-O3`.
Both also used `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C/C++ clients used `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`.
Two dependent BVP singular-term/reentry tests passed with runtime checks.
The complete generator suite passed all 222 tests, and readonly regeneration
confirmed all 1,319 pipeline artifacts were current. Native AST review confirmed
unchanged numerical statements, imports, argument lists and expanded declarations.

A full `fpm test` run began at the `52425c1` numerical/generated source state.
It completed successfully on December 11, 2026. It does not cover subsequently
added adapters or the adapter declaration fix below. Final-state full-suite
verification remains required before merge or release.

A repeated checked concurrent regression subsequently exposed an intermittent
nonrecursive guard in the generated QR adapter itself. Reviewed SVD/QR manifests
now opt into the generator's `recursive_adapter` policy. It changes the Fortran
adapter declaration while preserving C signatures and all numerical statements.
The generator's independent deterministic callback-free reentry fixture passed
both profiles. After regeneration all twelve consuming interface tests passed
again in each profile, including a strengthened four-thread concurrency check
with sixteen 60-by-12 matrix problems and synchronized starts. Review confirmed
that the generated source changes only the 27 adapter recursion attributes.
The complete generator suite subsequently passed all 224 tests, and the refreshed
1,351-artifact pipeline check passed. This is the generator state containing the
recursive-adapter policy, before the Hermitian input-array extensions.

Run both interface profiles from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_svd_qr_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_svd_qr_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```
