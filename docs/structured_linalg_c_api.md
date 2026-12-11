# Toeplitz systems and structured eigenproblems

Eleven manifests generate interfaces for 16 existing native overloads:

| Operations | Native overloads |
| --- | ---: |
| Real/complex rectangular `toeplitz` | 2 |
| `solve_toeplitz`, real/complex coefficients and RHS, vectors/matrices | 8 |
| `eigh_tridiagonal`, `eigvalsh_tridiagonal` | 2 |
| Real/complex `eig_banded`, `eigvals_banded` | 4 |

The adapters import public native generics or procedures. They do not implement
Toeplitz recurrences, eigenvalue algorithms or dense fallback solvers. Source
purpose and constrained-array shape comments cover the public procedures and
their reached private helpers. Toeplitz procedures explicitly declare recursion
after review found no saved numerical state. Eigensolver recursion/storage
behavior remains unchanged; concurrent eigenproblem calls are not established.

## Python examples

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
c = np.array([4., 1., .2])
a = api.linalg.toeplitz(c)
b = np.array([1., 2., 3.])
x = api.linalg.solve_toeplitz(c, b)
info = api.linalg.solve_toeplitz(c, b, return_info=True)
rectangular = api.linalg.toeplitz(c, [99., 2., 3., 4.])

d = np.array([2., 3., 4.])
e = np.array([.1, .2])
w, z = api.linalg.eigh_tridiagonal(d, e, select="i", select_range=(0, 1))
ab = np.array([[0., .1, .2], [2., 3., 4.]])
values = api.linalg.eigvals_banded(ab)
selected, vectors = api.linalg.eig_banded(ab, select="v", select_range=(2.5, 4.5))
```

`toeplitz(c,r=None)` returns shape `(len(c),len(r))`, using `len(c)` columns when
the row is absent. The absent row uses `c` for real inputs or `conjg(c)` for
complex inputs. An explicit row's first entry is ignored arithmetically, but
the native constructor still finite-checks it. Empty row/column axes are allowed.
Inputs must be vectors; no SciPy multidimensional batching is introduced.

`solve_toeplitz` accepts `c` or a tuple `(c,r)` with equal column/row lengths.
The RHS has shape `(n)` or `(n,h)`; both `n=0` and `h=0` are allowed. Every native
real/complex coefficient/RHS combination is exposed, with Python dispatch selecting
the corresponding overload. The native solver can fall back to pivoted dense LU
when its bordering recurrence breaks down, including a zero first diagonal.

`return_info=True` is a **SciFort extension** returning
`ToeplitzSolveResult(x,used_dense)`, with `used_dense` a bool. Raw generated groups
also retain that flag on native failure. `check_finite=True` is the default;
disabling it preserves the native option, including any later numerical checks.
No overwrite option is exposed. Native failures raise `numpy.linalg.LinAlgError`;
raw groups retain status and failure metadata.

## Spectrum selection and storage

`eigh_tridiagonal`/`eigvalsh_tridiagonal` take real vectors `d(n)` and
`e(max(0,n-1))`. Orders zero and one allow an empty offdiagonal. Complex diagonal
input is rejected. Eigenvalues are sorted ascending; eigenvectors are columns.
`eigh_tridiagonal(...,eigvals_only=True)` returns only values.

The banded methods accept real symmetric or complex Hermitian packed bands with
shape `(r,n)`, `r>=1`. With `lower=False`, the diagonal is at row `r-1`, and
`a_band[r-1+i-j,j]=A[i,j]` for `i<=j`. Lower storage puts the diagonal in row zero
and uses `a_band[i-j,j]=A[i,j]` for `i>=j`. Only the authoritative stored matrix
triangle is evaluated; these methods preserve each native backend's finite-check
and padding behavior. They do not introduce the general-band solvers' blanket
finite-check contract.

Selection uses SciPy's `select` and `select_range` names:

| `select` | Meaning |
| --- | --- |
| `"a"` | Full spectrum; `select_range` must be absent |
| `"i"` | Inclusive zero-based index endpoints |
| `"v"` | Value interval `(low,high]`; infinite bounds allowed |

The facade converts index limits to native inclusive one-based indices. It
allocates exactly the index count or a safe `n` capacity for value selection,
then returns the reported selected count without unused capacity. Empty value
selections return empty values and an `(n,0)` eigenvector array. Invalid selectors,
types and Python shapes raise `ValueError`/`TypeError`. Numerical or native call
errors raise `LinAlgError`.

Native `max_iterations` and `eigenvector_method`/`method` options are **SciFort
extensions**. Omitted iteration limits and `tol=None` retain native defaults;
defaults may differ between QL and Sturm paths. `tol` is the native absolute
bisection tolerance and does not promise to control QL convergence. Tridiagonal
eigenvectors accept `auto`, `inverse`, `ql`. `eig_banded` accepts `auto`, `inverse`,
`bulge`, `dense`; `eigvals_banded` accepts `auto`, `sturm`, `bulge`, `dense`.
Method-specific behavior and existing native crossover/fallback policies are
preserved. These are not SciPy LAPACK-driver selections. Banded selection arguments
are keyword-only in this facade. SciPy overwrite, `lapack_driver`, `max_ev` and
`check_finite=False` eigensolver options are not exposed.

## Raw transport and capacities

The aggregate [C header](../include/scifort_generated.h) includes the eleven
generated headers. Numeric arrays are contiguous, column-major and nonoverlapping.
All pointers remain valid/nonnull, including empty or absent-array placeholders.
Complex buffers contain interleaved real/imaginary double pairs. Native logical
inputs and the `used_dense` output use C ints, exactly `0=false`, `1=true`.
No Fortran logical representation or assumed-shape descriptor crosses C.

The raw Toeplitz constructor requires explicit output column extent `m`; its
default zero is appropriate only when the result has zero columns. The facade supplies
`m=len(r)` or `len(c)` when absent. Presence of an empty row is distinct from
absence. Raw constructors and solvers use `has_row` flags without substituting
zero arrays for native defaults.

Eigenvalue capacity `k` and eigenvector-column capacity `j` are independent.
Without selection, both requested capacities must equal `n`; with selection they
must hold the selected count. Native `num_selected` is always requested and remains
available on insufficient-capacity errors. Optional eigenvectors publish only on
success; raw Python results use None for absence/failure. Required real outputs
retain native failure behavior; complex result buffers publish only on success.
The raw default capacities are zero, and callers set appropriate `k`/`j`.
Invalid adapter dimensions, enums or presence flags return status 9 before output
writes. Status 6 reports optional-output allocation errors. Other statuses are
native `linalg_status_*` values. Source shape annotations check named axes and
minima; capacity inequalities and the exact tridiagonal offdiagonal length remain
documented/native-checked relationships.

Generated shape tables cover [tridiagonal spectra](tridiagonal_eigen_shapes.md),
[real banded spectra](banded_eigen_real_shapes.md),
[complex banded spectra](banded_eigen_complex_shapes.md), and Toeplitz
[real/real vectors](toeplitz_rr_shapes.md), [real/real matrices](toeplitz_rr_matrix_shapes.md),
[real/complex vectors](toeplitz_rc_shapes.md), [real/complex matrices](toeplitz_rc_matrix_shapes.md),
[complex/real vectors](toeplitz_cr_shapes.md), [complex/real matrices](toeplitz_cr_matrix_shapes.md),
[complex/complex vectors](toeplitz_cc_shapes.md), [complex/complex matrices](toeplitz_cc_matrix_shapes.md).

## Validation

The ten-test focused batch passed in checked and optimized builds on
December 11, 2026, with GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. Tests cover native/C exact equality for
all 16 overloads, strict C11/C++11 clients, SciPy/NumPy references, mixed categories,
empty inputs/RHS/selections, lower/upper packing, all reviewed
eigensolver methods, repeated eigenvalues, residuals and orthogonality, capacity
failure metadata, nonfinite/invalid inputs, and concurrent Toeplitz solves through
both bordering and dense fallback. Ten original native/dependent test programs
retain their assertions, including dense Hermitian eigenproblems. The additional
empty-banded-spectrum test and the expanded Toeplitz failure-metadata test also
passed separately in both profiles, covering all eleven current test methods.
The Python example above was executed against the focused library. The focused
library contains 30 sources. Other platforms remain unverified locally.
The complete generator suite also passed all 235 tests on this generator state.
Its independent logical-output fixtures compile checked/optimized Fortran with
strict C/C++ clients and test callback exceptions, integer mappings and reentry.
All 1,443 pipeline artifacts passed the final freshness check. The production
source plan contains 966 sources. Static review preserved 283 existing individual
C headers and 4,380 generated Python signatures.

Run both profiles in CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_structured_linalg_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_structured_linalg_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

The complete generator validation command was:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools\cabi_generator\tests -v
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`, both with `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Strict clients use `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`. AST comparison
preserves native numerical statements, imports, signatures and expanded
declarations after the final source comment edits. A full final-state `fpm test`
remains required before merge or release.
