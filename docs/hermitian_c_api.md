# Symmetric and Hermitian eigenvalue interfaces

Four generated adapters call the existing real/complex `eigh` and `eigvalsh`
generics in `scifort_linalg_dense_eigen`. They cover standard and generalized
definite problems, full spectra, inclusive index selections, half-open value
selections and independent output capacities. No eigensolver is implemented in
the C adapters or Python facade.

The consuming manifests are
[hermitian_real.json](../bindings/cabi_config/hermitian_real.json) and
[hermitian_complex.json](../bindings/cabi_config/hermitian_complex.json).
Generated [real](../include/scifort_generated_hermitian_real.h) and
[complex](../include/scifort_generated_hermitian_complex.h) headers are included
by [scifort_generated.h](../include/scifort_generated.h). Readable native array
constraints and literal selector declarations are retained in
[linalg_dense_eigen.f90](../src/linalg_dense_eigen.f90).

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[2., .25], [.25, 4.]])
b = np.diag([1., 2.])
w, z = api.linalg.eigh(a)
selected = api.linalg.eigvalsh(a, subset_by_index=[0, 0])
values, vectors = api.linalg.eigh(a, b, type=1, subset_by_value=(0., 3.))
```

`eigh` returns `(w,z)`, with ascending eigenvalues and eigenvectors by column.
`eigvals_only=True` and `eigvalsh` call the native value-only generic. Inputs are
two-dimensional matrices; real/complex mixed A/B inputs select the complex
overload. Noncontiguous and nonnative-byte-order arrays are normalized by the
existing Python transport.

`subset_by_index=[first,last]` uses inclusive **zero-based** indices, converted
to the native one-based selector. Value selection is **(low,high]**, including
infinite bounds but rejecting NaNs, equal/reversed bounds and complex endpoints.
The two selectors are mutually exclusive. Value mode uses a safe capacity of
the matrix order, then returns exactly the native selected count. Empty full
spectra and empty value-selected spectra are supported.

Optional B must be positive definite. Generalized `type` follows the native
and SciPy convention:

| Type | Equation | Eigenvector normalization |
| --- | --- | --- |
| 1 | `A Z = B Z diag(w)` | `Z^H B Z = I` |
| 2 | `A B Z = Z diag(w)` | `Z^H B Z = I` |
| 3 | `B A Z = Z diag(w)` | `Z^H inv(B) Z = I` |

Without B the problem is standard, with Euclidean-orthonormal eigenvectors.
`lower=True` selects the lower input triangle, otherwise the upper triangle.
Only the selected triangle is inspected by native code. This differs from
SciPy's default whole-array finite check: NaNs in the unused triangle are ignored.
No `check_finite=False`, overwrite or LAPACK-driver option is exposed. Native
code computes the full spectrum before optional selection.

`max_iterations` is a **SciFort extension** selecting the native QL iteration
limit. Omission preserves the native default 120; explicit values must be at
least one. Numerical/native failures raise `numpy.linalg.LinAlgError`; Python
geometry and selector validation raises `ValueError` or `TypeError`.

These interfaces do not yet establish checked concurrent-call support through
the Hermitian backend dependency chain. Serialize these calls pending review.
Existing `api.linalg` methods and C symbols retain their signatures.

## C arrays and native failure metadata

The C ABI uses contiguous column-major buffers, explicit extents, interoperable
scalars and complex real/imaginary double pairs. Buffers must not overlap. Every
array/scalar pointer must be valid and nonnull, including empty or deselected
arrays. Native descriptors, characters and logical representations stay inside
Fortran.

| Argument | Required logical shape or meaning |
| --- | --- |
| `a`, supplied `b` | `(n,n)`, with `n>=0` |
| `w` | `(k)` eigenvalue capacity |
| selected `z` | `(n,j)` eigenvector capacity |
| `subset_by_index` | `(2)` inclusive one-based endpoints |
| `subset_by_value` | `(2)` lower-exclusive/upper-inclusive endpoints |
| `num_selected` | required scalar count, including native capacity errors |

The explicit selector extents `p` and `q` must equal two, even when absent.
Presence flags for B and selectors are exactly 0 absent or 1 present. Their
buffers remain full-sized when absent, but values are not read or decoded.
Scalar `max_iterations`/`problem_type` presence flags similarly preserve native
defaults; ignored by-value placeholders are still supplied to C.
`lower` is `0=false`, `1=true`.

Full mode requires `k=n`. Index mode requires `k=last-first+1`, with
`1<=first<=last<=n`. When vectors are selected in these modes, `j=k`.
In value mode, with `s` selected values, require `k>=s` and selected-vector
capacity `j>=s`; capacities may differ. Successful unused tail elements are zero.
Raw native count is always available. Unlike a presence-controlled optional
output, `num_selected` is passed on every native call, preserving its error
metadata. A value-mode insufficient-capacity call returns status 1 and the
required count; count is normally zero when validation fails before selection.
Inspect status before interpreting unsuccessful results.

`want_z` selects native vector presence. Optional vectors publish only on native
success; absence and failure preserve supplied vector buffers, and Python raw
results report `z=None`. Required real eigenvalue outputs retain native failure
behavior, including zero initialization. Invalid adapter extents/flags return
status 9 before output writes; selected-vector allocation failure returns 6.
Other statuses come from the native API.

The raw groups `api.hermitian_real` and `api.hermitian_complex` expose these
statuses, buffers and independent capacities. Detailed per-entry contracts are
in [real shapes](hermitian_real_shapes.md) and
[complex shapes](hermitian_complex_shapes.md).

## Generator features and validation

This integration uses reusable `explicit_input_shapes`, broadened numeric
`optional_arrays` and `required_optional_outputs` policies. Literal native
selector extents are checked against configuration. No redundant shape comments
are added to their explicit declarations. Constrained assumed-shape dummies
retain readable shapes and reviewed prototype annotations.

All nine focused interface tests passed in both checked and optimized builds
on December 11, 2026, using GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. Checks include independent SciPy
values, generalized residuals/normalizations, all real/complex input pairs,
triangle selection, endpoints, duplicates, empty results, failure counts,
independent capacities and canaries. Native/C exact comparisons and strict
C11/C++11 clients exercise all four overloads. Existing native dense-eigenvalue
and value-selection programs retain their assertions.

Checked Fortran flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized
flags were `-O3`, both with `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C/C++ clients used `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`.
AST review preserves native numerical statements, imports, signatures and
expanded declarations. Final changes to native source after those tests are
documentation only. The full generator suite passed all 228 tests; the focused
compiled library contains 20 dependency-ordered sources. Review also preserved
271 existing individual C headers and 4,334 existing generated Python method
signatures. A final read-only pipeline check confirmed all 1,359 generated
artifacts were current on the main branch. The earlier full Fortran checkpoint predates these adapters;
a full final-state run is still required before merge or release.

Run focused tests from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_hermitian_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_hermitian_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```
