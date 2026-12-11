# Hessenberg, polar, pseudoinverse and matrix exponential interfaces

Four Python groups and fourteen manifests generate C and Python interfaces for
the following existing native overloads:

| Native generic | Real/complex overloads | Python method |
| --- | ---: | --- |
| `hessenberg` | 2 | `api.linalg.hessenberg` |
| `polar` | 2 | `api.linalg.polar` |
| `pinvh` | 4, including batches | `api.linalg.pinvh` |
| `expm` | 4, including batches | `api.linalg.expm` |
| `expm_frechet` | 2 | `api.linalg.expm_frechet` |

The adapters call the public native generics. They do not implement Householder
reduction, polar rotations, spectral pseudoinverses, Pade approximation or Frechet
derivative algorithms. Native changes in this batch are documentation only.

## Python example

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[2., .2], [.2, 3.]])
h, q = api.linalg.hessenberg(a, calc_q=True)
u, p = api.linalg.polar(a)
inverse, rank = api.linalg.pinvh(a, return_rank=True)
exponential = api.linalg.expm(a)
batch = api.linalg.expm(np.stack((a, a / 2)))
exp_a, derivative = api.linalg.expm_frechet(a, np.eye(2))
diagnostics = api.linalg.expm_frechet(a, np.eye(2), return_info=True)
```

`hessenberg(a,calc_q=False)` returns upper Hessenberg `h`; requesting `q` returns
`(h,q)` with `a=q@h@q.conj().T`. Both arrays have shape `(n,n)`. Order zero is
allowed. The implementation finite-checks all entries. No overwrite or
`check_finite=False` option is exposed.

`polar(a,side="right")` returns `(u,p)` with `a=u@p`; `side="left"` uses `a=p@u`.
For rectangular input `(m,n)`, `u` has shape `(m,n)` and `p` has shape `(n,n)` or
`(m,m)`, respectively. Native limits are `m,n>=1`, `min(m,n)<=64` and
`max(m,n)<=256`. Rank-deficient inputs use the native deterministic orthonormal
completion. The positive-semidefinite factor can be compared with SciPy; nullspace
choices for `u` need not be identical. All entries must be finite.

`polar(...,return_info=True)` is a **SciFort extension** returning
`PolarResult(u,p,residual,orthogonality)` from native diagnostics. `max_sweeps=None`
retains the native default of 120; specifying it is also a SciFort extension.

`pinvh` accepts real symmetric or complex Hermitian matrices. Negative eigenvalues
are retained according to their absolute magnitudes, so indefinite matrices are
supported. Native thresholds are `atol+rtol*max(abs(eigenvalues))`, defaulting to
`atol=0` and `rtol=n*epsilon`. Values at or below the threshold are discarded.
`return_rank=True` returns `(inverse,rank)`. Order zero is allowed.

`lower=True` is the default authoritative triangle. With `check_finite=True`,
all entries, including the unused triangle, are checked. Disabling that initial
check retains downstream native triangle checks. `max_iterations=None` retains
the eigensolver default; this explicit control is a **SciFort extension**.

`expm` returns the native Pade matrix exponential and permits order zero.
`return_info=True` is a **SciFort extension** returning `ExpmResult(x,scalings)`;
the native scaling count is zero for the diagonal shortcut or an empty matrix.
It is available for single matrices; batch results set `scalings=None` because
the native batch API does not report counts.

`expm_frechet(a,e,compute_expm=True)` returns `(exp_a,frechet)` or just `frechet`
when `compute_expm=False`. The flag selects the Python result; the native
derivative algorithm always computes the exponential internally. Mixed real and
complex coefficient/direction inputs select the complex native overload.
Overlapping coefficient/direction inputs are copied apart in this facade,
allowing the common `expm_frechet(a,a)` case.

The native derivative supports orders `1..48` and finite square matrices of the
same order. `tol` must be finite and positive; absence retains `8*epsilon`.
`max_terms` must be positive; absence retains 120. These controls are **SciFort
extensions**. `return_info=True` is another SciFort extension returning
`FrechetResult(expm,frechet,terms,scalings)`, with `.expm=None` when not requested.
Iteration/scaling metadata is the native result, including on raw failure calls.
SciPy method-selection and arbitrary batch/broadcast dimensions are not exposed
for this method.

## Batch geometry and errors

`expm` and `pinvh` accept rank-three input `(batch,n,n)`, matching their native
batch-first convention. Matrix axes must be square. `expm` permits an empty batch;
`pinvh` requires at least one member but permits `(batch,0,0)`. Pseudoinverse ranks
are a vector of length `batch`; thresholds and selectors are shared scalars.
No additional leading batch dimensions or broadcasting are introduced.

Both native batch APIs abort on their first failed member and clear every native
result matrix; pseudoinverse ranks are cleared together. The facade raises
`numpy.linalg.LinAlgError` on native failure. Python type/rank/geometry validation
raises `TypeError` or `ValueError`. Raw groups retain status and failure metadata.
Real output buffers retain native clearing behavior; complex output publication
is success-only, preserving caller buffers on failure.

## Raw C and generated Python

The [aggregate header](../include/scifort_generated.h) includes all fourteen new
headers. Each C symbol is `scifort_<manifest-name>_f64`. Arrays are contiguous,
column-major, caller-owned and nonoverlapping. Valid nonnull pointers are required
even for empty or absent output buffers. Complex arrays use interleaved
real/imaginary double pairs. No native Fortran descriptor or logical layout
crosses C. Logical inputs are C ints, exactly `0=false`, `1=true`.

Raw polar calls take explicit PSD output order `k`: use `k=n` for right or `k=m`
for left decomposition. The raw default `k=0` is invalid for valid polar input;
the facade supplies the reviewed side-dependent size. The source prototype checks
named axes and minima, while side-dependent equalities and algorithm limits are
documented and checked by native code.

Raw Hessenberg calls select optional `q` with `want_q=0/1`. Its buffer must still
be valid/full-sized when deselected. Absence and native failure preserve it;
raw Python returns None in those cases. Promoted native optional rank, scaling,
iteration and polar-diagnostic outputs are always requested through C. Their
ordinary native failure metadata is retained. Optional scalar input flags
preserve the difference between absence and an explicitly supplied value.

Adapter dimension/enum/flag errors return status 9 before output writes. Optional
Hessenberg output allocation errors return status 6. Other statuses are native
`linalg_status_*` values. Numeric outcomes and overflow behavior remain native
contracts; the binding layer does not expand algorithm limits or change methods.

Native public constants `polar_max_min_dimension`, `polar_max_max_dimension` and
`expm_frechet_max_order` remain Fortran-public constants. Their values are documented
above; generated C/Python constant accessors are not implemented by this batch.

Generated shape tables are available for [real Hessenberg](hessenberg_real_shapes.md),
[complex Hessenberg](hessenberg_complex_shapes.md), [real polar](polar_real_shapes.md),
[complex polar](polar_complex_shapes.md), [real pseudoinverse](pinvh_real_shapes.md),
[complex pseudoinverse](pinvh_complex_shapes.md), [real pseudoinverse batches](pinvh_real_batch_shapes.md),
[complex pseudoinverse batches](pinvh_complex_batch_shapes.md), [real exponential](expm_real_shapes.md),
[complex exponential](expm_complex_shapes.md), [real exponential batches](expm_real_batch_shapes.md),
[complex exponential batches](expm_complex_batch_shapes.md),
[real Frechet derivative](expm_frechet_real_shapes.md) and
[complex Frechet derivative](expm_frechet_complex_shapes.md).

## Validation

All eleven focused interface tests passed in checked and optimized builds on
December 11, 2026, with GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. They cover every overload with exact
native/C comparisons and strict C11/C++11 clients; reconstruction, orthogonality,
rank thresholds, indefinite and rank-deficient inputs, empty axes, batch clearing,
native caps/options, nonnative-endian/layout conversion, mixed directions,
failure canaries and native diagnostics are exercised. Six original/dependent
native test programs retain their assertions. The focused source plan has 36
sources; the exponential-condition program additionally compiles its existing
native module. Concurrent calls and other platforms were not validated here.
All 1,499 generated pipeline artifacts passed the final freshness check. The
production source plan contains 984 sources. Static review preserved 294 existing
individual C headers and 4,396 generated Python signatures. The Python example
above was executed against the focused library.

The native audit preserves executable statements, imports, signatures and
expanded declarations across all five modules. Generator implementation is
unchanged, so its existing 235-test checkpoint still applies; those tests were
not repeated for consuming configuration and documentation changes. A full
final-state `fpm test` remains required before merge or release.

Run the focused profiles in CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_matrix_methods_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_matrix_methods_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Clients use `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`.
