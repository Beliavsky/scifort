# Packed-band solvers and reusable factors

Four reviewed manifests generate C and Python interfaces for all 20 overloads in
`scifort_linalg_banded`. Real and complex coefficients support vector and matrix
right-hand sides. Adapters call the public native generics; no numerical solver
is duplicated in the binding layer.

| Native generic / Python method | Real/complex overloads |
| --- | ---: |
| `solve_banded` | 4 |
| `lu_factor_banded` | 2 |
| `lu_solve_banded` | 4 |
| `solveh_banded` | 4 |
| `cholesky_banded` | 2 |
| `cho_solve_banded` | 4 |

Reusable band LU factorization/solving is a **SciFort extension**. The other
Python names follow SciPy's compact-band and triangle conventions. Overwrite,
batched leading dimensions and `check_finite=False` are not exposed.

## Python example

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
# A = [[4, 1, 0], [1, 4, 1], [0, 1, 4]].
ab = np.array([[0., 1., 1.], [4., 4., 4.], [1., 1., 0.]])
b = np.array([1., 2., 3.])
x = api.linalg.solve_banded((1, 1), ab, b)
factor = api.linalg.lu_factor_banded((1, 1), ab)
y = api.linalg.lu_solve_banded(factor, b, trans="T")
upper_band = ab[:2]
cb = api.linalg.cholesky_banded(upper_band)
z = api.linalg.cho_solve_banded((cb, False), b)
w = api.linalg.solveh_banded(upper_band, b)
```

For general bands, `ab[u+i-j,j]=A[i,j]` with zero-based Python indices. Its shape
is `(l+u+1,n)`, with `n>=1` and `0<=l,u<n`. Reusable LU uses extended storage
`(u+2*l+1,n)` to retain pivot fill; its diagonal is at zero-based row `u+l`.
Do not feed compact input storage to `lu_solve_banded`.

`lu_factor_banded` returns `BandedLUFactor(lu,pivots,lower,upper)` with caller-owned
arrays. Pivots record **zero-based row swaps**, satisfying
`i<=pivots[i]<=min(n-1,i+l)`. They are not a final permutation. The solve method
accepts this result or a four-element tuple with those fields. It translates
indices to the native one-based convention. `trans` accepts `0/1/2` or `N/T/C`,
case-insensitively, for normal, transpose or conjugate-transpose solves.

Positive-definite bands store one triangle with shape `(bw+1,n)`, `0<=bw<n`.
With `lower=True`, the diagonal is the first row and
`ab[i-j,j]=A[i,j]` for `i>=j`; upper storage puts the diagonal in the last row and
uses `ab[bw+i-j,j]=A[i,j]` for `i<=j`. Cholesky factors retain the same storage
and triangle selection. Pass `(factor,lower)` to `cho_solve_banded`.

Right-hand sides and solutions have shape `(n)` or `(n,h)`, including `h=0`.
Complex right-hand sides promote real bands/factors to the complex native solve.
Noncontiguous and nonnative-endian inputs are converted by the generated runtime.
Native failures raise `numpy.linalg.LinAlgError`; Python shape/type/selector
validation raises `ValueError` or `TypeError`. All input entries, including unused
band padding, must be finite. Singular general bands and non-positive-definite
Hermitian bands fail without producing a successful factorization.

## Raw C and generated Python contracts

The aggregate [C header](../include/scifort_generated.h) includes all four new
headers. Arrays use contiguous column-major storage and must not overlap.
All pointers must be valid and nonnull, including for empty arrays. Complex arrays
are interleaved real/imaginary double pairs; no Fortran descriptor crosses C.
Logical selectors use exactly `0=false`, `1=true`; transpose enums are
`0=N`, `1=T`, `2=C`. Invalid adapter dimensions, enums or integer limits return
status 9 without output writes. Native statuses and output behavior remain intact.

The general-band C adapters restrict each integer bandwidth to `0..715827882`,
protecting the default-integer packed-width formula `upper+2*lower+1`. Native
checks also require each bandwidth smaller than `n` and exact packed row counts.
The Python facade checks compact factorization geometry before allocating the
extended output. Raw generated `lu_factor_banded` takes explicit output dimension
`t=upper+2*lower+1`; its default `t=0` is an invalid capacity for valid input.
The facade supplies the formula. C callers always supply `t` themselves. Native
checks enforce these arithmetic relationships; the structured shape prototype
verifies named axes and minima, and does not claim to prove these formulas.

Shape tables: [real vector/factor](banded_real_shapes.md),
[complex vector/factor](banded_complex_shapes.md),
[real matrix RHS](banded_real_matrix_shapes.md),
[complex matrix RHS](banded_complex_matrix_shapes.md).

## Validation

The native review preserves executable statements, imports, argument lists and
expanded declarations. Only procedure documentation and explicit recursion
attributes change. Reentry review found no saved numerical state in this module;
the finite-value helpers also declare recursion. This establishes no concurrency
claim for the separate banded eigensolver.

Focused validation includes SciPy/NumPy reference solves, asymmetric bandwidths,
nontrivial pivot fill, all transpose modes, Hermitian lower/upper storage, zero
RHS columns, mixed complex inputs, layout/endian conversion, invalid inputs,
failure canaries, native/C exact agreement for every overload, strict C11/C++11
clients, and synchronized independent concurrent calls. Original banded solver
tests and six dependent banded eigensolver test programs retain their assertions.

All eight interface tests passed in both checked and optimized builds on
December 11, 2026, with GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. After the preallocation geometry
guard was added, its invalid-input test passed again in both profiles. The Python
example above was executed against the 20-source focused library. All 1,399
generated pipeline artifacts passed the freshness check; the production source
plan contains 954 files. Static review preserved 279 existing individual C
headers and 4,360 generated Python signatures. This is focused validation of the
new interfaces and their affected dependencies; a full final-state `fpm test`
remains required before merge or release.

Run both profiles in CMD with GNU Fortran available:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_banded_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_banded_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

Checked compilation uses `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Strict clients use `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`.
