# COO and multidimensional sparse interfaces

This batch adds 94 generated C/Python entry points to the
[core sparse interfaces](sparse_core_c_api.md). Numerical work remains in the
existing native COO implementations. It covers real two-dimensional COO and
positive-rank real/complex coordinate arrays, including the implemented tensor
operations and real indexing/editing methods.

| Group | Additional entries | Scope |
| --- | ---: | --- |
| `sparse_coo` | 19 | All public real matrix procedures and three `sparse_find` generic forms |
| `sparse_coo_nd` | 14 | All public real ND constructors, queries, coalescing, layout and conversion methods |
| `sparse_coo_nd_complex` | 15 | All remaining public complex ND methods; validity was already exposed through `sparse_coo_record` |
| `sparse_coo_nd_ops` | 7 | Real sums, broadcasting, addition, multiplication and tensor contraction |
| `sparse_coo_nd_complex_ops` | 8 | Complex counterparts and Hermitian inner product |
| `sparse_coo_nd_index` | 6 | Four selector constructors, orthogonal selection and point gather |
| `sparse_coo_nd_edit` | 4 | Full/axis Boolean masks and transactional scatter/mask assignment |
| `sparse_coo_nd_filter` | 5 | Sparse comparisons, exact int64 nonzero counts and coordinate/value filters |
| `sparse_coo_fields` | 10 | Validated real COO/ND field constructors and copied components |
| Existing ownership group | 6 | Create/release real COO, real ND and selector owners |
| Total | 94 | Additional generated entry points |

[Boolean-valued COO arrays, mutable DOK/LIL formats and additional constructors](sparse_storage_c_api.md)
are covered by the following interface batch. Graph routines and general sparse
solvers remain separate interface work.

## Native representation and limits

COO preserves unsorted coordinates, duplicates and explicitly stored zeros.
`sum_duplicates` sorts/coalesces; `eliminate_zeros` removes stored zero values.
Queries and dense expansion sum duplicate contributions. Nonfinite inputs and
nonfinite accumulated values fail according to the native status contract.
Real and complex data use binary64 and complex binary64, respectively.

At the C/native boundary, coordinates are one-based. ND shapes are nonempty
default-integer vectors with nonnegative extents; coordinates have shape
`(ndim,nnz)` and values have length `nnz`. Zero extents and empty storage are
supported. Shape products for flattening must fit signed int64. Dense-flat
methods support the positive ranks representable by the native shape vector;
the native assumed-rank convenience procedures support ranks one through seven.
Their C adapters use a flat buffer and an explicit shape vector, with checked
products and byte strides; no Fortran descriptor crosses C.

Dense layout choices preserve the native `C`, `F`, `c` and `f` spellings, with C
enum values 0, 1, 2 and 3, respectively. Raw coordinate matrices still use
column-major storage. Flat dense-buffer interpretation follows the selected
layout. Complex buffers interleave real and imaginary binary64 components.

Dense-flat expansion defaults to at most ten million elements. Expansion,
broadcast, contraction, selection and editing procedures retain their documented
native `max_nnz` limits, usually one million entries. The limit can bound
candidate products or stored events before coalescing, rather than the final
nonzero count. Optional limits use exact signed int64 values and independent
presence flags. Large logical sparse shapes do not require a dense intermediate.

## Selectors, masks and reductions

Opaque selector constructors return values without declaring whether a selector
is applicable to a particular source array. The generator explicitly reviews
these pure, read-only, status-free constructors. Applying a selector performs
the native validation; invalid application preserves the destination. Slice
endpoints are native inclusive one-based coordinates with a signed nonzero step.
Explicit endpoints must be in bounds. Selection arrays are orthogonal Cartesian
indexing; repeated indices replicate contributions. Point gather instead uses
paired columns of `(ndim,npoints)` coordinates. Native selection retains a
rank-one singleton when all axes are indexed by scalars.

Full Boolean masks flatten in C order; axis masks have exactly the corresponding
axis length. C transports logical masks as integer zero/one arrays and scalar
logical options as flags. Other integer encodings fail. Sparse comparison masks
have an implicit false background. Comparisons true at implicit zero are rejected
rather than enumerating the dense complement. Supported comparisons are `>`,
`>=`, `<`, `<=`, `==`, `/=` and `abs>` (C enums 0 through 6). Coordinate and
sparse-mask filters preserve the native complement semantics.

Real/complex reductions accept distinct one-based axes. Raw `sum_axes` without
`keepdims` rejects a reduction over every axis; use the scalar `sum_all` entry.
Contraction validates paired equal-length axis lists and matching dimensions.
The native full contraction returns a rank-one singleton with shape `(1)`.
Complex `vdot` conjugates the first operand; complex-to-real conversion rejects
any nonzero imaginary component. Hermitian transpose requires rank two.

Scatter and mask assignment update a copied native value, committing only on
success. Repeated overwrite events use the native input order; accumulation
adds contributions. `keep_zeros` and resource limits preserve native defaults.

## Python

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
with lib.sparse.nd.from_dense(np.arange(24.).reshape(2, 3, 4)) as a:
    with a.select([None, [2, 0], slice(None, None, -1)]) as selected:
        values = selected.toarray()
    with a.sum(axis=[0, 2], keepdims=True) as reduced:
        totals = reduced.toarray()
    a.scatter([[0], [1], [2]], [99.])
    count = a.count_nonzero()
```

`lib.sparse.from_dense(..., format="coo")` and
`lib.sparse.from_coo(..., format="coo")` construct real COO matrices.
`lib.sparse.nd.from_dense` accepts any positive-rank NumPy input through the
native flat constructor. `from_triplets(shape, coordinates, values)` selects
real/complex ND storage from the value dtype. Arrays and returned fields are
copies; owners support context management and explicit `close()`.
`from_matrix` and matrix `tocoo_nd()` methods use the native COO/CSR/CSC
conversions; two-dimensional ND arrays can also convert back to CSR/CSC.

Python coordinates, axis lists and index/pointer fields are zero-based. Coordinate
matrices retain dimension-first layout. Explicit coordinate lists are
nonnegative; Python slices use normal clipping/exclusive stops, translated to
native inclusive selectors. Empty slices use empty integer selectors.
`None` selects a whole axis. `sum()` and an explicit complete axis reduction
return the native scalar sum; partial reductions return owned ND arrays.
`keepdims=True` returns an owned result with reduced axes of length one.
Self-arithmetic uses a copied input where raw scalar handle aliasing is prohibited.

ND objects provide copying, queries, reshape/transpose, duplicate/zero removal,
broadcasting, addition/multiplication, contraction, sums and real/complex
conversion. Real ND objects additionally expose selectors, gather, masks,
scatter, comparison/counting and filters. Methods absent from the native complex
API are not silently computed by a Python numerical fallback. `toarray` checks
its allocation limit before allocating the Python output buffer. SciPy is only
imported for optional copied-storage interchange and test references.

## C buffers, ownership and statuses

Use the [generated headers](../include/scifort_generated.h) for exact prototypes.
All array buffers, even empty ones, must be valid and must follow their declared
extent and non-overlap contracts. Status zero means success, one a native invalid
argument/result, eight a bridge allocation failure and nine an owner/shape/
capacity/enum transport error. Do not read numerical outputs on failure.
Capacity queries publish required `used_*` extents for retry with matching `n_*`
arguments. Getters copy into caller-owned storage.

Destroy each typed owner once with the matching factory. Scalar source and
destination handles must be distinct; raw scalar input aliases are also rejected.
Borrowed selector lists permit repeated live owners, copied before use. A null
selector is invalid. Unconditional selector construction preserves type, lifetime,
allocation and ownership checks; it does not assert that later application will
succeed. No native allocatable component, logical, record or allocator ownership
is exposed through C.

## Regeneration and checks

Ownership lives in the existing sparse registry; the nine new forwarding policy
files are under `bindings/cabi_config/forwarding/`. Regenerate/check the registry
and forwarding sources separately, then run the complete artifact pipeline:

```bat
python tools/cabi_generator/forward_ownership.py bindings/cabi_config/forwarding/sparse_ownership.json
for %g in (sparse_coo sparse_coo_nd sparse_coo_nd_complex sparse_coo_nd_ops sparse_coo_nd_complex_ops sparse_coo_nd_index sparse_coo_nd_edit sparse_coo_nd_filter sparse_coo_fields) do python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/%g.json
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --timing
```

Append `--check` to the Python generator commands for read-only checks. Use `%%g`
in a batch file. The focused test command is:

```bat
set "FC=C:\gcc16\mingw64\bin\gfortran.exe"
set "PATH=C:\gcc16\mingw64\bin;%PATH%"
set "SPARSE_BUILD_LABEL=sparse-coo16"
set "PYTHONPATH=%CD%\bindings\python;%CD%\bindings\python\tests"
python -m unittest test_sparse_coo_c_api -v
```

Set `SCIFORT_QUADRATURE_CHECKED=0` for the shared harness's optimized profile.
For GNU Fortran 17, select `C:\equation\bin`, its `gfortran.exe`, and a separate
`SPARSE_BUILD_LABEL=sparse-coo17`. Checked flags include
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses `-O3`. Both use
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. Local compilers are
GNU Fortran 16.2.0 (MinGW-UCRT r3) and GNU Fortran 17.0.0 20261129 (experimental).

Tests cover NumPy/SciPy references, duplicates/zeros, ranks one through seven
through native assumed-rank methods, flat rank-eight data, real/complex storage,
orders, capacities, rollback, selector lifetimes, strict C11/C++11 clients,
concurrent reads and seven native sparse programs. The 107 procedure descriptions
and constrained-array comments in eight native providers leave their comment-free
syntax trees unchanged. Existing numerical provenance remains authoritative.
