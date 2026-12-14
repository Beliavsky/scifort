# Core sparse C and Python interfaces

The generated adapters expose the existing real CSR, CSC, DIA and BSR matrix
implementations, complex CSR/CSC matrices and the public complex COO-ND record.
The native numerical algorithms are unchanged. Sparse solvers, graph algorithms,
other sparse formats and the remaining COO-ND operations are separate interface
work; this batch does not imply that all sparse functionality is wrapped.

## Coverage

| Group | Entries | Operations |
| --- | ---: | --- |
| `sparse_ownership` (core types) | 14 | Create/release seven independently owned native record types |
| `sparse_core` | 58 | All public real core procedures and the `csr_block`/`csr_assign` generic entry forms |
| `sparse_complex` | 21 | All public complex CSR/CSC procedures, including CSR/COO-ND conversion |
| `sparse_coo_record` | 1 | Complex COO-ND record validity |
| `sparse_fields` | 41 | Seven validated field constructors and 34 copied component getters |
| Total | 135 | Generated C and Python entry points |

These counts describe the core batch. The shared ownership group additionally
provides six COO/ND/selector factories covered by the
[coordinate-array interfaces](sparse_coo_c_api.md).

Real CSR covers triplets/dense construction, identity/diagonals, conversion,
selection, slicing, reshape, transpose, addition, scaling, elementwise and matrix
products, triangular extraction, entry/diagonal updates, block assignment,
deletion, zero removal, stacking, block matrices and Kronecker operations.
Real CSC, DIA and BSR provide their native construction, conversion and matrix-vector
operations. Complex CSR/CSC cover construction, conversion, transpose, Hermitian
transpose and matrix-vector multiplication; complex CSR additionally provides
conjugation and dense matrix multiplication. The Python facade composes existing
conversions for some additional conveniences; it does not invent native overloads.

## Storage and numerical contracts

Valid matrix records have nonnegative dimensions, allocated storage, finite data
and canonical ordering, with no repeated compressed indices/diagonal offsets.
Explicit stored zeros are permitted. The COO-ND record instead permits duplicate
and unsorted coordinates; validation checks dimensions, bounds and finite data.
Matrix triplet constructors sort coordinates and sum duplicates, rejecting
nonfinite inputs or sums. Native empty matrices remain supported, including
zero-by-zero matrices. Raw field constructors validate the complete candidate
before replacing the destination; callers cannot bypass the native validators.

At the native/C boundary:

- CSR/CSC index and pointer arrays are one-based. Pointers start at one and end
  at `nnz+1`; compressed indices increase strictly within each row/column.
- DIA data have shape `(number_of_diagonals,n_columns)`. Offsets identify
  column-minus-row diagonals; off-matrix padding is ignored by conversion.
- BSR data have shape `(block_rows,block_columns,number_of_blocks)`, and matrix
  dimensions must be divisible by the corresponding block dimensions.
- COO-ND coordinates have shape `(number_of_dimensions,nnz)` and are one-based;
  its shape and coordinate components use default integers. This batch exposes
  record copying/validation and the existing two-dimensional CSR conversions.
- Arrays use contiguous column-major storage. Complex values use interleaved
  real/imaginary binary64 components. Default integers use C `int`; the optional
  complex dense-conversion `max_elements` uses exact signed `int64_t`, with a
  separate presence flag. Absence and a supplied zero remain distinct.

See the generated [core](../include/scifort_generated_sparse_core.h),
[complex](../include/scifort_generated_sparse_complex.h),
[field](../include/scifort_generated_sparse_fields.h) and
[ownership](../include/scifort_generated_sparse_ownership.h) headers for exact
argument order, explicit lengths and buffer contracts. All array pointers,
including empty-array pointers, must be valid. Nonempty buffers must not overlap.

## Status, capacities and ownership

Status zero means success; one denotes an invalid native argument/result, eight
a bridge allocation failure and nine an invalid owner, transport shape or output
capacity. Native numerical status is returned directly, without a second
`native_code` output. Do not read numerical outputs after failure. Capacity
queries return required `used_*` extents; retry with the matching `n_*` capacities.
Copied getters never expose native allocatable storage.

Create each handle with its matching factory and destroy it exactly once.
Handles carry their concrete type; Fortran records and allocation ownership do
not cross C. Failed construction and updates preserve the prior destination.
Scalar source and destination owners must be distinct, and raw calls also reject
repeated scalar input handles. Borrowed block lists may repeat owners: their
native values are copied before use. Missing blocks in `csr_bmat` use live,
uninitialized CSR records, rather than null pointers; optional row/column sizes
resolve otherwise unknown dimensions. Empty block diagonals produce a valid
zero-by-zero matrix; horizontal/vertical stacks require at least one block.

## Python

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
with lib.sparse.from_dense([[1., 0.], [2., 3.]]) as a:
    product = a.dot(np.array([4., 5.]))
    with a.tocsc() as c:
        dense = c.toarray()
    a.assign([0], [1], 7.)
    with a.add(a) as twice:
        doubled = twice.toarray()
```

`lib.sparse` provides `from_dense`, `from_coo`, `from_scipy`, `eye`, packed
`diags`, `hstack`, `vstack`, `block_diag`, `bmat`, `kron` and `kronsum`.
Matrix objects provide explicit `copy()`, conversions, copied fields, native
operations, `close()` and context management. Ordinary copying and pickling are
rejected. Input arrays are copied; returned arrays can be modified independently.
Independent reads can run concurrently; synchronize mutations with other work
on the same matrix. Real matrix arithmetic/update conveniences require CSR;
convert explicitly when necessary. Complex right-hand vectors require complex
storage (`as_complex()` converts a real matrix).
`toarray(max_elements=...)` checks the limit before allocating the Python output
buffer and also forwards it to the complex native conversion. The limit must be
a nonnegative signed 64-bit integer.

Python coordinate/index/pointer arrays are zero-based. Selection preserves
requested order and repeated indices. `slice` accepts Python slices and translates
their exclusive stops to native inclusive endpoints; `reshape` follows the native
C-order convention. BSR `.data` uses Python/SciPy order
`(number_of_blocks,block_rows,block_columns)`. COO-ND `.coords` retains the
dimension-first layout with zero-based coordinates. `bmat` accepts `None` blocks
and manages the temporary missing-block owners. Self-comparison/arithmetic uses
a temporary copy where raw scalar-owner aliasing is prohibited.

`from_scipy` supports the formats above and COO triplets; compressed inputs must
already be canonical and finite. Use `sum_duplicates()` and `sort_indices()` on
a copy when needed. SciPy is only imported by the optional conversion methods;
ordinary sparse use requires NumPy and the compiled SciFort library. `to_scipy()`
also returns copied storage. The generated raw groups, such as `lib.sparse_core`
and `lib.sparse_fields`, provide direct status/capacity access.

## Regeneration and verification

All record factories, field constructors/getters, forwarding and C adapters
come from the generator. Sparse names, validation policies, index conversions
and Python conveniences remain in SciFort's configuration/facade layer.

```bat
python tools/cabi_generator/forward_ownership.py bindings/cabi_config/forwarding/sparse_ownership.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/sparse_core.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/sparse_complex.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/sparse_coo_record.json
python tools/cabi_generator/forward_bridges.py bindings/cabi_config/forwarding/sparse_fields.json
python tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --timing
```

Append `--check` for read-only checks. Ownership/forwarding checks are separate
from the pipeline. With the built library/compiler and NumPy/SciPy available:

```bat
set "FC=C:\gcc16\mingw64\bin\gfortran.exe"
set "PATH=C:\gcc16\mingw64\bin;%PATH%"
set "SPARSE_BUILD_LABEL=sparse-core16"
set "PYTHONPATH=%CD%\bindings\python;%CD%\bindings\python\tests"
python -m unittest test_sparse_core_c_api -v
set "SCIFORT_QUADRATURE_CHECKED=0"
python -m unittest test_sparse_core_c_api -v
set "SCIFORT_QUADRATURE_CHECKED="
```

The local compiler checks use GNU Fortran 16.2.0 (MinGW-UCRT r3), checked and
optimized, and GNU Fortran 17.0.0 20261129 (experimental), checked. For the latter,
select `C:\equation\bin` in `PATH`, set `FC=C:\equation\bin\gfortran.exe` and
`SPARSE_BUILD_LABEL=sparse-core17`, then run the same unittest command. Checked
flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are `-O3`.
Both include `-std=f2018 -fimplicit-none -Werror=implicit-interface`. The historical
`SCIFORT_QUADRATURE_CHECKED` variable selects the shared integration-test harness
profile, including these sparse checks.

The focused tests cover real/complex formats, SciPy references, empty matrices,
copies and lifetimes, invalid replacement rollback, capacities, index/layout
conversion, arithmetic, mutation, missing blocks, int64 limits, concurrent reads,
strict C11/C++11 clients and six native sparse test programs. Native procedure and
constrained-array documentation is reviewed against the forwarding policies.
The comment-free syntax trees of `src/sparse.f90` and `src/sparse_complex.f90`
are unchanged. The full numerical suite is not required for these adapter and
documentation changes; run it on the final state before merge/release.
