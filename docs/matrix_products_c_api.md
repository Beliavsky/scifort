# Columnwise products and tagged block assembly

Sixty-five reviewed manifests generate 78 C/Python adapters: all 64 native
Khatri-Rao overloads, four tagged-block constructors, a destructor, a geometry
query and eight typed assembly methods. Each constructor dispatches to all four
native scalar/vector/matrix/batch `as_block` variants for its input type.
Matrix arithmetic and block placement remain in native Fortran.

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[1., 2.], [3., 4.]])
b = np.array([[5., 6.], [7., 8.], [9., 10.]])
c = api.linalg.khatri_rao(a, b)       # shape (6, 2)
d = api.linalg.block_diag(a, [5., 6.], 7.)  # shape (4, 5)
```

Real and complex inputs use binary64; integer routes use signed int32 or int64.
Lower-precision real/complex inputs are promoted. Python booleans become int32
zero/one values, and unsigned integer inputs select int64 with checked range.
Values outside the selected signed integer range are rejected before C calls.
These dtype conventions intentionally differ from NumPy's full dtype system.
NaNs and infinities follow native arithmetic or copying without a finite-input
restriction.

## Khatri-Rao products

The column count `k` must agree. Two matrices `(n,k)` and `(m,k)` produce
`(n*m,k)`, with first-factor rows outermost:
`c[(i*m+j),col] = a[i,col]*b[j,col]` in zero-based notation. Complex products do
not conjugate either factor. Empty row or column extents are permitted.

Native overloads accept rank-two matrices and rank-three leading batches, in all
four rank combinations and all sixteen int32/int64/real/complex type pairs.
Explicit batches must be positive and must agree or be singleton; unbatched
factors have an implicit singleton batch. Empty leading batches are rejected.
There is one batch axis; arbitrary additional NumPy broadcasting is not exposed.

The integer output is int32 only for int32/int32 factors, otherwise int64. All
sixteen integer overloads check each product before multiplication; a result
outside its signed range returns native status 4 and zeroes the whole output,
including previously computed batch entries. This deliberately differs from
NumPy integer wraparound. Mixed integer/real or integer/complex routes use
binary64 arithmetic and may round large integer values.

Raw generated methods expose output row count `p` and, when needed, `batch`.
These must equal `n*m` and the native broadcast batch count. Python convenience
methods compute this geometry; native routines still validate the result shape.
The row product must fit the default Fortran integer/C int extent contract.
Each [manifest](../bindings/cabi_config/khatri_rao_i32_i64_33.json) selects a
reviewed generic-specific overload; no numeric kernel is generated or copied.

## Block-diagonal assembly

`block_diag(*arrays,dtype=None)` accepts scalars, vectors, matrices and tensors
with one leading batch axis. Scalars occupy `(1,1)` blocks and vectors occupy
`(1,length)` row blocks, even when empty. Empty matrices retain both extents.
No inputs produce `(1,0)`. Native row and column totals come from the new
`block_diag_shape` query, a **SciFort extension** that calls the existing private
validator before allocation. Failed queries reset all returned extents to zero.

Explicit batch inputs require a rank-three result. Singleton and unbatched
blocks broadcast to a common nonunit batch extent. A zero batch can combine
with singleton or unbatched blocks, producing an empty leading extent; it cannot
combine with a different nonunit extent. These are the reviewed native layouts.

`dtype` can select int32, int64, float64 or complex128. Without it, Python chooses
a common type and normalizes it to these native kinds. Native validation rejects
real-to-integer and complex-to-real/integer conversions, even for apparently
integral values or zero imaginary parts. Int64-to-int32 conversion is accepted
only when every value fits. Integer-to-binary64 conversion can round values
above 2^53. Default int64-only assembly preserves exact values above 2^53.

The convenience layer creates temporary owning blocks and releases all of them
after success, shape/type failure or a later constructor failure. `as_block(a)`
also exposes a copied owning handle for use with `api.block_diagonal`, the raw
generated group:

```python
owner = api.linalg.as_block(np.eye(2))
try:
    info = api.block_diagonal.blocks_shape([owner], output_kind=3, output_rank=2)
    if info.status:
        raise RuntimeError(info.status)
    result = api.block_diagonal.block_diag_real_2(
        [owner], rows=info.outputs["rows"], cols=info.outputs["cols"])
    if result.status:
        raise RuntimeError(result.status)
    matrix = result.outputs["a"]
finally:
    owner.close()
```

The handle owns an immutable copy and retains the loaded library. Numeric output
buffers belong to the caller. Raw callers may repeat the same borrowed handle;
the input array does not transfer ownership. Python accepts lists/tuples, freezes
the sequence, validates library/type/release identity and locks every distinct
owner through each call. Closed or foreign handles are rejected before C entry.

## C protocol and errors

The generated [block header](../include/scifort_generated_block_diagonal.h) uses
portable `void *` ownership slots, `void *const *` borrowed lists, C int extents,
fixed-width integer buffers and pairs of doubles for complex values. Native
object fields and descriptors never cross C. No global object registry is used.
Create each block with `scifort_block_create_i32`, `_i64`, `_f64` or `_c128`;
pass its original rank plus batches/rows/columns. Scalar extents are all one;
vectors have one batch and one row; matrices have one batch. The flattened
element count must equal their product and fit C int. Values use column-major
order; for a `(batch,rows,cols)` tensor the batch index varies fastest.

Query `scifort_block_shape` with output kind 1/2/3/4 for int32/int64/real/complex
and rank 2/3, then provide the exact result extents to its typed assembly method.
Creation output slots must not already own an object. Release every created
handle exactly once using `scifort_block_release`; it nulls the slot and accepts
an already-null slot. C clients must supply live handles of the correct type,
keep all referenced objects alive, and exclude concurrent mutation/destruction.
Fabricated/dangling pointers and duplicate ownership violate the C contract.

Array pointers remain valid, non-NULL and correctly sized for empty arrays too.
Status/output pointers must always be valid; numeric buffers and pointer-list
storage must not overlap. Block bridges return 1 for incompatible geometry/type,
5 for a null list entry and 6 for explicit object/list allocation failure.
Generated extent guards return 9 without publishing outputs. Direct real/integer
assembly buffers are zeroed on native failure; staged complex buffers are
published only on success. Python convenience calls raise `LinAlgError` for
nonzero native status and reject detectable type/shape errors before execution.

## Validation

All 13 consuming tests passed in checked and optimized GNU Fortran 17.0.0
20261129 (experimental) builds on Windows, including all 78 native/C comparisons,
strict C11/C++11 clients, all 64 saved SciPy 1.15.3 references, integer boundaries,
all sixteen typed block-constructor paths, original native programs, ownership
and failure cleanup. The full generator suite passed all 246 tests, including
an independent counter-object fixture for borrowed lists and concurrent close.
This is local validation, not evidence for other compiler/platform combinations.
The focused build includes 80 dependent sources. Final freshness verification
checked all 2,251 pipeline artifacts. Static review preserved 431 individual C
headers and 4,576 existing generated Python signatures. The sixteen integer
adapters received a subsequent status-comment clarification only; compiled
source/dependency fingerprints prove no executable change.

CMD commands:

```text
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_matrix_products_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_matrix_products_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

The checked profile adds `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C/C++ clients use `-Wall -Wextra -Werror`. Generator checks follow its
[guide](../tools/cabi_generator/README.md). Full `fpm test` remains required on
the final state before merge/release. The next large matrix-interface batch is
LDL factorization, RQ factorization and QR updates/insertion/deletion.
