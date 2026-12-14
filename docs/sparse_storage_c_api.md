# Boolean, editable and structured sparse interfaces

These interfaces extend the [core](sparse_core_c_api.md) and
[COO](sparse_coo_c_api.md) adapters using the existing native implementations.

| Group | New entries | Coverage |
| --- | ---: | --- |
| `sparse_coo_nd_bool` | 13 | Complement-aware masks, comparisons, logic, counts and filtering |
| `sparse_coo_nd_bool_reduce` | 12 | Broadcasting, axis reductions and exact sparse counts |
| `sparse_dok_lil` | 40 | Real DOK/LIL constructors, conversions, editing and products |
| `sparse_constructors` | 4 | Ragged diagonal arrays and explicit-state random CSR constructors |
| `sparse_laplacian_nd` | 8 | Grid construction, products, CSR conversion and eigenpairs |
| `sparse_storage_fields` | 15 | Validated copied records, exact-width fields and editable dimensions |
| Existing ownership group | 12 | Creation/destruction of six additional owner types |
| Total | 104 | Generated C/Python entry points |

The generator emits the Fortran forwarding bridges, explicit-shape C adapters,
headers and Python transport classes from reviewed configuration. The Python
conveniences below call those generated classes; numerical algorithms remain in
the native providers. Graph algorithms and general sparse solvers remain future
interface work.

## Python use

Use the existing `Scifort` library instance, here called `api`:

```python
import numpy as np

with api.sparse.dok((3, 4)) as matrix:
    matrix.set(0, 1, 2.0).add_at(0, 1, 3.0)
    dense = matrix.toarray()
    scipy_matrix = matrix.to_scipy()
    with matrix.tolil() as editable:
        editable.delete(0, 1)

with api.sparse.boolean.from_points(
    [2, 3], np.array([[0], [1]]), default_value=True
) as mask:
    assert mask.count_true() == 5
    with mask.count_axis(0) as counts:
        assert counts.toarray().tolist() == [2, 1, 2]

with api.sparse.laplacian((2, 3), boundary_conditions="neumann") as op:
    product = op.dot(np.ones(6))
    eigenvalues = op.eigenvalues(3)

state = api.rng(12345)
with api.sparse.random(3, 4, 0.5, state) as matrix:
    assert matrix.nnz == 6
```

Python points and axes are zero-based; raw generated groups and C calls retain
native one-based indices. Point matrices are dimension-first, with shape
`(ndim,npoints)`. Native arrays are column-major. Constructors and field getters
copy buffers; callers must close owners, preferably through context managers.
Explicit `copy()` methods create independent masks/counts/editable matrices.
Implicit copying and pickling are rejected. Conversion to SciPy produces an
independent DOK/LIL array.

## Representation and limits

Boolean masks store a uniform default and a sorted set of exceptions, including
when the default is true. This is a SciFort extension. `coords` are exception
coordinates, rather than all true coordinates. Logical operations broadcast by
default; `broadcast=False` selects the native equal-shape operations. Reductions
accept one axis; `any()` and `all()` without an axis return scalars. `keepdims`
applies to axis reductions. Native rank-one axis reductions retain the native
positive-rank result convention. See the
[native reduction contract](sparse_coo_nd_bool_reduce.md).

`SparseCounts.values` and `default_count` are exact signed 64-bit integers.
An exception value replaces the default count at that coordinate. They are
never transported through binary64. Empty extents are supported. For a
true-background mask, total counts fail if the grid product exceeds signed int64;
whole-mask `any`/`all` avoid that product. Native
exception limits default to one million and apply to intermediate broadcast
expansions as well as results. Python Boolean/count dense expansion defaults to
a ten-million-element allocation limit, adjustable with `max_elements`.

DOK/LIL support real binary64 values. Their native hash/list buffers remain
private; use conversion methods or copied dense results. Updates preserve the
owner on failure. `diags_array(diagonals, offsets, shape)` accepts independently
sized complete diagonals under the [native diagonal rules](sparse.md#sparse-random-matrices-and-diags_array-style-construction-2026-11-05).
Random constructors use caller-owned `StateBuffer` state. A failed constructor
preserves both the destination and RNG state; successful calls commit both.
RNG copying is generated from an explicitly reviewed value-record policy.

Grid Laplacians use positive integer grid extents and native C-order flattening
(last grid axis varies fastest). Boundary options are `neumann`, `dirichlet`
and `periodic`. Products accept real vectors or matrices; eigenvalue/eigenvector
requests follow the [native selection contract](sparse_laplacian_nd.md).
The Python operator exposes `grid_shape` and square matrix `shape` separately.

## C contracts and source documentation

Include the corresponding `include/scifort_generated_<group>.h` files plus the
ownership header. Boolean symbols use `scifort_sparse_bool_` to fit portable
Fortran identifier limits. C logical values use reviewed integer flag mappings.
The grid-shape query calls its output `grid_shape`; the native output is named
`shape`. This reviewed alias avoids hiding the Fortran intrinsic in generated
capacity checks without changing the native API.

Create each opaque owner with its factory and release it exactly once. Never
copy a handle or call it after destruction. Inputs and destinations must be
distinct wherever the generated header requires this. Required scalar and array
pointers must be valid, including zero-capacity array probes. Status zero means
success; transport errors use 8 for allocation and 9 for handle/capacity errors.
Native numerical status values retain their documented meanings. Capacity
failures report required extents; output buffers are only usable on success.

The five native providers now describe purpose and constrained-array
shapes, including private helpers. Parsing before/after documentation edits
confirms no numerical statements or signatures changed. Generated shape
contracts are recorded in the per-group `*_shapes.md` files.

Focused tests live in
[`test_sparse_storage_c_api.py`](../bindings/python/tests/test_sparse_storage_c_api.py).
They check native programs, SciPy/NumPy references, C11/C++11 clients, empty
capacities, failed-update preservation, exact counts and owner lifetimes. From
CMD, with a development library build toolchain available:

```bat
set "PYTHONPATH=%CD%\bindings\python;%CD%\bindings\python\tests"
python -m unittest test_sparse_storage_c_api -v
```

The published-package command passed all eleven tests locally with GNU Fortran
16.2.0 (MinGW-UCRT r3). Its checked flags were `-O0 -g -fcheck=all -fbacktrace
-ftrapv -std=f2018 -fimplicit-none -Werror=implicit-interface`. Additional focused
ten-test runs passed with GNU Fortran 16.2.0 at `-O3` and GNU Fortran 17.0.0
20261129 (experimental) with the checked flags. Those runs include strict C11
and C++11 clients and all five native-provider programs. The previous core and
COO interface batches each passed ten regression tests with GNU Fortran 16.2.0.
The affected closure has 69 sources; the native grid test additionally uses
LSMR and sparse-linalg providers for its bandwidth assertions. This bounded
interface change did not require a full numerical-suite run.

The final `pipeline.py bindings/cabi_config/pipeline.json --check --timing`
check verified 3,303 artifacts with zero cache misses and zero parser calls.
Separate forwarding checks cover the ownership registry and all six groups,
which the pipeline does not emit. All 717 other generated Python classes,
previous ownership methods and previous ownership C prototypes are unchanged.

## Native call re-entry

The fifteen native sparse provider modules used by these interfaces explicitly
mark their procedures `recursive`, including private helpers. This supplies
independent local storage on supported compilers without relying on implicit
Fortran 2018 recursion support. A source comparison verifies that removing the
298 added declaration qualifiers reproduces the prior source exactly.
The integration tests now include overlapping independent Boolean, CSR/complex
CSR, DOK/LIL, random-constructor and grid-Laplacian workflows on four threads.
Both GNU Fortran 16.2.0 and 17.0.0 checked runs pass all twelve tests.
The GNU Fortran 16.2.0 optimized run also passes all twelve; the earlier core
and COO batches each pass their ten regression tests on the same native state.
The shared-provider declaration change also uses the full debug suite:

```bat
fpm test --profile debug --compiler C:\gcc16\mingw64\bin\gfortran.exe
```
