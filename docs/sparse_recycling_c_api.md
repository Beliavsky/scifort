# Persistent sparse recycling interfaces

LGMRES and GCROT(m,k) can retain solver directions across related sparse systems.
The native Fortran API keeps its optional allocatable `outer_v` and `recycle_u`
arrays. Generated C adapters store those arrays in a caller-owned opaque
`SparseRecycle` value; no Fortran array descriptor crosses C.

```python
import numpy as np

matrix = np.diag(np.arange(4., 10.))
matrix += np.diag(np.ones(5), 1) + np.diag(np.ones(5), -1)
with api.sparse.from_dense(matrix) as a, api.sparse.linalg.recycle_state() as basis:
    for rhs in (np.arange(1., 7.), np.arange(1., 7.) + .25):
        result = api.sparse.linalg.lgmres(a, rhs, recycle=basis, rtol=1e-11)
        assert result.info == 0
        np.testing.assert_allclose(result.x, np.linalg.solve(matrix, rhs), rtol=1e-9)
    assert basis.valid
```

Use `gcrotmk` in the same way. The native algorithms retain their own basis
normalization, truncation and stopping rules. `outer_k` controls LGMRES storage;
`k` controls GCROT storage. GCROT stores its U directions and rebuilds their
images under the current operator. Omitting `recycle=` selects absent native
storage. Optional ILU factors use `ilu=`, as with the other sparse solvers.

`SparseRecycle.vectors` returns a copy. `update(vectors)` copies a finite real
matrix into the state, `copy()` creates an independent state, and `clear()`
restores its unallocated initial state. Implicit copies and pickling are
rejected. Close states explicitly or use context managers. Independent states
can be used concurrently without global solver memory.

An initial unallocated state differs from an allocated empty matrix. `allocated`
reports this distinction, and `copy()` preserves it. A stored matrix may have any
extents, but the native solver requires its row count to match the current system
when the matrix is allocated. An empty allocated basis with n rows is therefore
represented by `np.empty((n, 0))`. The solver validates finite values and applies
its column limit. Invalid basis updates preserve the previous state.

Calls with persistent storage stage a deep copy of the state. Native errors or
insufficient solution-buffer capacity preserve the caller's previous directions.
Nonnegative native convergence codes retain their exact value in `result.info`;
usable nonconverged solutions and their corresponding state can be returned.
Transport errors remain separate from numerical convergence.

## Generated entry points

`sparse_recycled` provides eight numerical entries: LGMRES and GCROT, each with
no optional owner, ILU only, persistent basis only, or both owners. The native
optional array is explicitly omitted or bound to the reviewed `vectors` field.
`sparse_recycle_state` provides five state operations: validity, allocation
query, clearing, copied construction and copied vectors. The shared
`sparse_ownership` group adds create/destroy functions.

The C headers are `scifort_generated_sparse_recycled.h`,
`scifort_generated_sparse_recycle_state.h` and
`scifort_generated_sparse_ownership.h`. Buffers use explicit dimensions and
column-major layout. All array and scalar output pointers must be valid, even
for empty buffers. Distinct buffers and owner slots must not alias.

Call-level status zero permits reading ordinary results. `native_info` retains
the native convergence code. Negative native errors remain call failures;
allocation failure is 8 and invalid handles, flags or capacities return 9.
Copied construction rejects nonfinite values with status 1. `used_*` values
report required output extents for capacity retries. A raw C alias must never
outlive its owner or close an owner during an active call.

The generator support is project-independent. The SciFort state type, numerical
names and policy choices live in this consuming project. The integration uses
the existing native numerical implementations; it does not replace their
algorithms or import third-party implementation code.
