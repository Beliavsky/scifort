# Typed and indexed elementwise objectives

The generated typed and indexed groups expose root/minimum refinement and
bracketing with independently shaped non-real arguments. Native iteration stays
in the existing Fortran providers. The bridge transports integer identifiers and
shape metadata; language bindings keep the actual foreign values.

In Python, `ElementwiseSolvers.typed_argument(values)` creates an owned snapshot.
NumPy arrays retain their dtype. Ordinary Python inputs use object arrays so
large integers and mixed values are not converted to floating point or strings.
The array storage is copied, including shape; objects inside object arrays retain
their identity and are not deep-copied. Their mutable attributes remain the
caller's responsibility. Masked arrays are rejected. Ranks zero through fifteen,
scalar arguments and empty extents are supported.

```python
import numpy as np
from scifort import API, ElementwiseSolvers

api = API("scifort.dll")
solvers = ElementwiseSolvers(api)
large = 10**80
with solvers.typed_argument([[large + 1], [large + 2]]) as integers:
    with solvers.typed_argument(np.array(["low", "high", "low"])) as labels:
        bracket = np.broadcast_to(np.array([0., 4.])[:, None, None], (2, 2, 3))

        def objective(x, parameters):
            # Subtract in integer arithmetic before converting to the real objective.
            target = np.array([value - large for value in parameters[0]], dtype=float)
            target += np.where(parameters[1] == "high", 0.25, 0.125)
            return x - target

        result = solvers.find_root_typed(objective, bracket, [integers, labels])
```

All eight method names use one of `find_root`, `find_minimum`, `bracket_root` or
`bracket_minimum`, followed by `_typed` or `_indexed`. Their first three arguments
are the objective, initial points and a list or tuple of typed snapshots. Initial
points, optional numerical arrays, stopping callbacks, result shapes and lane
statuses follow the [packed solver contract](elementwise_vectorized_c_api.md).
Real-only independently shaped handles are described
[separately](elementwise_argument_c_api.md) and cannot be mixed into a typed list.

For `_typed`, the objective receives `(x, parameters)`: a read-only packed point
vector and a tuple containing one read-only packed array per parameter. The
parameter arrays retain their original dtype and each has length `x.size`.
For `_indexed`, the objective receives `(x, sources, indices)`: the original
read-only source arrays flattened in Fortran order, and a read-only index matrix
of shape `(parameter_count, x.size)`. Python indices are zero-based. For example,
`sources[i][indices[i]]` selects the active values of parameter `i`. Indexed calls
avoid packing the actual Python values; integer metadata is still prepared.

Both forms must return a real numeric array of shape `(x.size,)`. Object-dtype
arithmetic may require an explicit conversion of the final objective result;
the wrapper does not coerce arbitrary objects into real numbers. No conversion
of argument payloads to binary64 occurs in the bridge. Empty grids invoke no
objective. Incompatible argument shapes produce invalid native lane results.

Snapshots are explicit owners and support `close()` and context managers.
Closing is idempotent; copying and pickling owners are rejected. Source arrays
and owners are retained for each synchronous call. Native identifier snapshots
are copied before callbacks execute, so closing an original owner during a
callback cannot invalidate an ongoing invocation. Nested and independent
concurrent calls have separate frames and snapshots. Original Python exceptions
are raised with the same identity after the native call returns.

## C representation

The `elementwise_token_ownership` and `elementwise_tokens` headers provide
individual create/destroy operations and `from_identifiers`. The constructor
copies an integer identifier vector and its nonnegative original shape. Empty
shape means one scalar. Signed identifiers, including integer endpoints, are
opaque values: the native bridge does not interpret them as addresses or perform
arithmetic on them. A C client retains the corresponding payload table in its
callback context. Construction returns zero on success, one for an incompatible
parameter shape, eight on checked allocation failure or nine for invalid C
metadata/ownership. Rejection preserves the previous destination value.

Each solver takes a borrowed array of live token owners. The typed C callback
receives packed value identifiers; the indexed C callback receives **one-based**
offsets into the caller's original parameter vectors. The integer matrix has
shape `(parameter_count, point_count)` in column-major order. Point and integer
buffers are borrowed and read-only. Fill every requested real output and return
zero; a nonzero callback return produces transport status eight and preserves
ordinary caller output buffers. Unsupported C extents return nine before native
execution. Native mathematical failures remain lane statuses. Do not retain
callback buffers, fabricate handles or share mutable owners without synchronization.

For flat grids the integration expands identifier snapshots once, then delegates
to the native typed or indexed controller. Indexed callbacks map those flat lane
offsets back to original source positions. This preparation copies metadata;
it does not copy the foreign payloads. No Fortran polymorphic descriptor,
allocatable storage, derived-type layout or Python object pointer crosses C.
The generator emits all ownership, forwarding, C and low-level Python layers
from reviewed policies; foreign value storage and indexing conventions stay in
the SciFort Python integration.
