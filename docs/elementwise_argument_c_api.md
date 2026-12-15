# Independently shaped real objective arguments

The generated `elementwise_arguments`, `elementwise_argument_roots` and
`elementwise_argument_minimize` groups expose real parameter snapshots and four
packed solver methods. Each parameter has its own scalar or array shape; native
trailing-axis broadcasting maps it onto the original problem grid. Parameters
need not share a leading parameter axis in the caller's storage.

```python
import numpy as np
from scifort import API, ElementwiseSolvers

api = API("scifort.dll")
solvers = ElementwiseSolvers(api)
row = solvers.argument(np.array([[0.1], [0.2]]))
column = solvers.argument(np.array([1.0, 2.0, 3.0]))
try:
    bracket = np.broadcast_to(np.array([-5.0, 5.0])[:, None, None], (2, 2, 3))
    result = solvers.find_root_arguments(
        lambda x, parameters: x - parameters.sum(axis=0),
        bracket, [row, column],
    )
    # result.x has shape (2, 3), with independently broadcast row/column sums.
finally:
    row.close()
    column.close()
```

`argument(values)` copies a real scalar or array of rank zero through fifteen.
Empty extents and nonfinite values are copied without numerical validation.
Changing the original NumPy array does not change the snapshot. Handles retain
the loaded library and must be closed when no longer needed. Default-created C
owners must be populated before solver use. Closed, wrong-type and foreign-library
handles are rejected by the Python layer.

The shaped methods are `find_root_arguments`, `find_minimum_arguments`,
`bracket_root_arguments` and `bracket_minimum_arguments`. Each takes its packed
objective, initial points and a list or tuple of argument handles as its first
three arguments. Refinement brackets have first-axis extent two or three;
bracketing starts have the problem-grid shape. Optional tolerances, limits,
expansion factors and refinement stopping callbacks follow the contracts in
[packed elementwise interfaces](elementwise_vectorized_c_api.md).

The objective receives a read-only point vector and a read-only parameter matrix
of shape `(argument_count, point_count)`, containing only the currently requested
lanes, in native order. It returns one real value per point. Repeated argument
handles are permitted. Empty grids do not invoke the objective. Empty or
incompatible parameter lists return native invalid-input lane results without
evaluating the objective. Typed and indexed parameter callbacks are separate
remaining interface work; these handles contain binary64 real values.

Every call copies all handle values into invocation-local native snapshots before
any objective or stop callback can execute. Closing or changing an original owner
inside a synchronous callback does not affect that call's snapshots. Nested calls
and independent concurrent calls use separate snapshots. Python freezes the input
sequence and locks its owners during entry; C clients must synchronize source
access and keep the pointer list and its entries valid until snapshots are made.
Callback buffers must not be retained after return.

The C headers provide explicit counts, column-major numeric buffers and borrowed
opaque handle arrays. Create/destroy symbols own each individual snapshot; the
solver never takes ownership of list elements. No Fortran descriptors, object
layouts or allocatable arrays cross C. C callbacks return zero on success;
nonzero returns produce transport status eight and preserve ordinary output
buffers. Unsupported C extents return nine before native execution. Forwarding
metadata/capacity errors also return nine, with the documented initialized
used-count/output behavior. Native numerical failures remain per-lane statuses.

The generator emits the ownership procedures, rank-dispatched constructors,
forwarding bridges, C adapters and Python binding classes from reviewed policies.
The SciFort integration prepares broadcast parameters and delegates all numerical
iteration to the existing native solvers.
