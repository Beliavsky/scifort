# Elementwise root and minimum refinement interfaces

The generated `elementwise_root_refinement` and
`elementwise_minimum_refinement` groups expose the native flat batch engines.
The Python facade provides `api.optimize.elementwise.find_root` and
`api.optimize.elementwise.find_minimum`.

```python
import numpy as np

brackets = np.array([[0.0, 1.0], [2.0, 3.0]])
result = api.optimize.elementwise.find_root(lambda x: x*x - 2, brackets)
print(result.x, result.status)
```

The first bracket axis contains two root endpoints or three minimum points.
Remaining axes describe the problem grid; results have exactly that grid shape.
A bracket vector describes a scalar problem, while zero grid extents are valid.
Inputs may be noncontiguous or use either memory order. Each objective invocation
receives one scalar point; these methods use independent scalar native solves.
Packed/vectorized objectives and typed parameter callbacks are separate native
APIs and are not exposed by these entries.

`xatol`, `xrtol`, `fatol` and `frtol` may independently be absent, scalar or arrays
whose trailing axes broadcast to the grid. Native optional inputs support ranks
zero through fifteen. Flat grid metadata may describe higher ranks. Tolerances
must be finite and nonnegative. The native maximum-iteration defaults are 2046
for root refinement and 100 for minimum refinement. Native tolerance defaults are
retained when an argument is absent; see the declarations of `find_root_batch`
and `find_minimum_batch` for the values.

An optional `callback(state)` receives an immutable named scalar iteration
record with `x`, `f_x`, bracket coordinates/values, `nit`, `nfev`, `status` and
`success`. It must return a Boolean: true requests that the current lane stop,
false continues. Native callbacks are invoked sequentially for each lane. A
callback does not receive a lane index. Its state follows the native solver's
initial and subsequent notification points, including already converged states.
Stopping a pending solve produces the native status -4; the solver retains an
already completed status. Exceptions are re-raised with their original identity
after native code returns. Nested and concurrent independent calls use separate
callback state.

All result fields are owned, read-only NumPy arrays. Numerical failure is
reported per lane in `status`, together with the corresponding native diagnostic
fields. Call-level metadata/capacity errors raise `ValueError`. Raw generated
bindings instead return the transport status alongside output buffers.

At the C boundary, brackets use column-major `(endpoints,n)` storage. The explicit
grid shape must have product `n`; all extents must be nonnegative, and the product
of their nonzero extents must fit the default integer kind. Each result field has
an independently checked caller-owned capacity. Optional tolerances use separate
flat buffers, shape vectors and presence flags. Neither native array descriptors
nor record layouts cross this boundary.

The objective callback uses the ordinary scalar-real C signature. The iteration
callback receives a real-field vector, an integer-field vector and a writable
one-element real decision buffer, followed by a borrowed context pointer. Real
field order is `(x,f_x,xl,xr,fl,fr)` for roots and
`(x,f_x,xl,xm,xr,fl,fm,fr)` for minima. Integer field order is
`(nit,nfev,status,success)`, with success encoded as zero or one. Write decision
zero to continue or one to stop and return zero for transport success. A nonzero
callback return code reports callback failure and preserves ordinary caller
outputs. Callback pointers and borrowed buffers must not be retained. A NULL
iteration callback preserves optional absence. The generated headers define the
exact symbols, parameter order and buffer contracts.
