# Global interpolation from C and Python

These 74 generated entry points cover all native real/complex barycentric,
Krogh and Floater-Hormann constructors, conveniences and methods. The numerical
providers remain [interpolate_barycentric.f90](../src/interpolate_barycentric.f90)
and [interpolate_global.f90](../src/interpolate_global.f90). The generator reviews
private allocatable components, including the nested Krogh/Floater core records;
only opaque handles cross C. No algorithm is reimplemented in Python.

## Python

```python
import numpy as np
from scifort import Scifort

lib = Scifort("path/to/scifort.dll")
x = np.array([0., 1., 2., 3.])
with lib.interpolate.barycentric_interpolator(x, x*x) as fit:
    assert np.allclose(fit([.5, 1.5]), [.25, 2.25])
    fit.set_values(np.column_stack((x*x, 2*x*x)))
    fit.add_nodes([4.], [[16., 32.]])
    assert np.allclose(fit(.5), [.25, .5])

# A repeated node supplies successive derivatives, starting with its value.
with lib.interpolate.krogh_interpolator([0., 0., 1., 2.], [1., 0., 2., 5.]) as fit:
    assert np.allclose(fit.derivative([.5, 1.5]), [1., 3.])
    derivatives = fit.derivatives([.5, 1.5], der=4)

with lib.interpolate.floater_hormann_interpolator(x, np.sin(x), d=2) as fit:
    values = fit([.5, 1.5])
```

Factories return owned `BarycentricInterpolator`, `KroghInterpolator` and
`FloaterHormannInterpolator` objects. Use a context manager or `close()`.
Inputs may be released after construction. Repeated close is harmless; calls
after close, copying and pickling are rejected. `nodes` returns a copy, and
`channels` reports the flattened data-channel count. Barycentric and Floater
objects also expose copied, normalized `weights`; Floater exposes `degree`.
Weights are defined up to a common nonzero multiplier and have maximum absolute
value one in the native implementation.

Coordinates are real binary64. Ordinates may be real or complex, with shape
`(nodes, ...)`. The first axis is always the node axis; there is no `axis` option.
Trailing data dimensions flatten in Fortran order and are restored after
evaluation at arbitrary query shapes. A scalar query returns the data-channel
shape, and empty query batches are supported. Integer/strided/endian input arrays
are converted to the native transport representation. Complex coordinates are
unsupported.

Barycentric nodes may be in arbitrary order but must be finite and distinct.
`set_values(y)` replaces ordinates and may change the trailing channel shape.
`add_nodes(xnew, ynew)` requires new distinct nodes and the existing channel
shape. These mutations are transactional; rejected requests retain the old
native value and Python shape metadata. The real/complex owner type stays fixed:
a real owner rejects complex replacement data, while a complex owner accepts
real data. Python locks cover each native mutation together with its metadata
update, and cover evaluation, getters and capacity probe/retry sequences.

Barycentric and Krogh evaluation accepts `nu`, default zero. Their
`derivative(q, nu=None)` defaults to the first derivative. Krogh
`derivatives(q, der=None)` returns shape `(count, query_shape..., data_shape...)`;
count defaults to the number of supplied nodes, including repeated nodes.
`der=0` is valid, and orders above the polynomial degree are zero. The facade
rejects negative derivative orders/counts. Raw native calls preserve their
documented zero/empty sentinels instead.

Equal Krogh nodes must occur in one contiguous block. Entries in each block are
the function value, first derivative, second derivative, and so on. Different
node blocks may occur in arbitrary order; inputs are not sorted by the facade.
Floater nodes must strictly increase or decrease. Its local degree satisfies
`0 <= d < node_count`; the native default is exactly three, so fewer than four
nodes require an explicit smaller `d`. Native Floater evaluation has no
derivative method. An explicit `nu=0` is accepted by the facade; other orders
are rejected.

The vector-data conveniences `barycentric_interpolate(x, y, q, nu=None)` and
`krogh_interpolate(x, y, q, nu=None)` preserve query shape and real/complex data.
Use owned objects for multichannel data or repeated evaluation. SciPy-specific
options such as supplied/randomized barycentric weights are not native options
and are not exposed.

Nonfinite-query behavior is a native compatibility difference: Krogh and
Floater currently return zero at NaN/infinite query coordinates. Raw scalar
selected-channel methods also return zero for an invalid channel index.
Successful transport therefore does not prove a finite or mathematically valid
result. Shared finite-domain functionality is compared against SciPy; these
existing sentinels are preserved explicitly rather than advertised as SciPy
parity. The constructors reject nonfinite nodes/ordinates.

## Generated groups and C memory

| Group | Entry points | Transport contracts |
| --- | ---: | --- |
| `interpolate_global_ownership` | 12 | [Ownership](interpolate_global_ownership_shapes.md) |
| `interpolate_barycentric` | 6 | [Barycentric construction/conveniences](interpolate_barycentric_shapes.md) |
| `interpolate_global` | 10 | [Krogh/Floater construction and Krogh conveniences](interpolate_global_shapes.md) |
| `interpolate_barycentric_real` | 9 | [Real barycentric](interpolate_barycentric_real_shapes.md) |
| `interpolate_barycentric_complex` | 9 | [Complex barycentric](interpolate_barycentric_complex_shapes.md) |
| `interpolate_krogh_real` | 7 | [Real Krogh](interpolate_krogh_real_shapes.md) |
| `interpolate_krogh_complex` | 7 | [Complex Krogh](interpolate_krogh_complex_shapes.md) |
| `interpolate_floater_real` | 7 | [Real Floater](interpolate_floater_real_shapes.md) |
| `interpolate_floater_complex` | 7 | [Complex Floater](interpolate_floater_complex_shapes.md) |

Headers are `include/scifort_generated_<group>.h`, also available through the
[aggregate header](../include/scifort_generated.h). In method groups the native
`values` method is named `evaluate`, avoiding a procedure/result-dummy name
collision in the generated Fortran bridge. C channel indices remain one-based.

Create handles with the matching factory; do not copy, dereference, forge or
release them with another type's destructor. Calls other than `valid` require
configured valid objects. Owned-result destinations must differ from inputs and
are preserved on failure. C callers retain lifetimes and coordinate access to
shared mutable handles. Independent owners can be used concurrently.

Arrays use contiguous column-major storage and valid non-NULL pointers even
for empty buffers. Nonempty buffers must not overlap. Real data uses C `double`;
complex data uses interleaved real/imaginary `double` components. Integer lengths,
degrees, counts and channels use C `int`. Optional scalars have zero/one presence
flags. No Fortran descriptor, derived-type layout or compiler complex ABI is
exposed. Results use explicit capacities `n_values*` and required extents
`used_values*`, including all three axes for Krogh derivative sequences.

Status zero is successful transport/native completion, 1 is an invalid fit or
configured object precondition, 8 is an allocation failure handled in transport,
and 9 is a transport/capacity error. Native allocation behavior beyond transport
follows the native implementation. On insufficient capacity, inspect required
extents and retry with larger buffers. Python facades perform getter/convenience
probes internally. Error-buffer behavior is stated in each generated header.
