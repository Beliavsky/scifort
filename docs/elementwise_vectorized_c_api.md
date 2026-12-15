# Packed elementwise solver interfaces

The generated `elementwise_vectorized_roots` and
`elementwise_vectorized_minimize` groups expose packed objectives for root and
minimum refinement and bracketing. The Python facade provides:

- `api.optimize.elementwise.find_root_vectorized`
- `api.optimize.elementwise.find_minimum_vectorized`
- `api.optimize.elementwise.bracket_root_vectorized`
- `api.optimize.elementwise.bracket_minimum_vectorized`

Each objective receives a read-only NumPy vector of active abscissae and returns
one value per point. Native code controls which lanes remain active, callback
ordering, iteration counts and termination. Callback lengths and every lane
record field are compared with direct calls to the original shaped native APIs.

```python
import numpy as np

brackets = np.broadcast_to(np.array([0.0, 4.0])[:, None, None], (2, 2, 3))
result = api.optimize.elementwise.find_root_vectorized(lambda x: x*x - 2, brackets)
print(result.x, result.status)

parameters = np.array([1.5, 2.0, 2.5]).reshape(1, 1, 3)
result = api.optimize.elementwise.find_root_vectorized(
    None, brackets, args=parameters, f_args=lambda x, p: x - p[0]
)
```

A parameter stack has a leading parameter axis. Its remaining axes broadcast to
the trailing problem-grid axes. The parameterized callback receives `x` with
shape `(nactive,)` and a read-only parameter matrix with shape `(nargs,nactive)`.
The first example has six lanes; the second broadcasts three parameter columns
across both rows. Pass `None` as the ordinary objective when using `f_args`.
The native requirement to provide `args` and `f_args` together is preserved.
When both objective forms are present, native parameterized-objective precedence
is retained.

Refinement brackets have first extent two for roots or three for minima; the
remaining extents define the result grid. Bracketing starts from an array of left
root endpoints or middle minimum points. A bracket vector is a scalar problem.
Empty grids are supported without invoking objectives. Results contain owned,
read-only arrays of the original grid shape and retain native numerical failures.

Refinement tolerances and bracketing endpoints/limits independently broadcast
according to the native trailing-axis rules. Expansion factors also broadcast
and must be finite and greater than one, with native default two. Maximum
iteration defaults are 2046 for root refinement, 100 for minimum refinement and
1000 for both bracketing methods. Absent tolerances retain native defaults.
Actual optional arrays have Fortran ranks zero through fifteen; a parameter stack
must include its parameter axis. Flat metadata may describe higher-rank grids as
a SciFort extension. Products of nonzero extents and expanded parameter storage
must fit the default integer range.
C extent ceilings also require `n <= 1073741823` for root methods and
`n <= 715827882` for minimum methods, keeping their `2*n`/`3*n` active-point
workspaces representable. Refinement widths are exactly two or three. Rejected
C extents preserve outputs and return nine before native execution; Python
validates the same ceilings before allocating result buffers.

Refinement accepts `callback(state)` with immutable named scalar lane fields.
Return a Boolean stop request. A pending lane stopped by a callback reports
status -4; completed native statuses remain completed. Callbacks run in native
lane order. Nested and concurrent calls keep independent state, and Python
exceptions are re-raised with their original identity after native code returns.

The C headers declare explicit dimensions, column-major buffers, presence flags
and separate callback/context pairs. Packed objectives use array callbacks with
explicit per-axis C integer extents. Input storage is borrowed and read-only;
fill every requested output element and return zero. Parameterized objectives
receive a vector, a parameter matrix and a writable result vector. Stop callbacks
use the numeric record transport described in
[elementwise refinement](elementwise_refinement_c_api.md). No native descriptors,
polymorphic values or derived-type layouts cross the C boundary.

A nonzero C callback return maps to transport status eight and preserves ordinary
caller output buffers. Invalid flags or C extents return status nine before the
native call. Invalid forwarding metadata/capacities return nine with the bridge's
initialized output/used-count behavior. Native invalid parameters remain lane
statuses. Every buffer needs its declared capacity; buffers must not overlap and
callback data must not be retained after return.

The implementation uses thin SciFort integration procedures for grid and
parameter preparation, then calls the existing native vectorized dispatchers.
The generator creates the forwarding procedures, C adapters, headers and Python
binding classes from reviewed policies. Stacked real parameters are covered here;
independently shaped argument lists and typed/indexed snapshots remain subsequent
interface work.

The C/Python routes use native subroutine controllers to avoid GNU 16/17
array-result descriptor failures with absent optional arguments. Their executable
controller bodies are retained verbatim. Native function compatibility is checked
with the FPM debug bounds profile; full runtime checks and integer-overflow traps
are used for C/Python subroutine dispatch. Higher-rank native array-valued function
calls still have compiler-generated descriptor limitations with overflow trapping.
Typed character snapshots use a statically typed copy path, preserving element
boundaries and lengths, including empty strings. This avoids incorrect character
strides observed with polymorphic array subscripting in the experimental GNU
17.0.0 20261129 build. Native character snapshots and active-lane packing have
separate regression coverage; typed/indexed C/Python interfaces remain pending.
