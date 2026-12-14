# Elementwise bracketing interfaces

`api.optimize.elementwise` exposes the native independent scalar-callback batch
engines. The forwarding Fortran, C adapters, headers and raw Python groups are
generated from reviewed policies. The Python facade manages flat buffers and
reshapes every diagnostic to the initial-point grid.

| Method | Initial points | Optional arrays | Shared scalar options |
| --- | --- | --- | --- |
| `bracket_root` | `xl0` | `xr0`, `xmin`, `xmax` | `factor`, `maxiter` |
| `bracket_minimum` | `xm0` | `xl0`, `xr0`, `xmin`, `xmax` | `factor`, `maxiter` |

The objective accepts one real scalar and returns one real scalar. Calls are
synchronous; callbacks and contexts are borrowed until return. Use closures for
additional objective parameters. Optional arrays follow native trailing-axis
broadcasting to the initial-point grid. Each source extent must be one or the
corresponding target extent. Native absence is preserved by Python `None`.

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
roots = api.optimize.elementwise.bracket_root(
    lambda x: x - 2.0, np.array([[0.0, 1.0], [-2.0, 3.0]])
)
print(roots.status, roots.xl, roots.xr)

minima = api.optimize.elementwise.bracket_minimum(
    lambda x: (x - 2.0)**2, [0.0, 1.0], factor=3.0
)
print(minima.success, minima.xm, minima.fm)
```

The native default expansion factor is two and the default iteration limit is
1,000. Initial endpoint defaults are computed per lane by the native solvers,
including their finite-bound adjustments. `factor` is a shared finite scalar
greater than one; `maxiter` is a shared nonnegative integer. Empty grids and
scalar initial points are supported. C-order, Fortran-order, strided, read-only
and non-native-endian numeric inputs use the ordinary binding conversion rules.
Masked and complex-valued real inputs are rejected.

## Results and errors

All native fields are preserved as independent, read-only NumPy arrays in a
`BatchSolverResult`. Field access works through attributes or its `values`
mapping. Scalars have shape `()`; empty grids retain their empty axes. Pickled
results restore read-only fields.

| Method | Native result fields |
| --- | --- |
| `bracket_root` | `xl`, `xr`, `fl`, `fr`, `nfev`, `nit`, `status`, `success` |
| `bracket_minimum` | `xl`, `xm`, `xr`, `fl`, `fm`, `fr`, `nit`, `nfev`, `status`, `success` |

The C call-level status is separate from each lane's native numerical status.
Transport status zero can accompany numerical failures in some or every lane;
their endpoints, values and work counts remain available. The facade raises
`ValueError` for transport errors. Callback exceptions, including
`BaseException` subclasses, are retained and raised after the native call
returns. They never unwind through Fortran. Callback side effects are not rolled
back by a result-capacity error.

## C and Fortran contracts

The C entry points are `scifort_elementwise_roots_bracket_root_f64` and
`scifort_elementwise_minimize_bracket_minimum_f64`. See
[the root header](../include/scifort_generated_elementwise_roots.h) and
[the minimum header](../include/scifort_generated_elementwise_minimize.h).
Callbacks have signature `double callback(double x, void *context)`.

Inputs and outputs use caller-owned memory with explicit lengths and Fortran
element order. No Fortran descriptors, native records or logical representations
cross the ABI. Every pointer must be valid and non-null, including empty buffers;
buffers must obey the headers' non-overlap requirements. Presence flags are zero
or one. A null context is permitted for a valid callback.

The required `batch_shape` describes the flat initial-point buffer. Its
mathematical product must equal the point count; an empty shape has product one.
Each present optional array has its own shape vector and flat buffer. Its
reconstructed native rank is at most fifteen. Flat grid metadata can describe
more dimensions because the result records stay flat inside Fortran.

Counts and extents use C integers. The product of `max(1,extent)` must not exceed
2,147,483,647 for the grid and for each present optional array, even for empty
grids. This explicit limit protects the native engines' default-integer
arithmetic. Invalid metadata returns transport status nine before evaluating the
objective. Each result vector has an independently checked capacity. A short
capacity returns status nine and the required `used` count, without publishing
partial record data. Forwarding data outputs are initialized on such errors.
The outer adapter preserves buffers for invalid presence flags or C extents.

The native Fortran entries are `bracket_root_batch` and
`bracket_minimum_batch`. They take flat starting points, explicit grid metadata,
native optional arrays and an allocated vector of result records. This explicit
flat-grid API is a SciFort extension. Existing shape-preserving native functions
and their numerical bodies are unchanged.

## Coverage and regeneration

Integration tests compare all fields for 40 reviewed native calls, covering
ordinary and invalid parameters, finite/infinite limits, NaNs, rank-fifteen and
higher-dimensional flat grids, independent broadcast shapes and empty grids.
Additional checks cover analytic brackets, buffer capacities, callback errors,
reentry, concurrency, and strict C11/C++11 clients.

From CMD at the repository root, using Python with generator dependencies:

```bat
python tools\cabi_generator\forward_bridges.py bindings\cabi_config\forwarding\elementwise_roots.json
python tools\cabi_generator\forward_bridges.py bindings\cabi_config\forwarding\elementwise_minimize.json
python tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json
```

This batch covers the scalar-objective bracketing families. Packed vectorized
objectives, typed/indexed argument containers, refinement methods and their
iteration-state stopping callbacks remain separate interface work.
