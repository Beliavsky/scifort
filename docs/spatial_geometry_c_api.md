# Symmetry groups and point geometry interfaces

These interfaces are generated from the existing native providers. Numerical
calculations remain in Fortran; Python supplies array, index and ownership
conventions.

| Generated group | Entries | Native functionality |
| --- | ---: | --- |
| `api.spatial_symmetry` | 17 | Finite rotation groups and scalar/stack reduction, with each combination of left/right groups and optional index results |
| `api.spatial_hausdorff` | 2 | Directed and symmetric Hausdorff distances with witness indices |
| `api.spatial_procrustes` | 2 | Standardized and orthogonal Procrustes fits |
| `api.spatial_slerp` | 2 | Scalar and vector great-circle interpolation |

Generated signatures and dimensions are in the
[symmetry](spatial_symmetry_shapes.md), [Hausdorff](spatial_hausdorff_shapes.md),
[Procrustes](spatial_procrustes_shapes.md) and [sphere-path](spatial_slerp_shapes.md)
guides. Existing [owned transform](spatial_transform_c_api.md) handles are reused.

## Python conveniences

```python
import numpy as np

rotation = api.spatial.transform.rotation
with rotation.create_group("C4", axis="Z") as group:
    with rotation.from_rotvec([[.1, .2, .3], [.3, -.1, .2]]) as original:
        reduced, left_indices, right_indices = original.reduce(
            left=group, right=group, return_indices=True)
        with reduced:
            print(reduced.magnitude(), left_indices, right_indices)

u = np.array([[0., 0.], [2., 0.]])
v = np.array([[0., 0.]])
print(api.spatial.directed_hausdorff(u, v))  # (2.0, 1, 0)
print(api.spatial.hausdorff_distance(u, v))  # symmetric; SciFort extension
print(api.spatial.geometric_slerp([1., 0.], [0., 1.], [0., .5, 1.]))
reference = np.array([[0., 0.], [1., 0.], [0., 1.]])
first, fitted, disparity = api.spatial.procrustes(reference, 2.*reference+3.)
print(disparity)
```

Groups are `T`, `O`, `I`, `Cn` or `Dn`, with integer `1 <= n <= 10000`.
The optional principal axis is X, Y or Z (lowercase is accepted), default Z;
polyhedral groups ignore it. Native group ordering can differ from SciPy's.
Reduction minimizes rotation angle and returns indices into the actual supplied
native groups. Python indices are zero-based; an absent group has index `None`.
Duplicate input handles are copied by native concatenation before raw calls.
The returned rotations are independently owned and support `with` and `close()`.

Point clouds have rows for observations and columns for coordinates. Directed
Hausdorff returns `(distance, index_u, index_v)`; tied witnesses follow native
input order, without SciPy's randomized traversal. `early_break=None` preserves
the native true default. Symmetric `hausdorff_distance` is a **SciFort extension**
and adds a boolean indicating whether u-to-v supplies the maximum. All witness
indices in these Python conveniences are zero-based.

`orthogonal_procrustes(a, b)` returns `(rotation, scale)` with `a @ rotation`
approximating b. `procrustes(data1, data2)` returns the standardized reference,
fitted configuration and disparity. Rank-deficient optimal maps need not be
unique. Standardization requires at least two rows and nonzero centered norm.

`geometric_slerp(start, finish, t, tol=None)` accepts unit vectors of equal
dimension at least two and scalar or vector fractions. Empty vector queries
return shape `(0, dimension)`. Finite extrapolation outside `[0, 1]` is a
**SciFort extension**. Native antipodal ambiguity returns an error rather than
selecting an arbitrary arc; the optional nonnegative chord tolerance defaults
to `1e-7`. This differs from SciPy's warning behavior for antipodal inputs.
An extrapolated fraction times the arc angle must remain finite in binary64.
Overlapping Python input arrays are copied as needed before entering C.

## C buffers and errors

All numeric arrays use contiguous column-major storage with explicit C-int
extents. Group names use printable ASCII bytes plus an explicit byte count;
exclude a C string's terminating NUL. Axis enums use the values listed in the
generated shape guide. No Fortran character descriptor crosses C.

Raw C/native witness and symmetry indices are one-based; absent symmetry groups
use zero. Numeric capacity outputs have separate returned extents. Every pointer
must be valid, including buffers with zero extent. Input/output buffers must not
overlap and owned handle arguments must be distinct. Handles must come from the
matching live SciFort library and ownership type. Do not dereference or duplicate
their storage; release each exactly once using its generated destructor.

Status 0 is success; native status 1 signals invalid inputs and Procrustes may
return status 2 for nonconvergence. Adapter status 9 signals invalid transport,
handle aliasing or insufficient capacity; allocation failures use status 8.
Failed reductions/group construction preserve the destination's previous value.
All numeric side capacities are checked before replacing an owned result.
Numeric side buffers are not readable on error; inspect status first. The Python
conveniences raise on a failed native/adapter status; raw groups expose it.

## Focused verification

The interface regression exercises all 23 generated entries, installed SciPy and
independent references, every optional-group combination, raw/Python indices,
capacity failures, destination preservation, ASCII validation, empty/invalid
inputs, strict C11/C++11 callers and independent concurrent calls. Native spatial
regressions cover the same providers and their existing transform dependencies.

From CMD after building the Python library, run the interface tests in each
profile:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_spatial_geometry_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_spatial_geometry_c_api -v
```

The fixture compiles only its dependency closure using gfortran. Checked flags
include `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses `-O3`. Both use
`-std=f2018 -fimplicit-none -Werror=implicit-interface`.
