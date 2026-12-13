# Rotation splines and arbitrary-rank transforms

The reusable generator forwards these native APIs through explicit C buffers,
shape vectors and caller-owned opaque values. Python offers both the generated
raw groups and objects at `api.spatial.transform`. Calculations remain in the
original native providers.

| Raw Python group | Coverage |
| --- | --- |
| `api.spatial_rotation_spline` | Construction, validity, scalar orientation/rate/acceleration, orientation paths and paths with derivatives |
| `api.spatial_rotation_nd` | All 15 public native constructor/method entries; required runtime inputs support every native rank |
| `api.spatial_rigid_nd` | All 18 public native constructor/method entries, including component broadcasting and powers |

The spline group has seven entries: two variants forward its native path
procedure. The shared ownership group adds create/destroy pairs for spline,
rotation-array and rigid-array values. Existing symbols and native APIs are
retained. Shape and signature details are generated in the
[spline](spatial_rotation_spline_shapes.md),
[rotation-array](spatial_rotation_nd_shapes.md),
[rigid-array](spatial_rigid_nd_shapes.md) and
[ownership](spatial_transform_ownership_shapes.md) guides.

## Owned Python objects

```python
import numpy as np

transform = api.spatial.transform
with transform.rotation_array.from_rotvec(np.zeros((2, 1, 3))) as rotations:
    print(rotations.shape)                        # (2, 1)
    print(rotations.apply(np.ones((1, 3, 3))).shape)  # (2, 3, 3)
    with transform.rigid_array.from_components(np.ones((1, 3, 3)), rotations) as rigid:
        print(rigid.as_matrix().shape)             # (2, 3, 4, 4)
        with rigid[-1, -1] as scalar:
            print(scalar.translation)

with transform.rotation.from_euler("z", [0., 45., 90.], degrees=True) as keys:
    with transform.spline([0., 1., 2.], keys) as spline:
        with spline([0., .5, 1.5, 2.]) as orientations:
            print(orientations.as_quat())
        print(spline([0., .5, 1.5, 2.], order=1))   # angular velocity
        print(spline(.5, order=2))                 # angular acceleration
```

`RotationSpline` and `TransformArray` are exported value classes; construct them
through this library-bound namespace. Use `close()` or context managers for
deterministic release. Returned NumPy arrays and returned native objects have
independent ownership. Generic Python copying/pickling is rejected; tensor
`copy()` reconstructs an independent owner through native representations.

Tensor `shape` contains batch axes, excluding representation axes; `size` counts
stored transforms. An empty shape `()` denotes one scalar, not an empty tensor.
`identity(shape)` accepts at most fourteen positive batch extents. Integer
coordinate indexing is zero-based and accepts negative coordinates; supply a
coordinate for every batch axis. Partial indexing and tensor slicing are not
implemented. The returned coordinate value is an ordinary owned scalar rotation
or rigid transform. Representations, inverse, composition and application follow
the native right-aligned size-one broadcasting rules. Powers are provided for
rigid tensors, matching the native API. Native rigid means/powers retain their
documented mathematical definitions in the [transform guide](spatial_transform_c_api.md).

Spline construction copies its keyframes, so source owners can be closed after
construction. Query times may be unordered, repeated or outside the keyframe
interval. Finite extrapolation uses the native endpoint polynomial. Order zero
returns an owned scalar rotation or stack; orders one and two return body angular
velocity and acceleration in radians per time unit and radians per squared time
unit. Vector derivative evaluation uses one generated joint-output call. Empty
query vectors are accepted. An invalid query leaves the spline usable.

## C layout and raw Python contracts

- Component inputs have native rank 1..15 and trailing widths 3, 4, 6 or 8.
  Matrix inputs have rank 2..15 and trailing `(3,3)` or `(4,4)` axes. Thus matrix
  constructors support at most thirteen batch axes; component constructors and
  identity can represent fourteen. Tensor representation outputs are flat native
  rows plus separate batch shape information; Python objects reshape them.
- A runtime-rank C input uses a contiguous flat real buffer and an integer vector
  containing its full native shape. Column-major order applies, with the first
  index varying fastest. The shape product must equal the real buffer length.
  Invalid ranks, negative extents, count mismatches and overflowing products
  return transport status 9 before native execution. No descriptor crosses C.
- Raw Python also receives these flat buffers and integer shape vectors. Use
  `array.ravel(order="F")` and `np.asarray(array.shape, dtype=np.intc)`. Runtime
  shape arguments precede ordinary inputs in generated Python signatures;
  keyword arguments avoid ordering mistakes. Use an explicitly integer empty
  vector such as `np.empty(0, dtype=np.intc)` for scalar batch shape/coordinates.
- Allocated representation and application results use explicit capacities and
  returned `used_*` extents. Application also returns the broadcast batch shape.
  Numeric result and shape capacities are checked jointly before copies. Numeric
  buffers are unreadable on error; insufficient capacity returns 9 and metadata.
- Spline paths accept live, distinct caller-owned rotation slots. Orientation-only
  calls omit the native optional derivative arrays. Derivative calls additionally
  take rate/acceleration capacities. All capacities are checked and all returned
  native values are staged before any slot is replaced. Failure preserves every
  slot; successful unused slots remain unchanged. Slot ownership never transfers.
- Constructors and object-producing methods replace destinations only after
  native completion and validity checks. Input/destination aliasing is rejected.
  Borrowed input lists retain ownership and may repeat handles. Independent
  objects support independent calls; C callers synchronize shared owners and
  destruction. Keep buffers valid, nonnull and nonoverlapping, even for empty
  placeholders. Native allocation/copy failures retain the general limitations
  described in the [transform guide](spatial_transform_c_api.md).
- Status 0 means completion; 1 means native/validity failure; spline construction
  can return native nonconvergence status 2. Allocation failure is 8 and transport
  or capacity failure is 9. Python objects raise `ValueError` for nonzero native
  completion; raw calls return `ArrayResult` for explicit inspection.

## Focused checks

[Interface tests](../bindings/python/tests/test_spline_nd_c_api.py) cover all
reviewed native entries, every supported constructor/application input rank,
native/SciPy references, column-major ordering, capacities, failures, ownership
and strict C11/C++11 clients. Native spatial regressions cover the private solver,
shape/count helpers and dependent transform APIs. From CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_spline_nd_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_spline_nd_c_api -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check --timing
```

Checked Fortran builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized
builds use `-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C/C++ clients use `-std=c11`/`-std=c++11 -pedantic-errors -Wall -Wextra -Werror`.
