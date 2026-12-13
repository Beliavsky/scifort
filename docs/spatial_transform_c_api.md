# Owned rotation and rigid-transform interfaces

The generator exposes scalar rotations, deterministic rotation stacks, scalar
rigid transforms and rigid-transform stack methods as raw C/Python interfaces. Numerical
calculations stay in the original native providers. Private quaternion fields,
allocation descriptors and derived-type layouts remain inside Fortran.

| Raw Python group | Operations |
| --- | --- |
| `api.spatial_transform_ownership` | Create/destroy rotation, rotation-stack, rigid and rigid-stack handles |
| `api.spatial_rotation` | Scalar constructors, conversions, apply, inverse, composition, magnitude, Slerp and means of borrowed rotation lists |
| `api.spatial_rotation_stack` | All 28 deterministic native stack overloads, including construction/concatenation from borrowed value lists |
| `api.spatial_rigid` | Scalar constructors, conversions, apply, inverse, composition and powers |
| `api.spatial_rigid_stack` | Constructors including borrowed rotations, conversions, indexing, broadcasting, inverse, composition, powers and mean |

These groups use the generated `ArrayResult` convention: inspect `status` before
reading `outputs`. They complement `api.spatial.distance`; a SciPy-style owned
object facade is still to be added. Existing native APIs are unchanged.

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
created = api.spatial_transform_ownership.rotation_create()
if created.status:
    raise ValueError(created.status)
rotation = created.outputs["handle"]
try:
    result = api.spatial_rotation.from_rotvec([0., 0., .3], destination=rotation)
    if result.status:
        raise ValueError(result.status)
    matrix = api.spatial_rotation.as_matrix(rotation)
    if matrix.status:
        raise ValueError(matrix.status)
    print(matrix.outputs["values"])
finally:
    rotation.close()
```

Each result-producing native object call takes a distinct, live `destination`
handle of the required type. The adapter evaluates into a temporary native value,
preserves a nonzero native status, then checks the result's logical `valid()`
method. It replaces the destination only after success. Failure leaves its
previous native value intact. Numeric output buffers have separate contracts;
their contents need not be preserved on error.

Scalar rotation/rigid factories initially hold native identity values. A newly
created stack is invalid until a successful constructor replaces it. `valid`
and `get_size` permit inspecting a default stack; other reviewed object methods
require valid inputs. Repeated Python close and C null destruction are harmless.
Wrong-type and closed handles are rejected by Python. C callers must use only
live handles created by the matching factory in the same library, and must not
forge pointers or reuse released slots.

Borrowed object lists use Python lists/tuples of typed owning handles, or C
`void *const *` arrays with an explicit length. The bridge copies each reviewed
native value into an invocation-local array before calling the unchanged native
routine. Lists may repeat handles; borrowing never transfers ownership. A scalar
input can also appear in a borrowed list. The destination must differ from every
input element, so `mean([rotation], destination=rotation)` is an alias error.
Python freezes and locks borrowed inputs for the call; C callers keep them
alive and synchronize access. Native private components are never exposed.

## Conventions and memory

- Rotations are active and right-handed. Default quaternions use `(x,y,z,w)`;
  optional `scalar_first` selects `(w,x,y,z)`. `canonical` chooses the documented
  quaternion sign. Degrees flags preserve the native defaults when absent.
- Euler axis strings are case-sensitive: lowercase extrinsic, uppercase
  intrinsic. The generated enums include all valid one-to-three-axis sequences;
  decomposition requires three axes. C `gimbal_lock` flags are integers 0/1;
  Python decodes logical arrays, including `approx_equal`, to NumPy booleans.
  Davenport order accepts `e`, `extrinsic`, `i`, or `intrinsic`.
- Rigid transforms apply `x' = R*x+t`. Exponential coordinates are
  `(rx,ry,rz,vx,vy,vz)`; dual quaternions contain real then dual components.
  Native fractional powers and the stack mean retain their native definitions.
- Points occupy rows. Stack matrices have shape `(n,4,4)`, point arrays `(n,3)`.
  Stack application/composition supports native size-one broadcasting. Raw
  stack `at` and rotation-stack `slice` indices are **one-based**. Raw Python
  `get_size` calls native `%size()`; C symbols end in `_size`. Empty integer
  index buffers need an integer dtype, such as `np.array([], dtype=np.intc)`.
- Allocated numeric results use explicit caller capacities and `used_values*`
  extents. Raw Python callers supply `n_values1`, `n_values2`, etc.; generated
  fixed-size conversion results have configured output extents. Insufficient
  capacity returns 9 and required extents. Successful excess capacity is zeroed.
  Euler/Davenport stack calls also take `n_gimbal_lock1` and return
  `used_gimbal_lock1`. Result and flag capacities are checked before either
  array's native values are copied; unused logical capacity is false.
- All C arrays are contiguous column-major buffers; all pointers, including empty
  placeholders and scalar outputs, must be valid and nonnull. Buffers must not
  overlap. Input/destination handles and multiple scalar input handles must be
  distinct; repetition within borrowed input lists is permitted.
  To compose a value with itself, first create a separate copy through a native
  representation constructor.
- Optional flags are 0/1; absent scalar values are ignored. Native logical values
  are converted to/from integer flags inside Fortran. No native logical layout
  crosses C. Unknown present enums or invalid flags return 9 before native work.
- Status 0 means completion, 1 native/validity failure, 8 bridge allocation
  failure and 9 transport/capacity failure. A few native numeric functions have
  no status channel and deliberately return NaN for invalid numeric inputs; that
  behavior is retained with status 0. Always follow the native method contract.
- Independent objects can be used concurrently. Python locks owning handles
  during calls; C callers synchronize shared objects and destruction. Intrinsic
  native allocation/copy failures retain compiler behavior; the bridge does not
  promise recovery from every native resource failure.

Rotation-stack `identity(0)`, an empty integer slice and concatenation of an empty
list produce valid empty stacks. Numeric representation constructors and
`from_rotations` require at least one orientation. Representations and a common
vector can be evaluated for a valid empty stack; paired-array application,
stack/stack composition, approximate equality and means have additional native
nonempty requirements. These rules follow the native procedures.

The generated shape guides give exact signatures and enums:
[ownership](spatial_transform_ownership_shapes.md),
[rotation](spatial_rotation_shapes.md), [rigid](spatial_rigid_shapes.md), and
[rigid stack](spatial_rigid_stack_shapes.md), plus
[rotation stack](spatial_rotation_stack_shapes.md). The corresponding headers are under
[include](../include/). Native mathematical contracts remain documented in
[rotation utilities](spatial_transform.md) and the source procedures.

## Coverage still to add

Borrowed native object-array inputs are implemented for rotation means, rotation
stack construction/concatenation and rigid-stack construction. Interfaces still
to add include explicit rotation RNG streams/random samplers, rotation/rigid
grids, rotation splines and N-dimensional transforms. `rotation_slerp_path` needs
object-array output transport; `rotation_align_vectors` needs reviewed side
outputs with an owned result. These remain part of the interface objective.

## Focused checks

[Scalar/rigid tests](../bindings/python/tests/test_spatial_transform_c_api.py) and
[rotation-stack tests](../bindings/python/tests/test_rotation_stack_c_api.py) check
every selected overload, constructor failure rollback, lifetime/type/alias
checks, capacities, Euler conventions, gimbal flags, direct native value/layout
agreement, independent concurrency and strict C11/C++11 clients.
Native rotation/rigid tests also cover dependent stacks,
grids, groups, splines and N-dimensional transforms. From CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_spatial_transform_c_api test_rotation_stack_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_spatial_transform_c_api test_rotation_stack_c_api -v
```

Checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use
`-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Strict C11/C++11 clients use `-pedantic-errors -Wall -Wextra -Werror`.
