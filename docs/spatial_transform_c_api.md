# Owned rotation and rigid-transform interfaces

The generator exposes scalar/stack rotations and rigid transforms, rank-two grids
and explicit rotation RNG streams as raw C/Python interfaces. Numerical
calculations stay in the original native providers. Private quaternion fields,
allocation descriptors and derived-type layouts remain inside Fortran.

| Raw Python group | Operations |
| --- | --- |
| `api.spatial_transform_ownership` | Create/destroy rotation, rotation-stack, rotation-RNG, rigid, rigid-stack and rotation/rigid-grid handles |
| `api.spatial_rotation` | Scalar constructors, conversions, apply, inverse, composition, magnitude, Slerp, means of borrowed rotation lists and vector alignment with optional sensitivity |
| `api.spatial_rotation_stack` | All 28 deterministic native stack overloads, including construction/concatenation from borrowed value lists |
| `api.spatial_rotation_rng` | Full-width seed construction, validity, uniform draws and scalar/stack random rotations |
| `api.spatial_symmetry` | Finite proper-rotation groups and scalar/stack symmetry reduction, with optional group indices |
| `api.spatial_rotation_grid` | All 24 rank-two rotation overloads, explicit random streams and axis means |
| `api.spatial_rigid_grid` | All 28 rank-two rigid overloads, generic constructors, broadcasting and reductions |
| `api.spatial_rotation_spline` | Cubic orientation paths, body angular rates and accelerations |
| `api.spatial_rotation_nd` / `api.spatial_rigid_nd` | Arbitrary-rank native constructors, representations, broadcasting and application |
| `api.spatial_rigid` | Scalar constructors, conversions, apply, inverse, composition and powers |
| `api.spatial_rigid_stack` | Constructors including borrowed rotations, conversions, indexing, broadcasting, inverse, composition, powers and mean |

These groups use the generated `ArrayResult` convention: inspect `status` before
reading `outputs`. Together they expose 202 operation entry points and twenty ownership
entry points. They complement `api.spatial.distance` and the owned rotation
object layer at `api.spatial.transform`. Existing native APIs are unchanged.
See [symmetry and point geometry](spatial_geometry_c_api.md) for group reduction,
ASCII input, index conventions and the six additional point-geometry entries.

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

## Owned Python rotation objects

`api.spatial.transform.rotation` constructs scalar rotations or one-dimensional
stacks according to the input rank. It supports quaternion, matrix, rotation-vector,
MRP, Euler and Davenport representations, application, composition, inverse,
powers, approximate equality, means, concatenation and indexing. Numerical work
uses the generated interfaces above. Python indexing is zero-based; negative
indices, slices and masks select independently owned values.

```python
transform = api.spatial.transform
with transform.rotation.from_rotvec([0., 0., .3]) as rotation:
    print(rotation.apply([1., 0., 0.]))
    with rotation * rotation as doubled:
        print(doubled.as_rotvec())

with transform.rng(123) as state:
    with transform.rotation.random(4, state=state) as rotations:
        print(rotations.as_quat())

with transform.rigid.from_translation([1., 2., 3.]) as rigid:
    print(rigid.apply([0., 0., 0.]))

with transform.rotation.from_euler("z", [0., 90.], degrees=True) as keys:
    with transform.slerp([0., 1.], keys) as interpolate:
        with interpolate([0., .5, 1.]) as values:
            print(values.as_matrix())
```

Use `close()` or context managers for deterministic release. Representation
arrays remain valid after their owner is closed. Explicit `rotation.copy()`
creates an independent native value; generic Python copy/deepcopy/pickling is
rejected. Slerp retains independent copies of its keyframes and returns new
owners. `transform.rigid` constructs scalar/stack rigid objects with the same
ownership rules; its translation and rotation properties return independent values.

Euler/Davenport decompositions warn when any returned orientation has gimbal
lock. The `return_gimbal_lock=True` option is a **SciFort extension**: it returns
`(angles, flags)` without the warning. `Rotation`, `RotationRNG`, `RotationSlerp`
and `RigidTransform` are exported value classes; construct them through this
library-bound namespace.

## Explicit streams and Slerp output slots

`transform.rng(seed)` and raw `api.spatial_rotation_rng.from_seed(seed, destination=...)`
accept exact signed 64-bit integers, including both endpoints. The corresponding
C symbol is `scifort_spatial_rotation_rng_seed` and takes `int64_t`. Floating-point,
boolean and out-of-range seeds are rejected by Python. `reseed` restarts the same
native stream. This stream is distinct from NumPy's RNG and SciFort distribution
streams; equal seeds do not imply equal streams across those APIs.

Random rotation calls require explicit valid state. The native optional RNG is
always supplied through these interfaces. They evaluate on a private trial state
and commit state and destination together after successful completion. A failed
call leaves both intact; a zero-length random stack consumes no draws.

Raw `slerp_path(times, rotations, query_times, values)` receives borrowed keyframe
handles and a list of live caller-owned rotation destination slots. It returns
`used_values`; C has an explicit slot capacity. Slots must be distinct from each
other and every input. Native failure returns count zero; insufficient capacity
returns status 9 and the required count. All slots remain unchanged on failure;
successful unused slots are also unchanged. Empty queries and empty output-slot
lists are supported. Output slots remain owned by their caller throughout.

## Rank-two grids and alignment

The raw grid groups retain native two-axis broadcasting and one-based indexing.
Numeric inputs use shapes such as `(n,m,3)` for rotation vectors or translations,
`(n,m,3,3)` for rotation matrices and `(n,m,4,4)` for homogeneous transforms.
All reviewed public native grid overloads are represented, including constructors,
conversion, application, composition, inversion and means. Grid factories start
invalid; constructors require positive batch extents. See the generated guides
for exact capacities and the dimensions of axis-reduction results.

Borrowed rank-two inputs (`from_rotations`, `from_transforms` and rigid
`from_components_array`) use a flat handle list and a separate shape vector.
Order handles with the first grid index varying fastest, for example
`[r00, r10, r01, r11]` with shape `[2,2]`. The shape product must equal the list
length; negative, overflowing or inconsistent dimensions return status 9 before
native work. The native values are copied locally; lists retain ownership and
may repeat inputs. The destination must differ from all borrowed handles.
`from_components_rotation_grid` accepts an existing rotation-grid handle instead.

`rotation.align_vectors(a, b, weights=None, return_sensitivity=False)` returns
an owned rotation and residual; requesting sensitivity adds its matrix to the
tuple. The two raw entries are `align_vectors` and `align_vectors_sensitivity`.
The former leaves native sensitivity absent, permitting native single-vector
and infinite-weight cases. Sensitivity requires finite weights and an identifiable
multi-vector fit. Failed calls preserve the destination rotation. Numeric side
outputs may be overwritten on failure and must be read only after status zero.
Native alignment weights must be strictly positive; zero weights are rejected,
which differs from SciPy's nonnegative-weight convention.

`transform.rigid` supports scalar/stack matrix, exponential-coordinate and dual
quaternion constructors, components from owned rotations, translation/rotation
properties, application, composition, inverse, powers and means. Numeric scalar
versus stack ranks follow the rotation object convention. Indexing is zero-based;
returned transforms own independent values. Native rigid stacks require at least
one transform, so empty construction/selection raises `ValueError`. This differs
from valid empty rotation stacks. Raw numeric methods without a native status
channel can retain native empty-array sentinels for invalid numeric input;
transport status zero does not turn those sentinels into a valid transform.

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
[rotation stack](spatial_rotation_stack_shapes.md) and
[rotation RNG](spatial_rotation_rng_shapes.md),
[rotation grid](spatial_rotation_grid_shapes.md) and
[rigid grid](spatial_rigid_grid_shapes.md). The corresponding headers are under
[include](../include/). Native mathematical contracts remain documented in
[rotation utilities](spatial_transform.md) and the source procedures.

## Additional coverage

Borrowed native object-array inputs are implemented for rotation means, rotation
stack construction/concatenation and rigid-stack construction. Interfaces still
now include [rotation splines and arbitrary-rank transforms](spatial_spline_nd_c_api.md).
Python grid object conveniences, finite rotation groups and symmetry-aware
reduction remain to be added; the raw grid operations are generated.

## Focused checks

[Scalar/rigid tests](../bindings/python/tests/test_spatial_transform_c_api.py) and
[rotation-stack tests](../bindings/python/tests/test_rotation_stack_c_api.py),
[stream/Slerp tests](../bindings/python/tests/test_rotation_stream_c_api.py) and
[Python object tests](../bindings/python/tests/test_rotation_facade.py) and
[grid/alignment/rigid tests](../bindings/python/tests/test_transform_grid_c_api.py) check
every selected overload, constructor failure rollback, lifetime/type/alias
checks, capacities, Euler conventions, gimbal flags, direct native value/layout
agreement, independent concurrency and strict C11/C++11 clients.
Native rotation/rigid tests also cover dependent stacks,
grids, groups, splines and N-dimensional transforms. From CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_spatial_transform_c_api test_rotation_stack_c_api test_rotation_stream_c_api test_rotation_facade test_transform_grid_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_spatial_transform_c_api test_rotation_stack_c_api test_rotation_stream_c_api test_rotation_facade test_transform_grid_c_api -v
```

Checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use
`-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Strict C11/C++11 clients use `-pedantic-errors -Wall -Wextra -Werror`.

Generator regeneration is checked separately:

```bat
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check --timing
```
