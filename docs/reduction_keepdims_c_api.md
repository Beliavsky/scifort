# Kept dimensions and Python reduction axes

Twenty-four C interfaces provide kept dimensions and explicit axis lists in
the reviewed real/complex rank-two through rank-four reduction bridges.
Native numerical kernels and existing symbols are unchanged.
Rank-one Python inputs use a singleton leading dimension internally.

| Raw method on `real_reductions` / `complex_reductions` | Output shape |
| --- | --- |
| `logsumexp_keepdims_2d` | Input shape with reduced extents replaced by one |
| `logsumexp_signed_keepdims_2d` | Same shape for `logabs` and `sign_value` |
| `softmax_axes_2d` | Input shape |
| `log_softmax_axes_2d` | Input shape |

The same four methods are available with suffixes `_3d` and `_4d`.
`dims` contains unique one-based Fortran axes through the input rank. An empty
integer array means no reduction; axis order is immaterial. `n_dims` is between
zero and the input rank. Empty input extents are valid. For kept-dimension
calls, rank-two callers provide `out_rows` and `out_cols`; rank-three/four
callers provide `o1` through `o3`/`o4`. Each reduced extent is exactly one, even
when its input extent is zero; unreduced extents equal the input extents.
The raw Python methods default all output extents to one; supply the actual
extents explicitly for partial or empty-axis reductions.
The higher-rank C dimensions `n1` through `n3`/`n4` are input extents in
Fortran order; they do not change axis numbering or column-major layout.

Raw weights must match the input shape, including when `has_b=0` omits them.
`has_b=1` applies them. Signed complex calls return real log magnitudes and
complex unit phases; exact cancellation returns negative infinity and zero.
Unsigned real negative sums return NaN. Native zero-weight NaN masking,
infinity behavior and complex branch conventions are preserved. Numerical
NaNs have status zero; a valid transport call does not imply a finite result.

Status 1 means invalid extents, axes, shapes or flags. Status 3 means an
unexpected native allocation shape, including incorrect caller-supplied kept
extents. Both statuses preserve all caller result buffers. Arrays use
contiguous column-major storage and must not overlap. All C pointers must be
valid and non-NULL, including pointers to empty buffers. These adapters do
not check arbitrary pointer validity. Complex buffers use the existing paired
real-component convention described in the generated headers.

See [real shapes](real_reductions_shapes.md),
[complex shapes](complex_reductions_shapes.md) and the
[earlier reduction contract](lambert_reductions_c_api.md).

## Python facade

`Scifort.reductions` owns the project-specific conventions. The reusable
generator remains unchanged. Methods return `ArrayResult(status, outputs)`:

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
x = np.array([[1., 2., 3.], [4., 5., 6.]])
r = api.reductions.logsumexp(x, axis=-1, b=[1., 2., 1.], keepdims=True)
assert r.status == 0
assert r.outputs["value"].shape == (2, 1)

signed = api.reductions.logsumexp(x, axis=0, b=[1., -1., 1.], return_sign=True)
logs, signs = signed.outputs["logabs"], signed.outputs["sign_value"]
probabilities = api.reductions.softmax(x, axis=-1).outputs["value"]
```

- Inputs must have rank one through four. Weights may be scalar or broadcastable;
  singleton expansion of `x` is allowed, and the joint rank must remain one
  through four. Integer/real inputs use float64; any complex input uses complex128.
- `axis=None` selects every axis of the joint broadcast shape. An integer or
  tuple selects axes using NumPy numbering, including negative indices.
  Duplicate axes, booleans, noninteger axes and out-of-range axes are rejected.
- `axis=()` selects no axes. Weighted log-sum-exp still applies each weight;
  softmax/log-softmax return one/zero for finite entries and native NaNs for
  nonfinite entries. No normalization mathematics is implemented in Python.
- `keepdims=True` retains reduced dimensions at extent one. Otherwise they
  are removed; a whole reduction returns a zero-dimensional array.
- `return_sign=True` returns `logabs` and `sign_value`; otherwise the key is
  `value`. Softmax/log-softmax preserve input shape.
- Optional `out` is a dictionary containing exactly the result keys. Arrays
  must have the exact result shape, native float64/complex128 dtype, writable
  Fortran-contiguous storage, and no overlap with original inputs or each
  other. Checks precede broadcast/dtype copies; returned buffers retain their
  identities. Python validation errors raise exceptions before native calls.

## Validation and limits

All fourteen focused tests pass in checked and optimized Windows builds with
Equation gfortran/gcc/g++ 17.0.0 20261129 (experimental), Python 3.13.3,
NumPy 2.2.6 and SciPy 1.15.3. Checked flags are
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Focused builds recompile the reduction/Lambert modules, bridges, adapters and
clients. Unchanged dependencies use cached DLLs compiled with gfortran
17.0.0 20260510; this is distinct from the compiler used for the fresh objects.

The focused Lambert/reduction harness exercises all 54 interfaces in these
three groups, including the sixteen new rank-three/rank-four entry points.
It checks real/complex native agreement for every axis subset,
C11/C++11 clients, SciPy public numerical references, broadcast expansion,
negative/empty axes, kept/scalar shapes, signed cancellation, empty inputs,
nonfinite behavior, output identity, alias rejection and atomic error results.
Eight existing native regression programs retain their assertions: Lambert W,
complex reductions, broadcast reductions, expanding broadcasts, rank-three
reductions and real/complex/weighted rank-four reductions.
Empty-sum checks use the mathematical identity (log magnitude negative
infinity, sign zero) and documented kept shapes: installed SciPy 1.15.3
returns inconsistent signs/shapes for some empty inputs. This reference
limitation does not change SciFort's native empty-sum contract.

Exact local CMD commands (the same harness supports a normal full binding
build when these local dependency-cache overrides are absent):

```bat
set SCIFORT_LAMBERT_REDUCTIONS_PYTHON=%CD%\build\reductions-nd-work\python\_generated.py
set SCIFORT_LAMBERT_REDUCTIONS_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_lambert_reductions_c_api.py -v
set SCIFORT_LAMBERT_REDUCTIONS_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_lambert_reductions_c_api.py -v
set SCIFORT_LAMBERT_REDUCTIONS_PYTHON=
set SCIFORT_LAMBERT_REDUCTIONS_BASELINE=
```

This interface is limited to joint ranks one through four. Native higher-rank
overloads remain outside this reviewed ABI. No Linux/macOS validation or
full `fpm test` is implied by the focused Windows checks.

The numerical statements and reusable generator are unchanged, so validation is
limited to the affected transport, facade and dependent integration paths.
The full suite and unchanged generator unit suite are not rerun. Source ASCII,
Fortran column limits, local links, existing C signatures and the final diff
are checked. The normal binding build plan changes only source hashes.

Regeneration with fparser 0.2.5 and the following consistency check cover all
1,176 pipeline artifacts:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

A scoped reduction audit finds 48 configured bridge interfaces, six reachable
native generic exports, zero candidates, zero unresolved exports and zero
source-inspection errors. These are reachability counts, not proof that every
rank or overload has a reviewed ABI. The historical whole-project inventory
is not refreshed. Audit-only assumed-rank/SELECT RANK projections never feed
wrapper generation or execution.

## Native shape review

The rank-three/rank-four native review covers ninety procedures, including
real/complex and mixed-weight overloads, single-axis and kept reductions,
normalizers, private full-weight kernels, broadcast helpers, dimension-mask
helpers and allocation helpers. Readable trailing comments define input and
result shapes. Procedure documentation defines joint extents, minimum sizes,
empty axes, retained axis order and error shapes. Private full-weight kernels
require weights already expanded to the input shape; they do not independently
broadcast. Broadcast helpers return joint-shaped arrays on success and empty
arrays on failure. Structured contracts remain limited to reviewed bridges;
the readable native comments are not executable assertions.
