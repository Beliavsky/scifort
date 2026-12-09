# Rank-seven through rank-ten reduction interfaces

Thirty-two additional C/Python adapters expose the existing native real and
complex reduction kernels for ranks seven through ten. Each rank and type has
`logsumexp_keepdims_Rd`, `logsumexp_signed_keepdims_Rd`, `softmax_axes_Rd` and
`log_softmax_axes_Rd`, where `R` is 7, 8, 9 or 10. The two raw groups now have
48 methods each. Existing symbols and buffer contracts are preserved.

The [Python reduction facade](../bindings/python/scifort/reductions.py) accepts
joint broadcast ranks one through ten. Numerical work stays in Fortran; this
batch adds no numerical approximation. Its complex phase-conversion array
evaluation is flattened as described below; scalar formulas are unchanged.
The reusable generator remains project-independent.

## Calling conventions and shapes

The [kept-dimension contract](reduction_keepdims_c_api.md) applies unchanged.
Raw C dimensions are `n1` through `nR`, then `n_dims`, followed by kept output
extents `o1` through `oR` for reductions. Raw Python methods infer input extents
but default kept extents to one; supply actual kept extents for partial or
empty-axis reductions. Prefer `api.reductions` when working with NumPy axes:

```python
import numpy as np

x = np.arange(12.0).reshape(2, 1, 3, 1, 1, 1, 1, 1, 1, 2)
r = api.reductions.logsumexp(x, axis=(0, -1), b=2.0, keepdims=True)
assert r.outputs["value"].shape == (1, 1, 3, 1, 1, 1, 1, 1, 1, 1)
r = api.reductions.logsumexp(x, b=1j, return_sign=True)
assert r.outputs["logabs"].shape == ()
```

Raw weights have exactly the input shape, even when `has_b=0` omits them.
`has_b=1` applies weights. Python broadcasts weights and inputs jointly before
calling the raw bridge, including singleton expansion and real-to-complex
promotion. Axes refer to that joint shape. `None` reduces all axes, `()` selects
none, and integers/tuples allow negative axes. Duplicate/out-of-range axes are
rejected. Raw `dims` uses unique one-based Fortran axes, including dimension ten.
An empty `dims` array selects no axes. Axis order does not change the result shape.

For each reduced axis, a kept result has extent one; unreduced extents retain
the joint input size in original order. Zero input extents are permitted. Signed
results contain real `logabs` and a real sign or complex unit phase; exact zero
sums return negative infinity and zero. Native zero-weight masking, nonfinite
behavior and complex branch conventions remain in force. Status zero means the
call was valid and can accompany numerical NaNs or infinities.

New weighted rank-seven through rank-ten calls forward directly to
`scifort_special_reductions_high_rank_weighted_6_10`; unweighted reductions and
normalizers use `scifort_special_reductions_high_rank`. The existing rank-six
packing path remains unchanged. Caller-owned result staging validates every
allocation before publishing output, including signed pairs. Status one means
invalid shape/axes/flag; status three means an unexpected allocated result shape.
These errors preserve caller buffers. Python checks output shape, native dtype,
Fortran layout, alignment, writability and non-overlap.

The C ABI uses contiguous column-major storage. Complex buffers interleave real
and imaginary binary64 components, represented by a leading extent two in
generated Fortran declarations. Every buffer pointer and status pointer must be
valid and non-NULL, including empty buffers. Inputs and outputs must be disjoint.
Arbitrary pointer validity cannot be checked by these explicit-shape adapters.
Element counts and all native stride/reduction-size products must fit the default
Fortran integer used by the layout helpers.

## Checked complex phase conversion

Initial checked standalone Fortran callers aborted at high-rank elemental
assignments converting `(logabs, phase)` into complex logarithms. The same
native regression passed in the optimized profile; a checked ABI caller also
passed under the debugger. Backtrace addresses mapped to those array
assignments in the existing unweighted and weighted kernels. The underlying
compiler/runtime cause has not been established.

Forty-eight conversions in the unweighted rank-seven through rank-fifteen and
weighted rank-six through rank-ten modules now flatten both inputs, apply the
same scalar elemental function, and reshape to the already allocated result.
This retains the scalar phase, signed-zero and zero-sum conventions. Flattening
can create additional temporaries; its performance has not been benchmarked. The new
checked callers retain `-O0`, bounds/overflow checks and every assertion.

## Generator and native documentation

Reusable numeric input/output and staged allocatable-output transport now
accept ranks through ten. Higher ranks and rank-three-and-higher `intent(inout)`
tensors remain rejected. High-rank function-result transport and optional arrays
retain their earlier limitations. Shape annotations accept axes one through ten,
then check that each referenced axis exists on its actual argument. No Python
runtime or C rendering convention is changed for existing ranks.

The native review documents 209 procedures: selected rank-seven through rank-ten
weighted/unweighted overloads, additional conversion procedures touched by the
checked-build repair, and the shared private/public layout, grouping,
flattening and broadcast helpers. Trailing shape comments and procedure notes
define original/joint/kept extents, axis-list lengths, empty/error shapes, flat
buffer lengths and index-buffer capacities. Structured annotations remain
limited to reviewed bridge procedures; native prose is not an executable
assertion. Native rank-eleven through rank-fifteen overloads have no reviewed ABI coverage,
even where their shape comments or phase-conversion expressions were updated.

## Validation

The following exact local commands reuse the completed initial same-profile
builds. For a fresh build, omit both `SCIFORT_HIGH_RANK_BASELINE` assignments;
the same test commands then build and cache the full required closure. Run
from the repository root in CMD:

```bat
set SCIFORT_HIGH_RANK_CHECKED=1
set SCIFORT_HIGH_RANK_BASELINE=build\high-rank-reductions-checked
python -m unittest discover -s bindings/python/tests -p test_high_rank_reductions_c_api.py -v
set SCIFORT_HIGH_RANK_CHECKED=0
set SCIFORT_HIGH_RANK_BASELINE=build\high-rank-reductions-optimized
python -m unittest discover -s bindings/python/tests -p test_high_rank_reductions_c_api.py -v
set SCIFORT_HIGH_RANK_CHECKED=
set SCIFORT_HIGH_RANK_BASELINE=
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_rank_seven_ten.py -v
set PYTHONPATH=tools\cabi_generator\tests;tools\cabi_generator
build\cabi-generator-venv\Scripts\python.exe -m unittest test_rank_five_six test_rank_three_inputs test_rank_three_outputs test_rank_four_affine test_shape_contracts test_integer_kinds test_allocatable_outputs -v
set PYTHONPATH=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The focused harness compiles only the changed groups' native dependency closure
and caches each library against compiler version, flags and source hashes.
On Windows, `SCIFORT_HIGH_RANK_BASELINE` may select a completed same-profile
focused build for incremental DLL reuse. Its compiler/version/flags and every
unchanged dependency hash must match; changed kernels, bridges and adapters
are rebuilt. The incremental build also hashes its dependency DLL. Native clients link a
filtered import library that excludes rebuilt exports, preventing GNU ld from
selecting duplicate old symbols from that dependency DLL.
Checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use
`-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
The existing compiler-sensitive rank-five weighted standalone regression caller
keeps its documented `-Og` adjustment, with all checks and assertions retained;
the checked library and ABI agreement client use `-O0`.

Tests include native/C agreement for every axis subset at each new rank, weighted
and unweighted real/complex sums, C11/C++11 clients, SciPy references, layouts,
broadcast expansion, cancellation, empty/nonfinite inputs and preserved caller
outputs on invalid requests. The new fixture independently exercises real,
integer and complex transport, nondefault allocation bounds, missing/wrong
allocations, negative extents and empty axes in both profiles. Lower-rank
regressions cover the changed facade and shared generator validation.
The existing unweighted native rank-seven through rank-fifteen regression is
also run with a direct module import in a local copy; its assertions are unchanged.

Source/prototype comparisons, ASCII/column checks, local links and the generated
artifact check complete validation. The full numerical suite is not rerun for
this bounded transport change; it remains required before a release or merge.

Final local results with Equation GNU Fortran/GCC/G++ 17.0.0
(20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3:

| Check | Result |
| --- | --- |
| Checked SciFort integration | 21 tests passed |
| Optimized SciFort integration | 21 tests passed |
| Independent rank-seven through rank-ten fixture | 2 tests passed |
| Selected lower-rank generator regressions | 18 tests passed |
| Reviewed pipeline | 1,191 artifacts consistent |

Both integration profiles include C11/C++11 clients, native/C comparisons for
every axis subset at each new rank, twelve existing native regression programs
and the repaired unsigned complex conversion paths. The new checked ABI client
and native high-rank regression remain at `-O0`.
