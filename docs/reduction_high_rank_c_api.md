# Rank-seven through rank-fifteen reduction interfaces

Real and complex reduction adapters now cover every Fortran array rank, one
through fifteen. This batch adds 40 C/Python methods for ranks eleven through
fifteen, following the 32 adapters for ranks seven through ten. The raw real and
complex groups each contain 68 methods; existing symbols and buffer contracts
are preserved. Each new rank and type provides `logsumexp_keepdims_Rd`,
`logsumexp_signed_keepdims_Rd`, `softmax_axes_Rd` and `log_softmax_axes_Rd`.

The [Python facade](../bindings/python/scifort/reductions.py) accepts joint
broadcast ranks one through fifteen. It supports scalar/broadcast weights,
negative or tuple axes, `None`, empty axes, scalar/kept results and caller-owned
outputs. Numerical work stays in Fortran. Structured shape annotations remain
limited to reviewed bridges; native shape prose is not an executable assertion.

## Shapes and calling conventions

The [kept-dimension contract](reduction_keepdims_c_api.md) applies. Raw C calls
receive `n1` through `nR`, then `n_dims`, and reduction result extents `o1`
through `oR`. Raw Python methods infer input extents but default result extents
to one; supply actual kept extents for partial/empty-axis reductions, or use
`api.reductions`:

```python
import numpy as np

x = np.arange(6.0).reshape((2,) + (1,) * 13 + (3,))
r = api.reductions.logsumexp(x, axis=(0, -1), b=2.0, keepdims=True)
assert r.outputs["value"].shape == (1,) * 15
r = api.reductions.logsumexp(x, b=1j, return_sign=True)
assert r.outputs["logabs"].shape == ()
```

Raw `b` matches `x` exactly, including when `has_b=0`; `has_b=1` applies weights.
The facade broadcasts jointly and promotes to complex as needed before calling
the bridge. Raw `dims` contains unique one-based axes; an empty list selects
none. Reduced axes have extent one, including empty reduced axes; other extents
retain their joint broadcast sizes. Empty input extents are permitted. Signed
results contain real log magnitude and a real sign or complex unit phase. A
zero sum yields negative infinity and zero. Valid calls may return numerical
NaNs or infinities according to native conventions.

Status 1 rejects invalid dimensions, axes or flags. Status 3 rejects missing or
wrong-shaped allocated results. Outputs remain unchanged on either error;
signed pairs are validated together before publication. Python validates dtype,
shape, alignment, Fortran layout, writability and non-overlap of output buffers.

Weighted ranks seven through ten call
`scifort_special_reductions_high_rank_weighted_6_10`; ranks eleven through
fifteen call `scifort_special_reductions_high_rank_weighted_11_15`. Unweighted
reductions and normalizers use `scifort_special_reductions_high_rank`. The
existing weighted rank-six packing path is retained.

## Complex transport at rank fifteen

C buffers contain contiguous column-major elements, each represented by real
then imaginary binary64 components. Ranks below fifteen retain a leading
component extent two in generated Fortran. At rank fifteen, adding that axis
would exceed Fortran's rank limit, so generated adapters use flat assumed-size
real buffers. The C byte order and Python packing convention stay the same.

The flat path checks counts before allocation or component-buffer access.
Twice each nonempty complex element count must fit the default Fortran integer;
overflow returns status 1 without changing outputs. Every input/output/status
pointer must be valid and non-NULL, including empty buffers. No buffers may
overlap. These adapters cannot establish arbitrary pointer validity. All native
element counts, strides and reduction-size products must fit default integers.

## Native documentation and complex evaluation

The review completes shape comments for the remaining high-rank native
overloads, defining original/joint/kept extents, axis-list lengths, permitted
empty shapes, invalid-result shapes and broadcasting. Previously reviewed
shared layout/grouping helpers keep their documented flat-buffer lengths and
capacity requirements. Explicit-shape declarations do not repeat their extents
in comments.

An earlier checked standalone caller aborted at high-rank elemental assignments
converting log magnitude and phase into complex logarithms. The underlying
compiler/runtime cause remains unresolved. The previous batch flattened 48
conversions; this batch applies the same evaluation form to 30 conversions in
the weighted rank-eleven through rank-fifteen module. Inputs are flattened, the
unchanged scalar elemental function is applied, and results are reshaped to the
allocated output. Scalar formulas, signed-zero and zero-sum conventions remain
unchanged. Extra temporary-array costs have not been benchmarked.

## Focused validation commands

From CMD, fresh focused builds use:

```bat
set SCIFORT_HIGH_RANK_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_high_rank_reductions_c_api.py -v
set SCIFORT_HIGH_RANK_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_high_rank_reductions_c_api.py -v
set SCIFORT_HIGH_RANK_CHECKED=
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_rank_eleven_fifteen.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

For the local runs, matching completed dependency builds were reused by setting
`SCIFORT_HIGH_RANK_BASELINE=build\high-rank-reductions-checked` or
`build\high-rank-reductions-optimized` for the respective command, then clearing
the variable. That mode verifies compiler version, flags and every unchanged
dependency hash; rebuilt exports take priority over baseline DLL exports.

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
The inherited standalone rank-five weighted caller retains its previously
documented `-Og` workaround; new high-rank callers retain `-O0`.

Independent fixtures exercise real/integer/complex arrays at all five new
ranks with C11/C++11/Python, nondefault lower bounds, missing/wrong allocations,
negative/empty extents and preserved buffers. A separate compiled fixture
checks flat nonallocatable complex outputs and count overflow. Integration
checks compare with SciPy, exercise layouts, broadcasts, endpoints/nonfinites,
cancellation, invalid calls and caller buffers. Native/C comparisons exhaust
axis masks through rank ten; ranks eleven through fifteen use no/all axes,
each single axis and its complement, and alternating axes. Existing native
unweighted and weighted high-rank regressions run with direct module imports
in local copies, preserving their assertions.

Validation is limited to the changed transport, native high-rank modules and
their dependents. A full numerical suite remains required before release or
merge. Local results are recorded below.


## Local results

Windows, Equation GNU Fortran/GCC/G++ 17.0.0 (20261129 experimental), Python
3.13.3, NumPy 2.2.6 and SciPy 1.15.3:

| Check | Result |
| --- | --- |
| Checked integration | 22 tests passed in the final run |
| Optimized integration | 21 tests passed; corrected weighted native test passed separately |
| Independent rank-eleven through rank-fifteen transport | 2 tests passed |
| Flat nonallocatable complex transport and overflow | 1 test passed |
| Selected lower-rank generator regressions | 18 tests passed |
| Reviewed artifact pipeline | 1,191 artifacts consistent |

The initial native weighted test harness omitted imports for its unweighted
reference calls. Those imports were corrected. The checked suite was rerun;
only that corrected test was rerun in the optimized profile, since the other
21 test bodies were unchanged and had passed. Independent transport and flat
output tests were run separately. The following additional exact CMD commands
were used (with the pinned generator virtual environment already installed):

```bat
set PYTHONPATH=tools\cabi_generator\tests;tools\cabi_generator
build\cabi-generator-venv\Scripts\python.exe -m unittest test_rank_eleven_fifteen.RankElevenFifteenTests.test_flat_complex_nonallocatable_outputs_and_overflow -v
build\cabi-generator-venv\Scripts\python.exe -m unittest test_rank_five_six test_rank_three_inputs test_rank_three_outputs test_rank_four_affine test_shape_contracts test_integer_kinds test_allocatable_outputs -v
set PYTHONPATH=bindings\python\tests
set SCIFORT_HIGH_RANK_CHECKED=0
set SCIFORT_HIGH_RANK_BASELINE=build\high-rank-reductions-optimized
python -m unittest test_high_rank_reductions_c_api.HighRankReductionTests.test_existing_native_high_rank_weighted_regression -v
set PYTHONPATH=
set SCIFORT_HIGH_RANK_CHECKED=
set SCIFORT_HIGH_RANK_BASELINE=
```

One initial checked run also aborted in the unchanged rank-three native
regression. The same executable immediately passed; the final 22-test checked
run and three further executions passed. The cause remains unresolved. This
is an observed limitation with the experimental compiler, not a disabled
assertion or a demonstrated numerical fix in that lower-rank module.

PE import-table checks confirmed that the Fortran, C11 and C++11 clients in
both profiles import all 40 new C symbols from the rebuilt DLL. Static checks
covered Python syntax, JSON, source ASCII, Fortran columns, local Markdown
links and whitespace. All existing C prototypes are preserved. Normalized
native numerical tokens are unchanged except for the 30 documented flattened
phase conversions. No full `fpm test` or Linux/macOS execution was performed.
