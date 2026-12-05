# QMC distribution and Poisson-disk interfaces

[The generated header](../include/scifort_generated_qmc_sampler.h) exposes nine
entry points for persistent QMC multinomial and multivariate-normal samplers,
Poisson-disk history, and integer mapping. [Generated shape contracts](qmc_sampler_bridge_shapes.md)
describe the bridge declarations. Existing [sequence engines](qmc_engines_c_api.md)
and [array utilities](qmc_c_api.md) remain separate interfaces.

`scifort_qmc_sampler_integers_i64` and
`api.qmc_sampler.integers64(sample, lower, upper, endpoint)` transport native
signed int64 bounds and results directly. Python output buffers must be native
int64 arrays. The original C-int mapping entry point and its Python method
retain their types and behavior.

## Python examples

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
state = api.rng(12345)
with api.qmc_multinomial([.2, .3, .5], 8, state) as sampler:
    counts = sampler.random(16)  # int32, shape (16, 3), each row sums to 8

with api.qmc_normal([0., 1.], state, cov=[[1., .4], [.4, 2.]]) as sampler:
    points = sampler.random(32)  # float64, shape (32, 2)

with api.poisson_disk(2, state, radius=.1) as sampler:
    first = sampler.random(20)  # may contain fewer than 20 rows
    rest = sampler.fill_space()  # newly accepted points until exhaustion

mapped = api.qmc_sampler.integers([[0., .5], [.75, 1.]], [0, -3], [8, 3], False)
assert mapped.status == 0
integers = mapped.outputs["values"]
```

The three factories return owners supporting `random(n, out=None)`, `reset()`,
`close()` and context managers. Copying and pickling are prohibited. Calls use
the existing owner locks to serialize against destruction; library and explicit
state objects remain alive while retained by the owner. External RNG state
must belong to the same library instance and must not be shared concurrently
without caller synchronization.

## Distribution behavior

Multinomial initialization copies finite nonnegative `pvals` and accepts the
native sum tolerance `abs(sum(pvals)-1) <= 1.001e-5`. Trial counts are nonnegative
C integers. Each row consumes `n_trials` consecutive points from a
one-dimensional Sobol sequence; the internal counter and configured bit depth
limit the whole request. Exhaustion is rejected before any draws are consumed.
Zero-trial draws return zeros without consuming Sobol points. Zero-probability
categories receive no counts, including at exact sequence boundaries. Category
intervals are left closed and right open; an interior cumulative-probability
boundary belongs to the next nonempty category. This corrects the previous
boundary rule, which could assign zero to an empty first category.
Installed SciPy 1.15.3 retains that boundary behavior: with probabilities
`[0,.5,.5]` and four unscrambled Sobol trials its first row is `[1,2,1]`.
SciFort intentionally returns `[0,2,2]` to preserve the zero-probability support.
Exact cumulative-boundary assignments can therefore differ from that SciPy
version; ordinary reference cases remain cross-checked.

Normal initialization accepts either `cov` or `cov_root`, or identity covariance
when both are absent. The native right root R follows `R.T @ R = cov`, and a
covariance may be positive semidefinite. `inv_transform=True` uses the native
clipped inverse-normal transformation; false selects Box-Muller and rounds the
internal Sobol dimension up to even. The maximum internal dimension is 21201.
An unscrambled Box-Muller sequence contains zero, which can produce infinities
or NaNs under the native logarithm transform; use scrambling or the inverse
transform when finite values at every generated point are required. This batch
preserves that native numerical behavior.

Both distribution constructors accept `scramble=True` and `bits=30` by default,
with bit depths 1..64. Their external RNG is consumed at scrambled initialization,
not during draws. Reset retains scrambling and replays the same internal Sobol
sequence. Empty draws succeed. Native default-integer buffer limits also apply.

## Poisson-disk behavior

Bounds default to zero and one and must have shape `(d,)`, be finite and satisfy
upper > lower. Radius is finite and positive; `ncandidates >= 1` defaults to
30. `hypersphere` is `"volume"` or `"surface"`. No post-processing optimizer is
enabled, so the accepted history maintains the native separation criterion.

The low-level `points` result contains a full `(n,d)` buffer plus `n_drawn`.
Only the leading `n_drawn` rows are valid; unused rows are NaN. Success with
`n_drawn < n` means the active history is exhausted. Further draws return zero
rows until reset. Python returns the accepted slice, including when `out=` is
supplied; the unused part of that output buffer remains NaN.

Reset clears disk history without rewinding external RNG. To replay a design,
also restore its pre-draw RNG snapshot with `state.set_state(snapshot)`.
Python `fill_space(batch_size=256)` repeatedly draws until exhaustion and
returns newly accepted rows only. It does not repeat points already returned.
Native proposal generation can depend on draw boundaries; changing batch sizes
need not produce the same design. Empty draws validate state without advancing
it. Counter overflow is rejected before proposals are made.

## Integer mapping

`api.qmc_sampler.integers(sample, lower, upper, endpoint)` maps a nonempty `(n,d)`
unit-cube sample to C `int` bounds and returns an int32 array of that shape.
`lower` and `upper` have shape `(d,)`. Bounds are inclusive below and exclusive
above, or inclusive above when `endpoint=True`. An inclusive singleton interval
is permitted. Input points must be finite and in `[0,1]`; accepting exactly one
and mapping it to the last permitted integer is a **SciFort extension** to
the half-open unit-point convention used by QMC engines. The previous exclusive
mapping could return the excluded upper bound at one; it now returns upper-1.

The native Fortran `qmc_to_integers` retains int64 bounds and outputs. Width
subtraction and inclusive-width addition are checked before arithmetic; the
positive width must fit signed int64. `floor(...,kind=int64)` handles intervals
wider than a default integer, and clamping preserves the declared support.
Binary64 point resolution limits distinct mapped integers for widths above
2**53. The C entry point intentionally accepts C-int bounds and outputs,
including intervals whose width exceeds the positive C-int maximum; it does
not expose the full native int64 range. Use the separate `integers64` entry
point for full signed bounds; its positive interval width must still fit
int64, and the same binary64 resolution limit applies. An inclusive singleton
at either signed extreme is supported. Intervals whose widths overflow are
rejected with status 2 and zero outputs.

## C ownership, layout and errors

Create into a null `void *` slot, borrow the handle for calls, and destroy it
once through its owning slot. Destruction nulls the slot and accepts an already
null slot. Copied pointers are borrowed aliases invalidated by destruction.
Arbitrary stale, wrong-type or foreign pointers cannot be validated. C callers
must serialize calls against destruction; no global registry is introduced.

The sampler type is validated for count versus point calls. All arrays use
Fortran column-major layout: point i, coordinate j occupies `i+n*j` with
zero-based C indices. Supply valid disjoint buffers, state, status and owning
slots, including valid dummy storage for empty extents as required by the
generated header. Calls retain caller-owned storage only for their duration;
initializers copy parameters into the owned native object.

| Status | Meaning |
| ---: | --- |
| 0 | Success, including a short disk result |
| 1 | Invalid shape, extent or logical flag |
| 2 | Invalid parameters, sampler kind or sequence/counter capacity |
| 3 | Nonfinite or out-of-range integer-mapping sample |
| 4 | Invalid serialized RNG state |
| 5 | Null handle |
| 6 | Outer owner allocation failure |

Native bridge errors zero count/integer outputs or fill point outputs with NaNs;
`n_drawn` is zero on point failure. Generated guards for extent, flag or state
errors return before writing ordinary output buffers. Initialization failures
return null owners. Allocation failures inside existing native algorithms are
not comprehensively converted to status codes; status 6 covers owner allocation.

## Validation

The focused Python QMC tests compile both native/C agreement programs and a
C client as C11 and C++11. They check independent probability partitions and
integer formulas, installed SciPy references, covariance/root behavior, disk
geometry/history/exhaustion, explicit-state agreement, ownership and buffers.
Native tests exercise signed-width overflow and large valid intervals with
integer trapping, plus all three sampler types against their native calls.


### Local results (2026-12-05)

GNU Fortran 17.0.0 20260510 (experimental), on Windows, passed 14 focused tests
in each of debug and optimized profiles. One complete-library constructor test
was skipped in addon mode. Both native/C programs and the C11/C++11 client
passed. Debug flags were `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized used
`-O3`. Both used `-std=f2018 -fimplicit-none -Werror=implicit-interface`.

The exact focused CMD command was:

```bat
set SCIFORT_QMC_BASELINE=C:\fortran\scifort\build\python-bindings\8560a7a140252687
set SCIFORT_QMC_PYTHON=C:\fortran\scifort\build\qmc-focused-python\_generated.py
python -m unittest discover -s bindings/python/tests -p test_qmc_c_api.py -v
```

Optimized checks used baseline `a29a106d8c8cf97e` in a separate process. These
local cache paths hold unchanged dependency modules/DLLs; the tests freshly
compiled the QMC module, RNG bridge and all three QMC bridges and generated
adapters. They are validation artifacts, not installation requirements.

The existing `test_qmc` regression also passed debug and optimized compilation
against the changed QMC DLL and native sensitivity-analysis module. As in the
prior engine batch, an ignored copy replaced only the umbrella import with
direct QMC/sensitivity imports; all numerical assertions and reference data
were unchanged. This covers the bounded native changes and their dependency
path. The full numerical suite and FPM driver were not rerun. Linux/macOS
were unavailable locally. Generator/audit reproducibility, changed source
ASCII, line lengths and documentation links were checked separately.


### Fixed-width integer follow-up (2026-12-05)

The independent generator suite passed all 163 tests. The focused QMC command
above passed 15 tests in each checked and optimized profile; its one complete
library-constructor test remains skipped in addon mode. These include exact
int64 endpoints, large signed bounds, overflow rejection, typed output buffers
and engine count queries. Native/C agreement and C11/C++11 callers passed in
both profiles with the compiler and flags recorded above. No native numerical
implementation changed in this follow-up, so the full numerical suite was not
rerun. Existing QMC C declarations were compared with the previous commit and
are unchanged; two new symbols extend the interface. The pipeline still
contains 992 reproducible artifacts.

The generator test command was:

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
```


A focused audit of `src/stats/qmc.f90`, the engine/sampler bridges and their
adapters completed with zero inspection errors. The optional whole-project
inventory refresh was stopped after it began reparsing unchanged sources from
a cold cache. The historical `docs/cabi_uncovered_apis` inventory was not
rewritten or claimed current; its complete source-hash check was not run to
completion for this batch. Pipeline/interface coverage and focused validation
cover the changed ABI without treating the scoped audit as full coverage.
