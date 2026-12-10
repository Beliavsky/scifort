# Custom-statistic bootstrap and permutation interfaces

`api.resampling.bootstrap` and `permutation_test` accept a scalar Python callable
in addition to the existing statistic names. `bootstrap_percentile(x, statistic,
state=...)` exposes the native percentile compatibility method. The four C entry
points, headers, low-level Python methods and callback transport are generated
from [`resampling_callbacks.json`](../bindings/cabi_config/resampling_callbacks.json).
Numerical work calls the existing native resampling procedures. The bridge owns
only result conversion, option validation, NaN selection and column traversal.

```python
import numpy as np

# api is an initialized Scifort instance.
state = api.rng(114)
x = np.array([1., 3., 2., 6., 4., 5.])
y = np.array([2., 4., 3., 7., 5., 1.])
bootstrap = api.resampling.bootstrap(
    (x,), lambda a: np.mean(a*a), state=state, n_resamples=31, method='percentile')
permutation = api.resampling.permutation_test(
    (x, y), lambda a, b: np.mean(a*a)-np.mean(b*b), state=state, n_resamples=99)
assert bootstrap.outputs['count'] == 31
assert permutation.outputs['count'] > 0
```

## Python behavior

The existing [resampling contract](resampling_c_api.md) defines axes, retained
dimensions, broadcast batches, alternative hypotheses, methods, paired sampling,
replicate distributions and result-buffer layouts. Custom methods retain those
conventions. One-sample statistics take one vector; two-sample statistics take
two vectors whose lengths are independent unless paired sampling/permutations
require equal lengths. Each invocation gets independent, read-only float64
copies it may retain; the result must be one real scalar. Scalars with NaN or
infinity retain native numerical handling.

- Bootstrap supports percentile, basic and BCa intervals, alternatives, paired
  and independent samples. BCa may call the statistic on jackknife samples too.
- `bootstrap(..., allow_singleton=True)` permits one-sample custom statistics on
  singleton samples. This option and the singleton-compatible
  `bootstrap_percentile` method are **SciFort extensions**. The option is limited
  to one-sample custom statistics; ordinary bootstrap requires two observations.
- Permutation tests support independent partitions, sample-label swaps and
  pairings, with exact enumeration when available and randomized tests otherwise.
  Actual count/exact metadata and NaN-padded unused distribution capacity remain
  available. Exact enumeration does not advance RNG state.
- `nan_policy='omit'` removes NaNs per sample, jointly for paired observations.
  `raise` rejects NaNs before callbacks or RNG advancement. `propagate` forwards
  observations unfiltered to a custom statistic: it can choose how to treat NaN
  or infinite values. Native invalid/NaN results retain count zero and
  `native_status=1`. This forwarding behavior differs from the built-in wrapper's
  early nonfinite rejection and preserves the native callback API.
- Zero batch columns invoke no callbacks. Invalid calls, data layouts and output
  capacities are validated before callbacks. Data-dependent native failures
  retain native result/status and RNG behavior.

Callbacks use the generator's synchronous transport and must follow its pure
statistic contract. Python exceptions, including `BaseException` subclasses,
are caught before returning through Fortran and raised after the native call
returns. The original RNG snapshot and supplied output buffers remain unchanged
on callback exceptions; later callbacks skip user code. This does not undo side
effects explicitly performed by user code on other objects.

An RNG owner may participate in only one active call. Recursive/concurrent reuse
of it through generated methods, `RandomState.uniform` or `set_state` raises
`RuntimeError`. Callback reentry with independent RNG owners is supported.
Snapshots within the owning callback see the pre-call state. Do not mutate
private serialized arrays or use raw foreign writes to bypass the owner guard.

Custom `statistic` callbacks are currently supported for bootstrap and
permutation methods. Monte Carlo generators and power-test callbacks remain
separate integration work. This batch does not claim arbitrary Python generator
support or a complete resampling callback ABI.

## C contract

[`scifort_generated_resampling_callbacks.h`](../include/scifort_generated_resampling_callbacks.h)
declares these stable symbols:

| Method | C symbol | Statistic callback |
| --- | --- | --- |
| One-sample bootstrap | `scifort_bootstrap_one_callback_slices_f64` | one vector |
| Two-sample bootstrap | `scifort_bootstrap_two_callback_slices_f64` | two vectors |
| Percentile compatibility bootstrap | `scifort_bootstrap_percentile_callback_slices_f64` | one vector |
| Permutation test | `scifort_permutation_test_callback_slices_f64` | two vectors |

The callback function pointer and context replace the built-in statistic code.
One-vector callbacks return `double` and take `(int n, const double *x, void *ctx)`;
two-vector callbacks take `(int nx, const double *x, int ny, const double *y,
void *ctx)`. Function pointers are required/non-null; context may be null and is
borrowed for the call only. Vectors are borrowed/read-only for the callback;
neither vector, function nor context may escape. Do not unwind C++/other-language
exceptions through Fortran or mutate external/context state in a pure statistic.

Observation matrices and distribution matrices use contiguous column-major
storage. Lengths and scalar options are by value; status/output pointers and
the six-component int64 RNG buffer are caller-owned and required/non-null,
including for empty arrays. Buffers must be adequately sized, aligned and
disjoint. `n_draws` must equal `n_resamples`; distribution size, combined sample
sizes and loop bounds are checked before native evaluation. `allow_singleton`
is an explicit 0/1 input on the one-sample bootstrap callback entry point.

Native allocations stay in Fortran. All result arrays are published only after
call success and shape validation. Call statuses are 0 success, 1 invalid call,
2 rejected NaN, 3 staged mismatch and 4 invalid RNG. Per-column numerical
failures use `native_status` and count zero. The C RNG policy remains native:
advancement from completed or failed numerical work is retained, whereas
invalid transport/options leave state unchanged. Python callback exception
rollback is implemented in the generated Python runtime, not by unwinding C.
See [reviewed shapes](resampling_callbacks_shapes.md) and the generated header
for ordered extents and all fields; raw methods are under
`api.resampling_callbacks`.

## Provenance and validation

The integration is original SciFort MIT code reusing its existing project-owned
built-in resampling bridge conventions. No external numerical implementation is
imported. Seventeen native active callback paths gain explicit recursion and
abstract interfaces gain `implicit none`; numerical tokens and argument lists
are unchanged. Native shape constraints remain documented; new bridge arrays
use reviewed shape annotations and readable comments.

Focused tests use checked and optimized builds, direct native/C comparisons of
all four symbols, every result field and final RNG state; C11/C++11 clients
exercise one/two-vector context callbacks and null-function guards. Original
native resampling programs retain all assertions in build copies with narrowed
umbrella imports. Python tests cover SciPy 1.15.3 interval references from saved
replicates, exact/randomized permutations, ranks/axes, singleton methods, NaN
policies, exception rollback, buffer identities, owner guards and reentry.
RNG replay is exact; tiny near-zero differences between native online means and
NumPy summation use an absolute tolerance of `2e-15`. Direct native/C comparisons
remain exact (with corresponding NaNs accepted).

Local compiler: Equation GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental).
Checked flags: `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized: `-O3`;
both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 use `-Wall -Wextra -Werror`. CMD commands:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_resampling_callbacks_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_resampling_callbacks_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_state_callbacks.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Nine focused resampling checks passed per profile across the main and targeted
runs, using an 85-source closure. The example above also passed with each focused
library. A complete all-module `Scifort` construction was outside this check.
The first full generator run exercised 180 cases: 179 passed, and the ownership
concurrency fixture exposed a checked-compiler nonrecursive-entry diagnostic.
Generated handle adapters and the fixture's native routines were made explicitly
recursive; both ownership checks then passed in checked/optimized C/C++/Python
reruns. The other 179 cases exercise unchanged paths; the entire generator suite
was not repeated solely for this isolated correction. The final pipeline checks
1,247 artifacts. This is not a claim that every native implementation is reentrant.

The numerical test scope is the resampling dependency closure and its integration
paths. Full `fpm test` was not run for this bounded change; it remains required
before release/merge. Other operating systems have not been checked locally.
