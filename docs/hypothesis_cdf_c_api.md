# Scalar CDF callbacks for KS and Cramer-von Mises

Three generated C interfaces expose native one-sample EDF tests against a caller
CDF. The Python facade accepts scalar callables through `api.hypothesis` and
adds the native `kstest` dispatch convention. Existing named-family and
two-sample interfaces retain their behavior.

| Generated Python method | C symbol |
| --- | --- |
| `hypothesis_cdf_callbacks.ks_1samp` | `scifort_ks_1samp_cdf_callback_slices_f64` |
| `hypothesis_cdf_callbacks.kstest` | `scifort_kstest_cdf_callback_slices_f64` |
| `hypothesis_cdf_callbacks.cramervonmises` | `scifort_cramervonmises_cdf_callback_slices_f64` |

See the [C header](../include/scifort_generated_hypothesis_cdf.h),
[generation manifest](../bindings/cabi_config/hypothesis_cdf.json) and
[shape contracts](hypothesis_cdf_shapes.md). C adapters, headers and low-level
Python transport come from the reusable generator. The consuming-project
[bridge](../src/c_api/hypothesis_cdf_bridge.f90) selects columns/options and
unpacks existing native results; it does not implement a new EDF test.

## Python calls

Given an initialized `api = Scifort(...)` instance:

```python
import numpy as np

def beta_power_cdf(x, power):
    return np.clip(x, 0.0, 1.0)**power

data = np.array([0.1, 0.3, 0.55, 0.8])
ks = api.hypothesis.ks_1samp(data, beta_power_cdf, args=(2.0,), method="exact")
cvm = api.hypothesis.cramervonmises(data, beta_power_cdf, args=(2.0,))
alias = api.hypothesis.kstest(data, beta_power_cdf, args=(2.0,))
two_sample = api.hypothesis.kstest(data, [0.2, 0.4, 0.7])
```

A callable receives `cdf(float_point, *args)` and returns one real numeric
scalar. It is called one observation at a time, matching the native Fortran
interface, rather than receiving a whole vector. Frozen distribution methods or
scalar-compatible SciPy/SciFort CDFs can be supplied. `args` must be a tuple/list
and may contain more than two parameters for custom CDFs. Named CDFs retain the
normal/exponential/uniform choices and loc/scale interpretation.

`kstest` accepts observed data against a named/callable CDF, or two observed
samples. It does not generate observations from a distribution name or sampling
function. A second observed sample does not take CDF args; its implementation
uses the existing two-sample KS interface.

Axes, keepdims, NaN selection and batch layouts follow the existing
[EDF interface](hypothesis_edf_c_api.md). Reduced axes are packed into columns,
up to rank 15. A shared CDF/argument tuple applies to all columns. Results carry
`status`, `statistic` and `pvalue`; KS also returns `statistic_location` and
`statistic_sign` (+1 D-plus, -1 D-minus, 0 undefined).

Supplied `out` dictionaries must contain exactly those fields, using aligned,
writable, Fortran-contiguous arrays with the required shapes/dtypes. Buffers must
be disjoint from observations, direct ndarray CDF arguments and each other.
Use `order="F"` when allocating them.

## Callback, numerical and error contracts

- The C callback is `double cdf(double point, void *context)`; point is passed by
  value. Context may be null and otherwise must remain valid throughout the call.
  Callbacks are synchronous, never retained and must not unwind exceptions
  through Fortran. No global RNG or hidden callback slot is added.
- The native interface is non-pure: explicit context mutation and external
  callback side effects are not rolled back. A mathematical CDF should behave
  consistently at each point; the binding does not verify this.
- Columns visit in increasing order. Within each native-valid sample the CDF is
  evaluated at sorted observations, including ties. Empty/undersized or nonfinite
  samples fail numerically before any CDF call. NaN omission applies to observed
  samples first; infinities are not omitted. Zero rows/columns are permitted by
  the bridge. Native minimum sample sizes are one for KS and two for CVM.
- KS clips finite CDF results into `[0,1]`; CVM uses finite results without that
  clipping. Neither verifies continuity or monotonicity. These existing native
  behaviors are preserved even for mathematically invalid user CDFs. NaN/infinite
  CDF results produce undefined summaries; observation NaN omission does not omit
  CDF failures.
- Call status is 0 for completed transport (including numerical NaNs), 1 for
  invalid extents/options or a null callback, 2 for rejected observed NaNs, and
  3 for missing/wrong-sized native results. Invalid calls preserve caller buffers;
  numerical failure publishes native NaNs and zero KS sign. C buffers must be
  valid/non-null, contiguous and nonoverlapping, including for empty calls.
  Observation counts are limited to `INT_MAX/2` before native index arithmetic.
- Python exceptions, including `BaseException`, are captured in the callback.
  Further invocations in that call skip user code and return NaN. The original
  exception is raised after native return; supplied result buffers are preserved
  even after successful earlier columns. Non-scalar/non-real results raise
  `TypeError`. External callback side effects cannot be rolled back.
- Generated adapters, the bridge and three active native entry points explicitly
  permit recursion. Nested calls and independent concurrent callback calls are
  tested. Caller context/argument synchronization remains the caller's responsibility.

The bridge uses `kstest(..., cdf=cdf_func, ...)` to identify the one-sample native
generic unambiguously. Under the tested compiler, a forwarded positional dummy
procedure resolved to the two-sample form, causing invalid results/checked-build
failure. The explicit keyword fixes this call path without changing either
native numerical algorithm. Both profiles cover direct native and generated
generic calls.

Existing native numerical statements and BSD-3-Clause/SciPy notices are unchanged.
Only three recursion attributes and an abstract-interface `implicit none` are
added to `src/goodness_of_fit.f90`. The reusable scalar policy contains no SciFort
names, CDF range policy or EDF algorithm.

## Validation scope and commands

`tools/cabi_generator/tests/test_scalar_callbacks.py` compiles independent
checked/optimized C11/C++11/Python calls with scalar and vector signatures in one
module. It covers contexts, validation, empty calls, nonfinite inputs, deferred
exceptions, output canaries, reentry and concurrency. The full callback subset
also checks existing one-/two-vector and stateful vector-output transport.

SciFort checks live in `bindings/python/tests/test_hypothesis_cdf_c_api.py`,
`test/test_hypothesis_cdf_c_api.f90`, and
`bindings/cabi_config/tests/fixtures/hypothesis_cdf_client.c`. They compare every
new symbol/result field with direct native calls and compare installed SciPy
using logistic, Cauchy and beta CDFs, all KS methods/tails, and CVM. Cases include
rank-15/multiple-axis layouts, generic dispatch, sorted callback order, arbitrary
parameters, empty/nonfinite data, clipping differences, aliasing, exception
identity, nested calls and independent concurrency.

Focused CMD commands:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p "test*callbacks.py" -v
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_hypothesis_cdf_c_api.py -v
python -c "import unittest; from test_hypothesis_edf_c_api import EDFTests as T; suite=unittest.TestSuite(T(n) for n in vars(T) if n.startswith('test_')); result=unittest.TextTestRunner(verbosity=2).run(suite); raise SystemExit(not result.wasSuccessful())"
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_hypothesis_cdf_c_api.py -v
python -c "import unittest; from test_hypothesis_edf_c_api import EDFTests as T; suite=unittest.TestSuite(T(n) for n in vars(T) if n.startswith('test_')); result=unittest.TextTestRunner(verbosity=2).run(suite); raise SystemExit(not result.wasSuccessful())"
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The focused EDF command selects nine declared EDF/Monte Carlo/OBrien methods,
including native and C client assertions, without repeating inherited unrelated
hypothesis tests. The old invalid-CDF case now uses a non-callable object because
callables are supported. A separate case checks partial-library facades without
the configured callback group.

Checked flags: `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized: `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. C11/C++11 use
`-Wall -Wextra -Werror`. Effects are bounded to callback validation/emission/runtime
and these EDF paths, so checks cover all callback regressions, new/dependent
integrations and the complete generated-artifact check. Unchanged high-rank
generator fixtures and full numerical `fpm test` are not repeated; a full
final-state suite remains required before release/merge.

Local Windows validation used Equation GNU Fortran/GCC/G++ 17.0.0 20261129
(experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. All nine generator
callback tests passed. The seven new and nine existing EDF tests passed in each
native profile; the strengthened self-reentry/concurrency case also passed in
both profiles. The CDF fixture uses an 82-source dependency closure. A final
read-only check passed all 1,259 generated artifacts in 10.524 seconds with zero
parses/cache misses. The production plan contains 868 sources; these counts
describe configured artifacts/dependencies, not complete project-wide API coverage.
