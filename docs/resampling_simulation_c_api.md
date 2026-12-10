# Custom Monte Carlo and power callbacks

The four generated entry points expose the existing one-/two-sample native
Monte Carlo and power routines with caller-supplied sample generators and
scalar statistic/p-value callbacks. Configuration is in
[resampling_simulation.json](../bindings/cabi_config/resampling_simulation.json).
The consuming-project [bridge](../src/c_api/resampling_simulation_bridge.f90)
selects columns, validates capacities and unpacks native result objects; C
adapters, headers and Python transport come from the reusable generator.

| Python group method | C symbol |
| --- | --- |
| `monte_carlo_one` | `scifort_monte_carlo_one_callbacks_f64` |
| `monte_carlo_two` | `scifort_monte_carlo_two_callbacks_f64` |
| `power_one` | `scifort_power_one_callbacks_f64` |
| `power_two` | `scifort_power_two_callbacks_f64` |

These methods are available under `api.resampling_simulation_callbacks` on a
`scifort.Scifort` instance. The existing higher-level `api.resampling` Monte Carlo
and power methods retain their built-in generators/tests for this checkpoint.
High-level custom-generator conveniences are a subsequent integration task.

## Python example

The low-level generator callback fills owned arrays and returns `None`. Its first
argument is a serialized native state snapshot, not an implicit global stream.
A caller can use the existing explicit-state Python API to advance it:

```python
import numpy as np
from scifort import Scifort

api = Scifort("build/scifort.dll")  # use the actual built-library path
state = api.rng(77)

def uniform_generator(serialized, values):
    temporary = api.rng()
    temporary.set_state(serialized)
    values[:] = temporary.uniform(values.size)
    serialized[:] = temporary.state

result = api.resampling_simulation_callbacks.monte_carlo_one(
    x=np.array([[0.2], [0.5], [0.7]]), state=state,
    rvs=uniform_generator, stat_func=np.mean,
    n_resamples=99, alternative_code=0, nan_policy=0,
)
assert result.status == 0
print(result.outputs["pvalue"])

power = api.resampling_simulation_callbacks.power_two(
    n_observations=[3, 5], n_observations_y=[2, 4], state=state,
    rvs=uniform_generator, rvs_y=uniform_generator,
    test_func=lambda x, y: float(np.mean(x) < np.mean(y)),
    significance=0.5, n_resamples=99,
)
```

The example p-value callback is a simple illustrative rule, not a calibrated
hypothesis test. In production supply the desired one-/two-sample p-value
function. It must return one real scalar and obey the native pure-function
contract. Both arrays passed to two-sample callbacks have independent lengths.
Callbacks are synchronous and never retained. Python scalar-statistic inputs
are owned read-only copies; generator state/output arrays are owned writable
copies. User code may retain these copies.

## Shapes, numerical behavior and errors

See the [generated shape contracts](resampling_simulation_shapes.md) and
[C header](../include/scifort_generated_resampling_simulation.h).

- Monte Carlo observations have shape `(n_x,n_slices)` and, for two samples,
  `(n_y,n_slices)`. Empty observation dimensions are permitted; native results
  then have zero count and undefined numerical summaries. NaN policies are
  0 propagate, 1 omit independently, and 2 reject before simulation. Custom
  statistics receive unfiltered infinities and propagated NaNs.
- Power sample-size vectors have shape `(n_slices)`, positive entries and
  independent lengths per experiment. They may include singleton samples.
  Significance is one scalar in `[0,1]`; rejection uses strict `p < significance`.
  The native implementation rejects NaN p-values but does not enforce `[0,1]`
  on custom p-value results. This interface preserves that behavior.
- Columns are visited in increasing order. Two-sample simulations request the
  first generator then the second for each replicate, sharing one explicit
  stream. Result distributions have shape `(n_resamples,n_slices)` in Fortran
  column-major order. Zero columns are permitted. Per-column `count` and
  `native_status` distinguish valid simulations from undefined numerical results;
  unused distribution capacity contains NaNs.
- Call status is 0 success, 1 invalid call, 2 rejected observed NaN, 3 malformed
  native result/capacity, 4 invalid initial RNG state, or 5 generator failure.
  `n_draws` must equal `n_resamples`; replicate counts and packed element counts
  must fit the documented native integer limits. Caller C buffers must be valid,
  contiguous and nonoverlapping, including buffers for empty arrays.
- A C generator has signature
  `int callback(int n, int64_t *state, double *values, void *context)`.
  It fills `n` values and the six-component state, returning zero on success.
  Context may be null. Nonzero callback return or invalid returned state causes
  status 5 and preserves caller state plus all result buffers, even after earlier
  successful draws. Further callbacks skip user code. Never retain borrowed C
  pointers or unwind exceptions through Fortran.
- Python exceptions, including `BaseException`, are deferred until native return
  and re-raised with original identity. Original state and supplied `out` buffers
  are preserved. Invalid returned serialized state instead reports status 5.
  User callback side effects outside these buffers cannot be rolled back.
  Native numerical failure after successful callbacks retains native stream
  advancement. A NaN observed statistic fails before generating null samples;
  a NaN simulated p-value can fail after advancing the stream.
- Active state-owner reuse is rejected; independent state owners may be used
  concurrently. The native entry points and generated adapters explicitly permit
  recursion. Reentry requires independent state owners and compatible callbacks.

No numerical formula, coefficient, p-value rule or RNG algorithm changes in this
batch. The four native entry points only gain the `recursive` attribute. Platform
results are local Windows evidence, not claims of macOS/Linux validation.

## Validation

The independent generator fixture is `tools/cabi_generator/tests/test_fill_callbacks.py`.
SciFort integration checks are in
`bindings/python/tests/test_resampling_simulation_c_api.py`,
`test/test_resampling_simulation_c_api.f90`, and the C/C++ client
`bindings/cabi_config/tests/fixtures/resampling_simulation_client.c`.
The native program compares all four generated calls against direct Fortran
calls, including complete distributions, summaries, counts and exact RNG bytes.
Python tests independently replay uniform draws and p-value/power calculations,
exercise batches, NaN selection, empty calls, singleton samples, callback errors,
invalid state, reentry and independent concurrent owners. Existing native
resampling program assertions are also retained.

Focused CMD commands (from the repository root):

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_resampling_simulation_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_resampling_simulation_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The fixture records compiler version, flags and source closure in
`build/rank-categorical-checked/build.json` or its optimized counterpart. Checked
flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. C11 and C++11
clients use `-Wall -Wextra -Werror`. Full numerical `fpm test` is deferred to the
pre-merge check; this batch's bounded changes use focused resampling and
interface regressions plus the complete generator regression.

Local Windows validation used Equation GNU Fortran/GCC/G++ 17.0.0
20261129 (experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
All six integration tests passed in each profile, using an 85-source dependency
closure. The independent callback subset passed seven tests after the local
binding-name correction; the updated reversed-order fixture also passed both
checked and optimized C/C++/Python executions. The correction distinguishes
internal names by C signature to avoid a compiler diagnostic when callback
ordinals coincide across procedures. It preserves public symbols and contracts.
The complete generator regression passed 182 tests in 1919.794 seconds. That
run started before the final internal-name correction; the seven callback tests,
updated reversed-order fixture and consuming integrations were rechecked after
that bounded correction. A final read-only pipeline check passed all 1,251
artifacts with zero parses/cache misses. The production build plan contains 865
sources; this is a dependency-plan count, not a claim of complete API coverage.
The affected existing binned-statistic and custom bootstrap/permutation suites
also passed 10 and 9 tests respectively in each profile after regeneration.
Their CMD commands are:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_BINNED_CHECKED=1
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_binned_statistic_c_api.py -v
python -m unittest discover -s bindings/python/tests -p test_resampling_callbacks_c_api.py -v
set SCIFORT_BINNED_CHECKED=0
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_binned_statistic_c_api.py -v
python -m unittest discover -s bindings/python/tests -p test_resampling_callbacks_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p "test*callbacks.py" -v
```
