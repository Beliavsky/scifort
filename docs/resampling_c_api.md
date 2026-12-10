# Explicit-state resampling interfaces

`api.resampling` exposes native bootstrap intervals, two-sample permutation
tests, Monte Carlo tests and simulated t-test power. Seven generated explicit-shape
C entry points are declared in [the header](../include/scifort_generated_resampling.h).
The [manifest](../bindings/cabi_config/resampling.json) and
[reviewed shapes](resampling_shapes.md) define their transport contracts.
The numerical algorithms remain in [the native module](../src/resampling.f90).

Four additional [custom-statistic interfaces](resampling_callbacks_c_api.md)
support Python/C callbacks for one-/two-sample bootstrap, singleton-compatible
percentile bootstrap and permutation tests. They retain the layouts below,
with generated callback transport and Python exception/RNG rollback.

## Supported calculations

| Python method | Native operations | Built-in choices |
| --- | --- | --- |
| `bootstrap` | One or two samples | BCa, percentile and basic intervals; independent or paired two-sample draws |
| `permutation_test` | Two samples | Independent partitions, within-pair sample swaps, pairings; automatic exact enumeration |
| `monte_carlo_test` | One or two samples | Fixed normal, exponential or uniform null generators |
| `power` | One or two generated samples | One-sample, pooled, Welch and paired t tests; normal, exponential or uniform alternatives |

The built-in statistics are `mean`, `median`, `std` and `var`. The latter two
use sample divisors (`ddof=1`). For two samples the statistic is the first
sample's summary minus the second's. Consequently, `pairings` cannot change
these marginal summaries apart from rounding; association statistics and
arbitrary callbacks remain outside this first built-in interface.

These seven entry points select existing native descriptive functions and
t tests. Python/C statistic callbacks and the `bootstrap_percentile` singleton
extension use the separate interfaces linked above. Arbitrary generator
families, Monte Carlo/power callbacks, bootstrap continuation and batch-size
controls remain outside these built-in entry points.

## Examples

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
state = api.rng(1234)
x = np.array([1., 2., 3., 4., 5.])

interval = api.resampling.bootstrap((x,), state=state, n_resamples=2000,
                                   method="percentile", confidence_level=.9)
assert interval.status == 0
print(interval.outputs["confidence_low"], interval.outputs["confidence_high"])

test = api.resampling.permutation_test((x, x+1), state=state, n_resamples=999)
mc = api.resampling.monte_carlo_test(x, rvs="norm", args=(0., 1.),
                                    state=state, n_resamples=999)
power = api.resampling.power(("norm", "norm"), n_observations=(20, 20),
                            state=state, loc=np.array([.2, .5, 1.]), loc_y=0.,
                            test="welch", n_resamples=1000, significance=.05)
assert test.status == mc.status == power.status == 0
```

For two-sample Monte Carlo tests pass two family names, two sample arrays, and
two parameter tuples: `rvs=("norm","expon"), args=((0.,1.),(.2,2.))`.
`power` uses one-sample t testing with one family; `popmean` specifies its null.
For two families `test` chooses `ttest_ind` (pooled default), `welch`, or
`ttest_rel`. Paired t tests require equal observation counts. Their alternative
generators produce independent samples; there is no correlation parameter.
Power counts strict `p < significance`, including significance endpoints 0/1.

## Shapes, state and results

Sample-based methods accept real arrays of ranks one through fifteen.
`axis` accepts an integer, negative integer, tuple, empty tuple or `None`;
empty tuples are a SciFort extension. Samples may have independent reduced
lengths; retained coordinates broadcast. Paired bootstrap and non-independent
permutations require equal reduced lengths. Reduced coordinates and retained
columns are traversed in Fortran order. `keepdims=True` restores reduced axes
as singleton dimensions. No random work is performed for zero retained columns.

Power broadcasts `loc`, `scale`, and (for two samples) `loc_y`, `scale_y` over
a parameter grid of rank zero through fifteen. Sample sizes, family names,
test choice and significance are shared by that grid. Locations must be finite
and scales finite and positive. Each generated observation consumes one native
uniform followed by the existing family's inverse CDF. For each experiment the
first sample is generated before the second. Grid coordinates visit in Fortran
order. SciPy's default generator is different, so seeded replicates are not
expected to match SciPy's seeded replicates.

Results are `ArrayResult` objects with a call-level integer `status`. Every
method returns `count` and `native_status` arrays; zero-dimensional results
remain NumPy arrays. Additional fields are:

| Method | Result fields |
| --- | --- |
| Bootstrap | `statistic`, `standard_error`, `confidence_low`, `confidence_high`, `bootstrap_distribution` |
| Permutation | `statistic`, `pvalue`, `exact`, `null_distribution` |
| Monte Carlo | `statistic`, `pvalue`, `null_distribution` |
| Power | `power`, `pvalues` |

Summary fields have retained/grid shape `S`; replicate fields have shape
`S+(n_resamples,)`, with optional kept axes included in `S`. Counts/statuses
and the permutation `exact` flag use native-endian NumPy `intc`; numerical
outputs use `float64`. Exact permutations return `count <= n_resamples` and
`exact=1`; unused replicate capacity is NaN. The raw C/Python transport calls
all replicate buffers `distribution`, stored as `(n_draws,n_slices)` in
column-major layout. The public facade restores names and dimensions.

`nan_policy` is `propagate`, `omit`, or `raise`. Omission is independent except
for paired bootstrap and sample/pairing permutations, where pairs are removed
jointly. Nonfinite remaining observations, undersized samples or undefined
native results produce `native_status=1`, `count=0` and NaN numerical outputs.
Such calls still have transport `status=0`. Degenerate BCa intervals can have
NaN endpoints with valid replicates (`native_status=0`); one-sided intervals
have the appropriate infinite endpoint. `native_status=0` records that the
native routine accepted its replicates; it does not assert that every summary
is finite. Numerical failures after drawing retain
the native routine's stream consumption; invalid input columns rejected before
calculation consume no draws.

All calls require a library-bound explicit state. C callers supply the existing
six-component `int64_t` RNG buffer; Python callers use `api.rng(seed)` or a
compatible `StateBuffer`. No global RNG or hidden callback state is introduced.
Exact enumeration consumes no random draws. Randomized permutation/Monte Carlo
p-values retain native plus-one correction and tie tolerance.

## C and caller-buffer contract

C arguments are interoperable lengths/scalars, explicit-shape arrays and
caller-owned buffers. `n_draws` must equal `n_resamples`. Replicate counts are
limited to `INT_MAX/2` (bootstrap also requires at least two), guarding native
BCa comparison arithmetic. Combined observation counts and replicate-buffer
element counts must fit the documented native integer guards. Full replicate
distributions are retained; callers must budget memory and exact enumeration
time. These interfaces do not provide a streaming or reduced-memory mode.

Every C buffer must be valid for its declared extent and disjoint from other
inputs, outputs and state. Arrays are column-major. These thin explicit-shape
adapters cannot validate C pointers or memory capacities; even empty calls
require valid buffer pointers. Python checks shapes, native dtypes, alignment,
writability, Fortran-contiguous output layout and overlapping buffers. `out`
must contain exactly the method's result-field dictionary, including counts,
statuses and replicate fields. Successful calls return those same buffers.

| Call status | Meaning |
| ---: | --- |
| 0 | Transport succeeded; inspect each `native_status` |
| 1 | Invalid dimensions/options/parameters or mismatched output capacity |
| 2 | NaNs rejected by `nan_policy='raise'` |
| 3 | Unexpected staged native result allocation/shape |
| 4 | Invalid serialized RNG state |

Call-level errors preserve every caller result buffer and the RNG state.
Native results are staged, and the bridge commits its trial state only after
validating every column's returned replicate allocation. Generated dimensions
are validated before decoding/advancing state. Python raises for NaN rejection
and invalid RNG serialization; ordinary numerical failures remain in results.

## Focused validation

From CMD, with the Fortran compiler directory on PATH:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_resampling_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_resampling_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check --timing
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 clients use `-Wall -Wextra -Werror`. Tests retain prior hypothesis
integration checks, exercise all seven new C symbols against native calls,
compare bootstrap intervals from saved replicates with SciPy, compare exact
permutation laws and replay simulated samples to check p-values, power and RNG
state. Original native resampling assertions run with narrowed imports in build
copies. No native resampling numerical algorithms are changed in this batch.
Unrelated modules do not need a numerical rerun; full `fpm test` remains a
pre-merge/release requirement. Linux/macOS are outside this local Windows check.

Local validation on 2026-12-10 used Equation GNU Fortran/GCC/G++ 17.0.0
(20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
Each focused library contains 83 dependency sources. Fifty-four distinct tests
passed in each profile across the main run and targeted follow-up runs. The
checked run's original-reference fixture initially needed its umbrella import
narrowed in the temporary build copy; its final native assertions passed.
The later output-grid and empty-axis checks passed separately in both profiles:

```bat
python -m unittest discover -s bindings/python/tests -p test_resampling_c_api.py -k test_original_native -k test_resampling_raw -v
python -m unittest discover -s bindings/python/tests -p test_resampling_c_api.py -k test_resampling_power_grid -v
```

Use the profile environment variable from the commands above. All seven symbols
passed native/C/C++ comparisons in both profiles. The generated pipeline checks
1,227 artifacts. Static review checks native numerical tokens, existing generated
API signatures/bodies, syntax, ASCII source, Fortran line lengths and local links.
Final documentation placement changes require artifact/hash refresh only.
The example calculations also pass against each focused library using a small
owner containing the new facade and RNG interface. Full `Scifort` construction
against an all-module shared library is outside this bounded integration check.
