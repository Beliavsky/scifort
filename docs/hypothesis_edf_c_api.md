# EDF, OBrien and Monte Carlo goodness-of-fit interfaces

Six additions bring `api.hypothesis` to 31 methods: `ks_1samp`, `ks_2samp`,
`cramervonmises`, `cramervonmises_2samp`, `obrientransform` and
`goodness_of_fit`. Their C symbols are `scifort_<method>_slices_f64` in
[scifort_generated_hypothesis_edf.h](../include/scifort_generated_hypothesis_edf.h).
The reusable generator/runtime is unchanged; SciFort bridge and facade policy
handle native results, reference families, missing data and explicit streams.

## Python examples

```python
import numpy as np
from scifort import Scifort, RandomState

api = Scifort("build/scifort.dll")  # replace with your built library path
x = np.array([.2, .4, .3, .8, 1.2, .7, 1.1, .9])
y = np.array([.1, .3, .5, .7, .9, 1.1, 1.3, 1.5, 1.7])
ks = api.hypothesis.ks_1samp(x, cdf="norm", args=(0., 1.))
cvm = api.hypothesis.cramervonmises_2samp(x, y, method="exact")
transformed = api.hypothesis.obrientransform(x, y).outputs["transformed"]
state = RandomState(api, seed=123)
mc = api.hypothesis.goodness_of_fit(
    "norm", x, state=state, statistic="ks", n_mc_samples=99,
    known_params={"loc": 0., "scale": 1.})
```

Samples have rank one through fifteen. All methods default to `axis=0`;
`None` reduces all axes, a tuple selects several axes, negative axes work and
`()` retains every axis. Duplicate/out-of-range axes fail. Independent sample
lengths may differ along reduced axes; retained coordinates broadcast jointly
after leading singleton axes align ranks. Scalar-field results have the retained
shape `S`; a whole reduction has shape `()`. `keepdims=True` restores singleton
reduced axes for tests. Empty retained dimensions yield empty results.

`nan_policy="propagate"` preserves native invalid-sample behavior, `"omit"`
removes NaNs independently per sample and column, and `"raise"` rejects NaNs
before publication. Infinities are retained and reach native finite-sample
validation. Numerical invalid samples return native NaNs with successful call
status; they do not become Python exceptions. Invalid options/shapes are errors.

One-sample KS/CvM accepts fixed `norm`, `expon` or `uniform` references (`normal`
and `exponential` aliases also work). `args=()` means location 0, scale 1;
`args=(loc,)` or `(loc,scale)` supplies finite location and finite positive scale.
The bridge evaluates the existing native CDF through a per-call Fortran callback;
there is no global callback state. Arbitrary Python/C CDF callbacks, other
reference families and shape parameters are not yet wrapped. The native Fortran
callback API remains available. Fixed-reference p-values should not be used as
if parameters estimated from the same sample were known: use refitting Monte
Carlo `goodness_of_fit` when appropriate.

KS results contain `statistic`, `pvalue`, `statistic_location` and integer
`statistic_sign` (+1 for D+, -1 for D-, 0 for invalid). CvM returns statistic and
p-value. Alternatives are `two-sided`, `less` and `greater`; these compare CDFs,
following native/SciPy conventions. On exactly equal D+ and D-, native KS1
selects D- for the location/sign; SciPy can select D+. The test statistic and
p-value still agree. This native tie convention is preserved.

## Methods and native limitations

KS1 accepts `auto`, `exact`, `approx` and `asymp` (`asymptotic` alias).
KS2 accepts `auto`, `exact` and `asymp`; two-sample CvM accepts `auto`, `exact`
and `asymptotic` (`asymp` alias). Preserve the native method limits:

- KS1 `auto` selects its exact two-sided probability path. One-sided results
  use the native one-sided KS survival function.
- KS2 `auto` selects exact only when both lengths are at most 10,000 and their
  product is at most 25,000,000. An `exact` request above the product limit also
  falls back to the native asymptotic path.
- Two-sample CvM `auto` uses exact enumeration only when both lengths are at
  most 20 and the number of pooled allocations is at most 2,000,000. An `exact`
  request above that enumeration cap falls back to the asymptotic path.
  SciPy's exact implementation has different computational limits, so its
  default p-value may differ when SciFort uses the asymptotic fallback.
- One-sample CvM requires at least two observations; KS requires at least one
  in every sample. Invalid/smaller samples retain native NaNs.

This batch fixes a native two-sample CvM ordering bug: the private pooled
sections are now sorted within each group before their ranks enter the
order-statistic formula. Previously, permuting a sample could change its
statistic and p-value. Sorted-input reference results remain unchanged. Native
and C/Python permutation, reversal and tied-data tests cover the correction.

## OBrien transformations

`obrientransform(*samples, axis=0, nan_policy=..., out=None)` returns an
`ArrayResult` whose `outputs["transformed"]` is a **tuple of arrays**, one per
sample. Each preserves that sample's reduced-axis extents with broadcast
retained coordinates. The native OBrien formula requires at least three finite
observations per group for valid values; empty groups return empty arrays.
Small/invalid groups yield native NaNs. Native convergence checks are preserved.

Axis/broadcast handling and position-preserving omission are SciFort extensions
to this transformation interface. Under omission, the transform is computed on
the retained observations and scattered back; removed NaNs remain at their
original coordinates. `out` is a tuple/list with one writable, Fortran-contiguous
float64 array of the corresponding expanded sample shape per group. Results
retain those buffer identities. Every buffer must be disjoint from all inputs
and every other result; rejection preserves all results.

## Explicit Monte Carlo state and fitting options

`goodness_of_fit(dist, data, *, state, ...)` supports `norm`, `expon` and
`uniform`, and statistics `ad`, `ks`, `cvm`, `filliben`.
Here `dist` is a family name, rather than a SciPy distribution object.
Custom statistic/sample-generator callbacks are not exposed by this interface.
An explicit library-bound `RandomState`/`StateBuffer` is required; no hidden stream or seed is
created. `n_mc_samples` defaults to 9999 and must be a positive C integer smaller
than `INT_MAX`. `known_params`, `fit_params` and `guessed_params` are optional
location/scale dictionaries; other keys are rejected.

Known parameters remain fixed for the observed and simulated statistic fits.
Prefit parameters set the null distribution used for draws, but are refitted
for statistic evaluation unless also known. If known and prefit entries overlap,
native precedence is preserved: prefit values select the draw distribution and
known values select the statistic fit. Guesses are validated but ignored by the
native closed-form fitters. Normal free-scale fitting uses the native unbiased
sample scale when location is estimated. Exponential and uniform fits preserve
their native support and fixed-parameter checks.

Outputs are `statistic`, `pvalue`, integer `native_status`, `fit_params` and
`null_distribution`. Scalar fields have shape `S`, fitted draw parameters
`S+(2,)` (location then scale), and null statistics `S+(n_mc_samples,)`.
The optional last axes remain with kept dimensions. Native status 0 means a
numerical result and 1 an invalid sample/fit. Unavailable null samples are NaN.
The native plus-one p-value and comparison tolerance are preserved; Filliben
counts the lower tail, the other statistics count the upper tail.

The native uniform fit can place observations at support endpoints; AD may
then be infinite. Infinite observed statistics retain the native plus-one
counting behavior. This wrapper does not improve native calibration, fitting
or tail approximations. Monte Carlo results are reproducible for the same
SciFort stream state and call options, not bitwise identical to SciPy's
different random-number generators.

Columns consume one stream sequentially in Fortran order of retained
coordinates. Removing NaNs changes draw counts. Empty batches validate the
stream without advancing it. Native numerical failures retain the native
consumption of draws, if any; successful transport publishes their status and
the resulting stream. Call-level validation/shape/option failures and rejected
NaNs preserve both stream and all caller buffers. Use independent streams for
concurrent calls; do not mutate/use one stream concurrently.

## C layout, bounds and ownership

KS/CvM input is `x(n_obs,n_slices)`, or `x(n_x,n_slices)` and
`y(n_y,n_slices)` for independent groups, in contiguous column-major order.
OBrien packs groups consecutively in `values(n_values,n_slices)` with
`lengths(n_groups)` summing to `n_values`; its output has the same packed shape.
Monte Carlo parameters occupy six slots: known location/scale, prefit
location/scale, guessed location/scale. `parameter_flags` is 0 absent or 1
present; absent values are not evaluated. MC input state is caller-owned
`int64_t[6]`; fitted parameters are `(n_fit,n_slices)` and null statistics
`(n_null,n_slices)` with parameter/draw coordinates varying fastest.

The MC adapter checks `n_fit == fit_count` and `n_null == n_mc_samples` before
decoding/calling the stream. The bridge requires `fit_count=2`, six parameter
slots and valid positive count/active scale values. Thus incompatible caller
output extents cannot consume the stream before returning a shape error.
Raw Python infers these output extents from the scalar counts; callers cannot
override them with separate output-dimension keywords. The raw MC method takes
state first; the public facade requires `state=` explicitly.

All C array/status pointers must be valid, aligned, sufficiently sized and
nonoverlapping, including valid dummy storage for zero extents. These adapters
do not check null pointers/allocation capacities. No Fortran descriptors or
derived types cross C. Scalar dimensions and options are by value. Call status
is 0 success, 1 invalid call/count/option, 2 rejected NaN, 3 unexpected staged
native result shape, and 4 invalid serialized RNG state. Numerical failures
are retained results, not call errors.

Conservative pre-omission count bounds protect existing native integer arithmetic:
combined observation count is at most `INT_MAX/2`; OBrien group lengths are at
most 46,340; for two-sample CvM, with `N=nx+ny`, `k=nx*ny`, both `4*k*N` and
`3*(nx*nx+ny*ny)+2*k` must fit. These also bound its other quadratic/cubic
integer expressions. MC uses at most `INT_MAX-1` draws and at most `INT_MAX`
packed null results. The C bridge repeats count checks with widened arithmetic.

Test `out` dictionaries require exactly the fields returned by that method,
with native float64 real arrays and `np.intc` integer arrays at the stated
shapes. Buffers must be writable, Fortran contiguous and disjoint from all
inputs, parameter values, RNG storage and other outputs. All native results are
staged before any caller copy. See the [reviewed shapes](hypothesis_edf_shapes.md).

## Focused validation

From CMD:

```bat
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_hypothesis_edf_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_hypothesis_edf_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags: `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized: `-O3`.
Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 callers use `-Wall -Wextra -Werror`. Tests cover SciPy/formula
references, all six native/C paths, explicit-stream equality, all three MC
families/four statistics, fitting flags, missing data, ranks/axes, ragged groups,
caller-buffer identities and error canaries. Original hypothesis, extended
hypothesis and goodness-of-fit assertions are retained; native CvM permutation
and reversal assertions are added.

The numerical change is confined to sorting the private inputs of native
two-sample CvM. Its native callers/dependencies and new integration paths are
covered by this focused suite; unrelated numerical suites are not rerun.
Full `fpm test` remains required before merge/release. Full-library construction
and Linux/macOS execution are outside this focused Windows check.

Local validation on 2026-12-10 used Equation GNU Fortran/GCC/G++ 17.0.0
(20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
The focused library includes 80 sources. The six new symbols extend the existing
raw hypothesis group, so its earlier initialization and integration checks
remain relevant. Numerical source comparison confirms the only algorithmic
edits are the two within-group sort calls; other native tokens/imports and
existing generated API methods are preserved.

| Check | Result |
| --- | --- |
| Checked integration | 44 tests passed with bounds/runtime/integer-overflow checks |
| Optimized integration | 44 tests passed at `-O3` |
| Native/C/C++ clients | All six symbols passed in both profiles, including final MC stream equality |
| Native hypothesis/extended/goodness-of-fit programs | All assertions retained; CvM permutation/reversal assertions added and passed |
| Generated pipeline | 1,223 artifacts consistent; no shape-review warnings |
| Final multidimensional transform/RNG checks | Passed separately in both profiles |
| Source/API/static checks | Native edit scope, old methods, syntax, ASCII, line lengths and local links checked |

After adding the final discontiguous-axis OBrien, multi-coordinate MC stream and
C output-extent canary checks, only their affected tests were rerun in each profile:

```bat
python -m unittest discover -s bindings/python/tests -p test_hypothesis_edf_c_api.py -k test_gof_batched -k test_obrien -v
python -m unittest discover -s bindings/python/tests -p test_hypothesis_edf_c_api.py -k test_edf_native_and_c_clients -v
```

Use the same profile environment variable as above. These checks compare
multidimensional batches with scalar calls in the documented column order.
