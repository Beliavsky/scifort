# Normality and fitted-family hypothesis interfaces

`api.hypothesis` provides `skewtest`, `kurtosistest`, `normaltest`, `jarque_bera`,
`shapiro` and `anderson`, bringing the facade to 25 methods. The bridge calls
the existing `scifort_goodness_of_fit` implementation. No numerical formulas,
coefficients, fitting algorithms or licenses change in this batch.

## Python usage and results

```python
import numpy as np
from scifort import Scifort

api = Scifort("build/scifort.dll")  # replace with your built library path
x = np.linspace(.2, 4., 32)
omnibus = api.hypothesis.normaltest(x)
skew = api.hypothesis.skewtest(x, alternative="greater")
shapiro = api.hypothesis.shapiro(x)
ad = api.hypothesis.anderson(x, dist="norm", interpolate_pvalue=True)
```

Every result is an `ArrayResult` with a call `status` and named output arrays.
All methods return `statistic` and `pvalue`. Shapiro additionally returns
integer `native_status`; Anderson also returns `native_status`, `critical_values`,
`significance_level` and `fit_params`. Native numerical/warning codes are
per-slice data, separate from the C call status. A successful call may contain
native NaNs, infinities, invalid-sample codes or approximation warnings.

Samples have rank one through fifteen. `axis=None` reduces the whole sample;
an integer, negative integer or tuple selects reduced axes; `()` retains every
axis. Duplicate and out-of-range axes fail. `skewtest`, `kurtosistest`,
`normaltest` and `anderson` default to axis zero; `jarque_bera` and `shapiro`
default to all axes. `keepdims=True` restores singleton reduced axes. Empty
retained dimensions yield empty result arrays. Inputs must be real numeric
arrays; complex, string and object arrays are rejected.

Skewness and kurtosis tests accept `alternative="two-sided"` (default),
`"less"` and `"greater"`. `nan_policy="propagate"` preserves native invalid
sample behavior, `"omit"` removes NaNs independently within each slice, and
`"raise"` rejects NaNs before publishing outputs. Omission retains infinities;
the native functions require finite samples and return numerical invalid results
for infinite observations.

For a scalar-field result shape `S`, Anderson tables have shape `S+(L,)` and
fitted parameters have shape `S+(2,)`; these final axes remain even with
`keepdims=True`. Parameters are fitted location followed by scale. Significance
levels are **percentages**. `L=6` for logistic and `L=5` for the other families.
These are per-slice tables: omission can change sample size and critical values.

Anderson accepts `norm` (default), `expon`, `logistic`, `gumbel_l` and `gumbel_r`.
`gumbel` and `extreme1` alias `gumbel_l`, preserving native conventions.
Family names are case-insensitive. Weibull fitting is unavailable.

`interpolate_pvalue=True` is a **SciFort extension**: it linearly interpolates
the native critical-value table against the corresponding significance
fractions and clamps outside the tabulated range. It is not an accurate
extreme-tail p-value calculation. Without this option, Anderson `pvalue` is
NaN. Native logistic and Gumbel fitting conventions are retained; this wrapper
does not add optimizer convergence diagnostics or change the fitting solver.
The native normal/exponential critical-value tables follow the repository's
saved SciPy 1.17.0 references and differ from installed SciPy 1.15.3 tables.
Those saved references validate all five families' tables. For an observed
SciPy 1.15.3 negative-scale logistic fit, the tests instead evaluate the AD
definition independently with the valid positive-scale fitted parameters;
the native fit and algorithm are preserved.

`out` requires exactly the named result fields, each with the correct shape
and native-endian dtype: float64 for real fields, C `int` (`np.intc`) for
`native_status`. Buffers must be writable, Fortran contiguous and disjoint
from inputs and every other output. All fields are validated and staged before
publication. Successful results retain caller buffer identities; rejected calls
leave all caller buffers unchanged.

## Numerical sizes and statuses

| Method | Minimum finite observations for a numerical result | Additional native information |
| --- | ---: | --- |
| `skewtest` | 8 | Constant/degenerate moments return NaNs |
| `kurtosistest` | 5 | Small-sample normal approximation; degenerate moments return NaNs |
| `normaltest` | 8 | Combines the native skewness and kurtosis tests |
| `jarque_bera` | 2 | Asymptotic chi-square reference; degenerate moments return NaNs |
| `shapiro` | 3 | `native_status`: 0 success, 1 invalid, 2 sample size above 5000 warning, 6 zero range |
| `anderson` | 2 | `native_status`: 0 native result, 1 invalid sample/fit; tables/parameters are NaN when unavailable |

The original Shapiro range-zero result is `W=1`, `pvalue=1`, status 6.
Samples above 5000 remain callable; the native approximate p-value and warning
code are returned. The facade does not emit Python warnings: inspect the
`native_status` array. Native formulas and their documented limitations remain
the contract; agreement with SciPy is checked in supported ordinary regimes.

The adapters impose conservative pre-omission integer safety bounds: at most
46,300 observations for skewness, 1,290 for kurtosis/omnibus, and 46,340 for
normal-family Anderson. They protect existing default-integer quadratic/cubic
products. Shapiro and other Anderson families allow at most
`huge(default_integer)/2`, protecting sorting midpoint and loop indices.
Jarque-Bera has no extra quadratic/cubic integer bound. All packed element
counts and dimensions must fit a C `int` in Python. Bounds also apply to
zero-batch calls and are checked before native allocation/evaluation. These
are transport limits on the supported 32-bit-default-integer build, not
mathematical sample-size limits or changes to native numerical algorithms.

## C interface and ownership

Include [scifort_generated_hypothesis_normality.h](../include/scifort_generated_hypothesis_normality.h)
or the aggregate generated header. Stable names are
`scifort_<method>_slices_f64`. Arrays use contiguous column-major storage.
`x(n_obs,n_slices)` contains an observation vector per column; both extents
may be zero. Scalar fields and native status are vectors of length `n_slices`.
Anderson uses `critical_values(n_levels,n_slices)`, matching significance
levels, and `fit_params(n_fit,n_slices)`; table/parameter coordinates vary
fastest. Pass `n_levels=6` for logistic, otherwise 5, and `n_fit=2`.

For direct raw Python calls, these output-only dimensions are keyword-only
`n_levels` and `n_fit` (defaults 5 and 2). The facade chooses them automatically.
Nonnegative capacities that disagree with native dimensions return call status 3
after native output shape checks;
no output buffer is published. All native outputs are staged and checked.
Unavailable per-slice native tables are filled with NaNs at the required shape.

Flags are `alternative_code=0/1/2` for two-sided/less/greater,
`nan_policy=0/1/2` for propagate/omit/reject, `dist_code=0/1/2/3/4` for
normal/exponential/logistic/Gumbel-left/Gumbel-right, and
`interpolate_pvalue=0/1`. Call status is 0 success, 1 invalid extent/flag/count,
2 rejected NaN or 3 unexpected staged result shape. Per-slice native statuses
do not change a successful transport status to an error.

Supply valid, aligned, sufficiently sized, nonoverlapping arrays and status
storage; no Fortran descriptors or derived types cross C. Null pointers and
allocation sizes are not checked by these explicit-shape adapters. Use valid
dummy storage for zero extents. Fortran callers retain the assumed-shape native
API. [Reviewed bridge shapes](hypothesis_normality_shapes.md) document its
transport dimensions; native public/private helper comments document sizes
and capacity constraints without turning conditional prose into assertions.

## Focused checks

From CMD:

```bat
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_hypothesis_normality_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_hypothesis_normality_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 callers use `-Wall -Wextra -Werror`. The isolated fixture caches
numerical objects and rebuilds affected dependencies, leaving production build
scripts unchanged. The original native goodness-of-fit regression is compiled
against its narrow native module with all assertions intact. The previous
26 hypothesis checks are inherited, including their native/C/C++ clients.

This scope covers the changed adapters, their numerical providers and integration
paths. Full `fpm test` is required before merge or release; all-group library
builds and Linux/macOS execution are outside this focused Windows validation.

Local validation on 2026-12-10 used Equation GNU Fortran/GCC/G++ 17.0.0
(20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
The focused dependency closure contains 77 sources. Extending the existing raw
group changes its symbol initialization, so earlier hypothesis integration
checks remain relevant; unrelated numerical module suites were not rerun.

| Check | Result |
| --- | --- |
| Checked integration | 35 tests passed with bounds/runtime/integer-overflow checks |
| Optimized integration | 35 tests passed at `-O3` |
| Expanded sorting-count guard checks | Passed separately in both profiles |
| Native/C/C++ clients | Passed in both profiles; all six new symbols exercised |
| Original native hypothesis/extended/goodness-of-fit programs | All passed with assertions retained |
| Anderson reference tables | All five families match the committed SciPy 1.17.0 references |
| Generated pipeline | 1,219 artifacts consistent; no shape-review warnings |
| Native numerical source and existing APIs | Executable tokens/imports and old methods preserved |

After adding the final zero-batch sorting-count boundary cases, only their
affected test was rerun in each profile:

```bat
python -m unittest discover -s bindings/python/tests -p test_hypothesis_normality_c_api.py -k normality_raw_guards -v
```

Use the same profile environment variable as above. These boundary checks use
zero-column arrays to validate very large extents without large allocations.
