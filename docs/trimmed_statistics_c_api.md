# Trimmed-statistics C and Python interfaces

Seven methods on `api.descriptive` call the existing native trimming kernels.
They support real numeric arrays of ranks one through fifteen, integer/tuple/
negative axes, `axis=None`, kept dimensions, NaN policies and caller-owned
results. The generator implementation and native numerical statements are
unchanged. See the [common descriptive contract](descriptive_c_api.md) for
packing, dtype, aliasing and result ownership rules.

| Method | Default axis | Options |
| --- | --- | --- |
| `trim_mean` | 0 | Required `proportiontocut`, finite in [0,0.5] |
| `tmean` | `None` | `limits=None`, `inclusive=(True,True)` |
| `tvar` | 0 | `limits=None`, `inclusive=(True,True)`, nonnegative integer `ddof=1` |
| `tstd` | 0 | Same options as `tvar` |
| `tsem` | 0 | Same options as `tvar` |
| `tmin` | 0 | `lowerlimit=None`, Boolean `inclusive=True` |
| `tmax` | 0 | `upperlimit=None`, Boolean `inclusive=True` |

Each method accepts `nan_policy="propagate"`, `"omit"` or `"raise"`,
`keepdims=False`, and `out={"value": buffer}`. Results use
`ArrayResult(status, outputs)` with the statistic in `outputs["value"]`.
`limits=None` omits both bounds; a pair such as `(None,10.)` omits only the
lower bound. Endpoint inclusion is specified independently for two-sided limits.
All limits are scalar real values. Inclusivity options must be Boolean.

```python
import numpy as np
from scifort import Scifort

api = Scifort("scifort.dll")
x = np.arange(24.0).reshape(2, 3, 4)
r = api.descriptive.trim_mean(x, .2, axis=(0, 2), keepdims=True)
assert r.outputs["value"].shape == (1, 3, 1)
r = api.descriptive.tmean(x, limits=(5., 20.), inclusive=(True, False))
assert r.outputs["value"].shape == ()
r = api.descriptive.tvar(x, limits=(None, 20.), axis=0, ddof=1)
r = api.descriptive.tstd(x, limits=(5., None), axis=None)
r = api.descriptive.tsem(x, axis=(0, 2))
r = api.descriptive.tmin(x, lowerlimit=5., inclusive=False)
r = api.descriptive.tmax(x, upperlimit=20.)
```

## Numerical behavior

Proportion trimming sorts each selected sample, removes
`floor(proportiontocut*n)` values from each tail and computes the native mean.
With omission, `n` counts the non-NaN observations. A fraction of 0.5 can leave
one value in an odd-length sample; an even-length sample becomes empty and
returns NaN. The C/Python domain [0,0.5] is deliberately narrower than native
sample-dependent acceptance of some larger fractions. Out-of-range/nonfinite
fractions return C status 1 or raise Python `ValueError` before invoking native
code, avoiding its error-stop paths and unsafe large-fraction integer conversion.

Value-limit trimming selects observations before evaluating the native mean,
variance, standard deviation, standard error, minimum or maximum. Variance uses
the selected count minus `ddof`; the standard error divides the selected-sample
standard deviation by the square root of the selected count.

Empty selections, reversed/NaN bounds that select no data, empty samples and
insufficient divisors produce numerical NaNs with status zero. This differs
from SciPy methods that raise for an empty value-limit selection. Invalid scalar
limit values retain native numerical behavior; they are not call-level errors.
Bounds flagged absent are truly omitted, including when their ignored numeric
storage contains NaN.

Propagation detects input NaNs before value-limit filtering. Omission removes
NaNs before selection or proportion trimming. Rejection scans the entire input
before allocation and preserves all caller outputs. The bridge maps rejection
to status 2 and never calls the terminating native `"raise"` policy; Python
translates that status to `ValueError`. Infinities are not omitted. Existing
native summation and variance arithmetic, including overflow and nonfinite
results, is preserved; these interfaces introduce no alternative approximation.

NaN policies and kept dimensions for `trim_mean`, and the uniform empty-axis
tuple convention, are **SciFort extensions** relative to tested SciPy 1.15.3.
An empty axis tuple evaluates singleton samples, including native NaNs when
the default variance-family divisor is insufficient.

## C contract

The [generated header](../include/scifort_generated_descriptive_slices.h) declares
`scifort_descriptive_METHOD_slices_f64` for each method in the table. C dimensions
are `n_obs,n_slices`, followed by column-major `x(n_obs,n_slices)`, scalar method
options, `nan_policy`, `value(n_slices)` and `status`. Zero extents are allowed.
The [generated shape reference](descriptive_slices_shapes.md) records reviewed
bridge contracts. Public native wrappers and relevant private engine helpers
retain readable argument-shape documentation.

Two-sided methods use `has_lower,lower_limit,has_upper,upper_limit,include_lower,
include_upper`; variance-family methods additionally take `ddof`. `tmin` uses
only the lower-bound pair and `include_lower`; `tmax` uses only the upper-bound
pair and `include_upper`. All flags accept only 0 or 1. `trim_mean` takes
`proportiontocut`. Raw policies are 0 propagate, 1 omit and 2 reject.

Status 0 is a valid call, including numerical NaNs; 1 is an invalid extent,
flag, policy, divisor adjustment or trimming fraction; 2 rejects NaNs; 3 detects
missing/wrong-sized native allocation. All call-level errors preserve outputs.
Buffers must be valid, non-NULL, sufficiently large, contiguous and disjoint,
including empty buffers. Pointer validity and capacity are caller obligations.
Only interoperable scalars, explicit shapes and caller-owned outputs cross C.

## Validation

Focused integration tests compare every new family against public installed
SciPy functions across ranks 1-15, axes, endpoint inclusion, bounds, fractions,
divisor adjustments, NaNs, empty arrays, memory layouts and outputs. SciPy vector
calls supply references where its array options differ. References are converted
to native float64 because SciPy 1.15 masked-array reductions can reject explicit
non-native-endian dtype details; SciFort still receives the original test view.

A native caller checks exact native/C agreement for all seven additions.
C11/C++11 clients exercise all 21 descriptive symbols. Original trimming,
proportion-trimming, standardization, NaN-policy and keepdims regressions retain
their assertions. Only the nine-source descriptive dependency closure and rank
wrappers needed by those regressions are compiled; no full FPM build/test or
Linux/macOS run is included. Native numerical statements are unchanged.
Full `fpm test` remains required before release or merge.

From CMD:

```bat
set SCIFORT_DESCRIPTIVE_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_trimmed_c_api.py -v
set SCIFORT_DESCRIPTIVE_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_trimmed_c_api.py -v
set SCIFORT_DESCRIPTIVE_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 checks use `-Wall -Wextra -Werror`.

Local Windows validation uses Equation GNU Fortran/GCC/G++ 17.0.0
(20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
All 29 integration tests passed in each checked and optimized profile.
All 1,195 generated pipeline artifacts passed their consistency check.
Static checks cover source ASCII, Fortran columns, Python syntax, JSON, local
documentation links and diff whitespace. Token comparison verifies unchanged
native numerical code in all six reviewed trimming files.
The C11, C++11 and native Fortran executables in each profile import all 21
descriptive symbols. The calculation examples above passed through the focused
Python facade and checked DLL; complete `Scifort` shared-library construction
was not run.
