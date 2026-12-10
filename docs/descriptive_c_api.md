# Descriptive-statistics C and Python interfaces

Thirty-two column-slice adapters expose existing native descriptive statistics:
means, dispersion, quantiles, moments, standard scores, trimmed statistics,
ranking, circular statistics, k-statistics, multi-output summaries and retained
trimming arrays.
Python's `api.descriptive` facade supports real numeric arrays of ranks one
through fifteen. Native numerical formulas and existing C symbols are preserved.
The generator implementation is unchanged; SciFort policies stay in its bridge,
manifest and Python facade.

| Method | Default axes | Options |
| --- | --- | --- |
| `mode` | `axis=0` | Modal values and integer counts; optional kept dimensions |
| `describe` | `axis=0` | Seven outputs; `ddof=1`, `bias=True`, optional kept dimensions |
| `trimboth` | `axis=0` | Sorted retained array; fraction per tail in [0,0.5] |
| `trim1` | `axis=0` | Sorted retained array; fraction in [0,1], `tail="right"` |
| `rankdata` | `axis=None` | Five ranking methods; whole-array result flattens in C order |
| `tiecorrect` | `axis=None` | Native tie correction; optional array axes and kept dimensions |
| `circmean` | `axis=None` | Finite circular bounds `high=2*pi`, `low=0` |
| `circvar` | `axis=None` | Same bounds as `circmean` |
| `circstd` | `axis=None` | Circular bounds, Boolean `normalize=False` |
| `kstat` | `axis=None` | Integer cumulant order `n=2` in 1..4 |
| `kstatvar` | `axis=None` | Integer variance order `n=2` in 1..2 |
| `trim_mean` | `axis=0` | Fraction per tail in [0,0.5] |
| `tmean` | `axis=None` | Optional value limits and endpoint inclusion |
| `tvar` | `axis=0` | Optional limits, endpoint inclusion, `ddof=1` |
| `tstd` | `axis=0` | Same options as `tvar` |
| `tsem` | `axis=0` | Same options as `tvar` |
| `tmin` | `axis=0` | Optional lower limit and endpoint inclusion |
| `tmax` | `axis=0` | Optional upper limit and endpoint inclusion |
| `zscore` | `axis=0` | Nonnegative integer `ddof=0`; preserves shape |
| `gzscore` | `axis=0` | Nonnegative integer `ddof=0`; preserves shape |
| `zmap` | `axis=0` | Reference samples `compare`, `ddof=0`; retains score reduction extents |
| `gstd` | `axis=0` | Nonnegative integer `ddof=1` |
| `gmean` | `axis=0` | Optional broadcast `weights` |
| `hmean` | `axis=0` | Optional broadcast `weights` |
| `pmean` | `axis=0` | Required scalar power `p`, optional broadcast `weights` |
| `sem` | `axis=0` | Nonnegative integer `ddof=1` |
| `variation` | `axis=0` | Nonnegative integer `ddof=0` |
| `iqr` | `axis=None` | `rng=(25,75)`, scalar numeric or `"normal"` scale |
| `median_abs_deviation` | `axis=0` | Center is the median; numeric or `"normal"` scale |
| `moment` | `axis=0` | Nonnegative scalar integer `order=1`, optional scalar `center` |
| `skew` | `axis=0` | Boolean `bias=True` |
| `kurtosis` | `axis=0` | Boolean `fisher=True`, `bias=True` |

Single-output methods accept an optional `out={"value": buffer}`; summaries
require all their named outputs. Except for `tiecorrect`, `trimboth` and `trim1`,
methods accept `nan_policy="propagate"`, `"omit"` or `"raise"`.
Reductions accept `keepdims=False`; score methods preserve score dimensions,
and `rankdata` follows its own axis-dependent output shape. Results are
`ArrayResult(status, outputs)` objects, usually with the statistic in `outputs["value"]`.
Without kept dimensions, whole reductions return an array of scalar shape `()`.
See the [summary and retained-trimming contract](descriptive_results_c_api.md)
for integer count buffers, multiple outputs, empty trimming results and the
existing native rank-15 `-ftrapv` limitation. Validation results below for earlier
batches retain their original scope and artifact counts.

```python
import numpy as np
from scifort import Scifort

api = Scifort("scifort.dll")
x = np.arange(24.0).reshape(2, 3, 4)
r = api.descriptive.sem(x, axis=(0, -1), keepdims=True)
assert r.status == 0
assert r.outputs["value"].shape == (1, 3, 1)
r = api.descriptive.moment(x, order=4, axis=None, center=0.0)
assert r.outputs["value"].shape == ()
r = api.descriptive.iqr(x, scale="normal")
```

## Axes, shapes and packing

Axes use NumPy numbering: an integer selects one axis, a tuple selects unique
axes, negative indices count from the end, and `None` selects all. Duplicate or
out-of-range axes are rejected. Retained axes stay in their original order;
`keepdims=True` replaces reduced extents by one. Zero extents are allowed.

Python permutes reduced axes before retained axes, packs them in Fortran order,
and calls one C adapter with a matrix `(n_obs,n_slices)`. Each column is one
complete observation vector, evaluated in Fortran by the existing vector kernel.
Results are reshaped in Fortran order. Python performs no statistical arithmetic. Score methods unpack a matrix of
standardized values back to the original axis order instead of reducing its rows.
Packed dimensions and the complete element count must fit a C int. Packing may
allocate a copy, and NaN omission can allocate per-slice temporaries. Performance
has not been benchmarked.

An empty tuple selects no axes and evaluates each input element as a singleton
sample: this is a **SciFort extension**, rather than an identity operation.
MAD `keepdims` and consistent tuple-axis handling, including NaN omission, are
also **SciFort extensions** relative to the tested SciPy 1.15.3 API.

Caller-owned results must have the exact result shape, native float64 dtype,
alignment, writable Fortran-contiguous storage and no overlap with the original
observations or weights. Supplied buffer identity is preserved. Inputs may be C/Fortran ordered,
strided, integer/boolean or non-native-endian real arrays; they are converted to
binary64. Complex/object/string observations and scalar inputs are rejected.

## Ranking, circular statistics and k-statistics

The [ranking/circular/k-statistics contract](rank_circular_kstat_c_api.md)
explains stable ordinal ordering, C-order whole-array ranking, native tie
correction, circular period guards, nonfinite-angle safeguards and supported
k-statistic orders. Existing native numerical statements are unchanged;
intentional C/Python safeguards and extensions are documented there.

## Trimmed statistics

Seven methods provide proportion-trimmed means and value-limited mean, variance,
standard deviation, standard error, minimum and maximum. The
[trimmed-statistics contract](trimmed_statistics_c_api.md) lists signatures,
fraction guards, endpoint inclusion, native empty-selection behavior, C flag
ordering, examples and focused validation commands.

## Weighted means

`gmean`, `hmean` and `pmean` accept real scalar or array weights. Python jointly
broadcasts observations and weights using NumPy trailing-axis rules before
interpreting axes; the resulting rank must be between one and fifteen. For a
matrix reduced along axis zero, use column weights shaped `(n,1)` rather than
assuming a vector is automatically aligned with that axis. Broadcasting can
expand the observations. Output shapes follow the jointly broadcast shape.

```python
x = np.array([[1., 2.], [3., 4.], [5., 6.]])
w = np.array([[1.], [2.], [3.]])
r = api.descriptive.gmean(x, weights=w, axis=0)
r = api.descriptive.hmean(x, weights=w, axis=None)
r = api.descriptive.pmean(x, p=2., weights=w, keepdims=True)
```

Omission removes observation/weight pairs when either member is NaN; rejection
checks both observations and active weights before publishing results. Native
numerical behavior, including NaNs for invalid inputs or zero total weight, is
preserved. The power must be a real scalar; nonfinite powers follow the native
numerical-NaN contract. Power zero agrees with `gmean`, and power minus one with
`hmean`. No new mean approximation is introduced.

## Raw C contract

The [earlier header](../include/scifort_generated_descriptive_slices.h) and
[ranking/circular/k-statistics header](../include/scifort_generated_rank_circular_kstat.h)
declare `scifort_descriptive_METHOD_slices_f64` for the methods above. Arguments start
with C ints `n_obs,n_slices` and a contiguous column-major `double *x`, followed
by method options, `nan_policy`, `double *value` and `int *status`. The generated
Fortran adapters have explicit shapes `x(n_obs,n_slices)` and either `value(n_slices)` for reductions or
`value(n_obs,n_slices)` for score methods.
The native bridge retains assumed-shape arguments with reviewed readable and
structured shape contracts. See the [earlier shape reference](descriptive_slices_shapes.md) and
[new shape reference](rank_circular_kstat_shapes.md).

Every buffer/status pointer must be valid and non-NULL, including empty buffers;
inputs and outputs must not overlap. Caller memory must cover the declared
extents. Pointer validity/capacity cannot be inferred or checked by these thin
adapters. Native allocations remain inside Fortran; results are staged and
checked before publication to caller memory.

| Status | Meaning |
| --- | --- |
| 0 | Valid call; numerical NaNs/infinities follow native behavior |
| 1 | Invalid extents, enum/flag, negative ddof/order, IQR endpoints or invalid trimming fraction, rank method, k-statistic order or circular bounds |
| 2 | NaN found with rejection policy; all outputs preserved |
| 3 | Adapter detected a missing/wrong-shaped native allocation; outputs preserved |

All call-level errors preserve caller outputs. Raw `nan_policy` codes are
0 propagate, 1 omit and 2 reject. Rejection scans the complete input before
allocating results. It never invokes the native string policy `"raise"`, which
can terminate a native program. The Python facade converts status 2 into
`ValueError` for `nan_policy="raise"` and preserves supplied output buffers.

Mean adapters additionally accept `weights(n_obs,n_slices)` and a 0/1
`has_weights` flag; `pmean` also accepts scalar `p`. With flag zero, weights
are ignored, including their NaNs, but their buffer remains required and must
not overlap another buffer. Python packs observations and weights separately,
even when their original arrays overlap, and supplies separate unused storage
when weights are absent. With flag one, weights must match the packed shape;
broadcasting belongs to Python. Native vector-weight matrix overloads retain
their existing trailing-dimension convention.

Raw flags `bias`, `fisher`, `has_center` and `normal_scale` accept only 0/1.
`has_center=0` omits the fixed center; `center` is then ignored.
`normal_scale=1` selects the existing native normal-reference divisor and ignores
the numeric scale. Otherwise that numeric scalar is used, including native
NaN/infinity/zero/negative-divisor behavior. IQR endpoints are scalar percentiles
in [0,100], and their order is immaterial. Native IQR uses type-7 (linear)
quantiles. The C boundary exposes no compiler-dependent strings or logicals.

## Standard scores and geometric standard deviation

`zscore` and `gzscore` return the input shape; `gzscore` applies the native
standardization kernel to logarithms. `gstd` reduces the selected axes and
supports kept dimensions. These methods use nonnegative integer `ddof`, default
zero for scores and one for geometric standard deviation.

`zmap(scores, compare, axis=0)` allows independent sample lengths along each
selected axis. The remaining extents must broadcast. Leading singleton axes
are added to the lower-rank input before axis numbering is interpreted; the
result retains score extents along selected axes and broadcasts elsewhere.
`axis=None` compares all scores with all reference values. An empty tuple
compares each score with its corresponding singleton reference. Output buffers
must not overlap either original input.

```python
x = np.arange(12.0).reshape(4, 3) + 1.0
r = api.descriptive.zscore(x, axis=0)
r = api.descriptive.gzscore(x, axis=None)
r = api.descriptive.gstd(x, axis=(0, 1), keepdims=True)
r = api.descriptive.zmap(x, np.arange(18.0).reshape(6, 3), axis=0)
assert r.outputs["value"].shape == x.shape
```

The raw score adapters return a matrix matching their packed score input.
`zmap` additionally takes `n_compare` and `compare(n_compare,n_slices)`; its
reference length is independent of `n_obs`. All four methods validate `ddof`
and NaN-policy enums before computation. Rejection scans original numerical
inputs, including both score and reference matrices, without calling native
`"raise"`. Errors preserve caller outputs.

Native semantics are retained: constant/insufficient-divisor score samples
produce NaNs; constant `zmap` references can produce signed infinities for
scores away from the constant and NaN at it. Omission excludes NaN reference
values; a NaN score stays NaN without removing a reference observation.
Infinities are not omitted. Negative geometric inputs become transformed NaNs
and are omitted with `"omit"`; zero or infinite geometric inputs produce NaNs.
`"raise"` rejects input NaNs, while negative geometric inputs remain numerical
domain errors with status zero. Empty/insufficient-divisor `gstd` slices produce
NaN; valid constant geometric samples produce one.

Empty-axis score standardization, rank padding for `zmap`, and the uniform
NaN-policy/keepdims/empty-axis options for `gstd` are **SciFort extensions**
relative to the tested SciPy 1.15.3 methods. Tests use independent SciPy vector
calls where that version lacks a matching array option. Native scaled kernels
can remain finite at extreme magnitudes where NumPy arithmetic overflows.

## Numerical compatibility limits

The ABI retains the native binary64 contracts. It does not promise bit-for-bit
agreement with SciPy, and it introduces no alternative approximation.

- Integer ddof/order and scalar centers/scales are supported. Callable MAD
  centers, multiple moment orders, array-valued scales/centers and selectable
  IQR interpolation methods are not exposed in this batch.
- Native SEM returns zero for a singleton with `ddof=0`; tested SciPy imposes a
  minimum of two observations. Empty slices and insufficient degrees of freedom
  return native numerical NaNs with status zero.
- Native zeroth moment returns one for nonempty data, including a NaN/infinity
  under propagation. Omission that leaves an empty slice returns NaN; rejection
  still rejects NaNs before evaluation.
- Mean-based kernels generally return NaN for nonfinite observations; omission
  removes NaNs, not infinities. IQR/MAD retain their native quantile conventions.
- Variation is ill-conditioned near a zero mean. Native scaled/compensated means
  may differ from NumPy's mean at cancellation; a tiny nonzero native mean can
  produce a large signed finite variation where SciPy produces infinity. The
  exact native zero-mean case returns infinity for nonzero standard deviation.

## Validation

The focused tests compile the descriptive dependency closure. They compare
ranking, circular and k-statistic methods against SciPy across ranks 1-15,
axes, options, layouts, NaN policies, empty samples and caller buffers. Wrapped
angle errors and separate near-zero/ordinary circular-standard-deviation
tolerances reflect numerical conditioning. C11/C++11/native Fortran clients
exercise all 28 symbols across the two headers. The original ranking, circular
and k-statistic reference programs run with all assertions intact, alongside
the relevant earlier descriptive facade and NaN-policy checks. New integration
code is bounded to these adapters; native numerical statements are unchanged.
Full `fpm test` remains required before release or merge.

From CMD:

```bat
set SCIFORT_DESCRIPTIVE_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_rank_circular_c_api.py -v
set SCIFORT_DESCRIPTIVE_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_rank_circular_c_api.py -v
set SCIFORT_DESCRIPTIVE_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags: `-O0 -g -fcheck=all -fbacktrace -ftrapv`. Optimized flags: `-O3`.
Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`. C/C++ callers
use `-std=c11` / `-std=c++11 -Wall -Wextra -Werror`. Compiler/version and actual
local results are recorded below.

### Local results

Windows with Equation GNU Fortran/GCC/G++ 17.0.0 (20261129 experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3:

| Check | Result |
| --- | --- |
| Checked integration | 19 tests passed |
| Optimized integration | 19 tests passed |
| Generated pipeline | 1,199 artifacts consistent |
| C11/C++11/native Fortran import tables | Twelve clients collectively import all 28 C symbols |
| Native numerical source comparison | All nine native ranking/circular/k-statistic files retain identical executable tokens |

Each focused library contains fifteen sources: kinds, math, constants, low-rank
statistics, named-scale constants, standardization, two trimming engines, the
ranking/circular/k-statistic engines, two bridges and two generated adapter
modules. The three new families' original reference programs compile their six
rank-wrapper modules separately. Original low-rank reference and full NaN-policy
checks remain enabled; earlier C clients exercise the existing 21 symbols.
Unchanged modules do not need their full numerical suites repeated for these
adapter additions and native documentation edits.

Static checks cover Python syntax, JSON, source ASCII, Fortran columns, local
links and whitespace. The documented calculation examples were exercised
through the focused facade. A full shared-library construction through all
`Scifort` groups, full `fpm test`, Linux and macOS were not run.

### Resolved checked optional-weights failure

The earlier report identifying a weighted NaN `gmean` call as the crash site
was incorrect. Isolation reproduced the checked failure at an unweighted call:
`gmean_keepdims(matrix, axis=1, nan_policy='omit')`. Forwarding an absent optional
weights array through an allocatable-result wrapper triggered the observed
failure with Equation GNU Fortran 17. The underlying compiler/runtime cause has
not been established.

Nine forwarding paths across geometric, harmonic and power means now test
`present(weights)` and omit the argument explicitly when absent. This covers
ordinary keepdims, NaN-policy keepdims and propagation forwarding. Numerical
formulas, constants and public signatures are unchanged. The new regression
checks absent/vector/matrix weights, both axes, ordinary/omit/propagate paths,
empty inputs and invalid axes. The full original NaN-policy regression now
passes at both checked `-O0` and optimized `-O3`, without removing assertions
or disabling runtime checks.
