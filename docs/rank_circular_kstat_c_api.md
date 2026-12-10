# Ranking, circular-statistics and k-statistics interfaces

Seven methods on `api.descriptive` call the existing native kernels for real
arrays of ranks one through fifteen. Results use `ArrayResult(status, outputs)`
with `outputs["value"]`. All methods accept an optional `out={"value": buffer}`.
See the [common contract](descriptive_c_api.md) for binary64 conversion, packing,
buffer validity, aliasing and ownership rules.

| Method | Default axis | Options |
| --- | --- | --- |
| `rankdata` | `None` | `method="average"`; `nan_policy="propagate"` |
| `tiecorrect` | `None` | `keepdims=False`; retains native NaN handling |
| `circmean` | `None` | `high=2*pi`, `low=0`, NaN policy, kept dimensions |
| `circvar` | `None` | Same options as `circmean` |
| `circstd` | `None` | Same options, plus Boolean `normalize=False` |
| `kstat` | `None` | Integer `n=2` in 1..4, NaN policy, kept dimensions |
| `kstatvar` | `None` | Integer `n=2` in 1..2, NaN policy, kept dimensions |

## Ranking and tie correction

`rankdata` supports `average`, `min`, `max`, `dense` and `ordinal`. An integer
axis preserves the input shape; `axis=None` returns a vector flattened in NumPy
C order. Ordinal ranks preserve occurrence order within each ranked vector.
The native whole-array overload flattens in Fortran order; Python deliberately
packs its input in C order to follow the SciPy convention. Fortran-contiguous,
strided and non-native-endian input storage does not change that ordering.
Tuple axes and kept dimensions are not options for `rankdata`.

NaN propagation makes the affected ranked vector NaN. Omission ranks the
remaining values and leaves NaNs at their original positions. Rejection raises
Python `ValueError` without changing caller outputs. Infinities are valid rank
keys. Empty inputs retain the corresponding empty result shape.

`tiecorrect` preserves the native rule: samples of length zero or one return
one, equal rank values contribute tie groups, and NaN entries remain in the
sample count without joining a tie group. The Python method has no NaN-policy
parameter. Array axes and kept dimensions are **SciFort extensions** relative
to SciPy's vector-only `tiecorrect`. The raw C adapter additionally offers
explicit NaN omission or rejection; omission changes the denominator by removing
those entries.

## Circular and k-statistic contracts

Circular bounds must be finite, with a finite positive `high-low` at least
`tiny(binary64)` and a finite angular scaling factor `2*pi/(high-low)`.
Python rejects unsafe bounds with `ValueError`; C returns status 1. This guard
avoids the native equal/too-small-period error-stop path. Descending periods
accepted by some native paths are outside the C/Python contract.

Circular variance is dimensionless. Standard deviation is in the input angle
units unless `normalize=True`, which returns its dimensionless angular value.
Circular means are compared modulo the period. A zero resultant has no unique
mean direction; native floating-point trigonometric residuals determine the
returned direction. Dispersion very near zero is sensitive to rounding of a
resultant near one; the square root in circular standard deviation amplifies it.

Infinite observations and angles whose native multiplication by the scaling
factor exceeds the binary64 range return numerical NaNs with status zero.
This is an intentional C/Python safeguard that prevents nonfinite trigonometric
intermediates from reaching the native resultant clamp.
NaNs are propagated or omitted according to the selected policy; infinities
are never omitted. Finite supported calculations use the unchanged native
kernel. No new approximation or angle-reduction algorithm is introduced.

`kstat` estimates cumulants of orders 1-4; `kstatvar` estimates variances of
k-statistics of orders 1-2. Invalid orders are rejected before calling native
error-stop paths. Insufficient selected samples give numerical NaNs with status
zero: at least `n` observations are needed for `kstat`, and `2*n` for
`kstatvar`. Existing native arithmetic, overflow and nonfinite behavior remain
unchanged. Omission removes NaNs before counting selected observations.

Circular and k-statistic reductions accept integer, tuple, negative or all axes,
with optional kept dimensions. Empty tuples evaluate each element as a singleton
sample, a **SciFort extension**. Rejection scans the complete input before
allocation; the bridge uses safe native propagation/omission policies and never
invokes native `"raise"`. C status 2 becomes Python `ValueError`.

```python
import numpy as np
from scifort import Scifort

api = Scifort("scifort.dll")
x = np.asfortranarray([[2., 1.], [1., 2.]])
r = api.descriptive.rankdata(x, method="ordinal")
assert np.array_equal(r.outputs["value"], [3., 1., 2., 4.])
r = api.descriptive.tiecorrect([1., 1., 2., 2.])
assert np.isclose(r.outputs["value"], .8)
angles = np.array([[20., 30.], [50., 80.], [110., 130.]])
r = api.descriptive.circmean(angles, high=360., axis=0)
r = api.descriptive.circvar(angles, high=360., axis=None)
r = api.descriptive.circstd(angles, high=360., normalize=True, keepdims=True)
r = api.descriptive.kstat(angles, n=4, axis=None)
r = api.descriptive.kstatvar(angles, n=1, axis=0)
```

## C layout and source

The [new generated header](../include/scifort_generated_rank_circular_kstat.h)
declares `scifort_descriptive_METHOD_slices_f64` for these seven methods. The
existing 21 symbols remain in the [earlier header](../include/scifort_generated_descriptive_slices.h);
the [aggregate header](../include/scifort_generated.h) includes both.
Python exposes both manifests through the existing `api.descriptive_slices`
raw group and `api.descriptive` facade. No generator/runtime implementation
change is needed.

Each C input is `x(n_obs,n_slices)` in column-major storage. `rankdata` returns
`value(n_obs,n_slices)`; the six reductions return `value(n_slices)`.
Dimensions may be zero. `method_code` is 1 average, 2 min, 3 max, 4 dense or
5 ordinal. Circular methods take `high,low`; `circstd` additionally takes
`normalize` (only 0 or 1). K-statistics take integer `order`. Every raw method
then takes `nan_policy,value,status`; policies are 0 native, 1 omit and 2 reject.
For tie correction, policy 0 retains its native NaN denominator convention.

Status 0 is a valid call, including numerical NaNs; 1 is an invalid extent,
enum, order, bound or normalization flag; 2 rejects NaNs; 3 detects a missing or
wrong-shaped native allocation. Call errors preserve outputs. All pointers
must be valid, non-NULL, sufficiently large and disjoint, including empty
buffers. Capacity and pointer validity are caller obligations.

The [shape reference](rank_circular_kstat_shapes.md) records structured bridge
contracts. Reviewed native code is in the
[ranking](../src/descriptive_rank_engine.f90),
[circular](../src/descriptive_circular_engine.f90) and
[k-statistic](../src/descriptive_kstat_engine.f90) engines and their rank wrappers.
Readable shape documentation covers 273 procedures, including private sort
helpers and their index validity requirements. Native executable tokens in all
nine files are unchanged.

## Validation

Focused checks cover ranks 1-15, all rank methods, stable ordinal ordering,
layouts, axes, NaNs, empty inputs, bounds, units, normalization, all supported
k-statistic orders, output buffers and raw status canaries. Public installed
SciPy calls supply independent references. Circular means use wrapped errors;
standard-deviation checks distinguish the ill-conditioned near-zero regime
from ordinary values.

Native Fortran and C11/C++11 clients call all seven additions; earlier clients
call the previous 21 symbols. Original ranking, circular and k-statistic native
reference programs run with all assertions retained, alongside the relevant
earlier descriptive facade and NaN-policy tests. Only the focused dependency
closure and its six rank-wrapper modules are compiled. No full FPM build/test,
full `Scifort` shared-library construction or Linux/macOS run is included.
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

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 clients use `-Wall -Wextra -Werror`.

Local Windows results with Equation GNU Fortran/GCC/G++ 17.0.0
(20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3:

| Check | Result |
| --- | --- |
| Checked integration | 19 tests passed |
| Optimized integration | 19 tests passed |
| Generated pipeline | 1,199 artifacts consistent |
| Native executable-token comparison | All nine reviewed files unchanged |
| Native/C/C++ import tables | Twelve clients collectively import all 28 symbols |

The focused shared library contains fifteen sources. Source ASCII, Fortran
column lengths, Python syntax, JSON, local links and diff whitespace are checked.
The calculation examples were exercised through the focused Python facade;
complete `Scifort` construction requires the full shared library.
