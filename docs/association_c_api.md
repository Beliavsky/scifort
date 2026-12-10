# Association, regression and ordered-trend interfaces

`api.association` exposes eleven native statistical methods through fourteen
generated C entry points. The [C header](../include/scifort_generated_association.h),
[consuming manifest](../bindings/cabi_config/association.json) and
[reviewed shapes](association_shapes.md) specify the transport contracts.
Numerical work stays in [the native module](../src/association_extended.f90).

| Python method | Options | Result fields besides `native_status` |
| --- | --- | --- |
| `kendalltau` | auto/exact/asymptotic, variants b/c, alternative | statistic, pvalue |
| `weightedtau` | importance convention/scores, built-in weigher, additive/multiplicative | statistic, pvalue (NaN) |
| `pointbiserialr` | paired observations | statistic, pvalue |
| `spearmanrho` | asymptotic/permutation/Monte Carlo, alternative | statistic, pvalue |
| `chatterjeexi` | general/continuous y, asymptotic/permutation | statistic, pvalue |
| `somersd` | paired ordinal observations or contingency tables, alternative | statistic, pvalue, correlation |
| `linregress` | alternative for zero-slope test | slope, intercept, rvalue, pvalue, stderr, intercept_stderr |
| `theilslopes` | confidence degree, separate/joint intercept | slope, intercept, low_slope, high_slope |
| `siegelslopes` | hierarchical/separate intercept | slope, intercept |
| `brunnermunzel` | independent samples, t/normal calibration, alternative | statistic, pvalue |
| `page_trend_test` | ranked input, predicted treatment order, auto/exact/asymptotic | statistic, pvalue, used_method |

Somers D returns the native statistical summaries and its `correlation` alias.
The native result's dynamically sized contingency table is not exposed by this
summary interface. Supplying a known table uses the separate raw table entry
point; its table remains caller-owned. Arbitrary weigher callbacks and public
C/Python callback trampolines are outside this batch.

## Examples

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
x = np.arange(7., dtype=float)
y = np.array([1., 2.2, 2.7, 10., 5.1, 6.2, 7.1])

linear = api.association.linregress(x, y)
robust = api.association.theilslopes(y, x, method="joint")
kendall = api.association.kendalltau(x, y, method="exact")
assert linear.status == robust.status == kendall.status == 0
print(linear.outputs["slope"], robust.outputs["slope"])

state = api.rng(1234)
rho = api.association.spearmanrho(x, y, method="permutation",
                                 state=state, n_resamples=199)
xi = api.association.chatterjeexi(x, y, method="permutation",
                                 state=state, n_resamples=199)
table = np.array([[3., 1., 0.], [2., 4., 1.], [0., 1., 3.]])
ordinal = api.association.somersd(table)
page = api.association.page_trend_test(np.array([[3., 1., 2.],
                                                [2., 3., 1.],
                                                [1., 2., 3.]]))
assert rho.status == xi.status == ordinal.status == page.status == 0
```

## Arrays, missing values and buffers

Sample-based methods accept real numeric arrays of ranks one through fifteen.
An integer, negative integer, tuple, empty tuple or `None` selects reduced
`axis` coordinates. Empty tuples are a SciFort extension. Retained coordinates
broadcast between samples; reduced coordinates flatten in Fortran order.
Paired methods require equal reduced lengths. Brunner-Munzel permits independent
reduced lengths. `keepdims=True` restores reduced axes as singleton dimensions.
Zero retained columns produce empty results, without invoking native statistics.

The robust-fit argument order is `y, x=None`, matching the native and SciPy
conventions. Omitted x uses `0,1,...` in the original flattened observation
order, before NaN omission. Generated C calls always receive explicit x and y.

For table inputs, `somersd(table, table_axes=(rows_axis, columns_axis))` packs
the two specified axes and retains the others as a batch. Page accepts
`axes=(subjects_axis, treatments_axis)`, default `(0,1)`. Matrix batches have
rank two through fifteen. `predicted_ranks` is a shared integer permutation
of `1..n_treatments`; its default is increasing treatment order. Page omission
removes any subject row containing a NaN treatment. Somers table counts are
not individual observations: NaNs remain undefined even with `nan_policy='omit'`;
no margins or categories are silently removed.

Ordinary `nan_policy` choices are `propagate`, `omit` and `raise`. Omission is
joint across paired samples and external importance scores; Brunner-Munzel
omits independently. Rejection checks all batch columns before random work.
Weighted tau additionally defaults to `nan_policy='native'`, preserving the
native ordering of NaN scores below ordinary scores. Explicit `propagate`,
`omit` and `raise` override that ordering policy.

Results are `ArrayResult(status, outputs)` values. Numerical arrays use
native-endian `float64`; `native_status` and Page's `used_method` use `intc`.
Summary fields all have the retained shape, including optional kept dimensions;
scalar summaries remain zero-dimensional NumPy arrays. `native_status=1` means
the primary statistic/slope is NaN; zero means the primary estimate is available.
It does not assert that every secondary field is finite or defined.

`out` must contain exactly the method's result-field dictionary. Its arrays
must have the correct shape/dtype, be writable and Fortran-contiguous,
and not overlap each other, observation/parameter arrays or serialized RNG state.
Publication is staged; successful calls return the same caller buffers.

## Weighted tau conventions

`rank=True` or `'average'` averages the two decreasing-lexicographic rank
conventions. `rank=None` or `'lexicographic'` uses decreasing `(x,y)` ordering;
`rank=False` or `'index'` uses zero-based observation indices.

An explicit numeric rank array supplies importance *scores*. The native API
converts them to zero-based **dense ranks**, with smaller scores more important.
This normalization is a SciFort extension/difference from SciPy's direct
importance-rank interpretation. For a SciPy comparison, first dense-rank the
scores and subtract one. A one-dimensional score vector aligns with a single
integer observation axis; otherwise supply the observation axes explicitly in
the score array's shape. Retained coordinates broadcast. Scalar scores apply
to all observations. Integer scores outside `[-2**53,2**53]` are rejected so
conversion to binary64 cannot collapse distinct large integer scores.

Built-in `weigher` names are `hyperbolic` (default `1/(r+1)`), `uniform` (one),
and `inverse_square` (`1/(r+1)**2`). `additive=True` adds a pair's weights;
false multiplies them. A p-value is not supplied by the native weighted-tau
algorithm and remains NaN, including valid statistics.

## Randomized inference

Spearman and Chatterjee have separate asymptotic and stateful raw entry points.
Permutation/Monte Carlo modes require a library-bound explicit state, including
when the requested budget permits exact enumeration. Asymptotic calls use no
state or resample budget; an optionally supplied Python state is checked for
library identity but is not decoded or advanced.

Native permutation inference enumerates re-pairings of one sample when
`n! <= n_resamples`; otherwise it shuffles using the explicit stream. Exact
enumeration consumes no draws. Spearman's `monte_carlo` mode always simulates
independent continuous-null rank permutations, even when observations contain
ties; it is not the same null law as permuting tied observed ranks. Randomized
p-values preserve the native plus-one correction and floating-point tie
tolerance. Chatterjee inference is upper-tailed; it has no alternative option.

Batch columns visit in Fortran order. Each native result and state advance
matches calling the corresponding native scalar routine in that order.
Trial state is committed after successful transport of all staged results.
Numerical NaNs follow native draw-consumption behavior; invalid call-level
options and NaN rejection leave state unchanged. Streams and callback selection
are invocation-local; there is no global mutable RNG or callback registry.

## Numerical and capacity limits

This batch changes no native numerical algorithms. Existing behavior remains
part of the contract:

- Kendall `method='exact'` with ties retains its computed statistic and NaN
  p-value. The C/Python summary does not raise SciPy's exact-with-ties exception.
  In very small exact tails, native factorial arithmetic can return zero before
  the binary64 probability underflows. The checked 171-observation, one-discordance
  case returns zero while SciPy 1.15.3 returns a representable positive tail.
- The new Kendall adapter caps the pre-omission sample capacity at 46,341 to
  protect the native exact recurrence's default-integer pair product. Theil-Sen
  caps it at 1,023 to protect `n*(n-1)*(2*n+5)`, even when omission would shrink
  the sample. Native line-fitting algorithms remain quadratic in time/storage
  where applicable; these guards do not guarantee inexpensive computations.
- Native constant-y linear regression preserves slope/intercept but returns
  NaN correlation, p-value and standard errors for more than two observations.
  Constant x, undersized samples and undefined rank statistics return native NaNs.
- Point-biserial input is treated numerically, without enforcing exactly two
  x categories. Native two-observation Spearman asymptotic p-values are one;
  SciPy 1.15.3's `spearmanr` returns NaN in that case.
- Chatterjee ties in x use stable input order. General-y and continuous-y
  normalizations/variances differ. Constant-y/degenerate cases retain native NaNs.
- Somers sample capacity is at most 46,340 to bound the possible category-table
  product. Supplied table entries must be finite, nonnegative integers for valid
  inference. Entries greater than `INT_MAX` are call errors, guarding native
  `floor` conversion; other invalid/undefined tables produce numerical NaNs.
- Brunner-Munzel requires at least two observations per independent sample.
  Its pre-omission `n_x*n_y` must fit a default integer. Degenerate pooled ranks
  retain native undefined-inference behavior.
- Page matrices require at least two subjects and three treatments for inference.
  Capacities must keep `m*n**2*(n+1)*(n**2-1)` within `INT_MAX`; the bridge checks
  this without overflowing. Native explicit exact inference supports at most
  ten treatments; larger exact requests retain the statistic/method and NaN
  p-value. Auto selection remains native. Pre-ranked inputs are range-checked
  natively, without additional verification of each row's rank permutation.
  Exact Page inference truncates fractional L toward zero, preserving native
  tied-rank behavior. `used_method` is 0 invalid, 1 exact or 2 asymptotic.

Other paired capacities are bounded by `INT_MAX/2` for native index arithmetic.
Python also checks packed dimensions and element counts fit C integers.
Native probability approximations, extreme scaling and default-integer
limitations are not repaired by transport adapters.

## C contract and validation

C arrays are explicit-shape, column-major and caller-owned. Paired observations
use `(n_obs,n_slices)`; independent samples have separate observation counts.
Matrices use `(n_rows,n_cols,n_slices)` or `(n_subjects,n_treatments,n_slices)`.
Every result field is a vector of length `n_slices`. Stateful calls use the
existing caller-owned `int64_t state[6]` codec. Shared enums/options are required
scalars. Every buffer must be valid for its declared extent and disjoint from
other inputs/outputs/state. Even empty calls require valid pointers; thin
explicit-shape adapters do not detect null pointers or insufficient C capacity.

| C option | Codes |
| --- | --- |
| alternative | 0 two-sided; 1 less; 2 greater |
| Kendall/Page method | 0 auto; 1 exact; 2 asymptotic |
| Theil method | 0 separate; 1 joint |
| Siegel method | 0 hierarchical; 1 separate |
| Stateful Spearman method | 1 permutation; 2 Monte Carlo |
| Kendall variant | 0 b; 1 c |
| Weighted importance | 0 average; 1 lexicographic; 2 index; 3 external scores |
| Weighted weigher | 0 hyperbolic; 1 uniform; 2 inverse-square |
| Brunner-Munzel distribution | 0 t; 1 normal |
| Boolean flags | 0 false; 1 true |
| NaN policy | 0 propagate; 1 omit; 2 reject; 3 native ordering for weighted tau only |

| Call status | Meaning |
| ---: | --- |
| 0 | Transport succeeded; inspect native estimates and `native_status` |
| 1 | Invalid dimensions, enum, scalar option or guarded capacity |
| 2 | Rejected NaN observations/counts/active importance scores |
| 3 | Unexpected staged native-result shape/allocation |
| 4 | Invalid serialized RNG state, stateful entry points only |

Call errors preserve every caller output and the live stream. Python raises
for status 2/4 and for invalid facade options/layouts; numerical NaNs remain
in returned results. Generated transport validates every staged array before
copying any caller output. The generator and runtime remain project-independent;
all numerical, enum, layout and callback-selection policies live in SciFort.

From CMD, with the compiler directory on PATH:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_association_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_association_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check --timing
```

The focused fixture reuses cached dependency objects and earlier fixture exports,
without inheriting or rerunning unrelated hypothesis/resampling test suites.
It compiles the new interfaces against those providers. Checked flags are
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are `-O3`.
Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`. C11/C++11
clients use `-Wall -Wextra -Werror`.

The checks cover SciPy references, exact enumeration, independent xi definitions,
RNG replay, ranks/axes, broadcasting, missing-data rules, buffer identity/error
canaries, all fourteen native/C paths, and the original native association
program with every assertion retained. Its umbrella import is narrowed only
in a build copy. Native implementation tokens and retained source notices are
checked against the committed source. Full `fpm test` remains a pre-merge/release
requirement; Linux/macOS and full-library `Scifort` construction are outside
this bounded local integration check.

Local validation on 2026-12-10 used Equation GNU Fortran/GCC/G++ 17.0.0
(20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
The selected library contains 86 sources, reusing cached unchanged objects.

| Check | Result |
| --- | --- |
| Checked numerical/integration tests | 14 distinct tests passed across the main and targeted runs |
| Optimized numerical/integration tests | 14 distinct tests passed across the main and targeted runs |
| Native/C/C++ agreement | All fourteen symbols and all returned fields passed in both profiles |
| Original native association program | Every original assertion retained and passed in both profiles |
| Generator pipeline | 1,231 artifacts consistent; no new shape-review warnings |
| Static compatibility | Native tokens/notices, old generated APIs and existing build-input hashes preserved |
| Syntax/content | Python syntax, ASCII source, Fortran line limits, local links and diff whitespace checked |
| Example calculations | Passed in both profiles with a focused owner; full-library constructor not exercised |

The first checked run needed two fixture corrections: a capacity-test input
that actually exceeds Page's integer guard, and a C local variable avoiding
the standard `stderr` macro. Only affected tests and newly added checks were
rerun; numerical implementation code was unchanged. Targeted commands were:

```bat
python -m unittest discover -s bindings/python/tests -p test_association_c_api.py -k test_association_buffers -k test_association_native -k test_association_raw -v
python -m unittest discover -s bindings/python/tests -p test_association_c_api.py -k test_association_random_batches -v
python -m unittest discover -s bindings/python/tests -p test_association_c_api.py -k test_association_matrix_ranks -v
```

Use the profile environment variable from the commands above. Later source
comment refinements were checked by token comparison and artifact regeneration;
documentation-only changes do not require numerical-suite reruns.
