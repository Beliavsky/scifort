# Contingency and meta-analysis interfaces

`api.contingency` exposes twelve Python methods through thirteen generated C
entry points. Both native `margins` overloads have C adapters. Confidence
intervals are independent calls, including the three native type-bound methods;
no Fortran object representation crosses the ABI.

See the [C header](../include/scifort_generated_contingency.h),
[manifest](../bindings/cabi_config/contingency.json),
[reviewed bridge shapes](contingency_shapes.md) and
[native implementation](../src/contingency_meta.f90).

| Python method | Options | Numerical result fields |
| --- | --- | --- |
| `binomtest` | null probability, alternative | statistic, pvalue |
| `binomtest_proportion_ci` | confidence level, exact/wilson/wilsoncc, alternative | low, high |
| `barnard_exact` | alternative, pooled, sampling control n | statistic, pvalue |
| `boschloo_exact` | alternative, sampling control n | statistic, pvalue |
| `odds_ratio` | conditional/sample | statistic |
| `odds_ratio_confidence_interval` | conditional/sample, confidence level, alternative | low, high |
| `relative_risk` | exposed/control cases and totals | relative_risk |
| `relative_risk_confidence_interval` | confidence level | low, high |
| `association` | cramer/tschuprow/pearson, correction, power-divergence lambda | statistic |
| `margins` | integer/real input, matrix axes | row_sums, column_sums |
| `combine_pvalues` | fisher/pearson/mudholkar_george/tippett/stouffer, weights | statistic, pvalue |
| `false_discovery_control` | bh/by | adjusted |

Except for margins, results also include an integer `native_status`: zero when
the primary statistic or estimate is available, one when undefined or invalid.
For intervals either NaN endpoint sets this flag; infinite endpoints are valid.
FDR flags a slice containing an undefined retained result. A completely omitted
slice has no retained results and succeeds. Check individual fields as needed:
one status flag cannot describe every aspect of a numerical result.

## Array and buffer contracts

Binomial and relative-risk parameters broadcast across ranks zero through
fifteen. Matrix batches accept ranks two through fifteen, with two selected
`axes` in row/column order. Exact tests and odds ratios require 2-by-2 tables.
Other coordinates form the batch; `keepdims=True` retains matrix axes as
singletons for summary results. Association accepts rectangular tables.

Margins preserve rank: `row_sums` has the column axis reduced to length one,
and `column_sums` has the row axis reduced to length one. These names follow
native row/column meaning; their order differs from SciPy's margins tuple.
Integer input selects integer margins by default; `integer=False` requests
binary64 margins, which also permit negative and nonfinite values.

P-value methods accept ranks one through fifteen, an integer, negative integer,
tuple, empty tuple or `None` for `axis`, and propagate/omit/raise NaN policies.
Tuple and empty-tuple axes are SciFort extensions. Reductions flatten selected
coordinates in Fortran order. Stouffer weights broadcast with p-values; a vector
aligns with a single reduced axis. Omission removes a p-value and its active
weight together. Other combination methods ignore weights entirely.
FDR omission restores NaNs at omitted positions. FDR `axis=None` returns a flat
array in original C order, matching SciPy; tuple axes preserve original shape.

Optional `out` mappings require the documented fields, exact shapes/dtypes,
writable Fortran-contiguous arrays and disjoint input/output storage. Results
are staged before publication. Raw C buffers must be valid, appropriately
aligned, column-major and disjoint, including the pointers for empty extents.
Raw status zero means transport success, one an invalid call, two a rejected
NaN and three a staged-result mismatch. Nonzero transport status leaves output
buffers unchanged. Numerical invalidity is reported in fields/native statuses.

Counts must fit C int and be integer-valued; invalid count domains produce NaN
batch results. Oversized otherwise valid problems are rejected before native
integer arithmetic. Table totals are bounded by half the native integer maximum;
unconditional grids also bound `(column_total_1+1)*(column_total_2+1)` by that
maximum. Integer margins preflight all row/column sums before publishing.
The unconditional sampling control is in `1..2**24`; this protects native grid
construction and is not a guarantee of practical runtime. Binomial trial counts
exclude the maximum C int to protect native loop and `n+1` arithmetic.

## Numerical behavior and limitations

Numerical calculations remain in Fortran. Barnard/Boschloo use the native
deterministic grid and refinement optimizer, which differs from SciPy's SHGO.
Increasing `n` cannot remove every optimizer or extreme-tail limitation.
Conditional odds-ratio interval searches retain the native finite log-odds
bracket, including at confidence level one.

Existing sample-odds-ratio edge cases remain visible: a zero estimate with the
greater alternative returns `[0, NaN]`, and an infinite estimate with the less
alternative returns `[NaN, infinity]`. These differ from SciPy's unbounded
intervals. Native Tippett combination can round extremely small probabilities
to zero through subtraction at one. Tests record these limitations explicitly.

This batch makes invalid probability/confidence-level checks explicit and
preserves NaNs for indeterminate Wilson endpoint formulas and opposing infinite
Stouffer scores. Fixed support bounds remain zero/one where defined. These
bounded corrections avoid presenting optimizer-dependent bounds or a zero
p-value for an undefined Stouffer statistic.

## Example and validation

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
test = api.contingency.binomtest([3, 7], 10, p=0.5)
ci = api.contingency.binomtest_proportion_ci([3, 7], 10, method="wilson")
combined = api.contingency.combine_pvalues([0.01, 0.2, 0.03])
assert test.status == ci.status == combined.status == 0
print(test.outputs["pvalue"], ci.outputs["low"], ci.outputs["high"])
```

Focused validation uses Equation GNU Fortran/GCC/G++ 17.0.0 (20261129
experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 on Windows.
Each checked/optimized profile runs fourteen tests, covering all thirteen
native/C paths, C11/C++11 clients, original native assertions plus new numerical
regressions, SciPy references, shapes/axes, missing values, invalid calls and
output canaries. Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`;
optimized flags are `-O3`. Both add `-std=f2018 -fimplicit-none
-Werror=implicit-interface`; C clients use `-Wall -Wextra -Werror`.

```bat
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_contingency_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_contingency_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check --timing
```

Only the contingency module's numerical behavior changes. Its dependents are
the new bridge and the stats umbrella; the focused fixture compiles the native
program with its umbrella import narrowed in a build copy, retaining every
assertion. Unrelated module suites are not rerun. Full `fpm test` remains required
before merging/releasing; Linux/macOS and construction of the full-library
`Scifort` object are outside this bounded check.
