# Binned-statistic C and Python interfaces

`api.binned` provides `binned_statistic`, `binned_statistic_2d` and
`binned_statistic_dd`. All numerical binning and statistics call the existing
native `scifort_binned_statistic` procedures. Six C adapters, their headers and
the low-level Python methods are generated from
[`binned_statistic.json`](../bindings/cabi_config/binned_statistic.json).
The project-owned bridge and facade handle native result components, capacities
and Python layouts; they contain no replacement binning algorithm.

```python
import numpy as np

# api is an initialized scifort.Scifort instance.
x = np.array([0., .1, .9, 1.])
values = np.array([1., 2., 3., 4.])
result = api.binned.binned_statistic(x, values, statistic='sum', bins=4)
assert np.array_equal(result.statistic, [3., 0., 0., 7.])
custom = api.binned.binned_statistic(
    x, values, statistic=lambda a: np.sum(a*a), bins=4)
assert np.array_equal(custom.statistic, [5., 0., 0., 25.])
```

## Statistics, geometry and layouts

- Built-ins are `mean`, population `std` (`ddof=0`), `median`, `count`, `sum`,
  `min` and `max`. Native name normalization accepts surrounding whitespace
  and case differences. Count ignores `values` and its `axis` entirely.
- One-dimensional coordinates and paired 2D coordinates are vectors. DD sample
  rows have shape `(observations, dimensions)`, with dimensions at least one.
  Automatic bins accept one shared positive integer or per-axis counts. Equal
  coordinate limits expand by the native half-unit rule.
- Explicit finite, strictly increasing edges need at least two entries. 2D
  supports mixed explicit/automatic axes. DD follows its native requirement
  that all axes use explicit edges or all use automatic bins. Explicit columns
  may have different lengths. Explicit edges override limits/counts on that axis.
- `range` uses one `(lower, upper)` pair per dimension; 1D also accepts a single
  pair. Limits must be finite and ordered on automatic axes. Fully explicit
  1D/2D grids ignore `range`; DD still checks a provided range's shape but ignores
  its limit values. Empty observations require explicit edges or ranges.
- Non-count `values` use observation `axis=-1` by default. Rank-one through
  rank-fifteen values are supported; other axes become a shared-coordinate batch.
  Result shape is `value_batch_shape + bin_shape`. This axis/batch interface is a
  **SciFort extension**. Empty observation axes and empty value batches are allowed.

`BinnedStatisticResult` has `status` and caller-owned `outputs`:

| Output | Shape | Meaning |
| --- | --- | --- |
| `statistic` | batch shape followed by bin shape | Native summaries in SciPy axis order |
| `bin_edges` | `(maximum_edges, dimensions)` | NaN-padded edge columns |
| `edge_counts` | `(dimensions,)` | Valid entries in each edge column |
| `statistic_shape` | `(dimensions,)` | Interior bin counts |
| `binnumber` | `(observations,)` | Native flat bin numbers including outliers |
| `binnumber_expanded` | `(dimensions, observations)` | Per-axis bin numbers |
| `native_status` | batch shape | Native statuses; empty-bin NaNs are valid results |

The `statistic`, `bin_edges`, `x_edge`, `y_edge` and `binnumber` properties
offer convenient access. The `bin_edges` property trims padding and returns a
vector for 1D or a tuple of vectors otherwise. `expand_binnumbers=True` on 2D/DD
selects the expanded `binnumber` property; `outputs['binnumber']` remains flat.
Arrays are independent of native allocations and remain valid after later calls.

## Callbacks and output buffers

A callable statistic receives an independent, read-only `float64` vector for
each interior bin, including every empty bin. It must return one real scalar;
NaN/infinity are preserved as numerical values. Callbacks must obey the native
pure-statistic contract. Reentry and concurrent calls use local callback state.
The native public binning procedures and active statistic helper now declare
recursion explicitly; numerical statements and signatures are unchanged.

Callback lifetime, owned vector copies and exception handling come from the
reusable generator. Python exceptions are caught before returning through Fortran;
later callback invocations return NaN without invoking user code. The original
exception is raised once the native call returns. No library output is published
to supplied `out` buffers on failure. Side effects of user Python code cannot be
rolled back. With zero value series, only geometry is evaluated and no callback
is invoked.

`out` must map **all seven output names** above to exact-shape, native-endian
`float64`/`intc` NumPy arrays. They must be aligned, writable, Fortran-contiguous,
and disjoint from original active inputs and each other. All buffers are validated
before numerical/callback execution; values are staged and copied only after
success. Returned buffers retain their identity. Invalid call geometry/capacities
raise `ValueError`; dtype/option type errors raise `TypeError` where appropriate.

## C contract

[`scifort_generated_binned_statistic.h`](../include/scifort_generated_binned_statistic.h)
and the aggregate generated header declare these stable symbols:

| Family | Built-in statistic | Custom statistic |
| --- | --- | --- |
| 1D | `scifort_binned_statistic_1d_f64` | `scifort_binned_statistic_1d_callback_f64` |
| 2D | `scifort_binned_statistic_2d_f64` | `scifort_binned_statistic_2d_callback_f64` |
| DD | `scifort_binned_statistic_dd_f64` | `scifort_binned_statistic_dd_callback_f64` |

The leading by-value extents are, in order, `n_obs`, `n_dim`, `n_values`,
`n_series`, `n_bounds`, `n_input_edges`, `n_core`, `n_output_edges`. All arrays
are contiguous column-major storage. `sample` is `(n_obs,n_dim)`, `values` is
`(n_values,n_series)`, `ranges` is `(2,n_dim)`, and `input_edges` is a padded
`(n_input_edges,n_dim)` matrix. Bin counts, input edge counts and explicit-edge
flags have length `n_dim`. Flags are exactly zero or one. `has_range` selects
automatic limits or the supplied range columns. Native family dimensions must
be 1 for 1D and 2 for 2D; DD accepts any positive dimension count fitting the grid.

For automatic axes, effective edge counts are `bins+1`; explicit axes use
`input_counts` in `[2,n_input_edges]`. Inactive input edge counts/storage are
ignored. DD requires positive `bins` entries even for explicit axes, matching
native validation; 1D/2D ignore automatic counts on explicit axes. Supply the
**exact** interior product as both `n_core` and `requested_core`, and the exact
maximum effective edge count as both `n_output_edges` and `requested_edges`.
Both the interior product and the product of outlier-grid extents (`bins+2` on
each effective axis) must fit a default/C integer. Observation and series extents
must be below its maximum, leaving room for loop termination. Checks precede
native/result allocation, default-integer multiplication and callback execution.

Statistic codes are 1 mean, 2 std, 3 median, 4 count, 5 sum, 6 min and 7 max.
Except count, `n_values` must equal `n_obs`. Count permits ignored values of any
declared nonnegative row extent. Zero observation/value-series extents are valid
when geometry is defined. All buffers, including empty ones, must have valid
non-null addresses and adequate storage; the ABI cannot infer pointer capacity.
Inputs and outputs must not overlap. Library allocations stay inside Fortran.

Callback variants replace the statistic code with
`double (*callback)(int count, const double *values, void *context)` followed by
its context pointer. The function pointer is required/non-null; context may be
null. Borrowed callback values are read-only and valid for the callback only;
`count` may be zero. Neither callback nor context is retained. Do not unwind
C++/other-language exceptions through Fortran, or mutate borrowed/context/external
state in a pure statistic. See the [generator callback policy](../tools/cabi_generator/README.md#synchronous-vector-callbacks).

Call status 0 is success, 1 is invalid call/native failure, and 3 denotes a
staged-result allocation/shape mismatch. All seven caller output buffers remain
unchanged on call errors. Native NaN statistics do not imply failure. Raw Python
calls are available as `api.binned_statistics_slices.binned_1d`, `binned_2d`,
`binned_dd`, and the corresponding `_callback` methods. Their statistic matrix is
`(n_core,n_series)` with C-order interior indices; the facade reshapes it.

## Native compatibility details and validation

Native right-edge inclusion uses `32*epsilon*max(1,abs(last_edge))` for small
overshoots, rather than SciPy's decimal-rounding rule. Explicit/ranged NaN or
positive-infinite coordinates map to upper outliers; negative infinity maps
below the grid. Automatic limit inference rejects nonfinite coordinates.
Native `min` omits NaN values within bins; `max` propagates them. Native callbacks
evaluate empty bins directly; they do not implement SciPy's empty-bin exception
fallback. The facade preserves these differences. Automatic edge construction
and built-in accumulation retain native binary64 arithmetic; these adapters add
no new extreme-scale accuracy guarantee.

Focused validation covers the five-source dependency closure, all six symbols
and every result field against direct native calls, all original native reference
assertions, SciPy 1.15.3 numerical references, ranks/axes, empty batches, outliers,
mixed edges, capacity/overflow guards, C context pointers, C11/C++11 headers,
callback retention/errors/reentry/concurrency and caller-buffer canaries.
GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental) on Windows were used. Checked
Fortran flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`; both include `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 clients use `-Wall -Wextra -Werror`. CMD reproduction:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_BINNED_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_binned_statistic_c_api.py -v
set SCIFORT_BINNED_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_binned_statistic_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The documented examples also pass against each focused library using a small
owner for the generated group and facade. Constructing `Scifort` against a
complete all-module shared library is outside this bounded check.

No full `fpm test` run was performed for this bounded integration. Unchanged
modules' tests are outside its five-source closure. A final full-suite run remains
required before release/merge under the repository rules.
