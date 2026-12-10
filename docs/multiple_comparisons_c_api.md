# Multiple-comparison interfaces

`api.multiple_comparisons` exposes all four public procedures in
[`scifort_multiple_comparisons`](../src/multiple_comparisons.f90) and both
type-bound confidence-interval methods through six generated C entry points.
The [header](../include/scifort_generated_multiple_comparisons.h),
[manifest](../bindings/cabi_config/multiple_comparisons.json) and
[bridge shape contracts](multiple_comparisons_shapes.md) describe the transport.
Fortran result types and allocatable components stay inside Fortran.

| Python method | Options | Numerical fields besides native_status |
| --- | --- | --- |
| `alexandergovern(*samples)` | independent groups | statistic, pvalue |
| `tukey_hsd(*samples)` | equal_var=True/False | statistic, pvalue, df, stand_err |
| `dunnett(*samples, control=...)` | alternative, maxpts | statistic, pvalue, rho, mean_samples, n_samples, residual_df, n_control_used, pooled_std, mean_control |
| `poisson_means_test(k1,n1,k2,n2)` | null diff, alternative | statistic, pvalue |
| `tukey_hsd_confidence_interval(result)` | confidence_level | low, high |
| `dunnett_confidence_interval(result)` | confidence_level, maxpts | low, high |

`equal_var=True` selects Tukey/Tukey-Kramer; false selects Games-Howell.
Alternatives are `two-sided`, `less` and `greater`. Confidence levels must be
finite and strictly between zero and one. Dunnett `maxpts=None` selects the
native default, with positive C-int budgets accepted explicitly. Zero or negative
budgets are rejected at this interface; use `None` to request the default.

Tukey and Dunnett return a `MultipleComparisonResult` with `status`, `outputs`
and a `confidence_interval()` method. The result retains the Dunnett alternative
and its numerical summaries. Intervals use these summaries without rerunning
the original tests or retaining a native handle. The other methods and interval
calls return `ArrayResult`. The raw C interval functions accept the same saved
summary arrays and, for Dunnett, the alternative code explicitly.

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
groups = ([1.2, 2.1, 1.7, 2.4], [3.2, 2.8, 3.6, 3.1, 2.9, 3.7],
          [2.0, 1.8, 2.6, 2.5, 2.3])
result = api.multiple_comparisons.tukey_hsd(*groups, equal_var=False)
interval = result.confidence_interval(.90)
assert result.status == interval.status == 0
print(result.outputs["statistic"], interval.outputs["low"])

dunnett = api.multiple_comparisons.dunnett(
    groups[1], groups[2], control=groups[0], alternative="greater", maxpts=8000)
limits = dunnett.confidence_interval(.95, maxpts=8000)
```

## Arrays and result layouts

Independent sample arguments accept ranks one through fifteen and may have
different observation counts. `axis` may be an integer, negative integer,
tuple, empty tuple or `None`. Selected coordinates are flattened in Fortran
order; retained coordinates broadcast across groups and the Dunnett control.
Tuple and empty-tuple axes and batched multiple-comparison matrices are
SciFort extensions to the corresponding SciPy calls.

Let `k` be the number of treatment/group arguments and `batch` the retained
shape, including reduced singleton axes when `keepdims=True`:

| Field | Python shape |
| --- | --- |
| Alexander-Govern statistic/pvalue | batch |
| Tukey statistic/pvalue/df/stand_err and interval low/high | (k,k) + batch |
| Dunnett statistic/pvalue/mean_samples/n_samples and interval low/high | (k,) + batch |
| Dunnett rho | (k,k) + batch |
| Dunnett residual_df/n_control_used/pooled_std/mean_control | batch |
| native_status | batch |

Comparison axes precede batch axes. Tukey statistics are mean differences
`mean_i - mean_j`; Dunnett test statistics are standardized treatment-control
differences, while its intervals describe unstandardized mean differences.
Poisson arguments broadcast over ranks zero through fifteen; every output has
the resulting parameter-grid shape. Counts must be integer-valued C-int values.

The grouped C routines use concatenated observations and an explicit lengths
vector, shared across batches. NaN omission can change retained sample sizes
independently in each batch. Grouped calls require at least two groups for
Alexander-Govern/Tukey, or one treatment for Dunnett. Empty batches are allowed.
Empty or undersized samples yield the native undefined numerical results.

The group and matrix guards protect default-integer sums, loop counters,
integration defaults and element-count products. Poisson guards preflight the
count sum and native upper quantiles before real-to-integer conversion or
enumeration. They do not impose a new practical-runtime promise: the native
E-test enumerates a count rectangle and can be expensive for large counts.

## Missing values, buffers and numerical limits

Grouped calls support `nan_policy='propagate'`, `'omit'` or `'raise'`. Omission
acts independently within each group/control, retaining infinities for native
validation. Counts/exposures are parameters rather than missing observations;
the Poisson call returns native NaNs for invalid numerical parameter domains.

`status=0` means transport succeeded. `native_status=1` marks an undefined or
invalid statistic/p-value, or a NaN interval endpoint; valid infinite interval
endpoints are allowed. Status zero is not an integration-error bound or a
proof of convergence. Dunnett uses the native multivariate-t integrator's fixed
local seed; it has no caller RNG option. Its p-values and bisection intervals
are approximate and differ from SciPy's randomized calculation. Existing native
degenerate-variance, tail, finite-search and subtraction behavior is preserved.
In particular, neither the native numerical kernels nor their tolerances are
changed by this batch.

Saved interval metadata must be an unmodified valid native summary with
consistent shapes, sample sizes, degrees of freedom, covariance and scales.
Python checks the result kind, transport status, shapes and dtypes; it does not
prove that caller-edited numerical summaries remain statistically consistent.
Raw C callers have the same precondition.

Optional `out` mappings must contain every field with the documented shape,
binary64/C-int dtype, writable Fortran-contiguous storage, and no overlap with
inputs or other outputs. Results are staged and published only after transport
success. Raw arrays use valid non-NULL, aligned, disjoint column-major buffers,
including empty arrays. Raw status one rejects an invalid call, two rejects a
NaN under the reject policy, and three reports a missing/wrong-sized staged
native result. These errors preserve caller outputs.

## Focused validation

The integration fixture compiles only the dependency closure of the reviewed
interfaces, reusing unchanged cached objects. Checked flags are
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 clients use `-Wall -Wextra -Werror`.

Tests cover SciPy references, independent Games-Howell formulas, all saved result
fields, intervals, deterministic replay, ranks/axes, broadcasting, missing values,
invalid parameters, buffer aliases/canaries, empty batches and integer guards.
All six C calls are compared directly with native Fortran, including every
returned field. The original native program retains every assertion; only its
umbrella import is narrowed in a build copy. Native executable tokens and
retained notices are checked against the previous commit.

```bat
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_multiple_comparisons_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_multiple_comparisons_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --check --timing
```

Local validation uses Equation GNU Fortran/GCC/G++ 17.0.0 (20261129
experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 on Windows.
The empty-axis extension uses independent singleton-sample assertions because
SciPy 1.15.3 raises an IndexError for that axis selection. C smoke expectations
allow binary64 mean roundoff; direct native/C agreement is exact.
Full `fpm test` remains required before merge/release. Linux/macOS and the
full-library `Scifort` constructor are outside this focused local check.

Eleven distinct focused tests passed per profile across the main and targeted
runs. After the final guard review, six affected tests passed together in each
profile, covering the new batch-layout test, shape/size guards, grouped inputs,
buffers and every native/C/C++ path. An additional raw guard case checks a
Poisson upper quantile above the C-int range even though the observed count sum
fits. The selected library contains 101 sources; 1,239 pipeline artifacts are
checked. The full-tree inventory is refreshed separately and remains incomplete
because of its documented inspection limitations.

The final targeted commands, using each profile environment above, were:

```bat
python -m unittest discover -s bindings/python/tests -p test_multiple_comparisons_c_api.py -k test_raw -k test_native_and -k test_group_axes -k test_out -k test_dunnett_retained -k test_missing -v
python -m unittest discover -s bindings/python/tests -p test_multiple_comparisons_c_api.py -k test_raw -v
```
