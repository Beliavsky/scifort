# Hypothesis-test C and Python interfaces

`api.hypothesis` exposes thirteen existing native hypothesis tests. This page
describes the first seven; the six additional rank/categorical methods are in
the [extended interface contract](hypothesis_extended_c_api.md). The validation
results below record the initial seven-method batch. The bridge
unpacks native derived-type results into named, caller-owned binary64 arrays;
no derived-type layout crosses the C boundary. Numerical formulas, native
public names and existing C symbols are unchanged. Generator implementation
and runtime code are unchanged; policies belong to SciFort's integration layer.

| Method | Inputs and options | Outputs |
| --- | --- | --- |
| `ttest_1samp` | Observations and required `popmean` | `statistic`, `pvalue`, `df` |
| `ttest_ind` | Two independent samples, `equal_var=True` | `statistic`, `pvalue`, `df` |
| `ttest_ind_from_stats` | `mean1, std1, nobs1, mean2, std2, nobs2`, `equal_var=True` | `statistic`, `pvalue`, `df` |
| `ttest_rel` | Two paired samples | `statistic`, `pvalue`, `df` |
| `pearsonr` | Two paired samples; exact beta null law | `statistic`, `pvalue` |
| `spearmanr` | Two paired samples; rank-transform t approximation | `statistic`, `pvalue` |
| `mannwhitneyu` | Independent samples; `use_continuity=True`, `method="asymptotic"` | `statistic`, `pvalue` |

Every method accepts uniform `alternative="two-sided"`, `"less"` or `"greater"`
and returns `ArrayResult(status, outputs)`. The U statistic refers to the first
sample. Exact, automatic and resampling methods are unavailable. In particular,
Mann-Whitney defaults to **asymptotic**, whereas SciPy defaults to automatic
selection. Unsupported methods raise `ValueError` instead of silently selecting
a different algorithm. Correlation confidence intervals and result-object
methods are not exposed.

## Observation axes and packing

Sample-based methods accept real arrays of ranks one through fifteen, with
`axis=0`, `nan_policy="propagate"` and `keepdims=False` by default. An integer
selects one NumPy axis, negative integers count from the last axis, tuples select
unique axes, and `None` selects all axes. Missing leading dimensions are padded
with ones before axes are interpreted for two inputs. Retained dimensions
broadcast; reduced observation dimensions are never broadcast between paired
samples. Paired tests and correlations require matching extents on every
reduced axis. Independent samples can have different reduced extents.

Reduced axes form observation columns; one C call evaluates the complete batch.
Outputs have the broadcast retained shape, or singleton reduced extents with
`keepdims=True`. Whole reductions without kept dimensions return scalar-shaped
arrays. Empty retained dimensions produce empty results. Empty observation
columns are valid calls yielding native numerical NaNs. `popmean` broadcasts
over the retained shape; an input-rank array with singleton reduced extents is
also accepted. It is not an observation array and is not filtered by NaN policy.

**SciFort extensions:** tuple/empty-tuple axes, kept dimensions where absent
from SciPy, and Pearson NaN omission/rejection. Spearman computes one pairwise
coefficient per slice; it does not produce SciPy's multi-variable correlation
matrix. An empty axis tuple tests single-observation slices and retains the
input shape, subject to the method's native minimum sample size.

```python
import numpy as np

# api = Scifort(library_path)
x = np.array([1., 2., 2., 4., 8., 16.])
y = np.array([3., -1., 5., 4., 9., 12.])
r = api.hypothesis.ttest_1samp(x, 3.)
assert r.status == 0
np.testing.assert_allclose(r.outputs["statistic"], 1.0708823421952984)
assert r.outputs["df"] == 5
batch = api.hypothesis.ttest_ind(np.column_stack((x, x+1)), y[:, None], equal_var=False)
assert batch.outputs["statistic"].shape == (2,)
u = api.hypothesis.mannwhitneyu(x, y, method="asymptotic")
assert 0 <= u.outputs["pvalue"] <= 1
```

## Missing values, numerical limits and compatibility

NaN propagation and numerical validity use the native routines. Omission removes
NaNs independently for independent samples and removes pairs for paired tests
and correlations. Infinities remain present: rank-based methods can rank them,
while arithmetic tests and Pearson generally return numerical NaNs for nonfinite
observations. Rejection scans original observation columns before any native
call or caller-output update. Python raises `ValueError`; C returns status 2.
Summary-statistics tests have no NaN-policy option.

Existing native behavior is preserved, including these differences from some
SciPy methods or versions:

- One-sample, independent and paired t-tests require at least two observations
  per sample after omission. Invalid samples produce NaN fields.
- Pearson requires two paired observations. Its two-observation p-value is one
  for every alternative. Spearman requires three observations; shorter samples
  produce NaN for both the coefficient and p-value.
- Constant correlations produce numerical NaNs. Constant, unequal-mean t samples
  can produce infinite statistics with zero p-values. Constant Welch samples use
  `min(n1,n2)-1` degrees of freedom, which can differ from SciPy's fallback.
- When every pooled Mann-Whitney observation ties, the U statistic remains valid
  but its p-value is NaN because the native asymptotic variance is zero.
- Summary-statistics inputs require integer observation counts, with no silent
  float truncation. Native counts below one produce numerical NaNs. Negative
  finite standard deviations are squared, preserving native/SciPy behavior;
  overflowed squared standard deviations produce NaNs. Single-observation Welch
  summary cases retain their existing native degrees-of-freedom conventions.

All inputs and packed element counts must fit a default Fortran/C integer.
Combined independent sample lengths must be strictly smaller than its maximum;
positive summary-count sums must not exceed that maximum. Spearman additionally
requires twice the per-sample observation count to fit; Mann-Whitney requires
twice the combined count to fit because the native average-rank calculation
adds two integer indices. Call-level option,
shape and count-overflow errors preserve all caller outputs. Numerical NaNs and
infinite statistics from a valid call retain status zero.

`ttest_ind_from_stats` jointly broadcasts all six scalar/array inputs, with
output rank zero through fifteen. Counts use native-endian NumPy `intc` in the
raw interface; the facade checks integer ranges before converting wider integer
inputs. Real inputs use binary64. The alternative and equal-variance options
are uniform across a batch.

## Output buffers and C ABI

Supply `out={"statistic": ..., "pvalue": ..., "df": ...}` for t-tests and
omit `df` for correlations/U. Every requested field must be present with exact
shape, native-endian `float64` dtype, writable Fortran-contiguous storage and
no overlap with any original input or another output. Successful calls preserve
buffer identities. Native results are staged; all shapes are validated before
any caller output is published.

[The generated C header](../include/scifort_generated_hypothesis.h) declares
seven `scifort_*_slices_f64` symbols. Use contiguous column-major observation
arrays `(n_obs,n_slices)` for paired/one-sample calls, or `(n_x,n_slices)` and
`(n_y,n_slices)` for independent calls. Summary-statistics inputs and all
outputs have extent `n_slices`. C real arrays use `double`; summary counts use
`int`. Scalar dimension and option codes are passed by value. All buffers must
be valid and non-null even for zero extents; explicit-shape adapters do not
check null pointers or actual memory capacities. Arrays must not overlap.

| Code | Meaning |
| --- | --- |
| `alternative_code` | 0 two-sided, 1 less, 2 greater |
| `nan_policy` | 0 propagate, 1 omit, 2 reject |
| `equal_var` | 0 Welch, 1 pooled variance |
| `use_continuity` | 0 disabled, 1 enabled |
| `status` | 0 success, 1 invalid call, 2 rejected NaN, 3 staged result shape mismatch |

`api.hypothesis_slices` exposes raw rank-two column methods. It has no NumPy
axis or broadcasting policy. [Reviewed shape contracts](hypothesis_shapes.md)
document the seven bridges. Native sample procedures also document independent
and paired length relationships directly on their assumed-shape declarations.

## Focused validation

From CMD:

```bat
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_hypothesis_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_hypothesis_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags: `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized: `-O3`.
Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`. C11/C++11
clients use `-Wall -Wextra -Werror`. The dependency closure contains 55 sources
because the native module imports the descriptive aggregation module; imports
and numerical statements are unchanged.

Focused tests cover independent SciPy references, ranks 1..15, axes, alternatives,
NaN policies, shapes, broadcasting, layouts, integer conversion, caller-buffer
identity and error canaries. Native/C comparisons exercise all seven symbols
and alternatives; the original native hypothesis regression keeps all its
assertions. Unchanged numerical modules do not need their suites rerun for these
adapter additions and native documentation edits. Full `fpm test` remains
required before release or merge. All-group library construction, Linux and
macOS are outside this focused validation.

Local results on Windows, 2026-12-09, with Equation GNU Fortran/GCC/G++
17.0.0 (20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3:

| Check | Result |
| --- | --- |
| Final checked integration | 10 tests passed; all runtime and integer-overflow checks retained |
| Optimized integration | 10 tests passed; final test module also passed against the built `-O3` library |
| Native/C/C++ callers and original native hypothesis regression | Passed in both profiles |
| Generated pipeline consistency | 1,207 artifacts checked |
| Documentation Python examples | Passed |
| Native source comparison | Both reviewed files retain identical executable tokens |
| Existing generated Python classes/functions | Unchanged; the API constructor adds the new group |

The optimized bridge compiled after the count guards were added. Its final
zero-column boundary checks and updated edge cases were rerun against that
library using the local `build/hypothesis-work/verify_optimized.py` harness;
the full checked library was rebuilt from the final source state. This reused
the optimized dependencies without changing assertions or compiler flags.
The commands above reproduce the complete current tests from a fresh checkout.
