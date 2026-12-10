# Rank and categorical hypothesis-test interfaces

Six additional methods extend `api.hypothesis` to thirteen tests. They call
the existing `scifort_hypothesis_extended` routines; numerical statements and
native imports are unchanged. The generator implementation/runtime is unchanged.
The new consuming manifest shares the existing `api.hypothesis_slices` raw group.

| Method | Default options | Outputs |
| --- | --- | --- |
| `ranksums` | `alternative="two-sided"` | `statistic`, `pvalue` |
| `wilcoxon` | `y=None`, `zero_method="wilcox"`, `correction=False`, `alternative="two-sided"`, `method="auto"` | `statistic`, `pvalue`, `zstatistic` |
| `chisquare` | `f_exp=None`, `ddof=0` | `statistic`, `pvalue` |
| `power_divergence` | `f_exp=None`, `ddof=0`, `lambda_=None` (Pearson) | `statistic`, `pvalue` |
| `fisher_exact` | `alternative="two-sided"` | `statistic` (sample odds ratio), `pvalue` |
| `chi2_contingency` | `correction=True`, `lambda_=None` (Pearson) | `statistic`, `pvalue`, `dof`, `expected_freq` |

Results are `ArrayResult(status, outputs)` objects. Float outputs use binary64;
contingency `dof` uses native-endian NumPy `intc`. Ordinary numerical invalidity
retains native NaNs with status zero. Call-level errors preserve caller buffers.

## Rank and frequency arrays

The first four methods accept real numeric arrays of ranks one through fifteen,
`axis=0`, `nan_policy="propagate"` and `keepdims=False`. Integer, negative,
tuple, empty-tuple and `None` axes follow the
[hypothesis axis contract](hypothesis_c_api.md). Reduced coordinates form
observation/category columns; one C call evaluates a whole batch. Retained
coordinates broadcast. Rank-sum sample lengths are independent. Paired
Wilcoxon inputs require equal extents on every reduced axis. With `y=None`,
`x` already contains differences. Supplied frequency arrays jointly broadcast
before category axes are packed.

Omission removes NaNs independently for rank sums, pairwise for paired signed
ranks, and pairwise from observed/active expected frequencies. With no supplied
expectations, remaining observations determine the uniform expected frequency.
Omission does not rescale a supplied expectation to restore matching totals.
Rejection scans active inputs before native computation and raises `ValueError`
in Python or returns C status 2. Inactive dummy `y`/`f_exp` buffers are ignored.
Infinities remain present; native numerical behavior is retained. A NaN created
by subtracting paired infinities is a numerical result, not an omitted input.

`ddof` is a signed C integer. Every retained column must have a representable
native `n_categories-1-ddof`, including after omission. An overflow returns C
status 1 and raises Python `ValueError`, preserving all outputs even if an
earlier column was computed. Nonpositive degrees of freedom otherwise retain
native numerical NaN p-values.

`power_divergence` and `chi2_contingency` accept finite numeric lambda values
or `"pearson"`, `"log-likelihood"`, `"freeman-tukey"`, `"mod-log-likelihood"`,
`"neyman"`, and `"cressie-read"`. These map to the native alias definitions.
Unknown aliases and nonfinite lambda values are call-level errors.

**SciFort extensions:** tuple/empty-tuple axes and explicit omission/rejection
where absent from a SciPy method/version. Whole reductions without kept
dimensions return scalar-shaped arrays. Empty retained dimensions produce
empty outputs; empty observations/categories retain native numerical NaNs.

## Signed-rank methods and native limits

`zero_method` accepts `"wilcox"`, `"pratt"`, or `"zsplit"`. The bridge forwards
all alternatives and the continuity-correction flag. `zstatistic` is always
present and is NaN unless the native selected method is asymptotic; for a
two-sided asymptotic test it is nonpositive.

| Method | Native selection/behavior |
| --- | --- |
| `auto` | More than 50 observations: asymptotic. Otherwise no ties/zeros: exact. Ties/zeros and at most 13 observations: exhaustive permutation. Remaining cases: asymptotic. |
| `exact` | Native dynamic-programming rank-sum law, preserving its treatment of zeros/ties. |
| `asymptotic` | Tie/zero-adjusted normal approximation, with optional correction. |
| `permutation` | Deterministic enumeration of every sign combination for at most 22 retained observations; larger samples yield native NaN p-values. No hidden RNG. |

The string `method="permutation"` is a **SciFort extension**; it is not SciPy's
randomized `PermutationMethod` object. Native auto selection and exact handling
with zeros/ties can differ from installed SciPy versions. Comparisons against
SciPy 1.15.3 use its `method="approx"` spelling for asymptotic references.
The native all-zero `wilcox`/`pratt` asymptotic case has NaN p/z values;
`zsplit` retains its own native behavior.

The adapters guard existing default-integer intermediates:

- Rank sums require `nx+ny <= huge(C int)/2` and, for positive lengths,
  `nx*ny*(nx+ny+1) <= huge(C int)`. The variance bound is checked by division
  before multiplication. Limits apply to packed input extents before omission.
- Wilcoxon accepts at most 1,023 packed observations per slice. With 32-bit
  default integers, `1023*1024*2047` fits but the corresponding product at
  1,024 overflows. This also protects native cubic tie and zero corrections.
  The bound applies before omission and to every method, including exact.

These guards return C status 1 / Python `ValueError`. They preserve numerical
code while documenting the current usable range. `ranksums` uses the native
normal approximation without a tie correction, unlike Mann-Whitney U.

## Table batches

Table methods accept ranks two through fifteen, with the last two dimensions
representing rows and columns. Leading dimensions are independent table-batch
coordinates. A single table produces scalar-shaped statistic/p-value/dof
outputs. `expected_freq` always has the original table shape and axis order.
The facade packs batch coordinates in Python C order and restores them after
the native call. C transport remains column-major.

Fisher tables require integer inputs with trailing shape `(2,2)`, checked before
conversion to `intc`; floats and Boolean counts are rejected. Each nonnegative
table must have total at most `huge(C int)/2`, guarding native marginal-sum
arithmetic. Negative counts retain the native NaN statistic/p-value behavior,
which differs from SciPy's validation exception. Zero margins return a NaN odds
ratio and p-value one. Two-sided p-values enumerate native hypergeometric
support; large support widths can take substantial time.

Contingency tables are two-dimensional, with positive row/column extents.
The per-table and packed element counts must fit a default/C integer. Yates
correction applies only when native `dof=1`. Invalid numerical tables, including
negative frequencies or zero expected cells, return native NaNs rather than
SciPy validation exceptions. Zero degrees of freedom retain native statistic
zero and p-value one. General multiway tables, resampling-based contingency
methods, and generalized Fisher tests are not exposed.

```python
import numpy as np

# api = Scifort(library_path)
r = api.hypothesis.ranksums([1., 3., 5., 7., 9.], [2., 4., 6., 8., 10.])
np.testing.assert_allclose(r.outputs["statistic"], -0.5222329678670935)
w = api.hypothesis.wilcoxon([1., 2., -3., 4.], method="exact")
assert w.status == 0 and np.isnan(w.outputs["zstatistic"])
tables = np.array([[[6, 2], [1, 4]], [[12, 5], [3, 9]]])
f = api.hypothesis.fisher_exact(tables)
assert f.outputs["statistic"].shape == (2,)
c = api.hypothesis.chi2_contingency(tables)
assert c.outputs["dof"].dtype == np.dtype(np.intc)
assert c.outputs["expected_freq"].shape == tables.shape
```

## C layouts and caller-owned buffers

[The generated header](../include/scifort_generated_hypothesis_extended.h)
declares six additional stable symbols. Rank/frequency arrays are
`(n_observations,n_slices)` or `(n_categories,n_slices)`. Independent rank sums
have separate `n_x`/`n_y`. Tables and expected results are
`(n_rows,n_cols,n_tables)`. Scalar result arrays have extent `n_slices` or
`n_tables`. Integer table/dof arrays use C `int`; real arrays use C `double`.

All raw options are required, with `alternative_code` 0 two-sided / 1 less /
2 greater; NaN policy 0 propagate / 1 omit / 2 reject; Boolean flags 0 or 1;
Wilcoxon zero code 0 wilcox / 1 pratt / 2 zsplit; method code 0 auto / 1 exact /
2 asymptotic / 3 permutation. `has_y=0` and `has_exp=0` still require valid
dummy buffers with the declared shapes.

Arrays must be contiguous column-major, nonoverlapping, valid and non-null,
including empty arrays. Adapters do not validate pointer nullness or actual
capacity. Status 0 means success, 1 invalid call/overflow, 2 rejected NaNs,
and 3 staged result shape failure. Every native allocation remains in Fortran;
all result shapes are validated before publishing any caller buffer.

Python `out` must contain all named fields, with exact shapes, writable
Fortran-contiguous buffers and native-endian `float64` (or `intc` for `dof`).
Outputs must be disjoint from original inputs and each other. Successful calls
preserve buffer identities; errors preserve every supplied buffer. Table
facades stage and restore all result layouts before copying to caller buffers.

[Reviewed bridge shapes](hypothesis_extended_shapes.md) cover all six methods.
Readable native shape documentation covers nine public/private procedures,
including optional expectations, paired samples and permutation-helper limits.

## Focused checks

From CMD:

```bat
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_hypothesis_extended_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_hypothesis_extended_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags
are `-O3`. Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 callers use `-Wall -Wextra -Werror`. The new isolated test harness
caches individual compiled objects and dependency fingerprints; production
build scripts are unchanged. It exercises earlier seven-method hypothesis
checks, the six additions, independent SciPy and sign-enumeration references,
ranks/layouts, broadcasting, integer boundaries and output/error canaries.
Both original native hypothesis reference programs retain all assertions.

Full `fpm test` remains required before release or merge. All-group library
construction, Linux and macOS are outside this focused validation.

Local Windows validation on 2026-12-09 used Equation GNU Fortran/GCC/G++
17.0.0 (20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
Each focused library has 62 sources, including the native descriptive providers.

| Check | Result |
| --- | --- |
| Final checked integration | 19 tests passed; bounds/runtime/integer-overflow checks retained |
| Final optimized integration | 19 tests passed at `-O3` |
| Native/C/C++ callers | Passed in both profiles; all 13 hypothesis symbols exercised |
| Original native hypothesis and extended-hypothesis regressions | Passed with all assertions |
| Generated pipeline | 1,211 artifacts consistent |
| Documentation Python examples | Passed |
| Native numerical source comparison | Executable tokens/imports unchanged |
| Existing generated API/classes and seven raw methods | Preserved; six methods added to the existing group |

The final checked/optimized reruns took 12.053/11.114 seconds respectively,
including reference tests and client compilation, while reusing cached numerical
objects. These are integration-test wall times, not algorithm speed benchmarks.
