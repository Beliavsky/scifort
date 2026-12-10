# Probability plots through C and Python

The named interfaces below are also available alongside
[custom PPF callbacks](probability_plot_callbacks_c_api.md) on `api.plots`.

Five named-distribution adapters expose the existing probability-plot algorithms
through caller-owned buffers and integer status returns. The generated Python
group is `api.plots`; see the [C header](../include/scifort_generated_probability_plot.h)
and [generated shape tables](probability_plot_bridge_shapes.md).
Native Fortran names, callbacks, algorithms and terminating error contracts are
unchanged. The bridge validates the named input paths before calling them.

| Python method | Inputs and outputs |
| --- | --- |
| `probplot(x, params, distribution=1, fit=1)` | Matching length-n theoretical `quantiles` and `ordered` data, plus `slope`, `intercept`, `r`. |
| `ppcc_max(x, bracket, distribution=6)` | A maximizing `shape`; bracket length is 0 (native default), 2 or 3. |
| `ppcc_plot(x, lower, upper, distribution=6, g=80)` | Shape `grid`, `correlations` and `n_used=g` on success. |
| `boxcox_normplot(x, lower, upper, g=80)` | Power `grid`, normality `correlations` and `n_used`. |
| `yeojohnson_normplot(x, lower, upper, g=80)` | Power `grid`, normality `correlations` and `n_used`. |

Each call returns `ArrayResult` with `status` and an `outputs` dictionary.
Required `params` and `bracket` are rank-one arrays, including `[]` when empty.
`fit` is an integer flag, 0 or 1. Array inputs are rank one; this interface
has no NumPy broadcasting or custom C/Python callback support. Native Fortran
callbacks remain available in the original module.

## Stable distribution IDs and parameter order

| ID | Native/SciPy name | Probability-plot params |
| ---: | --- | --- |
| 1 | norm | optional loc, scale |
| 2 | logistic | optional loc, scale |
| 3 | expon | optional loc, scale |
| 4 | laplace | optional loc, scale |
| 5 | cauchy | optional loc, scale |
| 6 | tukeylambda | shape, optional loc, scale |
| 7 | weibull_min | shape, optional loc, scale |
| 8 | t | df, optional loc, scale |
| 9 | loggamma | shape, optional loc, scale |
| 10 | gamma | shape, optional loc, scale |

IDs 1:5 accept zero through two parameters; IDs 6:10 require one through
three. Omitted loc/scale default to 0/1. These counts and IDs are checked even
for empty `probplot` data. Shape, loc and scale values retain the native
numerical domain/NaN contracts. PPCC grid/search calls require IDs 6:10 and
supply the varying shape internally with loc=0 and scale=1.

## Status and numerical behavior

- Status 0 means a valid call; numerical NaNs/infinities remain results.
- Status 1 means invalid extents or mismatched native output lengths.
- Status 2 means invalid options, parameter counts, bounds, brackets or data
  rejected to avoid an existing native input-termination path.

Outputs other than status are undefined on failure. In particular, a status
return is not a convergence or finite-result guarantee.

Probability plots preserve native order statistics, Filliben probabilities and
least-squares fits. Fitting disabled with 0 gives NaN coefficients/correlation;
empty input gives empty array outputs, NaN slope/intercept and r=0 even when
fit=0. Singleton, constant or nonfinite samples can give numerical NaNs on
status 0. Named distribution quantile accuracy remains the native contract.

PPCC maximum searches additionally require at least two finite nonconstant
observations. This is an intentional safe subset of the native routine, which
can produce uninterpretable search results for shorter or constant data.
Nonempty brackets must have two or three finite strictly increasing entries.
Two entries seed native bracket expansion; three fix the outer interval,
with the middle entry used only for the native ordering check. No SciPy-style
objective-value bracket condition is added. The native finite iteration and
search-accuracy limits remain unchanged. The empty bracket selects the native
[0,1] seed. The native and SciPy optimizers can return different nearby shapes;
reference tests compare the resulting correlation objective.

All nonempty grid evaluations require finite bounds with upper>lower. PPCC
validates these even for empty samples, returning its requested grid with zero
correlations. Box-Cox rejects nonempty samples containing values <=0. NaNs and
positive infinity retain their native numerical behavior, and can give NaN
correlations on status 0. Yeo-Johnson has no positivity restriction.

## Capacity and empty normality plots

Both grid buffers have capacity g>=0. On success use only the first `n_used`
entries, where 0<=n_used<=g. Nonempty samples use all g entries, including
g=0. Empty Box-Cox/Yeo-Johnson samples give n_used=0 before checking bounds,
matching the native zero-length result. Their capacity entries are filled with
NaN so the unused region is defined. The default Python capacity can therefore
remain 80 for empty calls; callers can also request g=0.

The bridge source documents all public and private array constraints, including
sample/parameter/bracket independence and equal output lengths. Its five public
procedures opt into the existing structured shape prototype; their dimensions,
minimum sizes and empty notes are checked against the configuration. The
private shared helper has plain FORD shape comments. The original
[native shape guide](probability_plot_shapes.md) remains applicable.

## Memory, C symbols and examples

Symbols are `scifort_probplot_f64`, `scifort_ppcc_max_f64`,
`scifort_ppcc_plot_f64`, `scifort_boxcox_normplot_f64` and
`scifort_yeojohnson_normplot_f64`. Lengths/IDs/flags use C int and numerical
buffers use binary64 doubles. Buffers are contiguous, caller-owned and must
not overlap. All array pointers must be valid and non-NULL, including zero extents;
explicit-shape wrappers do not check NULL pointers. Use distinct dummy
storage for empty C arrays, as required by the generated header. Invalid extents
are rejected before calling the native routines. Scalar output/status pointers
must always be valid.

Python converts strided, read-only and nonnative-endian inputs as needed.
Optional `out` dictionaries may supply writable contiguous binary64 arrays of
exactly the required shapes. Wrong rank/type/shape, output overlap and input/
output aliases are rejected by the existing runtime before C is called.

```python
plot = api.plots.probplot([1.0, 2.0, 4.0], [], distribution=1)
fit = plot.outputs["slope"], plot.outputs["intercept"]
tplot = api.plots.probplot([1.0, 2.0, 4.0], [5.0], distribution=8)
search = api.plots.ppcc_max([0.5, 1.0, 1.7, 2.8, 4.4], [])
curve = api.plots.boxcox_normplot([1.0, 2.0, 4.0], -1.0, 2.0, g=40)
if curve.status == 0:
    used = curve.outputs["n_used"]
    powers = curve.outputs["grid"][:used]
    correlations = curve.outputs["correlations"][:used]
```

The bridge and policies are original MIT SciFort code around existing native
implementations; [provenance](../CODE_PROVENANCE.md) and source notices remain
unchanged. No numerical implementation, coefficient or new dependency was
imported. Native/C equality, public installed SciPy references, failure-status,
layout and C11/C++17 checks validate these adapters.
