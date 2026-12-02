# Power-transform fitting and likelihood interfaces

The `api.power_transform` group retains eleven vector/matrix calls using caller-owned
arrays, integer options and integer status returns. They forward the existing
native Box-Cox/Yeo-Johnson engine; its algorithms and public Fortran API remain
unchanged. Two additional flat-buffer calls and a shaped NumPy facade expose
[rank-1 through rank-15 reductions](power_transform_nd_c_api.md).
See the [C header](../include/scifort_generated_power_transform.h),
[generated bridge shape tables](power_transform_bridge_shapes.md) and
[native shape review](power_transform_shapes.md).

| Python method | Result fields |
| --- | --- |
| `boxcox_fit(x)` | matching transformed `y` and maximum-likelihood `lmbda` |
| `yeojohnson_fit(x)` | matching transformed `y` and maximum-likelihood `lmbda` |
| `boxcox_llf(x,lmbda,nan_policy=0)` | scalar `value` |
| `yeojohnson_llf(x,lmbda,nan_policy=0)` | scalar `value` |
| `boxcox_llf_columns(data,lmbda,nan_policy=0)` | one entry of `values` per matrix column |
| `yeojohnson_llf_columns(data,lmbda,nan_policy=0)` | one entry of `values` per matrix column |
| `boxcox_llf_grid(x,powers,nan_policy=0)` | one entry of `values` per candidate power |
| `yeojohnson_llf_grid(x,powers,nan_policy=0)` | one entry of `values` per candidate power |
| `boxcox_normmax(x,bracket,method=0)` | optimized `lmbda` |
| `yeojohnson_normmax(x,bracket)` | maximum-likelihood `lmbda` |
| `boxcox_normmax_all(x,bracket)` | paired `pearson` and `mle` powers |

Calls return `ArrayResult` with `status` and an `outputs` dictionary. The existing
pointwise transformations also remain available in `api.special`; the fitted
transform calls above choose a power before evaluating the sample.

## Shapes and reduction conventions

Samples x have shape (n), n>=0. Fitted outputs y have exactly the same shape.
Column reductions take data of shape (n,k), n>=0, k>=0, and return shape-(k)
values. Each column is an independent sample reduced over its first axis;
this corresponds to Python/SciPy axis 0. In C the matrix is column-major.
A zero-row matrix gives k NaNs; a zero-column matrix gives an empty output.

A power grid has k>=0 independent powers and matching shape-(k) results for
one shared sample. These methods do not perform NumPy broadcasting. Vector
likelihoods, column reductions and power grids agree with repeated native
scalar-slice likelihoods. NaN omission is per sample/column. Higher-rank, arbitrary-axis, keepdims and all-elements reductions are now
exposed through the [multidimensional methods](power_transform_nd_c_api.md).

All 24 bridge array declarations, including private validation helpers, have
shape comments and dimension definitions. Eleven public procedures opt into
the existing structured shape prototype, checked against the manifest and
rendered in the generated tables. Native rank/engine documentation is retained;
no native procedure was modified to add these interfaces.

## Status and NaN policies

- Status 0 means a valid call. Native numerical NaNs and infinities are results.
- Status 1 means invalid extents or mismatched native output lengths.
- Status 2 means invalid option, search seed, fitting sample or rejected NaN.

Outputs other than status are undefined on failure. A valid optimizer call is
not a convergence or finite-result guarantee; native budgets and numerical
limits remain in force.

| nan_policy | Behavior |
| ---: | --- |
| 0 | Propagate NaNs to that sample's likelihood. |
| 1 | Omit NaN observations independently within each sample. |
| 2 | Reject any NaN with status 2 before evaluating any results. |

Policy IDs are validated for every call, including empty outputs. A grid with
zero powers still rejects a NaN sample under policy 2. This is the status-returning
counterpart of native `nan_policy='raise'`; no terminating native path is exposed.
Infinite observations are not omitted. Shape/option errors are distinct from
native mathematical-domain results.

Empty samples, including all-NaN samples after omission, have NaN likelihood.
Constant positive samples can have infinite likelihood. Box-Cox negative data
give NaN. The native zero-observation conventions remain: for mixed zero and
positive data, powers in (0,1) give positive infinity; powers above one can give
negative infinity, while other cases can give NaN. Overflow/nonfinite transformed
Yeo-Johnson samples can give negative infinity. In particular, a NaN power
gives NaN for the Box-Cox likelihood and negative infinity for the Yeo-Johnson
likelihood under the retained native contracts; this Yeo-Johnson convention
can differ from SciPy. Both are numerical results on status 0. Native variance, scaling and
roundoff behavior is preserved; uniform relative accuracy over extreme binary64
inputs is not added by the wrappers.

## Fitting and optimization subset

Empty fitted-transform inputs succeed with empty y and NaN lmbda. Nonempty
Box-Cox fits/searches require at least two finite, positive, nonconstant values.
Yeo-Johnson allows signed finite data and requires at least two nonconstant
values, except that its native all-zero convention is preserved: even a singleton
zero gives lmbda=1 and transformed zeros. Other nonzero constant or singleton
Yeo-Johnson samples are rejected. This is an intentional safe subset of native
optimizer inputs that can otherwise produce uninterpretable search results.
Empty optimizer samples are rejected.

Box-Cox method 0 maximizes Pearson normal-plot correlation; method 1 maximizes
likelihood. The all-method call returns paired powers in that order. Yeo-Johnson optimizes
likelihood. Searches retain the native coarse-grid expansion and golden-section
refinement; their results can differ slightly from SciPy's optimizers. Independent
reference tests compare objective quality rather than assuming bitwise equality
of maximizing powers.

Bracket is a required vector: use [] for the native [-2,2] default, or pass
exactly two finite strictly increasing entries. The pair is an expansion seed,
not a hard bound. Three-entry SciPy brackets and custom optimizer callbacks are
not supported here. Brackets are validated even for an all-zero Yeo-Johnson
sample, although that native special case returns before examining a bracket.
Confidence intervals and SciPy's ymax option remain outside these interfaces.
Multidimensional reductions support one axis or all elements, not axis tuples.

## Memory and examples

C symbols are `scifort_METHOD_f64` for the eleven method names in the table.
Dimensions/options use C int and numerical arrays use binary64 doubles. Arrays
are contiguous and nonoverlapping, with valid non-NULL pointers even for empty
extents; use dummy C array storage for zero lengths. Scalar result/status pointers
must always be valid. Explicit-shape wrappers cannot check NULL pointers.
Negative extents are rejected before native evaluation.

Python converts strided, read-only, C-order and nonnative-endian inputs as
needed. Optional `out` dictionaries accept matching writable contiguous binary64
output arrays. Wrong rank/type/shape, output/input aliases and output overlap are
rejected before C is called. Native dimensions, not descriptors, cross the ABI.

```python
fit = api.power_transform.boxcox_fit([0.5, 1.0, 2.0, 4.0])
if fit.status == 0:
    power, transformed = fit.outputs["lmbda"], fit.outputs["y"]

scan = api.power_transform.boxcox_llf_grid([1.0, 2.0, 4.0], [-1.0, 0.0, 1.0])
columns = api.power_transform.yeojohnson_llf_columns([[-2.0, 1.0], [0.0, 3.0]], 0.5)
both = api.power_transform.boxcox_normmax_all([0.5, 1.0, 2.0, 4.0], [])
```

The bridge, policies and interface tests are original MIT SciFort code. Existing
[native provenance](../CODE_PROVENANCE.md) remains applicable. No numerical
implementation, coefficient or dependency was imported. Independent references
use installed public SciPy functions; the existing native reference and
child-process error tests are also exercised by focused validation.
