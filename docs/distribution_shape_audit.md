# Distribution array-shape documentation audit

This audit accompanies the [17 stable elementary interfaces](stability_special.md).
It reviewed public and private distribution helpers, rather than limiting the
review to procedures with C wrappers. No executable native statements changed.

## Scope and method

A declaration screen covered all 162 files directly under `src/stats`, plus
`distribution_infrastructure.f90`, `empirical_distribution.f90`, `likelihood.f90`
and `fit.f90`: 166 files and 1,130 intent declarations with colon array bounds.
The count includes allocatable output declarations, whose extents are determined
by the procedure, as well as assumed-shape inputs and outputs.

Eight files were deferred by this initial distribution review: the three `power_transform_*` files, `probability_plot`, `qmc`,
`qmc_lloyd`, `sample_distance` and `sensitivity_analysis`. Their documentation
was not edited. These files produced 247 declarations without an explicit
`shape (...)` comment and remain candidates for later statistics-focused review;
that number is a screening count, not a confirmed count of missing constraints.

Within the remaining 158 files, 50 declarations lacked an explicit shape
annotation. Implementation/caller review identified 23 declarations with
constraints that needed clearer comments and 27 without a fixed input-shape
relationship. Existing annotated declarations were not revalidated exhaustively in this
batch; this is a declaration screen plus targeted implementation/caller review,
not a formal proof of every contract.

## Constraints clarified

| Source | Private procedure | Declarations | Contract documented |
| --- | --- | ---: | --- |
| `stats/multivariate_integration.f90` | `qmvn_auto` | 3 | n=size(low)>=1; matching bounds and (n,n) covariance |
| `stats/multivariate_integration.f90` | `qmvt_auto` | 3 | n=size(low)>=1; matching bounds and (n,n) shape matrix |
| `stats/multivariate_integration.f90` | `qmvn_qmc` | 3 | n=size(lo)>=1; matching limits and (n,n) factor; positive batch/point counts |
| `stats/multivariate_integration.f90` | `permuted_cholesky` | 6 | Matching vector/matrix extents; shape errors return status; local empty arrays allowed |
| `stats/multivariate_integration.f90` | `validate_box_input` | 3 | Nonempty matching extents for success; arbitrary candidate extents checked safely |
| `stats/multivariate_integration.f90` | Three matrix-swap helpers | 3 | Matrix capacities and index bounds for nonempty active segments; empty segments access nothing |
| `stats/normal.f90` | Two polynomial helpers | 2 | nc=size(coefficients)>=1; empty coefficient vectors are invalid |
| **Total** | **10 procedures** | **23** | |

The [integration source](../src/stats/multivariate_integration.f90) retains its
MIT/BSD notices; the [normal source](../src/stats/normal.f90) retains its existing
provenance. Matrix-swap contracts describe the actual rectangular capacities
needed by each accessed segment, without imposing an unnecessary square shape.

## Arrays intentionally left without a fixed shape requirement

| Source and procedure | Declarations | Reason |
| --- | ---: | --- |
| `dirichlet_multinomial.f90`: `valid_counts` | 1 | Candidate count vector has unrestricted length; empty passes the local predicate. |
| `gaussian_kde.f90`: `outer_product` | 2 | Independent input lengths; the result extent is derived from both inputs, including zero. |
| `invwishart.f90`: `valid_shapes` | 2 | Arbitrary candidate matrices are inspected without requiring valid distribution shapes first. |
| `invwishart.f90`: `valid_scale_and_df` | 1 | Arbitrary scale candidates return a validation result. |
| `multivariate_integration.f90`: `three_standard_error` | 1 | Any batch count is accepted; zero/one batches return the documented fallback estimate. |
| `poisson_binom.f90`: `valid_parameters` | 1 | Any candidate length is safe to inspect; empty returns false. |
| `random_table.f90`: `bounded_count_total` | 1 | Independent count vector; empty has total zero. |
| `vonmises_fisher.f90`: `is_unit_vector` | 1 | Any candidate length is safe to inspect; empty returns false. |
| `wishart.f90`: `valid_shapes` | 2 | Arbitrary candidate matrices are inspected without requiring valid distribution shapes first. |
| `wishart.f90`: `valid_scale_and_df` | 1 | Arbitrary scale candidates return a validation result. |
| `distribution_infrastructure.f90`: `distribution_scalar_callback` | 1 | The callback defines its own parameter-vector contract. |
| `distribution_infrastructure.f90`: `make_distribution` | 1 | Frozen callback parameter length is chosen by the caller/callback. |
| `empirical_distribution.f90`: `order_statistic_callback` | 1 | The supplied base-distribution callback defines the parameter-vector contract. |
| `empirical_distribution.f90`: `unpack_censored_data` | 2 | Allocatable outputs are sized from independent stored components; absent components yield empty vectors. |
| `empirical_distribution.f90`: `count_equal_value` | 1 | Independent event-time vector; no cross-array length requirement. |
| `empirical_distribution.f90`: `count_at_risk` | 2 | Independent event/censor arrays; lengths need not match. |
| `empirical_distribution.f90`: `quantile_test` | 1 | The sample length determines the trial count; no second array or preallocated output constrains its extent. |
| `empirical_distribution.f90`: `order_statistic` | 1 | The base-distribution callback defines its own parameter-vector contract. |
| `empirical_distribution.f90`: `clip_unit_interval` | 1 | An elementwise in-place helper accepts any length, including empty. |
| `empirical_distribution.f90`: `all_finite` | 1 | A predicate accepts any length; empty passes. |
| `empirical_distribution.f90`: `sort_real` | 1 | An in-place sort accepts any length, including empty. |
| `empirical_distribution.f90`: `sort_nan_last` | 1 | An in-place sort accepts any length, including empty. |

These are not missing fixed-shape contracts. Some helpers could still benefit
from fuller general prose or argument comments; that is distinct from inventing
size restrictions. Structured shape annotations were not extended beyond the
existing opt-in prototype. Explicit-shape generated wrappers do not repeat their
declared extents in trailing comments.

## Checks

Comment-stripped native source was compared with the previous committed state
to confirm that the integration and normal edits change no executable code.
Trailing shape comments, dimension definitions, index ranges, ASCII, line limits
and local links were checked. Numerical tests were not rerun solely for these
comment edits; focused tests cover the concurrently added foreign interfaces.

The three power-transform files have since received a
[complete rank-adapter and engine documentation pass](power_transform_shapes.md).
The counts above retain the original screening baseline.

The deferred probability-plot module has since received a
[complete procedure/array-contract review](probability_plot_shapes.md).
The original counts above remain the initial screening baseline.

The normal/Student t probability batch now adds five reviewed assumed-shape
adapters, with constrained arrays documented in declarations and
[generated shape tables](multivariate_probability_batch_bridge_shapes.md).
The existing integration helper contracts were inspected; the public box
procedures now clarify error-estimate and convergence semantics. See the
[batch probability contract](multivariate_probability_batch_c_api.md).

The next parameter batch adds three reviewed public adapters for normal fitting
and normal/t marginal extraction. Its private capacity helper documents its
unrestricted extent-vector length and rejection rules. Native declarations now
state retained-index ranges explicitly, and the fit description clarifies
centering on a fixed mean. The existing private normal/t parameter-processing
and symmetric-copy array contracts were reviewed without executable edits.
See the [parameter batch contract](multivariate_parameters_batch_c_api.md) and
[generated shapes](multivariate_parameters_batch_bridge_shapes.md).

The Poisson-binomial/normal-inverse-gamma batch adds twelve reviewed adapters
with [generated shapes](distribution_batch_bridge_shapes.md). The original
Poisson-binomial public probability/score procedures and private table/tail
helpers already document constrained arrays; its validator safely accepts
arbitrary candidate lengths and rejects empty input. The original paired-array
sampler also documents matching output lengths and permitted empties. No native
numerical or argument-comment edits were needed. New bridge declarations and
the private capacity helper are documented in the
[batch contract](distribution_batch_c_api.md).

## Distribution score batches (2026-12-04)

Reviewed all six adapters in
[`score_batch_bridge.f90`](../src/c_api/score_batch_bridge.f90), including every
input, derivative output and per-point flag. Each assumed-shape array has the
matching `(nbatch)` contract, empty extent permission and integer-capacity
requirements. Scalar guard helpers have no array constraints. The original
noncentral F/t/chi-square, Skellam and Fisher/Wallenius derivative procedures
have scalar arguments; Wallenius private allocatable PMF/derivative outputs
already document their `(draws+1)` shape and `0:draws` bounds. No numerical source
edit was needed. The [generated table](score_batch_bridge_shapes.md) and
[interface contract](score_batch_c_api.md) document the reviewed adapters.

## Specialized score extension (2026-12-04)

Reviewed the nine additional procedures in
[`score_batch_bridge.f90`](../src/c_api/score_batch_bridge.f90). All input,
log-density, derivative and point-flag arrays document matching `(nbatch)`
shapes, empty-batch permission and default-integer length limits. Private score
guards are scalar. The nine native numerical procedures are scalar; Landau's
private `polynomial_and_derivative` already documents its assumed-shape
coefficient vector, minimum length and `0:n-1` bounds. No native shape-comment
edit was needed. The [shape table](score_batch_bridge_shapes.md) covers all
fifteen bridge methods; the [contract](score_batch_c_api.md) records integer and
quadrature capacities separately from distribution support.
