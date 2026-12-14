# Public API coverage candidates

All module-level public exports inventoried from native src/**/*.f90, excluding src/c_api; src/c_api supplies observed C entry points/call paths.

Incomplete: false

| Classification | Count |
| --- | ---: |
| candidate | 695 |
| configured | 335 |
| public_exports | 9635 |
| reachable_from_c | 3396 |
| source_errors | 0 |
| unresolved_export | 5209 |

## Interpretation

- C reachability is an observed call path, not a reviewed native-to-C argument contract.
- Same-module calls and explicit ONLY imports/renames are followed conservatively; generic overloads are not selected.
- Wildcard imports, external procedures, procedure pointers and type-bound calls are not resolved.
- Unresolved exports (including public types/constants/reexports) and unparsed files are not declared missing APIs.
- Array declarations are reported; mathematical shape constraints require a separate manual review.
- Audit-only projections may omit long literal integer table values; declarations and original source hashes are retained.
- Audit-only syntax projections preserve assumed-rank metadata and visit all SELECT RANK branches; they never feed wrapper generation.
- Default-public modules expose known local/ONLY declarations; wildcard reexports remain unresolved.
- Python availability is not inferred from C reachability; generated and ergonomic Python paths need separate verification.
- Type-bound methods, callbacks, external procedures and unresolved exports remain separate completion requirements.
- Configured and reachable counts do not prove full argument/option/overload coverage or numerical correctness.

## Candidates without configured or observed C reachability

| Source | Module | Export | Kind | Declared arrays (shape review required) |
| --- | --- | --- | --- | --- |
| [src/bayes_mvs.f90](../src/bayes_mvs.f90) | scifort_bayes_mvs | bayes_mvs | function | data: .. |
| [src/bayes_mvs.f90](../src/bayes_mvs.f90) | scifort_bayes_mvs | mvsdist | function | data: .. |
| [src/special/bessel_jy.f90](../src/special/bessel_jy.f90) | scifort_bessel_jy | jn | function |  |
| [src/special/bessel_jy.f90](../src/special/bessel_jy.f90) | scifort_bessel_jy | jve | function |  |
| [src/special/bessel_jy.f90](../src/special/bessel_jy.f90) | scifort_bessel_jy | yve | function |  |
| [src/descriptive_circular_1_8.f90](../src/descriptive_circular_1_8.f90) | scifort_descriptive_circular_1_8 | circmean | generic |  |
| [src/descriptive_circular_1_8.f90](../src/descriptive_circular_1_8.f90) | scifort_descriptive_circular_1_8 | circmean_all | generic |  |
| [src/descriptive_circular_1_8.f90](../src/descriptive_circular_1_8.f90) | scifort_descriptive_circular_1_8 | circmean_keepdims | generic |  |
| [src/descriptive_circular_1_8.f90](../src/descriptive_circular_1_8.f90) | scifort_descriptive_circular_1_8 | circstd | generic |  |
| [src/descriptive_circular_1_8.f90](../src/descriptive_circular_1_8.f90) | scifort_descriptive_circular_1_8 | circstd_all | generic |  |
| [src/descriptive_circular_1_8.f90](../src/descriptive_circular_1_8.f90) | scifort_descriptive_circular_1_8 | circstd_keepdims | generic |  |
| [src/descriptive_circular_1_8.f90](../src/descriptive_circular_1_8.f90) | scifort_descriptive_circular_1_8 | circvar | generic |  |
| [src/descriptive_circular_1_8.f90](../src/descriptive_circular_1_8.f90) | scifort_descriptive_circular_1_8 | circvar_all | generic |  |
| [src/descriptive_circular_1_8.f90](../src/descriptive_circular_1_8.f90) | scifort_descriptive_circular_1_8 | circvar_keepdims | generic |  |
| [src/descriptive_circular_9_15.f90](../src/descriptive_circular_9_15.f90) | scifort_descriptive_circular_9_15 | circmean | generic |  |
| [src/descriptive_circular_9_15.f90](../src/descriptive_circular_9_15.f90) | scifort_descriptive_circular_9_15 | circmean_all | generic |  |
| [src/descriptive_circular_9_15.f90](../src/descriptive_circular_9_15.f90) | scifort_descriptive_circular_9_15 | circmean_keepdims | generic |  |
| [src/descriptive_circular_9_15.f90](../src/descriptive_circular_9_15.f90) | scifort_descriptive_circular_9_15 | circstd | generic |  |
| [src/descriptive_circular_9_15.f90](../src/descriptive_circular_9_15.f90) | scifort_descriptive_circular_9_15 | circstd_all | generic |  |
| [src/descriptive_circular_9_15.f90](../src/descriptive_circular_9_15.f90) | scifort_descriptive_circular_9_15 | circstd_keepdims | generic |  |
| [src/descriptive_circular_9_15.f90](../src/descriptive_circular_9_15.f90) | scifort_descriptive_circular_9_15 | circvar | generic |  |
| [src/descriptive_circular_9_15.f90](../src/descriptive_circular_9_15.f90) | scifort_descriptive_circular_9_15 | circvar_all | generic |  |
| [src/descriptive_circular_9_15.f90](../src/descriptive_circular_9_15.f90) | scifort_descriptive_circular_9_15 | circvar_keepdims | generic |  |
| [src/descriptive_circular_engine.f90](../src/descriptive_circular_engine.f90) | scifort_descriptive_circular_engine | circular_all_assumed_rank | function | x: .. |
| [src/descriptive_circular_engine.f90](../src/descriptive_circular_engine.f90) | scifort_descriptive_circular_engine | circular_reduce_assumed_rank | subroutine | x: .., reduced: :, out_shape: : |
| [src/descriptive_entropy_1_8.f90](../src/descriptive_entropy_1_8.f90) | scifort_descriptive_entropy_1_8 | differential_entropy | generic |  |
| [src/descriptive_entropy_1_8.f90](../src/descriptive_entropy_1_8.f90) | scifort_descriptive_entropy_1_8 | differential_entropy_all | generic |  |
| [src/descriptive_entropy_1_8.f90](../src/descriptive_entropy_1_8.f90) | scifort_descriptive_entropy_1_8 | differential_entropy_keepdims | generic |  |
| [src/descriptive_entropy_1_8.f90](../src/descriptive_entropy_1_8.f90) | scifort_descriptive_entropy_1_8 | entropy | generic |  |
| [src/descriptive_entropy_1_8.f90](../src/descriptive_entropy_1_8.f90) | scifort_descriptive_entropy_1_8 | entropy_all | generic |  |
| [src/descriptive_entropy_1_8.f90](../src/descriptive_entropy_1_8.f90) | scifort_descriptive_entropy_1_8 | entropy_keepdims | generic |  |
| [src/descriptive_entropy_9_15.f90](../src/descriptive_entropy_9_15.f90) | scifort_descriptive_entropy_9_15 | differential_entropy | generic |  |
| [src/descriptive_entropy_9_15.f90](../src/descriptive_entropy_9_15.f90) | scifort_descriptive_entropy_9_15 | differential_entropy_all | generic |  |
| [src/descriptive_entropy_9_15.f90](../src/descriptive_entropy_9_15.f90) | scifort_descriptive_entropy_9_15 | differential_entropy_keepdims | generic |  |
| [src/descriptive_entropy_9_15.f90](../src/descriptive_entropy_9_15.f90) | scifort_descriptive_entropy_9_15 | entropy | generic |  |
| [src/descriptive_entropy_9_15.f90](../src/descriptive_entropy_9_15.f90) | scifort_descriptive_entropy_9_15 | entropy_all | generic |  |
| [src/descriptive_entropy_9_15.f90](../src/descriptive_entropy_9_15.f90) | scifort_descriptive_entropy_9_15 | entropy_keepdims | generic |  |
| [src/descriptive_entropy_engine.f90](../src/descriptive_entropy_engine.f90) | scifort_descriptive_entropy_engine | differential_entropy_all_assumed_rank | function | values: .. |
| [src/descriptive_entropy_engine.f90](../src/descriptive_entropy_engine.f90) | scifort_descriptive_entropy_engine | differential_entropy_reduce_assumed_rank | subroutine | values: .., reduced: :, out_shape: : |
| [src/descriptive_entropy_engine.f90](../src/descriptive_entropy_engine.f90) | scifort_descriptive_entropy_engine | differential_entropy_vector | function | values: : |
| [src/descriptive_entropy_engine.f90](../src/descriptive_entropy_engine.f90) | scifort_descriptive_entropy_engine | entropy_all_assumed_rank | function | pk: .., qk: .. |
| [src/descriptive_entropy_engine.f90](../src/descriptive_entropy_engine.f90) | scifort_descriptive_entropy_engine | entropy_reduce_assumed_rank | subroutine | pk: .., qk: .., reduced: :, out_shape: : |
| [src/descriptive_entropy_engine.f90](../src/descriptive_entropy_engine.f90) | scifort_descriptive_entropy_engine | entropy_vector | function | pk: :, qk: : |
| [src/descriptive_expectile_sigmaclip.f90](../src/descriptive_expectile_sigmaclip.f90) | scifort_descriptive_expectile_sigmaclip | expectile | function | a: .., weights: .. |
| [src/descriptive_expectile_sigmaclip.f90](../src/descriptive_expectile_sigmaclip.f90) | scifort_descriptive_expectile_sigmaclip | sigmaclip | subroutine | a: .., clipped: : |
| [src/descriptive_frequency_1_8.f90](../src/descriptive_frequency_1_8.f90) | scifort_descriptive_frequency_1_8 | percentileofscore | generic |  |
| [src/descriptive_frequency_1_8.f90](../src/descriptive_frequency_1_8.f90) | scifort_descriptive_frequency_1_8 | scoreatpercentile | generic |  |
| [src/descriptive_frequency_1_8.f90](../src/descriptive_frequency_1_8.f90) | scifort_descriptive_frequency_1_8 | scoreatpercentile_all | generic |  |
| [src/descriptive_frequency_9_15.f90](../src/descriptive_frequency_9_15.f90) | scifort_descriptive_frequency_9_15 | percentileofscore | generic |  |
| [src/descriptive_frequency_9_15.f90](../src/descriptive_frequency_9_15.f90) | scifort_descriptive_frequency_9_15 | scoreatpercentile | generic |  |
| [src/descriptive_frequency_9_15.f90](../src/descriptive_frequency_9_15.f90) | scifort_descriptive_frequency_9_15 | scoreatpercentile_all | generic |  |
| [src/descriptive_frequency_engine.f90](../src/descriptive_frequency_engine.f90) | scifort_descriptive_frequency_engine | cumfreq | function | a: .., defaultreallimits: 2, weights: .. |
| [src/descriptive_frequency_engine.f90](../src/descriptive_frequency_engine.f90) | scifort_descriptive_frequency_engine | percentileofscore_scalar | function | a: : |
| [src/descriptive_frequency_engine.f90](../src/descriptive_frequency_engine.f90) | scifort_descriptive_frequency_engine | percentileofscore_vector | function | a: :, score: : |
| [src/descriptive_frequency_engine.f90](../src/descriptive_frequency_engine.f90) | scifort_descriptive_frequency_engine | relfreq | function | a: .., defaultreallimits: 2, weights: .. |
| [src/descriptive_frequency_engine.f90](../src/descriptive_frequency_engine.f90) | scifort_descriptive_frequency_engine | scoreatpercentile_all_assumed_rank | function | x: .., per: :, limit: 2 |
| [src/descriptive_frequency_engine.f90](../src/descriptive_frequency_engine.f90) | scifort_descriptive_frequency_engine | scoreatpercentile_reduce_assumed_rank | subroutine | x: .., per: :, reduced: :, out_shape: :, limit: 2 |
| [src/descriptive_frequency_engine.f90](../src/descriptive_frequency_engine.f90) | scifort_descriptive_frequency_engine | scoreatpercentile_vector | function | x: :, limit: 2 |
| [src/descriptive_frequency_engine.f90](../src/descriptive_frequency_engine.f90) | scifort_descriptive_frequency_engine | scoreatpercentile_vector_many | function | x: :, per: :, limit: 2 |
| [src/descriptive_highrank_means.f90](../src/descriptive_highrank_means.f90) | scifort_descriptive_highrank_means | gmean | generic |  |
| [src/descriptive_highrank_means.f90](../src/descriptive_highrank_means.f90) | scifort_descriptive_highrank_means | gmean_keepdims | generic |  |
| [src/descriptive_highrank_means.f90](../src/descriptive_highrank_means.f90) | scifort_descriptive_highrank_means | hmean | generic |  |
| [src/descriptive_highrank_means.f90](../src/descriptive_highrank_means.f90) | scifort_descriptive_highrank_means | hmean_keepdims | generic |  |
| [src/descriptive_highrank_means.f90](../src/descriptive_highrank_means.f90) | scifort_descriptive_highrank_means | pmean | generic |  |
| [src/descriptive_highrank_means.f90](../src/descriptive_highrank_means.f90) | scifort_descriptive_highrank_means | pmean_keepdims | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | iqr | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | iqr_keepdims | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | kurtosis | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | kurtosis_keepdims | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | median_abs_deviation | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | median_abs_deviation_keepdims | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | moment | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | moment_keepdims | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | sem | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | sem_keepdims | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | skew | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | skew_keepdims | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | variation | generic |  |
| [src/descriptive_highrank_stats_10_15.f90](../src/descriptive_highrank_stats_10_15.f90) | scifort_descriptive_highrank_stats_10_15 | variation_keepdims | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | iqr | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | iqr_keepdims | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | kurtosis | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | kurtosis_keepdims | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | median_abs_deviation | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | median_abs_deviation_keepdims | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | moment | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | moment_keepdims | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | sem | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | sem_keepdims | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | skew | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | skew_keepdims | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | variation | generic |  |
| [src/descriptive_highrank_stats_5_9.f90](../src/descriptive_highrank_stats_5_9.f90) | scifort_descriptive_highrank_stats_5_9 | variation_keepdims | generic |  |
| [src/descriptive_highrank_stats_engine.f90](../src/descriptive_highrank_stats_engine.f90) | scifort_descriptive_highrank_stats_engine | iqr_assumed_rank_all | function | x: .., rng: 2 |
| [src/descriptive_highrank_stats_engine.f90](../src/descriptive_highrank_stats_engine.f90) | scifort_descriptive_highrank_stats_engine | reduce_assumed_rank_stat | subroutine | x: .., reduced: :, out_shape: :, rng: 2 |
| [src/descriptive_highrank_weights_10_15.f90](../src/descriptive_highrank_weights_10_15.f90) | scifort_descriptive_highrank_weights_10_15 | gmean | generic |  |
| [src/descriptive_highrank_weights_10_15.f90](../src/descriptive_highrank_weights_10_15.f90) | scifort_descriptive_highrank_weights_10_15 | gmean_keepdims | generic |  |
| [src/descriptive_highrank_weights_10_15.f90](../src/descriptive_highrank_weights_10_15.f90) | scifort_descriptive_highrank_weights_10_15 | hmean | generic |  |
| [src/descriptive_highrank_weights_10_15.f90](../src/descriptive_highrank_weights_10_15.f90) | scifort_descriptive_highrank_weights_10_15 | hmean_keepdims | generic |  |
| [src/descriptive_highrank_weights_10_15.f90](../src/descriptive_highrank_weights_10_15.f90) | scifort_descriptive_highrank_weights_10_15 | pmean | generic |  |
| [src/descriptive_highrank_weights_10_15.f90](../src/descriptive_highrank_weights_10_15.f90) | scifort_descriptive_highrank_weights_10_15 | pmean_keepdims | generic |  |
| [src/descriptive_highrank_weights_4_9.f90](../src/descriptive_highrank_weights_4_9.f90) | scifort_descriptive_highrank_weights_4_9 | gmean | generic |  |
| [src/descriptive_highrank_weights_4_9.f90](../src/descriptive_highrank_weights_4_9.f90) | scifort_descriptive_highrank_weights_4_9 | gmean_keepdims | generic |  |
| [src/descriptive_highrank_weights_4_9.f90](../src/descriptive_highrank_weights_4_9.f90) | scifort_descriptive_highrank_weights_4_9 | hmean | generic |  |
| [src/descriptive_highrank_weights_4_9.f90](../src/descriptive_highrank_weights_4_9.f90) | scifort_descriptive_highrank_weights_4_9 | hmean_keepdims | generic |  |
| [src/descriptive_highrank_weights_4_9.f90](../src/descriptive_highrank_weights_4_9.f90) | scifort_descriptive_highrank_weights_4_9 | pmean | generic |  |
| [src/descriptive_highrank_weights_4_9.f90](../src/descriptive_highrank_weights_4_9.f90) | scifort_descriptive_highrank_weights_4_9 | pmean_keepdims | generic |  |
| [src/descriptive_kstat_1_8.f90](../src/descriptive_kstat_1_8.f90) | scifort_descriptive_kstat_1_8 | kstat | generic |  |
| [src/descriptive_kstat_1_8.f90](../src/descriptive_kstat_1_8.f90) | scifort_descriptive_kstat_1_8 | kstat_all | generic |  |
| [src/descriptive_kstat_1_8.f90](../src/descriptive_kstat_1_8.f90) | scifort_descriptive_kstat_1_8 | kstat_keepdims | generic |  |
| [src/descriptive_kstat_1_8.f90](../src/descriptive_kstat_1_8.f90) | scifort_descriptive_kstat_1_8 | kstatvar | generic |  |
| [src/descriptive_kstat_1_8.f90](../src/descriptive_kstat_1_8.f90) | scifort_descriptive_kstat_1_8 | kstatvar_all | generic |  |
| [src/descriptive_kstat_1_8.f90](../src/descriptive_kstat_1_8.f90) | scifort_descriptive_kstat_1_8 | kstatvar_keepdims | generic |  |
| [src/descriptive_kstat_9_15.f90](../src/descriptive_kstat_9_15.f90) | scifort_descriptive_kstat_9_15 | kstat | generic |  |
| [src/descriptive_kstat_9_15.f90](../src/descriptive_kstat_9_15.f90) | scifort_descriptive_kstat_9_15 | kstat_all | generic |  |
| [src/descriptive_kstat_9_15.f90](../src/descriptive_kstat_9_15.f90) | scifort_descriptive_kstat_9_15 | kstat_keepdims | generic |  |
| [src/descriptive_kstat_9_15.f90](../src/descriptive_kstat_9_15.f90) | scifort_descriptive_kstat_9_15 | kstatvar | generic |  |
| [src/descriptive_kstat_9_15.f90](../src/descriptive_kstat_9_15.f90) | scifort_descriptive_kstat_9_15 | kstatvar_all | generic |  |
| [src/descriptive_kstat_9_15.f90](../src/descriptive_kstat_9_15.f90) | scifort_descriptive_kstat_9_15 | kstatvar_keepdims | generic |  |
| [src/descriptive_kstat_engine.f90](../src/descriptive_kstat_engine.f90) | scifort_descriptive_kstat_engine | kstat_all_assumed_rank | function | x: .. |
| [src/descriptive_kstat_engine.f90](../src/descriptive_kstat_engine.f90) | scifort_descriptive_kstat_engine | kstat_reduce_assumed_rank | subroutine | x: .., reduced: :, out_shape: : |
| [src/descriptive_lmoment_1_8.f90](../src/descriptive_lmoment_1_8.f90) | scifort_descriptive_lmoment_1_8 | lmoment | generic |  |
| [src/descriptive_lmoment_1_8.f90](../src/descriptive_lmoment_1_8.f90) | scifort_descriptive_lmoment_1_8 | lmoment_all | generic |  |
| [src/descriptive_lmoment_1_8.f90](../src/descriptive_lmoment_1_8.f90) | scifort_descriptive_lmoment_1_8 | lmoment_keepdims | generic |  |
| [src/descriptive_lmoment_9_15.f90](../src/descriptive_lmoment_9_15.f90) | scifort_descriptive_lmoment_9_15 | lmoment | generic |  |
| [src/descriptive_lmoment_9_15.f90](../src/descriptive_lmoment_9_15.f90) | scifort_descriptive_lmoment_9_15 | lmoment_all | generic |  |
| [src/descriptive_lmoment_9_15.f90](../src/descriptive_lmoment_9_15.f90) | scifort_descriptive_lmoment_9_15 | lmoment_keepdims | generic |  |
| [src/descriptive_lmoment_engine.f90](../src/descriptive_lmoment_engine.f90) | scifort_descriptive_lmoment_engine | lmoment_all_orders_assumed_rank | subroutine | x: .., orders: :, values: : |
| [src/descriptive_lmoment_engine.f90](../src/descriptive_lmoment_engine.f90) | scifort_descriptive_lmoment_engine | lmoment_all_scalar_assumed_rank | function | x: .. |
| [src/descriptive_lmoment_engine.f90](../src/descriptive_lmoment_engine.f90) | scifort_descriptive_lmoment_engine | lmoment_reduce_orders_assumed_rank | subroutine | x: .., orders: :, reduced: :, out_shape: : |
| [src/descriptive_lmoment_engine.f90](../src/descriptive_lmoment_engine.f90) | scifort_descriptive_lmoment_engine | lmoment_reduce_scalar_assumed_rank | subroutine | x: .., reduced: :, out_shape: : |
| [src/descriptive_lmoment_engine.f90](../src/descriptive_lmoment_engine.f90) | scifort_descriptive_lmoment_engine | lmoment_vector_orders | subroutine | x: :, orders: :, values: : |
| [src/descriptive_lmoment_engine.f90](../src/descriptive_lmoment_engine.f90) | scifort_descriptive_lmoment_engine | lmoment_vector_scalar | function | x: : |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | covariance | function | x: :, y: : |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | gmean_keepdims | generic |  |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | hmean_keepdims | generic |  |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | iqr_keepdims | generic |  |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | kurtosis_keepdims | generic |  |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | median_abs_deviation_keepdims | generic |  |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | moment_keepdims | generic |  |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | pearson_correlation | function | x: :, y: : |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | pmean_keepdims | generic |  |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | sem_keepdims | generic |  |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | skew_keepdims | generic |  |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | variance | function | x: : |
| [src/descriptive_lowrank.f90](../src/descriptive_lowrank.f90) | scifort_descriptive_lowrank | variation_keepdims | generic |  |
| [src/descriptive_named_scale_highrank.f90](../src/descriptive_named_scale_highrank.f90) | scifort_descriptive_named_scale_highrank | iqr | generic |  |
| [src/descriptive_named_scale_highrank.f90](../src/descriptive_named_scale_highrank.f90) | scifort_descriptive_named_scale_highrank | iqr_keepdims | generic |  |
| [src/descriptive_named_scale_highrank.f90](../src/descriptive_named_scale_highrank.f90) | scifort_descriptive_named_scale_highrank | median_abs_deviation | generic |  |
| [src/descriptive_named_scale_highrank.f90](../src/descriptive_named_scale_highrank.f90) | scifort_descriptive_named_scale_highrank | median_abs_deviation_keepdims | generic |  |
| [src/descriptive_named_scale_lowrank.f90](../src/descriptive_named_scale_lowrank.f90) | scifort_descriptive_named_scale_lowrank | iqr | generic |  |
| [src/descriptive_named_scale_lowrank.f90](../src/descriptive_named_scale_lowrank.f90) | scifort_descriptive_named_scale_lowrank | iqr_keepdims | generic |  |
| [src/descriptive_named_scale_lowrank.f90](../src/descriptive_named_scale_lowrank.f90) | scifort_descriptive_named_scale_lowrank | median_abs_deviation | generic |  |
| [src/descriptive_named_scale_lowrank.f90](../src/descriptive_named_scale_lowrank.f90) | scifort_descriptive_named_scale_lowrank | median_abs_deviation_keepdims | generic |  |
| [src/descriptive_proportion_trim_1_8.f90](../src/descriptive_proportion_trim_1_8.f90) | scifort_descriptive_proportion_trim_1_8 | trim1 | generic |  |
| [src/descriptive_proportion_trim_1_8.f90](../src/descriptive_proportion_trim_1_8.f90) | scifort_descriptive_proportion_trim_1_8 | trim1_all | generic |  |
| [src/descriptive_proportion_trim_1_8.f90](../src/descriptive_proportion_trim_1_8.f90) | scifort_descriptive_proportion_trim_1_8 | trim_mean | generic |  |
| [src/descriptive_proportion_trim_1_8.f90](../src/descriptive_proportion_trim_1_8.f90) | scifort_descriptive_proportion_trim_1_8 | trim_mean_all | generic |  |
| [src/descriptive_proportion_trim_1_8.f90](../src/descriptive_proportion_trim_1_8.f90) | scifort_descriptive_proportion_trim_1_8 | trim_mean_keepdims | generic |  |
| [src/descriptive_proportion_trim_1_8.f90](../src/descriptive_proportion_trim_1_8.f90) | scifort_descriptive_proportion_trim_1_8 | trimboth | generic |  |
| [src/descriptive_proportion_trim_1_8.f90](../src/descriptive_proportion_trim_1_8.f90) | scifort_descriptive_proportion_trim_1_8 | trimboth_all | generic |  |
| [src/descriptive_proportion_trim_9_15.f90](../src/descriptive_proportion_trim_9_15.f90) | scifort_descriptive_proportion_trim_9_15 | trim1 | generic |  |
| [src/descriptive_proportion_trim_9_15.f90](../src/descriptive_proportion_trim_9_15.f90) | scifort_descriptive_proportion_trim_9_15 | trim1_all | generic |  |
| [src/descriptive_proportion_trim_9_15.f90](../src/descriptive_proportion_trim_9_15.f90) | scifort_descriptive_proportion_trim_9_15 | trim_mean | generic |  |
| [src/descriptive_proportion_trim_9_15.f90](../src/descriptive_proportion_trim_9_15.f90) | scifort_descriptive_proportion_trim_9_15 | trim_mean_all | generic |  |
| [src/descriptive_proportion_trim_9_15.f90](../src/descriptive_proportion_trim_9_15.f90) | scifort_descriptive_proportion_trim_9_15 | trim_mean_keepdims | generic |  |
| [src/descriptive_proportion_trim_9_15.f90](../src/descriptive_proportion_trim_9_15.f90) | scifort_descriptive_proportion_trim_9_15 | trimboth | generic |  |
| [src/descriptive_proportion_trim_9_15.f90](../src/descriptive_proportion_trim_9_15.f90) | scifort_descriptive_proportion_trim_9_15 | trimboth_all | generic |  |
| [src/descriptive_proportion_trim_engine.f90](../src/descriptive_proportion_trim_engine.f90) | scifort_descriptive_proportion_trim_engine | proportion_trim_assumed_rank | subroutine | x: .., trimmed: :, out_shape: : |
| [src/descriptive_proportion_trim_engine.f90](../src/descriptive_proportion_trim_engine.f90) | scifort_descriptive_proportion_trim_engine | trim_mean_all_assumed_rank | function | x: .. |
| [src/descriptive_proportion_trim_engine.f90](../src/descriptive_proportion_trim_engine.f90) | scifort_descriptive_proportion_trim_engine | trim_mean_reduce_assumed_rank | subroutine | x: .., reduced: :, out_shape: : |
| [src/descriptive_proportion_trim_engine.f90](../src/descriptive_proportion_trim_engine.f90) | scifort_descriptive_proportion_trim_engine | trim_mode_from_tail | function |  |
| [src/descriptive_rank_1_8.f90](../src/descriptive_rank_1_8.f90) | scifort_descriptive_rank_1_8 | rankdata | generic |  |
| [src/descriptive_rank_9_15.f90](../src/descriptive_rank_9_15.f90) | scifort_descriptive_rank_9_15 | rankdata | generic |  |
| [src/descriptive_rank_engine.f90](../src/descriptive_rank_engine.f90) | scifort_descriptive_rank_engine | rankdata_all_assumed_rank | function | x: .. |
| [src/descriptive_rank_engine.f90](../src/descriptive_rank_engine.f90) | scifort_descriptive_rank_engine | rankdata_axis_assumed_rank | subroutine | x: .., ranked: :, dims: : |
| [src/descriptive_standardize_10_15.f90](../src/descriptive_standardize_10_15.f90) | scifort_descriptive_standardize_10_15 | gstd | generic |  |
| [src/descriptive_standardize_10_15.f90](../src/descriptive_standardize_10_15.f90) | scifort_descriptive_standardize_10_15 | gstd_all | generic |  |
| [src/descriptive_standardize_10_15.f90](../src/descriptive_standardize_10_15.f90) | scifort_descriptive_standardize_10_15 | gstd_keepdims | generic |  |
| [src/descriptive_standardize_10_15.f90](../src/descriptive_standardize_10_15.f90) | scifort_descriptive_standardize_10_15 | gzscore | generic |  |
| [src/descriptive_standardize_10_15.f90](../src/descriptive_standardize_10_15.f90) | scifort_descriptive_standardize_10_15 | gzscore_all | generic |  |
| [src/descriptive_standardize_10_15.f90](../src/descriptive_standardize_10_15.f90) | scifort_descriptive_standardize_10_15 | zmap | generic |  |
| [src/descriptive_standardize_10_15.f90](../src/descriptive_standardize_10_15.f90) | scifort_descriptive_standardize_10_15 | zmap_all | generic |  |
| [src/descriptive_standardize_10_15.f90](../src/descriptive_standardize_10_15.f90) | scifort_descriptive_standardize_10_15 | zscore | generic |  |
| [src/descriptive_standardize_10_15.f90](../src/descriptive_standardize_10_15.f90) | scifort_descriptive_standardize_10_15 | zscore_all | generic |  |
| [src/descriptive_standardize_1_9.f90](../src/descriptive_standardize_1_9.f90) | scifort_descriptive_standardize_1_9 | gstd | generic |  |
| [src/descriptive_standardize_1_9.f90](../src/descriptive_standardize_1_9.f90) | scifort_descriptive_standardize_1_9 | gstd_all | generic |  |
| [src/descriptive_standardize_1_9.f90](../src/descriptive_standardize_1_9.f90) | scifort_descriptive_standardize_1_9 | gstd_keepdims | generic |  |
| [src/descriptive_standardize_1_9.f90](../src/descriptive_standardize_1_9.f90) | scifort_descriptive_standardize_1_9 | gzscore | generic |  |
| [src/descriptive_standardize_1_9.f90](../src/descriptive_standardize_1_9.f90) | scifort_descriptive_standardize_1_9 | gzscore_all | generic |  |
| [src/descriptive_standardize_1_9.f90](../src/descriptive_standardize_1_9.f90) | scifort_descriptive_standardize_1_9 | zmap | generic |  |
| [src/descriptive_standardize_1_9.f90](../src/descriptive_standardize_1_9.f90) | scifort_descriptive_standardize_1_9 | zmap_all | generic |  |
| [src/descriptive_standardize_1_9.f90](../src/descriptive_standardize_1_9.f90) | scifort_descriptive_standardize_1_9 | zscore | generic |  |
| [src/descriptive_standardize_1_9.f90](../src/descriptive_standardize_1_9.f90) | scifort_descriptive_standardize_1_9 | zscore_all | generic |  |
| [src/descriptive_standardize_engine.f90](../src/descriptive_standardize_engine.f90) | scifort_descriptive_standardize_engine | gstd_all_assumed_rank | subroutine | x: .. |
| [src/descriptive_standardize_engine.f90](../src/descriptive_standardize_engine.f90) | scifort_descriptive_standardize_engine | gstd_reduce_assumed_rank | subroutine | x: .., reduced: :, out_shape: : |
| [src/descriptive_standardize_engine.f90](../src/descriptive_standardize_engine.f90) | scifort_descriptive_standardize_engine | gstd_reduce_dims_keepdims_assumed_rank | subroutine | x: .., axes: :, reduced: :, out_shape: : |
| [src/descriptive_standardize_engine.f90](../src/descriptive_standardize_engine.f90) | scifort_descriptive_standardize_engine | gzscore_assumed_rank | subroutine | x: .., values: :, dims: : |
| [src/descriptive_standardize_engine.f90](../src/descriptive_standardize_engine.f90) | scifort_descriptive_standardize_engine | zmap_assumed_rank | subroutine | scores: .., compare: .., values: :, dims: : |
| [src/descriptive_standardize_engine.f90](../src/descriptive_standardize_engine.f90) | scifort_descriptive_standardize_engine | zscore_assumed_rank | subroutine | x: .., values: :, dims: : |
| [src/descriptive_summary_engine.f90](../src/descriptive_summary_engine.f90) | scifort_descriptive_summary_engine | describe_all | subroutine | x: .. |
| [src/descriptive_summary_engine.f90](../src/descriptive_summary_engine.f90) | scifort_descriptive_summary_engine | mode_all | subroutine | x: .. |
| [src/descriptive_summary_engine.f90](../src/descriptive_summary_engine.f90) | scifort_descriptive_summary_engine | mode_keepdims | subroutine | x: .., mode_value: .., count_value: .. |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tmax | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tmax_all | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tmax_keepdims | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tmean | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tmean_all | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tmean_keepdims | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tmin | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tmin_all | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tmin_keepdims | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tsem | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tsem_all | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tsem_keepdims | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tstd | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tstd_all | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tstd_keepdims | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tvar | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tvar_all | generic |  |
| [src/descriptive_trimmed_1_8.f90](../src/descriptive_trimmed_1_8.f90) | scifort_descriptive_trimmed_1_8 | tvar_keepdims | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tmax | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tmax_all | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tmax_keepdims | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tmean | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tmean_all | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tmean_keepdims | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tmin | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tmin_all | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tmin_keepdims | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tsem | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tsem_all | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tsem_keepdims | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tstd | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tstd_all | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tstd_keepdims | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tvar | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tvar_all | generic |  |
| [src/descriptive_trimmed_9_15.f90](../src/descriptive_trimmed_9_15.f90) | scifort_descriptive_trimmed_9_15 | tvar_keepdims | generic |  |
| [src/descriptive_trimmed_engine.f90](../src/descriptive_trimmed_engine.f90) | scifort_descriptive_trimmed_engine | trimmed_reduce_assumed_rank | subroutine | x: .., reduced: :, out_shape: :, inclusive: 2 |
| [src/descriptive_trimmed_engine.f90](../src/descriptive_trimmed_engine.f90) | scifort_descriptive_trimmed_engine | trimmed_stat_all_assumed_rank | function | x: .., inclusive: 2 |
| [src/descriptive_weighted_engine.f90](../src/descriptive_weighted_engine.f90) | scifort_descriptive_weighted_engine | reduce_assumed_rank_weighted_mean | subroutine | x: .., weights: .., reduced: :, out_shape: :, broadcast_shape: : |
| [src/differentiate.f90](../src/differentiate.f90) | scifort_differentiate | complex_step_derivative | function |  |
| [src/differentiate.f90](../src/differentiate.f90) | scifort_differentiate | complex_step_gradient | function | x: : |
| [src/differentiate.f90](../src/differentiate.f90) | scifort_differentiate | complex_step_jacobian | function | x: : |
| [src/differentiate.f90](../src/differentiate.f90) | scifort_differentiate | derivative | generic |  |
| [src/differentiate.f90](../src/differentiate.f90) | scifort_differentiate | hessian | function | x: : |
| [src/differentiate.f90](../src/differentiate.f90) | scifort_differentiate | jacobian | generic |  |
| [src/directional_stats.f90](../src/directional_stats.f90) | scifort_directional_stats | directional_stats | generic |  |
| [src/distribution_infrastructure.f90](../src/distribution_infrastructure.f90) | scifort_distribution_infrastructure | make_distribution | function | support: 2, parameters: :, inclusive: 2 |
| [src/distribution_infrastructure.f90](../src/distribution_infrastructure.f90) | scifort_distribution_infrastructure | truncate | function |  |
| [src/empirical_distribution.f90](../src/empirical_distribution.f90) | scifort_empirical_distribution | order_statistic | function | parameters: : |
| [src/empirical_distribution.f90](../src/empirical_distribution.f90) | scifort_empirical_distribution | quantile_test | function | x: : |
| [src/fit.f90](../src/fit.f90) | scifort_fit | exponential_fit_right_censored | subroutine |  |
| [src/hypothesis_extended.f90](../src/hypothesis_extended.f90) | scifort_hypothesis_extended | chisquare | function | f_obs: :, f_exp: : |
| [src/hypothesis_extended.f90](../src/hypothesis_extended.f90) | scifort_hypothesis_extended | make_sample_group | function | values: : |
| [src/hypothesis_extended.f90](../src/hypothesis_extended.f90) | scifort_hypothesis_extended | power_divergence_named | function | f_obs: :, f_exp: : |
| [src/integrate.f90](../src/integrate.f90) | scifort_integrate | solve_ivp | generic |  |
| [src/linalg_clarkson_woodruff.f90](../src/linalg_clarkson_woodruff.f90) | scifort_linalg_clarkson_woodruff | clarkson_woodruff_csr | generic |  |
| [src/linalg_clarkson_woodruff.f90](../src/linalg_clarkson_woodruff.f90) | scifort_linalg_clarkson_woodruff | clarkson_woodruff_transform | generic |  |
| [src/linalg_clarkson_woodruff.f90](../src/linalg_clarkson_woodruff.f90) | scifort_linalg_clarkson_woodruff | make_countsketch_plan | subroutine |  |
| [src/linalg_hilbert.f90](../src/linalg_hilbert.f90) | scifort_linalg_hilbert | invhilbert_exact_decimal | subroutine | h: :, : |
| [src/linalg_interpolative_svd_operator.f90](../src/linalg_interpolative_svd_operator.f90) | scifort_linalg_interpolative_svd_operator | randomized_interpolative_svd_operator_complex | generic |  |
| [src/linalg_pascal.f90](../src/linalg_pascal.f90) | scifort_linalg_pascal | invpascal_exact_decimal | subroutine | p: :, : |
| [src/linalg_pascal.f90](../src/linalg_pascal.f90) | scifort_linalg_pascal | pascal_exact_decimal | subroutine | p: :, : |
| [src/multiscale_graphcorr.f90](../src/multiscale_graphcorr.f90) | scifort_multiscale_graphcorr | multiscale_graphcorr | generic |  |
| [src/nonparametric_extended.f90](../src/nonparametric_extended.f90) | scifort_nonparametric_extended | anderson_ksamp | function | groups: : |
| [src/nonparametric_extended.f90](../src/nonparametric_extended.f90) | scifort_nonparametric_extended | ansari | function | x: :, y: : |
| [src/nonparametric_extended.f90](../src/nonparametric_extended.f90) | scifort_nonparametric_extended | bws_test | function | x: :, y: : |
| [src/nonparametric_extended.f90](../src/nonparametric_extended.f90) | scifort_nonparametric_extended | epps_singleton_2samp | function | x: :, y: :, t: : |
| [src/nonparametric_extended.f90](../src/nonparametric_extended.f90) | scifort_nonparametric_extended | median_test | function | groups: : |
| [src/nonparametric_extended.f90](../src/nonparametric_extended.f90) | scifort_nonparametric_extended | median_test_named | function | groups: : |
| [src/nonparametric_extended.f90](../src/nonparametric_extended.f90) | scifort_nonparametric_extended | mood | function | x: :, y: : |
| [src/optimize/assignment.f90](../src/optimize/assignment.f90) | scifort_optimize_assignment | linear_sum_assignment | subroutine | cost_matrix: :, :, row_ind: :, col_ind: : |
| [src/optimize/basinhopping.f90](../src/optimize/basinhopping.f90) | scifort_optimize_basinhopping | basinhopping_core | function | x0: : |
| [src/optimize/basinhopping_minimize.f90](../src/optimize/basinhopping_minimize.f90) | scifort_optimize_basinhopping_minimize | basinhopping | function | x0: : |
| [src/optimize/cobyla_prima.f90](../src/optimize/cobyla_prima.f90) | scifort_optimize_cobyla_prima | prima_cobyla | subroutine | x0: :, x: :, constr: : |
| [src/optimize/df_sane.f90](../src/optimize/df_sane.f90) | scifort_optimize_df_sane | solve_df_sane | subroutine | x0: :, x: :, fvec: : |
| [src/optimize/differential_evolution.f90](../src/optimize/differential_evolution.f90) | scifort_optimize_differential_evolution | differential_evolution | function | bounds: :, :, mutation_range: 2, x0: :, integrality: :, linear_a: :, :, linear_lb: :, linear_ub: :, nonlinear_lb: :, nonlinear_ub: : |
| [src/optimize/differential_evolution_polish.f90](../src/optimize/differential_evolution_polish.f90) | scifort_optimize_differential_evolution_polish | de_lbfgsb_polisher | subroutine | x0: :, lower: :, upper: :, x: : |
| [src/optimize/direct.f90](../src/optimize/direct.f90) | scifort_optimize_direct | direct | function | bounds: :, : |
| [src/optimize/dual_annealing.f90](../src/optimize/dual_annealing.f90) | scifort_optimize_dual_annealing | dual_annealing_core | function | bounds: :, :, x0: : |
| [src/optimize/dual_annealing_minimize.f90](../src/optimize/dual_annealing_minimize.f90) | scifort_optimize_dual_annealing_minimize | dual_annealing | function | bounds: :, :, x0: : |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_argument_from | function | arg: .. |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_broadcast | subroutine | arg: .., batch_shape: :, values: : |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_broadcast_argument_list | subroutine | args: :, batch_shape: :, values: :, : |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_broadcast_arguments | subroutine | args: .., batch_shape: :, values: :, : |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_broadcast_optional | subroutine | arg: .., batch_shape: :, values: : |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_broadcast_typed_argument_list | subroutine | args: :, batch_shape: :, indices: :, : |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_flatten | subroutine | arg: .., values: : |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_gather_typed_indices | subroutine | indices: :, :, lanes: :, selected: :, : |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_pack_typed_arguments | subroutine | args: :, indices: :, :, packed: : |
| [src/optimize/elementwise_batch.f90](../src/optimize/elementwise_batch.f90) | scifort_optimize_elementwise_batch | elementwise_typed_argument_from | function | arg: .. |
| [src/optimize/isotonic.f90](../src/optimize/isotonic.f90) | scifort_optimize_isotonic | isotonic_regression | function | y: :, weights: : |
| [src/optimize/krylov_augmentation.f90](../src/optimize/krylov_augmentation.f90) | scifort_optimize_krylov_augmentation | reset_lgmres_direction_pruning_stream | subroutine |  |
| [src/optimize/krylov_augmentation.f90](../src/optimize/krylov_augmentation.f90) | scifort_optimize_krylov_augmentation | reset_lgmres_image_pruning_stream | subroutine |  |
| [src/optimize/krylov_augmentation.f90](../src/optimize/krylov_augmentation.f90) | scifort_optimize_krylov_augmentation | retain_lgmres_direction | subroutine | stored: :, :, direction: :, basis_work: :, : |
| [src/optimize/krylov_augmentation.f90](../src/optimize/krylov_augmentation.f90) | scifort_optimize_krylov_augmentation | retain_lgmres_direction_fifo | subroutine | stored: :, :, direction: : |
| [src/optimize/krylov_augmentation.f90](../src/optimize/krylov_augmentation.f90) | scifort_optimize_krylov_augmentation | retain_lgmres_direction_stream | subroutine | stored: :, :, direction: : |
| [src/optimize/krylov_augmentation.f90](../src/optimize/krylov_augmentation.f90) | scifort_optimize_krylov_augmentation | retain_lgmres_image_candidate_cached | subroutine | stored: :, :, direction: :, direction_image: :, basis_work: :, : |
| [src/optimize/krylov_augmentation.f90](../src/optimize/krylov_augmentation.f90) | scifort_optimize_krylov_augmentation | retain_lgmres_image_direction | subroutine | stored: :, :, direction: :, images: :, :, direction_image: :, basis_work: :, : |
| [src/optimize/krylov_augmentation.f90](../src/optimize/krylov_augmentation.f90) | scifort_optimize_krylov_augmentation | retain_lgmres_image_direction_stream | subroutine | stored: :, :, direction: :, direction_image: :, basis_work: :, : |
| [src/optimize/krylov_iterative.f90](../src/optimize/krylov_iterative.f90) | scifort_optimize_krylov_iterative | krylov_iterative_solve | subroutine | rhs: :, solution: : |
| [src/optimize/krylov_rank_ls.f90](../src/optimize/krylov_rank_ls.f90) | scifort_optimize_krylov_rank_ls | krylov_rank_least_squares | subroutine | a: :, :, rhs: :, solution: : |
| [src/optimize/least_squares.f90](../src/optimize/least_squares.f90) | scifort_optimize_least_squares | curve_fit | function | xdata: :, ydata: :, p0: :, sigma: :, diag: :, lower: :, upper: : |
| [src/optimize/least_squares.f90](../src/optimize/least_squares.f90) | scifort_optimize_least_squares | least_squares | generic |  |
| [src/optimize/least_squares.f90](../src/optimize/least_squares.f90) | scifort_optimize_least_squares | leastsq | function | x0: :, diag: : |
| [src/optimize/linear_least_squares.f90](../src/optimize/linear_least_squares.f90) | scifort_optimize_linear_least_squares | lsq_linear | function | a: :, :, b: :, lower: :, upper: : |
| [src/optimize/linear_least_squares.f90](../src/optimize/linear_least_squares.f90) | scifort_optimize_linear_least_squares | nnls | subroutine | a: :, :, b: :, x: : |
| [src/optimize/linear_least_squares_slsqp.f90](../src/optimize/linear_least_squares_slsqp.f90) | scifort_optimize_linear_least_squares_slsqp | lsq_linear_slsqp | function | a: :, :, b: :, lower: :, upper: : |
| [src/optimize/linear_least_squares_slsqp.f90](../src/optimize/linear_least_squares_slsqp.f90) | scifort_optimize_linear_least_squares_slsqp | nnls_slsqp | subroutine | a: :, :, b: :, x: : |
| [src/optimize/linprog.f90](../src/optimize/linprog.f90) | scifort_optimize_linprog | linprog | function | c: :, a_ub: :, :, b_ub: :, a_eq: :, :, b_eq: :, lower: :, upper: : |
| [src/optimize/milp.f90](../src/optimize/milp.f90) | scifort_optimize_milp | milp | function | c: :, integrality: :, a: :, :, b_l: :, b_u: :, lower: :, upper: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | bfgs | function | x0: :, hess_inv0: :, : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | cg | function | x0: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | cobyla | function | x0: :, lower: :, upper: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | dogleg | function | x0: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | lbfgsb | function | x0: :, lower: :, upper: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | linear_constraint | function | matrix: :, :, lower: :, upper: :, keep_feasible: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | minimize | function | x0: :, initial_simplex: :, :, direc: :, :, hess_inv0: :, :, lower: :, upper: :, constraint_lower: :, constraint_upper: :, constraint_keep_feasible: :, bounds_keep_feasible: :, constraint_objects: :, objective_finite_diff_rel_step: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | nelder_mead | function | x0: :, initial_simplex: :, :, lower: :, upper: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | newton_cg | function | x0: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | powell | function | x0: :, direc: :, :, lower: :, upper: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | slsqp | function | x0: :, lower: :, upper: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | tnc | function | x0: :, lower: :, upper: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | trust_constr | function | x0: :, lower: :, upper: :, constraint_lower: :, constraint_upper: :, constraint_keep_feasible: :, bounds_keep_feasible: :, constraint_objects: :, objective_finite_diff_rel_step: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | trust_exact | function | x0: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | trust_krylov | function | x0: : |
| [src/optimize/minimize.f90](../src/optimize/minimize.f90) | scifort_optimize_minimize | trust_ncg | function | x0: : |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | bounded | function |  |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | bracket | function |  |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | bracket_minimum | generic |  |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | bracket_minimum_vectorized | generic |  |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | bracket_minimum_vectorized_args_into | generic |  |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | bracket_minimum_vectorized_indexed_args_into | subroutine | xm0: .., args: :, res: .., xl0: .., xr0: .., xmin: .., xmax: .., factor: .. |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | bracket_minimum_vectorized_into | subroutine | xm0: .., res: .., xl0: .., xr0: .., xmin: .., xmax: .., factor: .., args: .., args_list: :, typed_args: : |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | brent | function | bracket: : |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | find_minimum | generic |  |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | find_minimum_vectorized | generic |  |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | find_minimum_vectorized_args_into | generic |  |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | find_minimum_vectorized_indexed_args_into | subroutine | bracket: .., args: :, res: .., xatol: .., xrtol: .., fatol: .., frtol: .. |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | find_minimum_vectorized_into | subroutine | bracket: .., res: .., xatol: .., xrtol: .., fatol: .., frtol: .., args: .., args_list: :, typed_args: : |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | golden | function | bracket: : |
| [src/optimize/minimize_scalar.f90](../src/optimize/minimize_scalar.f90) | scifort_optimize_minimize_scalar | minimize_scalar | function | bracket: :, bounds: : |
| [src/optimize/nonlin.f90](../src/optimize/nonlin.f90) | scifort_optimize_nonlin | solve_krylov_root | subroutine | x0: :, x: :, fvec: :, inner_m_diag: :, inner_m_diag_rank_one_right: :, inner_m_diag_rank_two_right: :, :, inner_m_diag_rank_two_symmetric_base: :, inner_m_diag_rank_two_nonsymmetric_base: : |
| [src/optimize/nonlin.f90](../src/optimize/nonlin.f90) | scifort_optimize_nonlin | solve_nonlin_root | subroutine | x0: :, x: :, fvec: : |
| [src/optimize/quadratic_assignment.f90](../src/optimize/quadratic_assignment.f90) | scifort_optimize_quadratic_assignment | quadratic_assignment | function | a: :, :, b: :, :, partial_match: :, :, partial_guess: :, :, p0: :, : |
| [src/optimize/quadratic_assignment.f90](../src/optimize/quadratic_assignment.f90) | scifort_optimize_quadratic_assignment | quadratic_assignment_score | function | a: :, :, b: :, :, col_ind: : |
| [src/optimize/root.f90](../src/optimize/root.f90) | scifort_optimize_root | anderson | function | x0: : |
| [src/optimize/root.f90](../src/optimize/root.f90) | scifort_optimize_root | broyden1 | function | x0: : |
| [src/optimize/root.f90](../src/optimize/root.f90) | scifort_optimize_root | broyden2 | function | x0: : |
| [src/optimize/root.f90](../src/optimize/root.f90) | scifort_optimize_root | diagbroyden | function | x0: : |
| [src/optimize/root.f90](../src/optimize/root.f90) | scifort_optimize_root | excitingmixing | function | x0: : |
| [src/optimize/root.f90](../src/optimize/root.f90) | scifort_optimize_root | fsolve | function | x0: :, band: :, diag: : |
| [src/optimize/root.f90](../src/optimize/root.f90) | scifort_optimize_root | linearmixing | function | x0: : |
| [src/optimize/root.f90](../src/optimize/root.f90) | scifort_optimize_root | newton_krylov | function | x0: :, inner_m_diag: :, inner_m_diag_rank_one_right: :, inner_m_diag_rank_two_right: :, :, inner_m_diag_rank_two_symmetric_base: :, inner_m_diag_rank_two_nonsymmetric_base: : |
| [src/optimize/root.f90](../src/optimize/root.f90) | scifort_optimize_root | root | function | x0: :, band: :, diag: :, inner_m_diag: :, inner_m_diag_rank_one_right: :, inner_m_diag_rank_two_right: :, :, inner_m_diag_rank_two_symmetric_base: :, inner_m_diag_rank_two_nonsymmetric_base: : |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | bisect | function |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | bracket_root | generic |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | bracket_root_vectorized | generic |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | bracket_root_vectorized_args_into | generic |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | bracket_root_vectorized_indexed_args_into | subroutine | xl0: .., args: :, res: .., xr0: .., xmin: .., xmax: .., factor: .. |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | bracket_root_vectorized_into | subroutine | xl0: .., res: .., xr0: .., xmin: .., xmax: .., factor: .., args: .., args_list: :, typed_args: : |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | brenth | function |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | brentq | function |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | find_root | generic |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | find_root_vectorized | generic |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | find_root_vectorized_args_into | generic |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | find_root_vectorized_indexed_args_into | subroutine | bracket: .., args: :, res: .., xatol: .., xrtol: .., fatol: .., frtol: .. |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | find_root_vectorized_into | subroutine | bracket: .., res: .., xatol: .., xrtol: .., fatol: .., frtol: .., args: .., args_list: :, typed_args: : |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | newton | function |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | ridder | function |  |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | root_scalar | function | bracket: : |
| [src/optimize/root_scalar.f90](../src/optimize/root_scalar.f90) | scifort_optimize_root_scalar | toms748 | function |  |
| [src/optimize/shgo.f90](../src/optimize/shgo.f90) | scifort_optimize_shgo | shgo_constraint_blocks_valid | function | constraints: : |
| [src/optimize/shgo.f90](../src/optimize/shgo.f90) | scifort_optimize_shgo | shgo_core | function | bounds: :, :, linear_a: :, :, linear_lb: :, linear_ub: :, nonlinear_lb: :, nonlinear_ub: :, constraints: : |
| [src/optimize/shgo_minimize.f90](../src/optimize/shgo_minimize.f90) | scifort_optimize_shgo_minimize | shgo | function | bounds: :, :, linear_a: :, :, linear_lb: :, linear_ub: :, nonlinear_lb: :, nonlinear_ub: :, constraints: : |
| [src/optimize/wolfe.f90](../src/optimize/wolfe.f90) | scifort_optimize_wolfe | scalar_search_wolfe1 | subroutine |  |
| [src/optimize/wolfe.f90](../src/optimize/wolfe.f90) | scifort_optimize_wolfe | scalar_search_wolfe2 | subroutine |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | c_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | cg_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | h_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | he_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | j_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | js_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | l_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | la_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | p_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | ps_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | s_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | t_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | ts_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | u_roots | generic |  |
| [src/special/orthogonal_roots.f90](../src/special/orthogonal_roots.f90) | scifort_orthogonal_roots | us_roots | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | boxcox_llf | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | boxcox_llf_all | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | boxcox_llf_keepdims | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | yeojohnson_llf | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | yeojohnson_llf_all | generic |  |
| [src/stats/power_transform_1_8.f90](../src/stats/power_transform_1_8.f90) | scifort_power_transform_1_8 | yeojohnson_llf_keepdims | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | boxcox_llf | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | boxcox_llf_all | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | boxcox_llf_keepdims | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | yeojohnson_llf | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | yeojohnson_llf_all | generic |  |
| [src/stats/power_transform_9_15.f90](../src/stats/power_transform_9_15.f90) | scifort_power_transform_9_15 | yeojohnson_llf_keepdims | generic |  |
| [src/stats/power_transform_engine.f90](../src/stats/power_transform_engine.f90) | scifort_power_transform_engine | boxcox_llf_all_assumed_rank | function | data: .. |
| [src/stats/power_transform_engine.f90](../src/stats/power_transform_engine.f90) | scifort_power_transform_engine | boxcox_llf_reduce_assumed_rank | subroutine | data: .., reduced: :, out_shape: : |
| [src/stats/power_transform_engine.f90](../src/stats/power_transform_engine.f90) | scifort_power_transform_engine | yeojohnson_llf_all_assumed_rank | function | data: .. |
| [src/stats/power_transform_engine.f90](../src/stats/power_transform_engine.f90) | scifort_power_transform_engine | yeojohnson_llf_reduce_assumed_rank | subroutine | data: .., reduced: :, out_shape: : |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | alpha_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | anglit_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | arcsine_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | argus_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | bernoulli_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | beta_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | betabinom_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | betanbinom_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | betaprime_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | binomial_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | boltzmann_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | bradford_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | burr12_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | burr_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | cauchy_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | chi2_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | chi_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | cosine_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | crystalball_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | dgamma_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | dlaplace_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | dpareto_lognorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | dweibull_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | erlang_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | exponential_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | exponnorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | exponpow_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | exponweib_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | f_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | fatiguelife_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | fisk_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | foldcauchy_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | foldnorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | gamma_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | gausshyper_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | genexpon_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | genextreme_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | gengamma_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | genhalflogistic_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | genhyperbolic_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | geninvgauss_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | genlogistic_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | gennorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | genpareto_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | geometric_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | gibrat_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | gompertz_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | gumbel_l_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | gumbel_r_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | halfcauchy_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | halfgennorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | halflogistic_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | halfnorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | hypergeom_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | hypsecant_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | invgamma_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | invgauss_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | invweibull_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | irwinhall_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | jf_skew_t_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | johnsonsb_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | johnsonsu_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | kappa3_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | kappa4_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | ksone_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | kstwo_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | kstwobign_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | landau_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | laplace_asymmetric_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | laplace_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | levy_l_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | levy_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | levy_stable_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | loggamma_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | logistic_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | loglaplace_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | lognormal_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | logser_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | loguniform_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | lomax_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | maxwell_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | mielke_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | moyal_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | nakagami_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | ncf_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | nchypergeom_fisher_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | nct_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | ncx2_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | negative_binomial_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | nhypergeom_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | normal_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | norminvgauss_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | pareto_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | pearson3_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | planck_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | poisson_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | powerlaw_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | powerlognorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | powernorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | randint_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | rayleigh_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | rdist_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | recipinvgauss_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | rel_breitwigner_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | rice_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | semicircular_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | skellam_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | skewcauchy_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | skewnorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | studentized_range_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | t_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | trapezoid_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | triang_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | truncexpon_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | truncnorm_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | truncpareto_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | truncweibull_min_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | tukeylambda_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | uniform_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | vonmises_line_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | vonmises_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | wald_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | weibull_max_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | weibull_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | wrapcauchy_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | yulesimon_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | zipf_rvs | function |  |
| [src/random_variates.f90](../src/random_variates.f90) | scifort_random_variates | zipfian_rvs | function |  |
| [src/stats/sample_distance.f90](../src/stats/sample_distance.f90) | scifort_sample_distance | energy_distance | function | u_values: :, v_values: :, u_weights: :, v_weights: : |
| [src/stats/sample_distance.f90](../src/stats/sample_distance.f90) | scifort_sample_distance | wasserstein_distance | function | u_values: :, v_values: :, u_weights: :, v_weights: : |
| [src/stats/sample_distance.f90](../src/stats/sample_distance.f90) | scifort_sample_distance | wasserstein_distance_nd | generic |  |
| [src/stats/sensitivity_analysis.f90](../src/stats/sensitivity_analysis.f90) | scifort_sensitivity_analysis | sobol_indices | generic |  |
| [src/stats/sensitivity_analysis.f90](../src/stats/sensitivity_analysis.f90) | scifort_sensitivity_analysis | sobol_uniform_distribution | function |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | coherence | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | csd | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | periodogram | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | spectrogram | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | stft | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | welch | generic |  |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | band_multiple_coherence_matrix | function | bands: :, : |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | band_multiple_coherence_tf_matrix | function | bands: :, : |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | band_partial_coherence_matrix | function | bands: :, : |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | band_partial_coherence_tf_matrix | function | bands: :, : |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | integrate_spectral_bands | function | bands: :, : |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | integrate_tf_spectral_bands | function | bands: :, : |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | multitaper_band_multiple_coherence | generic |  |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | multitaper_band_partial_coherence | generic |  |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | multitaper_tf_band_multiple_coherence | generic |  |
| [src/signal_band_coherence.f90](../src/signal_band_coherence.f90) | scifort_signal_band_coherence | multitaper_tf_band_partial_coherence | generic |  |
| [src/signal_band_stop_obj.f90](../src/signal_band_stop_obj.f90) | scifort_signal_band_stop_obj | band_stop_obj | function | passb: 2, stopb: 2 |
| [src/signal_canonical_block_selection.f90](../src/signal_canonical_block_selection.f90) | scifort_signal_canonical_block_selection | select_canonical_block_length | function |  |
| [src/signal_canonical_block_selection.f90](../src/signal_canonical_block_selection.f90) | scifort_signal_canonical_block_selection | select_canonical_influence_block_length | function | group_a: :, group_b: :, conditioned_on: :, bands: :, : |
| [src/signal_canonical_bootstrap.f90](../src/signal_canonical_bootstrap.f90) | scifort_signal_canonical_bootstrap | canonical_moving_block_bootstrap | function | group_a: :, group_b: :, conditioned_on: :, bands: :, : |
| [src/signal_canonical_bootstrap.f90](../src/signal_canonical_bootstrap.f90) | scifort_signal_canonical_bootstrap | multitaper_canonical_moving_block_bootstrap | generic |  |
| [src/signal_canonical_coherence.f90](../src/signal_canonical_coherence.f90) | scifort_signal_canonical_coherence | band_canonical_coherence_matrix | function | bands: :, :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_canonical_coherence.f90](../src/signal_canonical_coherence.f90) | scifort_signal_canonical_coherence | band_canonical_coherence_tf_matrix | function | bands: :, :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_canonical_coherence.f90](../src/signal_canonical_coherence.f90) | scifort_signal_canonical_coherence | canonical_coherence_matrix | function | group_a: :, group_b: :, conditioned_on: : |
| [src/signal_canonical_coherence.f90](../src/signal_canonical_coherence.f90) | scifort_signal_canonical_coherence | canonical_coherence_tf_matrix | function | group_a: :, group_b: :, conditioned_on: : |
| [src/signal_canonical_coherence.f90](../src/signal_canonical_coherence.f90) | scifort_signal_canonical_coherence | multitaper_band_canonical_coherence | generic |  |
| [src/signal_canonical_coherence.f90](../src/signal_canonical_coherence.f90) | scifort_signal_canonical_coherence | multitaper_canonical_coherence | generic |  |
| [src/signal_canonical_coherence.f90](../src/signal_canonical_coherence.f90) | scifort_signal_canonical_coherence | multitaper_tf_band_canonical_coherence | generic |  |
| [src/signal_canonical_coherence.f90](../src/signal_canonical_coherence.f90) | scifort_signal_canonical_coherence | multitaper_tf_canonical_coherence | generic |  |
| [src/signal_canonical_jackknife.f90](../src/signal_canonical_jackknife.f90) | scifort_signal_canonical_jackknife | canonical_block_jackknife | function | group_a: :, group_b: :, conditioned_on: :, bands: :, : |
| [src/signal_canonical_jackknife.f90](../src/signal_canonical_jackknife.f90) | scifort_signal_canonical_jackknife | canonical_window_jackknife | function | group_a: :, group_b: :, conditioned_on: :, bands: :, : |
| [src/signal_canonical_jackknife.f90](../src/signal_canonical_jackknife.f90) | scifort_signal_canonical_jackknife | multitaper_canonical_block_jackknife | generic |  |
| [src/signal_canonical_jackknife.f90](../src/signal_canonical_jackknife.f90) | scifort_signal_canonical_jackknife | multitaper_canonical_window_jackknife | generic |  |
| [src/signal_canonical_subspace_tracking.f90](../src/signal_canonical_subspace_tracking.f90) | scifort_signal_canonical_subspace_tracking | track_canonical_subspaces | generic |  |
| [src/signal_canonical_tracking.f90](../src/signal_canonical_tracking.f90) | scifort_signal_canonical_tracking | track_canonical_modes | generic |  |
| [src/signal_clti.f90](../src/signal_clti.f90) | scifort_signal_clti | clti | generic |  |
| [src/signal_deconvolve.f90](../src/signal_deconvolve.f90) | scifort_signal_deconvolve | deconvolve | generic |  |
| [src/signal_denoise.f90](../src/signal_denoise.f90) | scifort_signal_denoise | medfilt | generic |  |
| [src/signal_denoise.f90](../src/signal_denoise.f90) | scifort_signal_denoise | medfilt2d | generic |  |
| [src/signal_denoise.f90](../src/signal_denoise.f90) | scifort_signal_denoise | wiener | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | group_delay_sos | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | group_delay_zpk | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dimpulse_sos | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dlsim_sos | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dlsim_sos_bank | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dstep_sos | generic |  |
| [src/signal_dlti.f90](../src/signal_dlti.f90) | scifort_signal_dlti | dlti | generic |  |
| [src/signal_envelope.f90](../src/signal_envelope.f90) | scifort_signal_envelope | envelope | generic |  |
| [src/signal_envelope.f90](../src/signal_envelope.f90) | scifort_signal_envelope | envelope_into | generic |  |
| [src/signal_fir_advanced.f90](../src/signal_fir_advanced.f90) | scifort_signal_fir_advanced | firls | function | bands: :, desired: :, weight: : |
| [src/signal_fir_advanced.f90](../src/signal_fir_advanced.f90) | scifort_signal_fir_advanced | firwin2 | function | freq: :, gain: :, window_coefficients: :, window_values: : |
| [src/signal_fir_advanced.f90](../src/signal_fir_advanced.f90) | scifort_signal_fir_advanced | minimum_phase | function | h: : |
| [src/signal_fixed_taper_spectrogram.f90](../src/signal_fixed_taper_spectrogram.f90) | scifort_signal_fixed_taper_spectrogram | fixed_taper_spectral_matrix_spectrogram | generic |  |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | band_group_coherence_matrix | function | bands: :, :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | band_group_coherence_tf_matrix | function | bands: :, :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | group_coherence_matrix | function | group_a: :, group_b: :, conditioned_on: : |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | group_coherence_tf_matrix | function | group_a: :, group_b: :, conditioned_on: : |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | multitaper_band_group_coherence | generic |  |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | multitaper_group_coherence | generic |  |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | multitaper_tf_band_group_coherence | generic |  |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | multitaper_tf_group_coherence | generic |  |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | lombscargle | function | x: :, y: :, freqs: :, weights: : |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | lombscargle_amplitude | function | x: :, y: :, freqs: :, weights: : |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | lombscargle_harmonic_fit | function | x: :, y: :, freqs: :, weights: : |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | lombscargle_harmonic_fit_batch | function | y: :, : |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | lombscargle_harmonic_fit_prepared | function | y: : |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | lombscargle_harmonic_predict | function | xnew: : |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | lombscargle_harmonic_predict_std | function | xnew: : |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | lombscargle_harmonic_prepare | function | x: :, freqs: :, weights: : |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | lombscargle_multiharmonic | function | x: :, y: :, freqs: :, weights: : |
| [src/signal_irregular.f90](../src/signal_irregular.f90) | scifort_signal_irregular | vectorstrength | generic |  |
| [src/signal_irregular_nd.f90](../src/signal_irregular_nd.f90) | scifort_signal_irregular_nd | lombscargle_amplitude_into | subroutine | x: :, y: .., freqs: :, result: .., weights: :, weights_nd: .. |
| [src/signal_irregular_nd.f90](../src/signal_irregular_nd.f90) | scifort_signal_irregular_nd | lombscargle_into | subroutine | x: :, y: .., freqs: :, result: .., weights: :, weights_nd: .. |
| [src/signal_irregular_nd.f90](../src/signal_irregular_nd.f90) | scifort_signal_irregular_nd | lombscargle_plan_amplitude_into | subroutine | y: .., result: .. |
| [src/signal_irregular_nd.f90](../src/signal_irregular_nd.f90) | scifort_signal_irregular_nd | lombscargle_plan_into | subroutine | y: .., result: .. |
| [src/signal_multiple_coherence.f90](../src/signal_multiple_coherence.f90) | scifort_signal_multiple_coherence | multiple_coherence_matrix | function |  |
| [src/signal_multiple_coherence.f90](../src/signal_multiple_coherence.f90) | scifort_signal_multiple_coherence | multiple_coherence_tf_matrix | function |  |
| [src/signal_multiple_coherence.f90](../src/signal_multiple_coherence.f90) | scifort_signal_multiple_coherence | multitaper_multiple_coherence | generic |  |
| [src/signal_multiple_coherence.f90](../src/signal_multiple_coherence.f90) | scifort_signal_multiple_coherence | multitaper_tf_multiple_coherence | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_coherence | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_cross_spectrogram | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_csd | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_effective_tapers | function | weights: : |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_harmonic_ftest | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_harmonic_scan | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_noise_floor | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_noise_floor_spectrogram | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_psd | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_psd_ci | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_spectral_matrix | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_spectral_matrix_spectrogram | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_spectrogram | generic |  |
| [src/signal_multitaper.f90](../src/signal_multitaper.f90) | scifort_signal_multitaper | multitaper_tf_coherence | generic |  |
| [src/signal_partial_coherence.f90](../src/signal_partial_coherence.f90) | scifort_signal_partial_coherence | multitaper_partial_coherence | generic |  |
| [src/signal_partial_coherence.f90](../src/signal_partial_coherence.f90) | scifort_signal_partial_coherence | multitaper_tf_partial_coherence | generic |  |
| [src/signal_partial_coherence.f90](../src/signal_partial_coherence.f90) | scifort_signal_partial_coherence | partial_coherence_matrix | function |  |
| [src/signal_partial_coherence.f90](../src/signal_partial_coherence.f90) | scifort_signal_partial_coherence | partial_coherence_tf_matrix | function |  |
| [src/signal_peak_excursion.f90](../src/signal_peak_excursion.f90) | scifort_signal_peak_excursion | peak_detect | subroutine | x: :, imx: :, mx: :, imn: :, mn: : |
| [src/signal_sequences.f90](../src/signal_sequences.f90) | scifort_signal_sequences | max_len_seq | function | state: :, taps: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | gauss_spline | function |  |
| [src/signal_stft_dual.f90](../src/signal_stft_dual.f90) | scifort_signal_stft_dual | closest_stft_dual_window | generic |  |
| [src/signal_var1_taper_spectrum.f90](../src/signal_var1_taper_spectrum.f90) | scifort_signal_var1_taper_spectrum | var1_expected_taper_spectrum | function | a: :, :, innovation_covariance: :, :, taper: :, frequencies: : |
| [src/signal_varp_canonical_target.f90](../src/signal_varp_canonical_target.f90) | scifort_signal_varp_canonical_target | varp_expected_band_canonical_coherence | function | a: :, :, :, innovation_covariance: :, :, taper: :, bands: :, :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_varp_canonical_target.f90](../src/signal_varp_canonical_target.f90) | scifort_signal_varp_canonical_target | varp_expected_canonical_coherence | function | a: :, :, :, innovation_covariance: :, :, taper: :, frequencies: :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_varp_multitaper_target.f90](../src/signal_varp_multitaper_target.f90) | scifort_signal_varp_multitaper_target | varp_expected_band_multitaper_canonical_coherence | function | a: :, :, :, innovation_covariance: :, :, tapers: :, :, bands: :, :, group_a: :, group_b: :, conditioned_on: :, taper_weights: : |
| [src/signal_varp_multitaper_target.f90](../src/signal_varp_multitaper_target.f90) | scifort_signal_varp_multitaper_target | varp_expected_band_multitaper_spectrum | function | a: :, :, :, innovation_covariance: :, :, tapers: :, :, bands: :, :, taper_weights: : |
| [src/signal_varp_multitaper_target.f90](../src/signal_varp_multitaper_target.f90) | scifort_signal_varp_multitaper_target | varp_expected_multitaper_canonical_coherence | function | a: :, :, :, innovation_covariance: :, :, tapers: :, :, frequencies: :, group_a: :, group_b: :, conditioned_on: :, taper_weights: : |
| [src/signal_varp_multitaper_target.f90](../src/signal_varp_multitaper_target.f90) | scifort_signal_varp_multitaper_target | varp_expected_multitaper_spectrum | function | a: :, :, :, innovation_covariance: :, :, tapers: :, :, frequencies: :, taper_weights: : |
| [src/signal_varp_taper_spectrum.f90](../src/signal_varp_taper_spectrum.f90) | scifort_signal_varp_taper_spectrum | varp_expected_band_taper_spectrum | function | a: :, :, :, innovation_covariance: :, :, taper: :, bands: :, : |
| [src/signal_varp_taper_spectrum.f90](../src/signal_varp_taper_spectrum.f90) | scifort_signal_varp_taper_spectrum | varp_expected_taper_spectrum | function | a: :, :, :, innovation_covariance: :, :, taper: :, frequencies: : |
| [src/special.f90](../src/special.f90) | scifort_special | dawsn | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | digamma | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | erf | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | erfc | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | erfcx | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | erfi | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | exp1 | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | expi | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | expm1 | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | fresnel | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | iv | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | ive | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | ivp | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | jn | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | jv | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | jve | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | jvp | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | kv | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | kve | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | kvp | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | log1p | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | log_ndtr | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | ndtr | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | psi | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | shichi | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | sici | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | spherical_in | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | spherical_jn | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | spherical_kn | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | spherical_yn | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | xlog1py | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | xlogy | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | yv | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | yve | generic |  |
| [src/special.f90](../src/special.f90) | scifort_special | yvp | generic |  |
| [src/special/reductions_high_rank.f90](../src/special/reductions_high_rank.f90) | scifort_special_reductions_high_rank | logsumexp | generic |  |
| [src/special/reductions_high_rank.f90](../src/special/reductions_high_rank.f90) | scifort_special_reductions_high_rank | logsumexp_signed | generic |  |
| [src/special/reductions_high_rank_weighted_11_15.f90](../src/special/reductions_high_rank_weighted_11_15.f90) | scifort_special_reductions_high_rank_weighted_11_15 | logsumexp | generic |  |
| [src/special/reductions_high_rank_weighted_11_15.f90](../src/special/reductions_high_rank_weighted_11_15.f90) | scifort_special_reductions_high_rank_weighted_11_15 | logsumexp_signed | generic |  |
| [src/special/reductions_high_rank_weighted_6_10.f90](../src/special/reductions_high_rank_weighted_6_10.f90) | scifort_special_reductions_high_rank_weighted_6_10 | logsumexp | generic |  |
| [src/special/reductions_high_rank_weighted_6_10.f90](../src/special/reductions_high_rank_weighted_6_10.f90) | scifort_special_reductions_high_rank_weighted_6_10 | logsumexp_signed | generic |  |
| [src/special/reductions_high_rank_weighted_support.f90](../src/special/reductions_high_rank_weighted_support.f90) | scifort_special_reductions_high_rank_weighted_support | drop_dimension_shape | subroutine | xshape: :, outshape: size(xshape) - 1 |

## Audit-only syntax projections

- `src/bayes_mvs.f90`: assumed_rank, select_rank_all_branches
- `src/c_api/generated/ndimage_generic_bridge.f90`: assumed_rank, select_rank_all_branches
- `src/c_api/generated/ndimage_grey_bridge.f90`: assumed_rank
- `src/c_api/generated/ndimage_morphology_bridge.f90`: assumed_rank
- `src/c_api/generated/ndimage_order_bridge.f90`: assumed_rank
- `src/c_api/generated/ndimage_vectorized_bridge.f90`: assumed_rank
- `src/c_api/generated/spline_nd_bridge.f90`: assumed_rank
- `src/c_api/spline_nd_tensor_transport.f90`: assumed_rank
- `src/descriptive_circular_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches
- `src/descriptive_entropy_1_8.f90`: assumed_rank
- `src/descriptive_entropy_9_15.f90`: assumed_rank
- `src/descriptive_entropy_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches
- `src/descriptive_expectile_sigmaclip.f90`: assumed_rank, select_rank_all_branches, select_rank_association
- `src/descriptive_frequency_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches, select_rank_association
- `src/descriptive_highrank_means.f90`: assumed_rank, select_rank_all_branches, select_rank_association
- `src/descriptive_highrank_stats_engine.f90`: assumed_rank, select_rank_all_branches, select_rank_association
- `src/descriptive_highrank_weights_10_15.f90`: assumed_rank
- `src/descriptive_highrank_weights_4_9.f90`: assumed_rank
- `src/descriptive_kstat_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches, select_rank_association
- `src/descriptive_lmoment_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches, select_rank_association
- `src/descriptive_lowrank.f90`: quiet_error_stop
- `src/descriptive_proportion_trim_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches, select_rank_association
- `src/descriptive_rank_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches
- `src/descriptive_standardize_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches, select_rank_association
- `src/descriptive_summary_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches, select_rank_association
- `src/descriptive_trimmed_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches, select_rank_association
- `src/descriptive_weighted_engine.f90`: assumed_rank, select_rank_all_branches, select_rank_association
- `src/fft.f90`: assumed_rank
- `src/fftlog.f90`: assumed_rank
- `src/integrate/bdf_complex.f90`: recursive_elemental_prefix
- `src/integrate/ivp.f90`: assumed_rank, select_rank_all_branches
- `src/integrate/ivp_complex.f90`: assumed_rank, recursive_elemental_prefix, select_rank_all_branches
- `src/integrate/odeint.f90`: assumed_rank, select_rank_all_branches
- `src/interpolate_clough_tocher.f90`: multiple_type_bound_bindings
- `src/interpolate_legacy.f90`: multiple_type_bound_bindings
- `src/interpolate_piecewise.f90`: multiple_type_bound_bindings
- `src/interpolate_rbf.f90`: multiple_type_bound_bindings
- `src/interpolate_regular_grid.f90`: assumed_rank, select_rank_all_branches
- `src/interpolate_scattered.f90`: multiple_type_bound_bindings
- `src/math.f90`: recursive_elemental_prefix
- `src/ndimage.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_chamfer.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_distance.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_measurements.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_morphology.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_watershed.f90`: assumed_rank, select_rank_all_branches
- `src/optimize/elementwise_batch.f90`: assumed_rank, select_rank_all_branches
- `src/optimize/minimize_scalar.f90`: assumed_rank, select_rank_all_branches
- `src/optimize/root_scalar.f90`: assumed_rank, select_rank_all_branches
- `src/signal_convolve_nd.f90`: assumed_rank
- `src/signal_czt_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_envelope.f90`: assumed_rank, select_rank_all_branches
- `src/signal_fftconvolve.f90`: assumed_rank
- `src/signal_filtfilt_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_hilbert_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_irregular_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_istft_nd.f90`: assumed_rank
- `src/signal_lfilter.f90`: assumed_rank
- `src/signal_multirate_nd_into.f90`: assumed_rank, select_rank_all_branches
- `src/signal_relative_extrema.f90`: assumed_rank, select_rank_all_branches
- `src/signal_savgol.f90`: assumed_rank
- `src/signal_short_time_fft.f90`: multiple_type_bound_bindings
- `src/signal_sos.f90`: assumed_rank
- `src/signal_spectral_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_spline_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_timefreq_nd.f90`: assumed_rank
- `src/sparse_coo_nd.f90`: assumed_rank, select_rank_all_branches
- `src/sparse_coo_nd_complex.f90`: assumed_rank, select_rank_all_branches
- `src/spatial_transform_nd.f90`: assumed_rank, select_rank_all_branches
- `src/special/bessel_complex.f90`: recursive_elemental_prefix
- `src/special/bessel_jy.f90`: recursive_elemental_prefix
- `src/special/bessel_k.f90`: recursive_elemental_prefix
- `src/special/bessel_order.f90`: recursive_elemental_prefix
- `src/special/hankel.f90`: recursive_elemental_prefix, two_argument_atan
- `src/special/reductions_high_rank_weighted_11_15.f90`: assumed_rank
- `src/special/reductions_high_rank_weighted_6_10.f90`: assumed_rank
- `src/special/reductions_high_rank_weighted_support.f90`: assumed_rank, select_rank_all_branches
- `src/special/reductions_low.f90`: assumed_rank, select_rank_all_branches
- `src/stats/foldcauchy.f90`: two_argument_atan
- `src/stats/power_transform_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches
- `src/stats/probability_plot.f90`: quiet_error_stop
- `src/stats/qmc_sobol_data.f90`: integer_literal_values_omitted
- `src/stats/sample_distance.f90`: quiet_error_stop
- `src/stats/skewcauchy.f90`: two_argument_atan

## Inspection errors

None.

The JSON companion contains every inspected export, observed symbols and source hashes.
