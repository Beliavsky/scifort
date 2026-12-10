# Public API coverage candidates

All module-level public exports inventoried from native src/**/*.f90, excluding src/c_api; src/c_api supplies observed C entry points/call paths.

Incomplete: true

| Classification | Count |
| --- | ---: |
| configured | 203 |
| reachable_from_c | 2245 |
| candidate | 1845 |
| unresolved_export | 5098 |
| source_errors | 25 |
| public_exports | 9391 |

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
| [src/binned_statistic.f90](../src/binned_statistic.f90) | scifort_binned_statistic | binned_statistic | function | x: :, values: :, range: 2, bin_edges: : |
| [src/binned_statistic.f90](../src/binned_statistic.f90) | scifort_binned_statistic | binned_statistic_2d | function | x: :, y: :, values: :, bins: :, range: 2, 2, x_edges: :, y_edges: : |
| [src/binned_statistic.f90](../src/binned_statistic.f90) | scifort_binned_statistic | binned_statistic_dd | function | sample: :, :, values: :, bins: :, range: :, :, bin_edges: :, :, edge_counts: : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | average | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | centroid | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | complete | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | cophenetic_correlation | function | z: :, :, y: : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | cophenetic_distances | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | correspond | function | z: :, :, y: : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | cut_tree | function | z: :, :, n_clusters: :, height: : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | dendrogram | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | fcluster | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | fcluster_distance | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | fcluster_inconsistent | function | z: :, :, r: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | fcluster_maxclust | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | fcluster_maxclust_monocrit | function | z: :, :, criterion: : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | fcluster_monocrit | function | z: :, :, criterion: : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | fclusterdata | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | from_mlab_linkage | function | mlab: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | inconsistent | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | is_isomorphic | function | labels1: :, labels2: : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | is_monotonic | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | is_valid_im | function | r: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | is_valid_linkage | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | leaders | function | z: :, :, labels: : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | leaves_list | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | linkage | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | maxdists | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | maxinconsts | function | z: :, :, r: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | maxrstat | function | z: :, :, r: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | median | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | num_obs_linkage | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | optimal_leaf_ordering | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | single | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | to_mlab_linkage | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | to_tree | function | z: :, : |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | ward | generic |  |
| [src/cluster_hierarchy.f90](../src/cluster_hierarchy.f90) | scifort_cluster_hierarchy | weighted | generic |  |
| [src/cluster_vq.f90](../src/cluster_vq.f90) | scifort_cluster_vq | kmeans | generic |  |
| [src/cluster_vq.f90](../src/cluster_vq.f90) | scifort_cluster_vq | kmeans2 | generic |  |
| [src/cluster_vq.f90](../src/cluster_vq.f90) | scifort_cluster_vq | vq | generic |  |
| [src/cluster_vq.f90](../src/cluster_vq.f90) | scifort_cluster_vq | whiten | generic |  |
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
| [src/descriptive_frequency_1_8.f90](../src/descriptive_frequency_1_8.f90) | scifort_descriptive_frequency_1_8 | percentileofscore | generic |  |
| [src/descriptive_frequency_1_8.f90](../src/descriptive_frequency_1_8.f90) | scifort_descriptive_frequency_1_8 | scoreatpercentile | generic |  |
| [src/descriptive_frequency_1_8.f90](../src/descriptive_frequency_1_8.f90) | scifort_descriptive_frequency_1_8 | scoreatpercentile_all | generic |  |
| [src/descriptive_frequency_9_15.f90](../src/descriptive_frequency_9_15.f90) | scifort_descriptive_frequency_9_15 | percentileofscore | generic |  |
| [src/descriptive_frequency_9_15.f90](../src/descriptive_frequency_9_15.f90) | scifort_descriptive_frequency_9_15 | scoreatpercentile | generic |  |
| [src/descriptive_frequency_9_15.f90](../src/descriptive_frequency_9_15.f90) | scifort_descriptive_frequency_9_15 | scoreatpercentile_all | generic |  |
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
| [src/descriptive_lmoment_1_8.f90](../src/descriptive_lmoment_1_8.f90) | scifort_descriptive_lmoment_1_8 | lmoment | generic |  |
| [src/descriptive_lmoment_1_8.f90](../src/descriptive_lmoment_1_8.f90) | scifort_descriptive_lmoment_1_8 | lmoment_all | generic |  |
| [src/descriptive_lmoment_1_8.f90](../src/descriptive_lmoment_1_8.f90) | scifort_descriptive_lmoment_1_8 | lmoment_keepdims | generic |  |
| [src/descriptive_lmoment_9_15.f90](../src/descriptive_lmoment_9_15.f90) | scifort_descriptive_lmoment_9_15 | lmoment | generic |  |
| [src/descriptive_lmoment_9_15.f90](../src/descriptive_lmoment_9_15.f90) | scifort_descriptive_lmoment_9_15 | lmoment_all | generic |  |
| [src/descriptive_lmoment_9_15.f90](../src/descriptive_lmoment_9_15.f90) | scifort_descriptive_lmoment_9_15 | lmoment_keepdims | generic |  |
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
| [src/goodness_of_fit.f90](../src/goodness_of_fit.f90) | scifort_goodness_of_fit | kstest | generic |  |
| [src/hypothesis_extended.f90](../src/hypothesis_extended.f90) | scifort_hypothesis_extended | chisquare | function | f_obs: :, f_exp: : |
| [src/hypothesis_extended.f90](../src/hypothesis_extended.f90) | scifort_hypothesis_extended | make_sample_group | function | values: : |
| [src/hypothesis_extended.f90](../src/hypothesis_extended.f90) | scifort_hypothesis_extended | power_divergence_named | function | f_obs: :, f_exp: : |
| [src/integrate.f90](../src/integrate.f90) | scifort_integrate | solve_ivp | generic |  |
| [src/integrate/bdf.f90](../src/integrate/bdf.f90) | scifort_integrate_bdf | bdf_advance | subroutine | y_new: :, dense_d: :, :, f_new_out: :, atol_vector: :, jac_sparsity: :, :, rtol_vector: : |
| [src/integrate/bdf.f90](../src/integrate/bdf.f90) | scifort_integrate_bdf | bdf_dense_state | subroutine | d: :, :, yq: : |
| [src/integrate/bdf.f90](../src/integrate/bdf.f90) | scifort_integrate_bdf | bdf_initialize | subroutine | y: :, f: :, atol_vector: :, jac_matrix: :, :, jac_sparsity: :, :, rtol_vector: : |
| [src/integrate/bdf_complex.f90](../src/integrate/bdf_complex.f90) | scifort_integrate_bdf_complex | bdf_complex_advance | subroutine | y_new: :, dense_d: :, :, atol_vector: :, jac_sparsity: :, :, rtol_vector: : |
| [src/integrate/bdf_complex.f90](../src/integrate/bdf_complex.f90) | scifort_integrate_bdf_complex | bdf_complex_dense_state | subroutine | d: :, :, yq: : |
| [src/integrate/bdf_complex.f90](../src/integrate/bdf_complex.f90) | scifort_integrate_bdf_complex | bdf_complex_initialize | subroutine | y: :, f: :, atol_vector: :, jac_matrix: :, :, jac_sparsity: :, :, rtol_vector: : |
| [src/integrate/bvp.f90](../src/integrate/bvp.f90) | scifort_integrate_bvp | solve_bvp | generic |  |
| [src/integrate/cubature.f90](../src/integrate/cubature.f90) | scifort_integrate_cubature | cubature | generic |  |
| [src/integrate/dop853.f90](../src/integrate/dop853.f90) | scifort_integrate_dop853 | dop853_dense_coefficients | subroutine | y: :, ynew: :, fnew: :, kstore: :, :, coeff: :, : |
| [src/integrate/dop853.f90](../src/integrate/dop853.f90) | scifort_integrate_dop853 | dop853_dense_state | subroutine | y0: :, coeff: :, :, yq: : |
| [src/integrate/dop853.f90](../src/integrate/dop853.f90) | scifort_integrate_dop853 | dop853_step | subroutine | y: :, f0: :, ynew: :, fnew: :, err5: :, err3: :, kstore: :, : |
| [src/integrate/dop853_complex.f90](../src/integrate/dop853_complex.f90) | scifort_integrate_dop853_complex | dop853_dense_coefficients | subroutine | y: :, ynew: :, fnew: :, kstore: :, :, coeff: :, : |
| [src/integrate/dop853_complex.f90](../src/integrate/dop853_complex.f90) | scifort_integrate_dop853_complex | dop853_dense_state | subroutine | y0: :, coeff: :, :, yq: : |
| [src/integrate/dop853_complex.f90](../src/integrate/dop853_complex.f90) | scifort_integrate_dop853_complex | dop853_step | subroutine | y: :, f0: :, ynew: :, fnew: :, err5: :, err3: :, kstore: :, : |
| [src/integrate/ivp.f90](../src/integrate/ivp.f90) | scifort_integrate_ivp | solve_ivp | function | t_span: 2, y0: :, t_eval: :, rtol: .., atol: .., jac_matrix: :, :, jac_sparsity: :, :, lsoda_tcrit: : |
| [src/integrate/ivp_complex.f90](../src/integrate/ivp_complex.f90) | scifort_integrate_ivp_complex | solve_ivp_complex | function | t_span: 2, y0: :, t_eval: :, rtol: .., atol: .., jac_matrix: :, :, jac_sparsity: :, : |
| [src/integrate/jacobian_fd.f90](../src/integrate/jacobian_fd.f90) | scifort_integrate_jacobian_fd | group_fd_columns | subroutine | sparsity: :, :, groups: : |
| [src/integrate/lebedev.f90](../src/integrate/lebedev.f90) | scifort_integrate_lebedev | lebedev_rule | subroutine | x: :, :, w: : |
| [src/integrate/lsoda.f90](../src/integrate/lsoda.f90) | scifort_integrate_lsoda | lsoda_adams_dense_state | subroutine | yh: :, :, yq: : |
| [src/integrate/lsoda.f90](../src/integrate/lsoda.f90) | scifort_integrate_lsoda | lsoda_advance | subroutine | y: :, f: :, y_new: :, f_new: :, dense_d: :, :, atol_vector: :, rtol_vector: : |
| [src/integrate/lsoda.f90](../src/integrate/lsoda.f90) | scifort_integrate_lsoda | lsoda_initialize | subroutine | y: :, f: : |
| [src/integrate/nested.f90](../src/integrate/nested.f90) | scifort_integrate_nested | dblquad | subroutine |  |
| [src/integrate/nested.f90](../src/integrate/nested.f90) | scifort_integrate_nested | nquad | subroutine |  |
| [src/integrate/nested.f90](../src/integrate/nested.f90) | scifort_integrate_nested | tplquad | subroutine |  |
| [src/integrate/odeint.f90](../src/integrate/odeint.f90) | scifort_integrate_odeint | odeint | function | y0: :, t: :, rtol: .., atol: .., tcrit: : |
| [src/integrate/odeint.f90](../src/integrate/odeint.f90) | scifort_integrate_odeint | odeint_tfirst | function | y0: :, t: :, rtol: .., atol: .., tcrit: : |
| [src/integrate/qmc_quad.f90](../src/integrate/qmc_quad.f90) | scifort_integrate_qmc_quad | qmc_quad | subroutine | a: :, b: : |
| [src/integrate/quad_vec.f90](../src/integrate/quad_vec.f90) | scifort_integrate_quad_vec | quad_vec | subroutine | result: :, points: : |
| [src/integrate/quadpack_wrapper.f90](../src/integrate/quadpack_wrapper.f90) | scifort_integrate_quadpack | quad | subroutine | points: : |
| [src/integrate/quadrature.f90](../src/integrate/quadrature.f90) | scifort_integrate_quadrature | cumulative_simpson | function | y: :, x: : |
| [src/integrate/quadrature.f90](../src/integrate/quadrature.f90) | scifort_integrate_quadrature | cumulative_trapezoid | function | y: :, x: : |
| [src/integrate/quadrature.f90](../src/integrate/quadrature.f90) | scifort_integrate_quadrature | fixed_quad | function |  |
| [src/integrate/quadrature.f90](../src/integrate/quadrature.f90) | scifort_integrate_quadrature | newton_cotes | generic |  |
| [src/integrate/quadrature.f90](../src/integrate/quadrature.f90) | scifort_integrate_quadrature | romb | function | y: : |
| [src/integrate/quadrature.f90](../src/integrate/quadrature.f90) | scifort_integrate_quadrature | simpson | function | y: :, x: : |
| [src/integrate/quadrature.f90](../src/integrate/quadrature.f90) | scifort_integrate_quadrature | trapezoid | function | y: :, x: : |
| [src/integrate/radau.f90](../src/integrate/radau.f90) | scifort_integrate_radau | radau_advance | subroutine | y: :, f: :, y_new: :, f_new: :, dense_q: :, :, atol_vector: :, jac_sparsity: :, :, rtol_vector: : |
| [src/integrate/radau.f90](../src/integrate/radau.f90) | scifort_integrate_radau | radau_dense_state | subroutine | y_old: :, q: :, :, yq: : |
| [src/integrate/radau.f90](../src/integrate/radau.f90) | scifort_integrate_radau | radau_initialize | subroutine | y: :, f: :, atol_vector: :, jac_matrix: :, :, jac_sparsity: :, :, rtol_vector: : |
| [src/integrate/sparse_jacobian.f90](../src/integrate/sparse_jacobian.f90) | scifort_integrate_sparse_jacobian | ivp_csc_from_pattern | generic |  |
| [src/integrate/sparse_jacobian.f90](../src/integrate/sparse_jacobian.f90) | scifort_integrate_sparse_jacobian | ivp_csc_matrix | generic |  |
| [src/integrate/sparse_lu.f90](../src/integrate/sparse_lu.f90) | scifort_integrate_sparse_lu | sparse_lu_factor | generic |  |
| [src/integrate/tanhsinh.f90](../src/integrate/tanhsinh.f90) | scifort_integrate_tanhsinh | tanhsinh | subroutine |  |
| [src/interpolate.f90](../src/interpolate.f90) | scifort_interpolate | akima1d_interpolator | function | x: :, y: : |
| [src/interpolate.f90](../src/interpolate.f90) | scifort_interpolate | cubic_hermite_spline | function | x: :, y: :, dydx: : |
| [src/interpolate.f90](../src/interpolate.f90) | scifort_interpolate | cubic_spline | generic |  |
| [src/interpolate.f90](../src/interpolate.f90) | scifort_interpolate | griddata | generic |  |
| [src/interpolate.f90](../src/interpolate.f90) | scifort_interpolate | pchip_interpolate | generic |  |
| [src/interpolate.f90](../src/interpolate.f90) | scifort_interpolate | pchip_interpolator | function | x: :, y: : |
| [src/interpolate.f90](../src/interpolate.f90) | scifort_interpolate | ppoly_from_cubic | generic |  |
| [src/interpolate.f90](../src/interpolate.f90) | scifort_interpolate | ppoly_from_spline | generic |  |
| [src/interpolate_aaa.f90](../src/interpolate_aaa.f90) | scifort_interpolate_aaa | aaa | generic |  |
| [src/interpolate_aaa_spectrum.f90](../src/interpolate_aaa_spectrum.f90) | scifort_interpolate_aaa_spectrum | aaa_arrowhead_eigenvalues | subroutine | s: :, u: :, alpha: :, beta: : |
| [src/interpolate_barycentric.f90](../src/interpolate_barycentric.f90) | scifort_interpolate_barycentric | barycentric_interpolate | generic |  |
| [src/interpolate_barycentric.f90](../src/interpolate_barycentric.f90) | scifort_interpolate_barycentric | barycentric_interpolator | generic |  |
| [src/interpolate_bspline.f90](../src/interpolate_bspline.f90) | scifort_interpolate_bspline | bspline | generic |  |
| [src/interpolate_bspline.f90](../src/interpolate_bspline.f90) | scifort_interpolate_bspline | bspline_design_matrix | function | x: :, t: : |
| [src/interpolate_bspline.f90](../src/interpolate_bspline.f90) | scifort_interpolate_bspline | interpolated_univariate_spline | generic |  |
| [src/interpolate_bspline.f90](../src/interpolate_bspline.f90) | scifort_interpolate_bspline | lsq_univariate_spline | generic |  |
| [src/interpolate_bspline.f90](../src/interpolate_bspline.f90) | scifort_interpolate_bspline | make_interp_spline | generic |  |
| [src/interpolate_bspline.f90](../src/interpolate_bspline.f90) | scifort_interpolate_bspline | make_lsq_spline | generic |  |
| [src/interpolate_curfit_core.f90](../src/interpolate_curfit_core.f90) | scifort_interpolate_curfit_core | fitpack_periodic_curve | subroutine | x: :, y: :, w: :, knots: :, coeff: :, full_knots: : |
| [src/interpolate_curfit_core.f90](../src/interpolate_curfit_core.f90) | scifort_interpolate_curfit_core | fitpack_periodic_lsq | subroutine | u: :, x: :, :, w: :, t: :, coeff: :, : |
| [src/interpolate_curfit_core.f90](../src/interpolate_curfit_core.f90) | scifort_interpolate_curfit_core | fitpack_periodic_parametric | subroutine | u: :, x: :, :, w: :, knots: :, coeff: :, :, full_knots: : |
| [src/interpolate_curfit_core.f90](../src/interpolate_curfit_core.f90) | scifort_interpolate_curfit_core | fitpack_smooth_curve | subroutine | x: :, y: :, w: :, bounds: 2, knots: :, coeff: :, full_knots: : |
| [src/interpolate_curfit_core.f90](../src/interpolate_curfit_core.f90) | scifort_interpolate_curfit_core | fitpack_smooth_parametric | subroutine | u: :, x: :, :, w: :, bounds: 2, knots: :, coeff: :, :, full_knots: : |
| [src/interpolate_fitpack_bivariate.f90](../src/interpolate_fitpack_bivariate.f90) | scifort_interpolate_fitpack_bivariate | bisplev | generic |  |
| [src/interpolate_fitpack_bivariate.f90](../src/interpolate_fitpack_bivariate.f90) | scifort_interpolate_fitpack_bivariate | bisplev_points | function | x: :, y: : |
| [src/interpolate_fitpack_bivariate.f90](../src/interpolate_fitpack_bivariate.f90) | scifort_interpolate_fitpack_bivariate | bispline_insert_knot | function |  |
| [src/interpolate_fitpack_bivariate.f90](../src/interpolate_fitpack_bivariate.f90) | scifort_interpolate_fitpack_bivariate | bispline_integral | function |  |
| [src/interpolate_fitpack_bivariate.f90](../src/interpolate_fitpack_bivariate.f90) | scifort_interpolate_fitpack_bivariate | bispline_partial_derivative | function |  |
| [src/interpolate_fitpack_bivariate.f90](../src/interpolate_fitpack_bivariate.f90) | scifort_interpolate_fitpack_bivariate | rect_bivariate_spline | function | x: :, y: :, z: :, : |
| [src/interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) | scifort_interpolate_fitpack_compat | make_splprep | function | x: :, :, w: :, u: :, t: :, parameters: : |
| [src/interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) | scifort_interpolate_fitpack_compat | make_splrep | function | x: :, y: :, w: :, t: : |
| [src/interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) | scifort_interpolate_fitpack_compat | spalde | function |  |
| [src/interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) | scifort_interpolate_fitpack_compat | splantider | function |  |
| [src/interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) | scifort_interpolate_fitpack_compat | splder | function |  |
| [src/interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) | scifort_interpolate_fitpack_compat | splev | generic |  |
| [src/interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) | scifort_interpolate_fitpack_compat | splint | function |  |
| [src/interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) | scifort_interpolate_fitpack_compat | splprep | function | x: :, :, u: :, w: :, t: : |
| [src/interpolate_fitpack_compat.f90](../src/interpolate_fitpack_compat.f90) | scifort_interpolate_fitpack_compat | splrep | function | x: :, y: :, w: :, t: :, bbox: : |
| [src/interpolate_fixed_smoothing.f90](../src/interpolate_fixed_smoothing.f90) | scifort_interpolate_fixed_smoothing | fixed_knots_valid | function | t: :, bounds: 2 |
| [src/interpolate_fixed_smoothing.f90](../src/interpolate_fixed_smoothing.f90) | scifort_interpolate_fixed_smoothing | fixed_smoothing | subroutine | u: :, x: :, :, w: :, t: :, bounds: 2, coeff: :, : |
| [src/interpolate_generate_knots.f90](../src/interpolate_generate_knots.f90) | scifort_interpolate_generate_knots | generate_knots | generic |  |
| [src/interpolate_global.f90](../src/interpolate_global.f90) | scifort_interpolate_global | floater_hormann_interpolator | generic |  |
| [src/interpolate_global.f90](../src/interpolate_global.f90) | scifort_interpolate_global | krogh_interpolate | generic |  |
| [src/interpolate_global.f90](../src/interpolate_global.f90) | scifort_interpolate_global | krogh_interpolator | generic |  |
| [src/interpolate_kdtree.f90](../src/interpolate_kdtree.f90) | scifort_interpolate_kdtree | kd_tree | generic |  |
| [src/interpolate_periodic_lsq.f90](../src/interpolate_periodic_lsq.f90) | scifort_interpolate_periodic_lsq | periodic_lsq | subroutine | u: :, x: :, :, w: :, interior: :, knots: :, coeff: :, : |
| [src/interpolate_regular_grid.f90](../src/interpolate_regular_grid.f90) | scifort_interpolate_regular_grid | complex_interpn | generic |  |
| [src/interpolate_regular_grid.f90](../src/interpolate_regular_grid.f90) | scifort_interpolate_regular_grid | complex_regular_grid_interpolator | function | axes: :, values: .. |
| [src/interpolate_regular_grid.f90](../src/interpolate_regular_grid.f90) | scifort_interpolate_regular_grid | interpn | generic |  |
| [src/interpolate_regular_grid.f90](../src/interpolate_regular_grid.f90) | scifort_interpolate_regular_grid | regular_grid_interpolator | function | axes: :, values: .. |
| [src/interpolate_smoothing.f90](../src/interpolate_smoothing.f90) | scifort_interpolate_smoothing | make_smoothing_spline | generic |  |
| [src/interpolate_sphere.f90](../src/interpolate_sphere.f90) | scifort_interpolate_sphere | lsq_sphere_bivariate_spline | function | theta: :, phi: :, r: :, tt: :, tp: :, w: : |
| [src/interpolate_sphere.f90](../src/interpolate_sphere.f90) | scifort_interpolate_sphere | rect_sphere_bivariate_spline | function | u: :, v: :, r: :, :, pole_continuity: :, pole_values: :, pole_exact: :, pole_flat: : |
| [src/interpolate_sphere.f90](../src/interpolate_sphere.f90) | scifort_interpolate_sphere | smooth_sphere_bivariate_spline | function | theta: :, phi: :, r: :, w: : |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | equal | function |  |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | fitpack_sphere_grid | subroutine | u: :, v: :, r: :, :, continuity: 2, poles: 2, given: 2, exact: 2, flat: 2, tu: :, tv: :, c: : |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | fp_knot_interval | function | t: : |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | fpback | function | a: nest, k, z: n |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | fpbspl | function | t: n |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | fpdisc | subroutine | t: n, b: nest, k2 |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | fpgivs | subroutine |  |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | fprota | subroutine |  |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | not_equal | function |  |
| [src/interpolate_sphere_grid_core.f90](../src/interpolate_sphere_grid_core.f90) | scifort_interpolate_sphere_grid_core | root_finding_iterate | subroutine |  |
| [src/interpolate_sphere_scattered_core.f90](../src/interpolate_sphere_scattered_core.f90) | scifort_interpolate_sphere_scattered_core | fitpack_sphere_scattered | subroutine | theta: :, phi: :, r: :, w: :, tt: :, tp: :, c: : |
| [src/linalg_balance.f90](../src/linalg_balance.f90) | scifort_linalg_balance | matrix_balance | generic |  |
| [src/linalg_banded.f90](../src/linalg_banded.f90) | scifort_linalg_banded | cho_solve_banded | generic |  |
| [src/linalg_banded.f90](../src/linalg_banded.f90) | scifort_linalg_banded | cholesky_banded | generic |  |
| [src/linalg_banded.f90](../src/linalg_banded.f90) | scifort_linalg_banded | lu_factor_banded | generic |  |
| [src/linalg_banded.f90](../src/linalg_banded.f90) | scifort_linalg_banded | lu_solve_banded | generic |  |
| [src/linalg_banded.f90](../src/linalg_banded.f90) | scifort_linalg_banded | solve_banded | generic |  |
| [src/linalg_banded.f90](../src/linalg_banded.f90) | scifort_linalg_banded | solveh_banded | generic |  |
| [src/linalg_banded_eigen.f90](../src/linalg_banded_eigen.f90) | scifort_linalg_banded_eigen | eig_banded | generic |  |
| [src/linalg_banded_eigen.f90](../src/linalg_banded_eigen.f90) | scifort_linalg_banded_eigen | eigh_tridiagonal | subroutine | d: :, e: :, w: :, z: :, :, subset_by_index: 2, subset_by_value: 2 |
| [src/linalg_banded_eigen.f90](../src/linalg_banded_eigen.f90) | scifort_linalg_banded_eigen | eigvals_banded | generic |  |
| [src/linalg_banded_eigen.f90](../src/linalg_banded_eigen.f90) | scifort_linalg_banded_eigen | eigvalsh_tridiagonal | subroutine | d: :, e: :, w: :, subset_by_index: 2, subset_by_value: 2 |
| [src/linalg_banded_tridiagonal.f90](../src/linalg_banded_tridiagonal.f90) | scifort_linalg_banded_tridiagonal | band_to_tridiagonal | generic |  |
| [src/linalg_block_diag.f90](../src/linalg_block_diag.f90) | scifort_linalg_block_diag | as_block | generic |  |
| [src/linalg_block_diag.f90](../src/linalg_block_diag.f90) | scifort_linalg_block_diag | block_diag | generic |  |
| [src/linalg_cdf2rdf.f90](../src/linalg_cdf2rdf.f90) | scifort_linalg_cdf2rdf | cdf2rdf | generic |  |
| [src/linalg_circulant.f90](../src/linalg_circulant.f90) | scifort_linalg_circulant | circulant | generic |  |
| [src/linalg_circulant.f90](../src/linalg_circulant.f90) | scifort_linalg_circulant | solve_circulant | generic |  |
| [src/linalg_clarkson_woodruff.f90](../src/linalg_clarkson_woodruff.f90) | scifort_linalg_clarkson_woodruff | clarkson_woodruff_csr | generic |  |
| [src/linalg_clarkson_woodruff.f90](../src/linalg_clarkson_woodruff.f90) | scifort_linalg_clarkson_woodruff | clarkson_woodruff_transform | generic |  |
| [src/linalg_clarkson_woodruff.f90](../src/linalg_clarkson_woodruff.f90) | scifort_linalg_clarkson_woodruff | make_countsketch_plan | subroutine |  |
| [src/linalg_companion.f90](../src/linalg_companion.f90) | scifort_linalg_companion | companion | generic |  |
| [src/linalg_companion.f90](../src/linalg_companion.f90) | scifort_linalg_companion | fiedler_companion | generic |  |
| [src/linalg_convolution_matrix.f90](../src/linalg_convolution_matrix.f90) | scifort_linalg_convolution_matrix | convolution_matrix | generic |  |
| [src/linalg_convolution_matrix.f90](../src/linalg_convolution_matrix.f90) | scifort_linalg_convolution_matrix | convolution_matrix_rows | function |  |
| [src/linalg_cossin.f90](../src/linalg_cossin.f90) | scifort_linalg_cossin | cossin | generic |  |
| [src/linalg_cossin.f90](../src/linalg_cossin.f90) | scifort_linalg_cossin | cossin_separate | generic |  |
| [src/linalg_dense.f90](../src/linalg_dense.f90) | scifort_linalg_dense | cho_factor | generic |  |
| [src/linalg_dense.f90](../src/linalg_dense.f90) | scifort_linalg_dense | cho_solve | generic |  |
| [src/linalg_dense.f90](../src/linalg_dense.f90) | scifort_linalg_dense | cholesky | generic |  |
| [src/linalg_dense.f90](../src/linalg_dense.f90) | scifort_linalg_dense | lu_factor | generic |  |
| [src/linalg_dense.f90](../src/linalg_dense.f90) | scifort_linalg_dense | lu_solve | generic |  |
| [src/linalg_dense.f90](../src/linalg_dense.f90) | scifort_linalg_dense | solve_triangular | generic |  |
| [src/linalg_dense_eigen.f90](../src/linalg_dense_eigen.f90) | scifort_linalg_dense_eigen | eigh | generic |  |
| [src/linalg_dense_eigen.f90](../src/linalg_dense_eigen.f90) | scifort_linalg_dense_eigen | eigvalsh | generic |  |
| [src/linalg_det_inv.f90](../src/linalg_det_inv.f90) | scifort_linalg_det_inv | det | generic |  |
| [src/linalg_det_inv.f90](../src/linalg_det_inv.f90) | scifort_linalg_det_inv | inv | generic |  |
| [src/linalg_dft.f90](../src/linalg_dft.f90) | scifort_linalg_dft | dft | subroutine | a: :, : |
| [src/linalg_diagsvd.f90](../src/linalg_diagsvd.f90) | scifort_linalg_diagsvd | diagsvd | generic |  |
| [src/linalg_estimate_rank.f90](../src/linalg_estimate_rank.f90) | scifort_linalg_estimate_rank | estimate_rank | generic |  |
| [src/linalg_estimate_rank.f90](../src/linalg_estimate_rank.f90) | scifort_linalg_estimate_rank | estimate_rank_operator | subroutine |  |
| [src/linalg_estimate_rank.f90](../src/linalg_estimate_rank.f90) | scifort_linalg_estimate_rank | estimate_rank_operator_complex | subroutine |  |
| [src/linalg_expm.f90](../src/linalg_expm.f90) | scifort_linalg_expm | expm | generic |  |
| [src/linalg_expm_condition.f90](../src/linalg_expm_condition.f90) | scifort_linalg_expm_condition | expm_cond | generic |  |
| [src/linalg_expm_frechet.f90](../src/linalg_expm_frechet.f90) | scifort_linalg_expm_frechet | expm_frechet | generic |  |
| [src/linalg_fiedler.f90](../src/linalg_fiedler.f90) | scifort_linalg_fiedler | fiedler | generic |  |
| [src/linalg_funm.f90](../src/linalg_funm.f90) | scifort_linalg_funm | funm | generic |  |
| [src/linalg_funm.f90](../src/linalg_funm.f90) | scifort_linalg_funm | funm_real | subroutine | a: :, :, x: :, : |
| [src/linalg_general_eigen.f90](../src/linalg_general_eigen.f90) | scifort_linalg_general_eigen | eig | generic |  |
| [src/linalg_general_eigen.f90](../src/linalg_general_eigen.f90) | scifort_linalg_general_eigen | eigvals | generic |  |
| [src/linalg_generalized_eigen.f90](../src/linalg_generalized_eigen.f90) | scifort_linalg_generalized_eigen | eig | generic |  |
| [src/linalg_generalized_eigen.f90](../src/linalg_generalized_eigen.f90) | scifort_linalg_generalized_eigen | eigvals | generic |  |
| [src/linalg_hadamard.f90](../src/linalg_hadamard.f90) | scifort_linalg_hadamard | hadamard | generic |  |
| [src/linalg_hankel.f90](../src/linalg_hankel.f90) | scifort_linalg_hankel | hankel | generic |  |
| [src/linalg_helmert.f90](../src/linalg_helmert.f90) | scifort_linalg_helmert | helmert | subroutine | h: :, : |
| [src/linalg_hessenberg.f90](../src/linalg_hessenberg.f90) | scifort_linalg_hessenberg | hessenberg | generic |  |
| [src/linalg_hilbert.f90](../src/linalg_hilbert.f90) | scifort_linalg_hilbert | hilbert | subroutine | h: :, : |
| [src/linalg_hilbert.f90](../src/linalg_hilbert.f90) | scifort_linalg_hilbert | invhilbert | generic |  |
| [src/linalg_hilbert.f90](../src/linalg_hilbert.f90) | scifort_linalg_hilbert | invhilbert_exact_decimal | subroutine | h: :, : |
| [src/linalg_indefinite_solve.f90](../src/linalg_indefinite_solve.f90) | scifort_linalg_indefinite_solve | ldl_solve | generic |  |
| [src/linalg_indefinite_solve.f90](../src/linalg_indefinite_solve.f90) | scifort_linalg_indefinite_solve | solve_indefinite | generic |  |
| [src/linalg_interpolative.f90](../src/linalg_interpolative.f90) | scifort_linalg_interpolative | id_to_svd | generic |  |
| [src/linalg_interpolative.f90](../src/linalg_interpolative.f90) | scifort_linalg_interpolative | interp_decomp | generic |  |
| [src/linalg_interpolative.f90](../src/linalg_interpolative.f90) | scifort_linalg_interpolative | reconstruct_interp_matrix | generic |  |
| [src/linalg_interpolative.f90](../src/linalg_interpolative.f90) | scifort_linalg_interpolative | reconstruct_matrix_from_id | generic |  |
| [src/linalg_interpolative.f90](../src/linalg_interpolative.f90) | scifort_linalg_interpolative | reconstruct_skel_matrix | generic |  |
| [src/linalg_interpolative_operator.f90](../src/linalg_interpolative_operator.f90) | scifort_linalg_interpolative_operator | randomized_interp_decomp_operator | generic |  |
| [src/linalg_interpolative_operator.f90](../src/linalg_interpolative_operator.f90) | scifort_linalg_interpolative_operator | randomized_interp_decomp_operator_complex | generic |  |
| [src/linalg_interpolative_random.f90](../src/linalg_interpolative_random.f90) | scifort_linalg_interpolative_random | randomized_interp_decomp | generic |  |
| [src/linalg_interpolative_svd.f90](../src/linalg_interpolative_svd.f90) | scifort_linalg_interpolative_svd | interpolative_svd | generic |  |
| [src/linalg_interpolative_svd_operator.f90](../src/linalg_interpolative_svd_operator.f90) | scifort_linalg_interpolative_svd_operator | randomized_interpolative_svd_operator | generic |  |
| [src/linalg_interpolative_svd_operator.f90](../src/linalg_interpolative_svd_operator.f90) | scifort_linalg_interpolative_svd_operator | randomized_interpolative_svd_operator_complex | generic |  |
| [src/linalg_interpolative_svd_random.f90](../src/linalg_interpolative_svd_random.f90) | scifort_linalg_interpolative_svd_random | randomized_interpolative_svd | generic |  |
| [src/linalg_khatri_rao.f90](../src/linalg_khatri_rao.f90) | scifort_linalg_khatri_rao | khatri_rao | generic |  |
| [src/linalg_ldl.f90](../src/linalg_ldl.f90) | scifort_linalg_ldl | ldl | generic |  |
| [src/linalg_leslie.f90](../src/linalg_leslie.f90) | scifort_linalg_leslie | leslie | generic |  |
| [src/linalg_logarithm.f90](../src/linalg_logarithm.f90) | scifort_linalg_logarithm | fractional_matrix_power | generic |  |
| [src/linalg_logarithm.f90](../src/linalg_logarithm.f90) | scifort_linalg_logarithm | fractional_matrix_power_real | subroutine | a: :, :, x: :, : |
| [src/linalg_logarithm.f90](../src/linalg_logarithm.f90) | scifort_linalg_logarithm | logm | generic |  |
| [src/linalg_logarithm.f90](../src/linalg_logarithm.f90) | scifort_linalg_logarithm | logm_real | subroutine | a: :, :, x: :, : |
| [src/linalg_lu.f90](../src/linalg_lu.f90) | scifort_linalg_lu | lu | generic |  |
| [src/linalg_lu.f90](../src/linalg_lu.f90) | scifort_linalg_lu | lu_indices | generic |  |
| [src/linalg_lu.f90](../src/linalg_lu.f90) | scifort_linalg_lu | lu_permuted | generic |  |
| [src/linalg_matmul_convolution_matrix.f90](../src/linalg_matmul_convolution_matrix.f90) | scifort_linalg_matmul_convolution_matrix | matmul_convolution_matrix | generic |  |
| [src/linalg_matmul_hankel.f90](../src/linalg_matmul_hankel.f90) | scifort_linalg_matmul_hankel | matmul_hankel | generic |  |
| [src/linalg_matmul_toeplitz.f90](../src/linalg_matmul_toeplitz.f90) | scifort_linalg_matmul_toeplitz | matmul_toeplitz | generic |  |
| [src/linalg_matrix_equations.f90](../src/linalg_matrix_equations.f90) | scifort_linalg_matrix_equations | solve_continuous_lyapunov | generic |  |
| [src/linalg_matrix_equations.f90](../src/linalg_matrix_equations.f90) | scifort_linalg_matrix_equations | solve_discrete_lyapunov | generic |  |
| [src/linalg_matrix_equations.f90](../src/linalg_matrix_equations.f90) | scifort_linalg_matrix_equations | solve_sylvester | generic |  |
| [src/linalg_matrix_functions.f90](../src/linalg_matrix_functions.f90) | scifort_linalg_matrix_functions | dense_complex_schur | subroutine | a: :, :, t: :, :, z: :, : |
| [src/linalg_matrix_functions.f90](../src/linalg_matrix_functions.f90) | scifort_linalg_matrix_functions | dense_inverse | subroutine | a: :, :, inverse: :, : |
| [src/linalg_matrix_functions.f90](../src/linalg_matrix_functions.f90) | scifort_linalg_matrix_functions | signm | generic |  |
| [src/linalg_matrix_functions.f90](../src/linalg_matrix_functions.f90) | scifort_linalg_matrix_functions | sqrtm | generic |  |
| [src/linalg_matrix_functions.f90](../src/linalg_matrix_functions.f90) | scifort_linalg_matrix_functions | sqrtm_real | subroutine | a: :, :, x: :, : |
| [src/linalg_ordqz.f90](../src/linalg_ordqz.f90) | scifort_linalg_ordqz | ordqz | generic |  |
| [src/linalg_ordqz.f90](../src/linalg_ordqz.f90) | scifort_linalg_ordqz | ordqz_factors | subroutine | aa: :, :, bb: :, :, q: :, :, z: :, : |
| [src/linalg_pascal.f90](../src/linalg_pascal.f90) | scifort_linalg_pascal | invpascal | generic |  |
| [src/linalg_pascal.f90](../src/linalg_pascal.f90) | scifort_linalg_pascal | invpascal_exact_decimal | subroutine | p: :, : |
| [src/linalg_pascal.f90](../src/linalg_pascal.f90) | scifort_linalg_pascal | pascal | generic |  |
| [src/linalg_pascal.f90](../src/linalg_pascal.f90) | scifort_linalg_pascal | pascal_exact_decimal | subroutine | p: :, : |
| [src/linalg_pinvh.f90](../src/linalg_pinvh.f90) | scifort_linalg_pinvh | pinvh | generic |  |
| [src/linalg_polar.f90](../src/linalg_polar.f90) | scifort_linalg_polar | polar | generic |  |
| [src/linalg_procrustes.f90](../src/linalg_procrustes.f90) | scifort_linalg_procrustes | orthogonal_procrustes | generic |  |
| [src/linalg_qr.f90](../src/linalg_qr.f90) | scifort_linalg_qr | lstsq | generic |  |
| [src/linalg_qr.f90](../src/linalg_qr.f90) | scifort_linalg_qr | qr | generic |  |
| [src/linalg_qr.f90](../src/linalg_qr.f90) | scifort_linalg_qr | qr_factor | generic |  |
| [src/linalg_qr.f90](../src/linalg_qr.f90) | scifort_linalg_qr | qr_solve | generic |  |
| [src/linalg_qr.f90](../src/linalg_qr.f90) | scifort_linalg_qr | qr_unpack | generic |  |
| [src/linalg_qr_multiply.f90](../src/linalg_qr_multiply.f90) | scifort_linalg_qr_multiply | qr_apply | generic |  |
| [src/linalg_qr_multiply.f90](../src/linalg_qr_multiply.f90) | scifort_linalg_qr_multiply | qr_multiply | generic |  |
| [src/linalg_qr_updates.f90](../src/linalg_qr_updates.f90) | scifort_linalg_qr_updates | qr_delete | generic |  |
| [src/linalg_qr_updates.f90](../src/linalg_qr_updates.f90) | scifort_linalg_qr_updates | qr_insert | generic |  |
| [src/linalg_qr_updates.f90](../src/linalg_qr_updates.f90) | scifort_linalg_qr_updates | qr_update | generic |  |
| [src/linalg_qz.f90](../src/linalg_qz.f90) | scifort_linalg_qz | qz | generic |  |
| [src/linalg_qz_lapack.f90](../src/linalg_qz_lapack.f90) | scifort_linalg_qz_lapack | dgghrd | subroutine | a: lda, *, b: ldb, *, q: ldq, *, z: ldz, * |
| [src/linalg_qz_lapack.f90](../src/linalg_qz_lapack.f90) | scifort_linalg_qz_lapack | dhgeqz | subroutine | h: ldh, *, t: ldt, *, alphar: *, alphai: *, beta: *, q: ldq, *, z: ldz, *, work: * |
| [src/linalg_qz_lapack.f90](../src/linalg_qz_lapack.f90) | scifort_linalg_qz_lapack | dlag2 | subroutine | a: lda, *, b: ldb, * |
| [src/linalg_qz_lapack.f90](../src/linalg_qz_lapack.f90) | scifort_linalg_qz_lapack | dtgexc | subroutine | a: lda, *, b: ldb, *, q: ldq, *, z: ldz, *, work: * |
| [src/linalg_real_qz.f90](../src/linalg_real_qz.f90) | scifort_linalg_real_qz | real_qz | subroutine | a: :, :, b: :, :, aa: :, :, bb: :, :, q: :, :, z: :, :, alpha: :, beta: : |
| [src/linalg_real_qz.f90](../src/linalg_real_qz.f90) | scifort_linalg_real_qz | real_qz_check | subroutine | a: :, :, b: :, :, aa: :, :, bb: :, :, q: :, :, z: :, : |
| [src/linalg_real_qz.f90](../src/linalg_real_qz.f90) | scifort_linalg_real_qz | real_qz_eigenvalues | subroutine | aa: :, :, bb: :, :, alpha: :, beta: : |
| [src/linalg_riccati.f90](../src/linalg_riccati.f90) | scifort_linalg_riccati | solve_continuous_are | generic |  |
| [src/linalg_riccati.f90](../src/linalg_riccati.f90) | scifort_linalg_riccati | solve_discrete_are | generic |  |
| [src/linalg_rq.f90](../src/linalg_rq.f90) | scifort_linalg_rq | rq | generic |  |
| [src/linalg_rq.f90](../src/linalg_rq.f90) | scifort_linalg_rq | rq_r | generic |  |
| [src/linalg_schur.f90](../src/linalg_schur.f90) | scifort_linalg_schur | rsf2csf | subroutine | tr: :, :, zr: :, :, tc: :, :, zc: :, : |
| [src/linalg_schur.f90](../src/linalg_schur.f90) | scifort_linalg_schur | schur | generic |  |
| [src/linalg_spectral_norm.f90](../src/linalg_spectral_norm.f90) | scifort_linalg_spectral_norm | estimate_spectral_norm | generic |  |
| [src/linalg_spectral_norm.f90](../src/linalg_spectral_norm.f90) | scifort_linalg_spectral_norm | estimate_spectral_norm_diff | generic |  |
| [src/linalg_spectral_norm.f90](../src/linalg_spectral_norm.f90) | scifort_linalg_spectral_norm | estimate_spectral_norm_diff_operator | generic |  |
| [src/linalg_spectral_norm.f90](../src/linalg_spectral_norm.f90) | scifort_linalg_spectral_norm | estimate_spectral_norm_diff_operator_complex | subroutine | start: : |
| [src/linalg_spectral_norm.f90](../src/linalg_spectral_norm.f90) | scifort_linalg_spectral_norm | estimate_spectral_norm_operator | generic |  |
| [src/linalg_spectral_norm.f90](../src/linalg_spectral_norm.f90) | scifort_linalg_spectral_norm | estimate_spectral_norm_operator_complex | subroutine | start: : |
| [src/linalg_structure.f90](../src/linalg_structure.f90) | scifort_linalg_structure | bandwidth | generic |  |
| [src/linalg_structure.f90](../src/linalg_structure.f90) | scifort_linalg_structure | ishermitian | generic |  |
| [src/linalg_structure.f90](../src/linalg_structure.f90) | scifort_linalg_structure | issymmetric | generic |  |
| [src/linalg_subspaces.f90](../src/linalg_subspaces.f90) | scifort_linalg_subspaces | null_space | generic |  |
| [src/linalg_subspaces.f90](../src/linalg_subspaces.f90) | scifort_linalg_subspaces | orth | generic |  |
| [src/linalg_subspaces.f90](../src/linalg_subspaces.f90) | scifort_linalg_subspaces | subspace_angles | generic |  |
| [src/linalg_svd.f90](../src/linalg_svd.f90) | scifort_linalg_svd | cond2 | generic |  |
| [src/linalg_svd.f90](../src/linalg_svd.f90) | scifort_linalg_svd | diagsvd | subroutine | s: :, d: :, : |
| [src/linalg_svd.f90](../src/linalg_svd.f90) | scifort_linalg_svd | matrix_rank | generic |  |
| [src/linalg_svd.f90](../src/linalg_svd.f90) | scifort_linalg_svd | pinv | generic |  |
| [src/linalg_svd.f90](../src/linalg_svd.f90) | scifort_linalg_svd | svd | generic |  |
| [src/linalg_svd.f90](../src/linalg_svd.f90) | scifort_linalg_svd | svd_lstsq | generic |  |
| [src/linalg_svd.f90](../src/linalg_svd.f90) | scifort_linalg_svd | svdvals | generic |  |
| [src/linalg_toeplitz.f90](../src/linalg_toeplitz.f90) | scifort_linalg_toeplitz | solve_toeplitz | generic |  |
| [src/linalg_toeplitz.f90](../src/linalg_toeplitz.f90) | scifort_linalg_toeplitz | toeplitz | generic |  |
| [src/linalg_trigonometric.f90](../src/linalg_trigonometric.f90) | scifort_linalg_trigonometric | coshm | generic |  |
| [src/linalg_trigonometric.f90](../src/linalg_trigonometric.f90) | scifort_linalg_trigonometric | cosm | generic |  |
| [src/linalg_trigonometric.f90](../src/linalg_trigonometric.f90) | scifort_linalg_trigonometric | sinhm | generic |  |
| [src/linalg_trigonometric.f90](../src/linalg_trigonometric.f90) | scifort_linalg_trigonometric | sinm | generic |  |
| [src/linalg_trigonometric.f90](../src/linalg_trigonometric.f90) | scifort_linalg_trigonometric | tanhm | generic |  |
| [src/linalg_trigonometric.f90](../src/linalg_trigonometric.f90) | scifort_linalg_trigonometric | tanm | generic |  |
| [src/multiple_comparisons.f90](../src/multiple_comparisons.f90) | scifort_multiple_comparisons | alexandergovern | function | groups: : |
| [src/multiple_comparisons.f90](../src/multiple_comparisons.f90) | scifort_multiple_comparisons | dunnett | function | groups: :, control: : |
| [src/multiple_comparisons.f90](../src/multiple_comparisons.f90) | scifort_multiple_comparisons | poisson_means_test | function |  |
| [src/multiple_comparisons.f90](../src/multiple_comparisons.f90) | scifort_multiple_comparisons | tukey_hsd | function | groups: : |
| [src/multiscale_graphcorr.f90](../src/multiscale_graphcorr.f90) | scifort_multiscale_graphcorr | multiscale_graphcorr | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | black_tophat_nd | subroutine | x: .., y: .., sizes: :, footprint: .., structure: .., origin: :, axes: :, modes: : |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | convolve1d_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | convolve_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | correlate1d_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | correlate_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | fourier_ellipsoid_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | fourier_gaussian_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | fourier_shift_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | fourier_uniform_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | gaussian_filter1d_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | gaussian_filter_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | gaussian_gradient_magnitude_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | gaussian_laplace_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | generic_filter1d_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | generic_filter_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | generic_gradient_magnitude_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | generic_laplace_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | grey_closing_nd | subroutine | x: .., y: .., sizes: :, footprint: .., structure: .., origin: :, axes: :, modes: : |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | grey_dilation_nd | subroutine | x: .., y: .., sizes: :, footprint: .., structure: .., origin: :, axes: :, modes: : |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | grey_erosion_nd | subroutine | x: .., y: .., sizes: :, footprint: .., structure: .., origin: :, axes: :, modes: : |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | grey_opening_nd | subroutine | x: .., y: .., sizes: :, footprint: .., structure: .., origin: :, axes: :, modes: : |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | laplace_nd | subroutine | x: .., y: .. |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | maximum_filter1d_nd | subroutine | x: .., y: .. |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | maximum_filter_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | median_filter_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | minimum_filter1d_nd | subroutine | x: .., y: .. |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | minimum_filter_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | morphological_gradient_nd | subroutine | x: .., y: .., sizes: :, footprint: .., structure: .., origin: :, axes: :, modes: : |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | morphological_laplace_nd | subroutine | x: .., y: .., sizes: :, footprint: .., structure: .., origin: :, axes: :, modes: : |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | percentile_filter_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | prewitt_nd | subroutine | x: .., y: .. |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | rank_filter_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | sobel_nd | subroutine | x: .., y: .. |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | uniform_filter1d_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | uniform_filter_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | vectorized_filter_multi_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | vectorized_filter_nd | generic |  |
| [src/ndimage.f90](../src/ndimage.f90) | scifort_ndimage | white_tophat_nd | subroutine | x: .., y: .., sizes: :, footprint: .., structure: .., origin: :, axes: :, modes: : |
| [src/ndimage_chamfer.f90](../src/ndimage_chamfer.f90) | scifort_ndimage_chamfer | distance_transform_cdt_nd | subroutine | x: .., y: .., feature_indices: :, :, axis_weights: : |
| [src/ndimage_chamfer.f90](../src/ndimage_chamfer.f90) | scifort_ndimage_chamfer | distance_transform_weighted_cdt_nd | subroutine | x: .., weights: .., y: .., feature_indices: :, : |
| [src/ndimage_distance.f90](../src/ndimage_distance.f90) | scifort_ndimage_distance | distance_transform_bf_nd | subroutine | x: .., y: .., sampling: :, feature_indices: :, : |
| [src/ndimage_distance.f90](../src/ndimage_distance.f90) | scifort_ndimage_distance | distance_transform_edt_nd | subroutine | x: .., y: .., sampling: :, feature_indices: :, : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | bounding_boxes_nd | subroutine | labels: .., index: :, lower: :, :, upper: :, : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | center_of_mass_nd | subroutine | x: .., labels: .., index: :, centers: :, : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | count_labels_nd | subroutine | labels: .., index: :, counts: : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | extrema_labels_nd | subroutine | x: .., labels: .., index: :, minimums: :, maximums: :, min_positions: :, :, max_positions: :, : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | find_objects_nd | subroutine | labels: .., lower: :, :, upper: :, : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | histogram_labels_nd | subroutine | x: .., labels: .., index: :, histograms: :, : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | labeled_comprehension_nd | subroutine | x: .., labels: .., index: :, values: : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | maximum_labels_nd | subroutine | x: .., labels: .., index: :, values: : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | maximum_position_nd | subroutine | x: .., labels: .., index: :, positions: :, : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | mean_labels_nd | subroutine | x: .., labels: .., index: :, values: : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | minimum_labels_nd | subroutine | x: .., labels: .., index: :, values: : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | minimum_position_nd | subroutine | x: .., labels: .., index: :, positions: :, : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | standard_deviation_labels_nd | subroutine | x: .., labels: .., index: :, values: : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | sum_labels_nd | subroutine | x: .., labels: .., index: :, totals: : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | value_indices_nd | subroutine | x: .., values: :, starts: :, coordinates: :, : |
| [src/ndimage_measurements.f90](../src/ndimage_measurements.f90) | scifort_ndimage_measurements | variance_labels_nd | subroutine | x: .., labels: .., index: :, values: : |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | binary_closing_nd | subroutine | x: .., y: .., structure: .., origin: :, mask: .., axes: : |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | binary_dilation_nd | subroutine | x: .., y: .., structure: .., origin: :, mask: .., axes: : |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | binary_erosion_nd | subroutine | x: .., y: .., structure: .., origin: :, mask: .., axes: : |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | binary_fill_holes_nd | subroutine | x: .., y: .., structure: .., axes: : |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | binary_hit_or_miss_nd | subroutine | x: .., y: .., structure1: .., structure2: .., origin1: :, origin2: : |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | binary_opening_nd | subroutine | x: .., y: .., structure: .., origin: :, mask: .., axes: : |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | binary_propagation_nd | subroutine | x: .., mask: .., y: .., structure: .., axes: : |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | generate_binary_structure_nd | subroutine | structure: .. |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | iterate_structure_nd | subroutine | structure: .., expanded: .., origin: :, new_origin: : |
| [src/ndimage_morphology.f90](../src/ndimage_morphology.f90) | scifort_ndimage_morphology | label_nd | generic |  |
| [src/ndimage_watershed.f90](../src/ndimage_watershed.f90) | scifort_ndimage_watershed | watershed_ift_nd | subroutine | x: .., markers: .., y: .., structure: .. |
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
| [src/optimize/lsmr.f90](../src/optimize/lsmr.f90) | scifort_optimize_lsmr | lsmr_solve | subroutine | b: :, x: : |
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
| [src/resampling.f90](../src/resampling.f90) | scifort_resampling | bootstrap_percentile | function | x: : |
| [src/stats/rice.f90](../src/stats/rice.f90) | scifort_rice | rice_i1_i0_ratio | function |  |
| [src/stats/sample_distance.f90](../src/stats/sample_distance.f90) | scifort_sample_distance | energy_distance | function | u_values: :, v_values: :, u_weights: :, v_weights: : |
| [src/stats/sample_distance.f90](../src/stats/sample_distance.f90) | scifort_sample_distance | wasserstein_distance | function | u_values: :, v_values: :, u_weights: :, v_weights: : |
| [src/stats/sample_distance.f90](../src/stats/sample_distance.f90) | scifort_sample_distance | wasserstein_distance_nd | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | alpha_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | anglit_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | arcsine_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | argus_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | bernoulli_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | beta_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | betabinom_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | betanbinom_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | betaprime_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | binomial_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | boltzmann_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | bradford_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | burr12_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | burr_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | cauchy_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | chi2_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | chi_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | cosine_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | crystalball_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | dgamma_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | dlaplace_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | dpareto_lognorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | dweibull_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | erlang_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | exponential_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | exponnorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | exponpow_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | exponweib_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | f_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | fatiguelife_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | fisk_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | foldcauchy_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | foldnorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | gamma_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | gausshyper_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | genexpon_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | genextreme_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | gengamma_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | genhalflogistic_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | genhyperbolic_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | geninvgauss_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | genlogistic_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | gennorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | genpareto_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | geometric_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | gibrat_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | gompertz_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | gumbel_l_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | gumbel_r_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | halfcauchy_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | halfgennorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | halflogistic_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | halfnorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | hypergeom_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | hypsecant_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | invgamma_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | invgauss_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | invweibull_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | irwinhall_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | jf_skew_t_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | johnsonsb_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | johnsonsu_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | kappa3_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | kappa4_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | ksone_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | kstwo_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | kstwobign_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | landau_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | laplace_asymmetric_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | laplace_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | levy_l_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | levy_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | levy_stable_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | loggamma_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | logistic_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | loglaplace_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | lognormal_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | logser_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | loguniform_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | lomax_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | maxwell_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | mielke_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | moyal_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | nakagami_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | ncf_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | nchypergeom_fisher_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | nchypergeom_wallenius_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | nct_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | ncx2_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | negative_binomial_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | nhypergeom_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | normal_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | norminvgauss_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | pareto_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | pearson3_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | planck_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | poisson_binom_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | poisson_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | powerlaw_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | powerlognorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | powernorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | randint_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | rayleigh_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | rdist_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | recipinvgauss_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | rel_breitwigner_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | rice_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | semicircular_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | skellam_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | skewcauchy_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | skewnorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | studentized_range_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | t_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | trapezoid_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | triang_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | truncexpon_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | truncnorm_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | truncpareto_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | truncweibull_min_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | tukeylambda_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | uniform_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | vonmises_line_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | vonmises_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | wald_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | weibull_max_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | weibull_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | wrapcauchy_score | function | data: : |
| [src/score.f90](../src/score.f90) | scifort_score | yulesimon_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | zipf_score | generic |  |
| [src/score.f90](../src/score.f90) | scifort_score | zipfian_score | generic |  |
| [src/stats/sensitivity_analysis.f90](../src/stats/sensitivity_analysis.f90) | scifort_sensitivity_analysis | sobol_indices | generic |  |
| [src/stats/sensitivity_analysis.f90](../src/stats/sensitivity_analysis.f90) | scifort_sensitivity_analysis | sobol_uniform_distribution | function |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | coherence | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | csd | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | periodogram | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | spectrogram | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | stft | generic |  |
| [src/signal.f90](../src/signal.f90) | scifort_signal | welch | generic |  |
| [src/signal_abcd_normalize.f90](../src/signal_abcd_normalize.f90) | scifort_signal_abcd_normalize | abcd_normalize | function | a: :, :, b: :, :, c: :, :, d: :, : |
| [src/signal_analog.f90](../src/signal_analog.f90) | scifort_signal_analog | findfreqs | generic |  |
| [src/signal_analog.f90](../src/signal_analog.f90) | scifort_signal_analog | freqs | generic |  |
| [src/signal_analog.f90](../src/signal_analog.f90) | scifort_signal_analog | freqs_zpk | generic |  |
| [src/signal_analog.f90](../src/signal_analog.f90) | scifort_signal_analog | polynomial_roots | subroutine | c: :, roots: : |
| [src/signal_analog_design.f90](../src/signal_analog_design.f90) | scifort_signal_analog_design | analog_iir | function | cutoff: : |
| [src/signal_analog_prototypes.f90](../src/signal_analog_prototypes.f90) | scifort_signal_analog_prototypes | besselap | function |  |
| [src/signal_analog_prototypes.f90](../src/signal_analog_prototypes.f90) | scifort_signal_analog_prototypes | buttap | function |  |
| [src/signal_analog_prototypes.f90](../src/signal_analog_prototypes.f90) | scifort_signal_analog_prototypes | cheb1ap | function |  |
| [src/signal_analog_prototypes.f90](../src/signal_analog_prototypes.f90) | scifort_signal_analog_prototypes | cheb2ap | function |  |
| [src/signal_analog_sos.f90](../src/signal_analog_sos.f90) | scifort_signal_analog_sos | iirfilter_sos | generic |  |
| [src/signal_analog_sos.f90](../src/signal_analog_sos.f90) | scifort_signal_analog_sos | iirfilter_zpk | generic |  |
| [src/signal_analog_sos.f90](../src/signal_analog_sos.f90) | scifort_signal_analog_sos | sosfreqs | function | sos: :, :, w: : |
| [src/signal_analog_sos.f90](../src/signal_analog_sos.f90) | scifort_signal_analog_sos | zpk2sos_analog | function | z: :, p: : |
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
| [src/signal_bessel_design.f90](../src/signal_bessel_design.f90) | scifort_signal_bessel_design | bessel | generic |  |
| [src/signal_bilinear.f90](../src/signal_bilinear.f90) | scifort_signal_bilinear | bilinear | generic |  |
| [src/signal_bilinear.f90](../src/signal_bilinear.f90) | scifort_signal_bilinear | bilinear_zpk | generic |  |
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
| [src/signal_clti.f90](../src/signal_clti.f90) | scifort_signal_clti | clti_ss | generic |  |
| [src/signal_clti.f90](../src/signal_clti.f90) | scifort_signal_clti | clti_tf | generic |  |
| [src/signal_clti.f90](../src/signal_clti.f90) | scifort_signal_clti | clti_zpk | generic |  |
| [src/signal_cont2discrete.f90](../src/signal_cont2discrete.f90) | scifort_signal_cont2discrete | cont2discrete | generic |  |
| [src/signal_cont2discrete.f90](../src/signal_cont2discrete.f90) | scifort_signal_cont2discrete | cont2discrete_zpk | generic |  |
| [src/signal_cont2discrete.f90](../src/signal_cont2discrete.f90) | scifort_signal_cont2discrete | matrix_exp_pade | subroutine | matrix: :, :, exp_matrix: :, : |
| [src/signal_continuous_simulation.f90](../src/signal_continuous_simulation.f90) | scifort_signal_continuous_simulation | impulse | generic |  |
| [src/signal_continuous_simulation.f90](../src/signal_continuous_simulation.f90) | scifort_signal_continuous_simulation | impulse_zpk | generic |  |
| [src/signal_continuous_simulation.f90](../src/signal_continuous_simulation.f90) | scifort_signal_continuous_simulation | lsim | generic |  |
| [src/signal_continuous_simulation.f90](../src/signal_continuous_simulation.f90) | scifort_signal_continuous_simulation | lsim_zpk | generic |  |
| [src/signal_continuous_simulation.f90](../src/signal_continuous_simulation.f90) | scifort_signal_continuous_simulation | step | generic |  |
| [src/signal_continuous_simulation.f90](../src/signal_continuous_simulation.f90) | scifort_signal_continuous_simulation | step_zpk | generic |  |
| [src/signal_convolve.f90](../src/signal_convolve.f90) | scifort_signal_convolve | choose_conv_method | generic |  |
| [src/signal_convolve.f90](../src/signal_convolve.f90) | scifort_signal_convolve | convolve | generic |  |
| [src/signal_convolve.f90](../src/signal_convolve.f90) | scifort_signal_convolve | correlate | generic |  |
| [src/signal_convolve.f90](../src/signal_convolve.f90) | scifort_signal_convolve | correlation_lags | function |  |
| [src/signal_convolve2d.f90](../src/signal_convolve2d.f90) | scifort_signal_convolve2d | convolve2d | generic |  |
| [src/signal_convolve2d.f90](../src/signal_convolve2d.f90) | scifort_signal_convolve2d | correlate2d | generic |  |
| [src/signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) | scifort_signal_cwt_peaks | cwt_complex_wavelet | generic |  |
| [src/signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) | scifort_signal_cwt_peaks | cwt_morlet2 | generic |  |
| [src/signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) | scifort_signal_cwt_peaks | cwt_ricker | function | x: :, widths: : |
| [src/signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) | scifort_signal_cwt_peaks | cwt_wavelet | function | x: :, widths: : |
| [src/signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) | scifort_signal_cwt_peaks | find_peaks_cwt | function | x: :, widths: :, max_distances: : |
| [src/signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) | scifort_signal_cwt_peaks | find_peaks_cwt_complex | generic |  |
| [src/signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) | scifort_signal_cwt_peaks | find_peaks_cwt_magnitude | function | coefficients: :, :, widths: :, max_distances: : |
| [src/signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) | scifort_signal_cwt_peaks | morlet2_wavelet | function |  |
| [src/signal_cwt_peaks.f90](../src/signal_cwt_peaks.f90) | scifort_signal_cwt_peaks | ricker_wavelet | function |  |
| [src/signal_czt.f90](../src/signal_czt.f90) | scifort_signal_czt | czt | generic |  |
| [src/signal_czt.f90](../src/signal_czt.f90) | scifort_signal_czt | czt_points | function |  |
| [src/signal_czt.f90](../src/signal_czt.f90) | scifort_signal_czt | zoom_fft | generic |  |
| [src/signal_czt_nd.f90](../src/signal_czt_nd.f90) | scifort_signal_czt_nd | czt_into | generic |  |
| [src/signal_czt_nd.f90](../src/signal_czt_nd.f90) | scifort_signal_czt_nd | czt_plan_into | generic |  |
| [src/signal_czt_nd.f90](../src/signal_czt_nd.f90) | scifort_signal_czt_nd | zoom_fft_into | generic |  |
| [src/signal_czt_nd.f90](../src/signal_czt_nd.f90) | scifort_signal_czt_nd | zoom_fft_plan_into | generic |  |
| [src/signal_deconvolve.f90](../src/signal_deconvolve.f90) | scifort_signal_deconvolve | deconvolve | generic |  |
| [src/signal_denoise.f90](../src/signal_denoise.f90) | scifort_signal_denoise | medfilt | generic |  |
| [src/signal_denoise.f90](../src/signal_denoise.f90) | scifort_signal_denoise | medfilt2d | generic |  |
| [src/signal_denoise.f90](../src/signal_denoise.f90) | scifort_signal_denoise | wiener | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | butter | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | cheby1 | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | firwin | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | freqz | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | freqz_zpk | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | group_delay | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | group_delay_sos | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | group_delay_zpk | generic |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | kaiser_atten | function |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | kaiser_beta | function |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | kaiserord | function |  |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | sos2tf | function | sos: :, : |
| [src/signal_design.f90](../src/signal_design.f90) | scifort_signal_design | sosfreqz | generic |  |
| [src/signal_detrend.f90](../src/signal_detrend.f90) | scifort_signal_detrend | detrend | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dimpulse | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dimpulse_sos | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dimpulse_zpk | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dlsim | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dlsim_sos | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dlsim_sos_bank | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dlsim_zpk | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dstep | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dstep_sos | generic |  |
| [src/signal_discrete_simulation.f90](../src/signal_discrete_simulation.f90) | scifort_signal_discrete_simulation | dstep_zpk | generic |  |
| [src/signal_dlti.f90](../src/signal_dlti.f90) | scifort_signal_dlti | dlti | generic |  |
| [src/signal_dlti.f90](../src/signal_dlti.f90) | scifort_signal_dlti | dlti_ss | generic |  |
| [src/signal_dlti.f90](../src/signal_dlti.f90) | scifort_signal_dlti | dlti_tf | generic |  |
| [src/signal_dlti.f90](../src/signal_dlti.f90) | scifort_signal_dlti | dlti_zpk | generic |  |
| [src/signal_dpss.f90](../src/signal_dpss.f90) | scifort_signal_dpss | dpss | function |  |
| [src/signal_ellipap.f90](../src/signal_ellipap.f90) | scifort_signal_ellipap | ellipap | function |  |
| [src/signal_elliptic.f90](../src/signal_elliptic.f90) | scifort_signal_elliptic | elliptic_analog_zpk | function | cutoff: : |
| [src/signal_elliptic.f90](../src/signal_elliptic.f90) | scifort_signal_elliptic | elliptic_k | function |  |
| [src/signal_elliptic.f90](../src/signal_elliptic.f90) | scifort_signal_elliptic | elliptic_k_complement | function |  |
| [src/signal_envelope.f90](../src/signal_envelope.f90) | scifort_signal_envelope | envelope | generic |  |
| [src/signal_envelope.f90](../src/signal_envelope.f90) | scifort_signal_envelope | envelope_into | generic |  |
| [src/signal_filtfilt.f90](../src/signal_filtfilt.f90) | scifort_signal_filtfilt | filtfilt | generic |  |
| [src/signal_filtfilt.f90](../src/signal_filtfilt.f90) | scifort_signal_filtfilt | sosfiltfilt | generic |  |
| [src/signal_filtfilt.f90](../src/signal_filtfilt.f90) | scifort_signal_filtfilt | valid_sos_gust_complex | function | sos: :, : |
| [src/signal_filtfilt.f90](../src/signal_filtfilt.f90) | scifort_signal_filtfilt | valid_sos_gust_real | function | sos: :, : |
| [src/signal_filtfilt_gust.f90](../src/signal_filtfilt_gust.f90) | scifort_signal_filtfilt_gust | filtfilt_gust | generic |  |
| [src/signal_filtfilt_gust.f90](../src/signal_filtfilt_gust.f90) | scifort_signal_filtfilt_gust | sosfiltfilt_gust | generic |  |
| [src/signal_fir2d.f90](../src/signal_fir2d.f90) | scifort_signal_fir2d | firwin_2d | generic |  |
| [src/signal_fir_advanced.f90](../src/signal_fir_advanced.f90) | scifort_signal_fir_advanced | firls | function | bands: :, desired: :, weight: : |
| [src/signal_fir_advanced.f90](../src/signal_fir_advanced.f90) | scifort_signal_fir_advanced | firwin2 | function | freq: :, gain: :, window_coefficients: :, window_values: : |
| [src/signal_fir_advanced.f90](../src/signal_fir_advanced.f90) | scifort_signal_fir_advanced | minimum_phase | function | h: : |
| [src/signal_fixed_taper_spectrogram.f90](../src/signal_fixed_taper_spectrogram.f90) | scifort_signal_fixed_taper_spectrogram | fixed_taper_spectral_matrix_spectrogram | generic |  |
| [src/signal_fourier_resample.f90](../src/signal_fourier_resample.f90) | scifort_signal_fourier_resample | evaluate_complex_frequency_window | subroutine | weights: : |
| [src/signal_fourier_resample.f90](../src/signal_fourier_resample.f90) | scifort_signal_fourier_resample | evaluate_real_frequency_window | subroutine | weights: : |
| [src/signal_fourier_resample.f90](../src/signal_fourier_resample.f90) | scifort_signal_fourier_resample | resample | generic |  |
| [src/signal_frequency_transforms.f90](../src/signal_frequency_transforms.f90) | scifort_signal_frequency_transforms | lp2bp | generic |  |
| [src/signal_frequency_transforms.f90](../src/signal_frequency_transforms.f90) | scifort_signal_frequency_transforms | lp2bp_zpk | generic |  |
| [src/signal_frequency_transforms.f90](../src/signal_frequency_transforms.f90) | scifort_signal_frequency_transforms | lp2bs | generic |  |
| [src/signal_frequency_transforms.f90](../src/signal_frequency_transforms.f90) | scifort_signal_frequency_transforms | lp2bs_zpk | generic |  |
| [src/signal_frequency_transforms.f90](../src/signal_frequency_transforms.f90) | scifort_signal_frequency_transforms | lp2hp | generic |  |
| [src/signal_frequency_transforms.f90](../src/signal_frequency_transforms.f90) | scifort_signal_frequency_transforms | lp2hp_zpk | generic |  |
| [src/signal_frequency_transforms.f90](../src/signal_frequency_transforms.f90) | scifort_signal_frequency_transforms | lp2lp | generic |  |
| [src/signal_frequency_transforms.f90](../src/signal_frequency_transforms.f90) | scifort_signal_frequency_transforms | lp2lp_zpk | generic |  |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | band_group_coherence_matrix | function | bands: :, :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | band_group_coherence_tf_matrix | function | bands: :, :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | group_coherence_matrix | function | group_a: :, group_b: :, conditioned_on: : |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | group_coherence_tf_matrix | function | group_a: :, group_b: :, conditioned_on: : |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | multitaper_band_group_coherence | generic |  |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | multitaper_group_coherence | generic |  |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | multitaper_tf_band_group_coherence | generic |  |
| [src/signal_group_coherence.f90](../src/signal_group_coherence.f90) | scifort_signal_group_coherence | multitaper_tf_group_coherence | generic |  |
| [src/signal_hilbert.f90](../src/signal_hilbert.f90) | scifort_signal_hilbert | hilbert | function | x: : |
| [src/signal_hilbert.f90](../src/signal_hilbert.f90) | scifort_signal_hilbert | hilbert2 | generic |  |
| [src/signal_hilbert_nd.f90](../src/signal_hilbert_nd.f90) | scifort_signal_hilbert_nd | hilbert2_into | subroutine | x: .., y: .., axes: :, n: : |
| [src/signal_hilbert_nd.f90](../src/signal_hilbert_nd.f90) | scifort_signal_hilbert_nd | hilbert_into | subroutine | x: .., y: .. |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | buttord | generic |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | cheb1ord | generic |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | cheb2ord | generic |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | cheby2 | generic |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | ellip | generic |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | ellipord | generic |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | gammatone | function |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | iircomb | function |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | iirdesign | generic |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | iirfilter | generic |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | iirnotch | function |  |
| [src/signal_iir_extra.f90](../src/signal_iir_extra.f90) | scifort_signal_iir_extra | iirpeak | function |  |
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
| [src/signal_istft.f90](../src/signal_istft.f90) | scifort_signal_istft | check_cola | generic |  |
| [src/signal_istft.f90](../src/signal_istft.f90) | scifort_signal_istft | check_nola | generic |  |
| [src/signal_istft.f90](../src/signal_istft.f90) | scifort_signal_istft | istft | generic |  |
| [src/signal_istft_nd.f90](../src/signal_istft_nd.f90) | scifort_signal_istft_nd | istft_into | generic |  |
| [src/signal_istft_stream.f90](../src/signal_istft_stream.f90) | scifort_signal_istft_stream | istft_stream_finish | generic |  |
| [src/signal_istft_stream.f90](../src/signal_istft_stream.f90) | scifort_signal_istft_stream | istft_stream_init | subroutine | window_values: : |
| [src/signal_istft_stream.f90](../src/signal_istft_stream.f90) | scifort_signal_istft_stream | istft_stream_push | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | bode | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | bode_mimo | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | bode_zpk | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | dbode | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | dbode_mimo | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | dbode_zpk | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | dfreqresp | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | dfreqresp_mimo | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | dfreqresp_zpk | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | freqresp | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | freqresp_mimo | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | freqresp_zpk | generic |  |
| [src/signal_lti_frequency.f90](../src/signal_lti_frequency.f90) | scifort_signal_lti_frequency | prepare_mimo_frequency | generic |  |
| [src/signal_multiple_coherence.f90](../src/signal_multiple_coherence.f90) | scifort_signal_multiple_coherence | multiple_coherence_matrix | function |  |
| [src/signal_multiple_coherence.f90](../src/signal_multiple_coherence.f90) | scifort_signal_multiple_coherence | multiple_coherence_tf_matrix | function |  |
| [src/signal_multiple_coherence.f90](../src/signal_multiple_coherence.f90) | scifort_signal_multiple_coherence | multitaper_multiple_coherence | generic |  |
| [src/signal_multiple_coherence.f90](../src/signal_multiple_coherence.f90) | scifort_signal_multiple_coherence | multitaper_tf_multiple_coherence | generic |  |
| [src/signal_multirate_nd_into.f90](../src/signal_multirate_nd_into.f90) | scifort_signal_multirate_nd_into | decimate_into | generic |  |
| [src/signal_multirate_nd_into.f90](../src/signal_multirate_nd_into.f90) | scifort_signal_multirate_nd_into | resample_into | generic |  |
| [src/signal_multirate_nd_into.f90](../src/signal_multirate_nd_into.f90) | scifort_signal_multirate_nd_into | resample_poly_into | generic |  |
| [src/signal_multirate_nd_into.f90](../src/signal_multirate_nd_into.f90) | scifort_signal_multirate_nd_into | upfirdn_into | generic |  |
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
| [src/signal_partial_fraction.f90](../src/signal_partial_fraction.f90) | scifort_signal_partial_fraction | invres | generic |  |
| [src/signal_partial_fraction.f90](../src/signal_partial_fraction.f90) | scifort_signal_partial_fraction | invresz | generic |  |
| [src/signal_partial_fraction.f90](../src/signal_partial_fraction.f90) | scifort_signal_partial_fraction | residue | generic |  |
| [src/signal_partial_fraction.f90](../src/signal_partial_fraction.f90) | scifort_signal_partial_fraction | residuez | generic |  |
| [src/signal_peak_excursion.f90](../src/signal_peak_excursion.f90) | scifort_signal_peak_excursion | peak_detect | subroutine | x: :, imx: :, mx: :, imn: :, mn: : |
| [src/signal_peaks.f90](../src/signal_peaks.f90) | scifort_signal_peaks | find_peaks | function | x: :, height_min_samples: :, height_max_samples: :, threshold_min_samples: :, threshold_max_samples: :, prominence_min_samples: :, prominence_max_samples: :, width_min_samples: :, width_max_samples: :, plateau_size_min_samples: :, plateau_size_max_samples: : |
| [src/signal_peaks.f90](../src/signal_peaks.f90) | scifort_signal_peaks | peak_prominences | subroutine | x: :, peaks: :, prominences: :, left_bases: :, right_bases: : |
| [src/signal_peaks.f90](../src/signal_peaks.f90) | scifort_signal_peaks | peak_widths | subroutine | x: :, peaks: :, widths: :, width_heights: :, left_ips: :, right_ips: :, prominences: :, left_bases: :, right_bases: : |
| [src/signal_periodic.f90](../src/signal_periodic.f90) | scifort_signal_periodic | sawtooth | generic |  |
| [src/signal_periodic.f90](../src/signal_periodic.f90) | scifort_signal_periodic | square | generic |  |
| [src/signal_periodic.f90](../src/signal_periodic.f90) | scifort_signal_periodic | unit_impulse | generic |  |
| [src/signal_place_poles.f90](../src/signal_place_poles.f90) | scifort_signal_place_poles | place_poles | generic |  |
| [src/signal_place_poles_mimo.f90](../src/signal_place_poles_mimo.f90) | scifort_signal_place_poles_mimo | place_poles_mimo_nullspace | subroutine | a: :, :, b: :, :, poles: :, gain: :, : |
| [src/signal_relative_extrema.f90](../src/signal_relative_extrema.f90) | scifort_signal_relative_extrema | argrelextrema | function | x: : |
| [src/signal_relative_extrema.f90](../src/signal_relative_extrema.f90) | scifort_signal_relative_extrema | argrelextrema_mask_into | subroutine | x: .., mask: .. |
| [src/signal_relative_extrema.f90](../src/signal_relative_extrema.f90) | scifort_signal_relative_extrema | argrelmax | function | x: : |
| [src/signal_relative_extrema.f90](../src/signal_relative_extrema.f90) | scifort_signal_relative_extrema | argrelmax_mask_into | subroutine | x: .., mask: .. |
| [src/signal_relative_extrema.f90](../src/signal_relative_extrema.f90) | scifort_signal_relative_extrema | argrelmin | function | x: : |
| [src/signal_relative_extrema.f90](../src/signal_relative_extrema.f90) | scifort_signal_relative_extrema | argrelmin_mask_into | subroutine | x: .., mask: .. |
| [src/signal_remez.f90](../src/signal_remez.f90) | scifort_signal_remez | remez | function | bands: :, desired: :, weight: : |
| [src/signal_resample.f90](../src/signal_resample.f90) | scifort_signal_resample | decimate | generic |  |
| [src/signal_resample.f90](../src/signal_resample.f90) | scifort_signal_resample | resample_poly | generic |  |
| [src/signal_resample.f90](../src/signal_resample.f90) | scifort_signal_resample | upfirdn | generic |  |
| [src/signal_sequences.f90](../src/signal_sequences.f90) | scifort_signal_sequences | max_len_seq | function | state: :, taps: : |
| [src/signal_spatial.f90](../src/signal_spatial.f90) | scifort_signal_spatial | order_filter | generic |  |
| [src/signal_spatial.f90](../src/signal_spatial.f90) | scifort_signal_spatial | sepfir2d | generic |  |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | array_median | function | values: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | coherence | function | x: :, y: :, window_coefficients: :, window_values: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | csd | function | x: :, y: :, window_coefficients: :, window_values: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | fill_stft_edges | generic |  |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | forward_fft | subroutine | values: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | forward_fft_planned | subroutine | values: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | gauss_spline | function |  |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | get_window | function | coefficients: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | median_bias | function |  |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | periodogram | function | x: :, window_coefficients: :, window_values: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | spectral_named_window | function | coefficients: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | spectral_setup | subroutine | w: :, window_coefficients: :, window_values: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | spectral_unwrap_phase | subroutine | phase: :, : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | spectrogram | function | x: :, window_coefficients: :, window_values: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | stft | function | x: :, window_coefficients: :, window_values: : |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | stft_edge_mode_valid | function |  |
| [src/signal_spectral.f90](../src/signal_spectral.f90) | scifort_signal_spectral | welch | function | x: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | coherence_complex | function | x: :, y: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | coherence_complex_real | function | x: :, y: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | coherence_real_complex | function | x: :, y: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | csd_complex | function | x: :, y: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | csd_complex_real | function | x: :, y: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | csd_real_complex | function | x: :, y: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | periodogram_complex | function | x: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | spectrogram_complex | function | x: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | stft_complex | function | x: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_complex.f90](../src/signal_spectral_complex.f90) | scifort_signal_spectral_complex | welch_complex | function | x: :, window_coefficients: :, window_values: : |
| [src/signal_spectral_nd.f90](../src/signal_spectral_nd.f90) | scifort_signal_spectral_nd | coherence_into | generic |  |
| [src/signal_spectral_nd.f90](../src/signal_spectral_nd.f90) | scifort_signal_spectral_nd | csd_into | generic |  |
| [src/signal_spectral_nd.f90](../src/signal_spectral_nd.f90) | scifort_signal_spectral_nd | flatten_complex | subroutine | x: .., flat: : |
| [src/signal_spectral_nd.f90](../src/signal_spectral_nd.f90) | scifort_signal_spectral_nd | flatten_real | subroutine | x: .., flat: : |
| [src/signal_spectral_nd.f90](../src/signal_spectral_nd.f90) | scifort_signal_spectral_nd | periodogram_into | generic |  |
| [src/signal_spectral_nd.f90](../src/signal_spectral_nd.f90) | scifort_signal_spectral_nd | scatter_complex | subroutine | y: .., flat: : |
| [src/signal_spectral_nd.f90](../src/signal_spectral_nd.f90) | scifort_signal_spectral_nd | scatter_real | subroutine | y: .., flat: : |
| [src/signal_spectral_nd.f90](../src/signal_spectral_nd.f90) | scifort_signal_spectral_nd | welch_into | generic |  |
| [src/signal_spline.f90](../src/signal_spline.f90) | scifort_signal_spline | cspline1d | generic |  |
| [src/signal_spline.f90](../src/signal_spline.f90) | scifort_signal_spline | cspline1d_eval | generic |  |
| [src/signal_spline.f90](../src/signal_spline.f90) | scifort_signal_spline | qspline1d | generic |  |
| [src/signal_spline.f90](../src/signal_spline.f90) | scifort_signal_spline | qspline1d_eval | generic |  |
| [src/signal_spline2d.f90](../src/signal_spline2d.f90) | scifort_signal_spline2d | cspline2d | generic |  |
| [src/signal_spline2d.f90](../src/signal_spline2d.f90) | scifort_signal_spline2d | qspline2d | generic |  |
| [src/signal_spline2d.f90](../src/signal_spline2d.f90) | scifort_signal_spline2d | spline_filter | generic |  |
| [src/signal_spline2d.f90](../src/signal_spline2d.f90) | scifort_signal_spline2d | symmetric_iir1 | function | signal: : |
| [src/signal_spline2d.f90](../src/signal_spline2d.f90) | scifort_signal_spline2d | symmetric_iir2 | function | signal: : |
| [src/signal_spline2d_eval.f90](../src/signal_spline2d_eval.f90) | scifort_signal_spline2d_eval | cspline2d_eval | generic |  |
| [src/signal_spline2d_eval.f90](../src/signal_spline2d_eval.f90) | scifort_signal_spline2d_eval | cspline2d_grid | generic |  |
| [src/signal_spline2d_eval.f90](../src/signal_spline2d_eval.f90) | scifort_signal_spline2d_eval | qspline2d_eval | generic |  |
| [src/signal_spline2d_eval.f90](../src/signal_spline2d_eval.f90) | scifort_signal_spline2d_eval | qspline2d_grid | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | affine_transform_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | cspline_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_affine_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_affine_with_gradient_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_affine_with_hessian_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_displacement_grid_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_displacement_grid_with_gradient_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_displacement_grid_with_hessian_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_displacement_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_displacement_with_gradient_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_displacement_with_hessian_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_geometric_batch_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_geometric_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_grid_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_grid_with_gradient_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_grid_with_hessian_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_tensor_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_with_gradient_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | evaluate_spline_plan_with_hessian_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | geometric_transform_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | map_coordinates_grid_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | map_coordinates_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | prepare_spline_plan_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | qspline_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | rotate_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | rotate_shape_nd | function | input_shape: :, axes: : |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | shift_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | spline_filter1d | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | spline_filter_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | zoom_nd | generic |  |
| [src/signal_spline_nd.f90](../src/signal_spline_nd.f90) | scifort_signal_spline_nd | zoom_shape_nd | generic |  |
| [src/signal_state_space.f90](../src/signal_state_space.f90) | scifort_signal_state_space | ss2tf | generic |  |
| [src/signal_state_space.f90](../src/signal_state_space.f90) | scifort_signal_state_space | ss2zpk | generic |  |
| [src/signal_state_space.f90](../src/signal_state_space.f90) | scifort_signal_state_space | tf2ss | generic |  |
| [src/signal_state_space.f90](../src/signal_state_space.f90) | scifort_signal_state_space | zpk2ss | generic |  |
| [src/signal_stft_dual.f90](../src/signal_stft_dual.f90) | scifort_signal_stft_dual | closest_stft_dual_window | generic |  |
| [src/signal_stft_stream.f90](../src/signal_stft_stream.f90) | scifort_signal_stft_stream | spectrogram_stream_finish | subroutine | power: :, :, times: : |
| [src/signal_stft_stream.f90](../src/signal_stft_stream.f90) | scifort_signal_stft_stream | spectrogram_stream_init | subroutine | window_values: : |
| [src/signal_stft_stream.f90](../src/signal_stft_stream.f90) | scifort_signal_stft_stream | spectrogram_stream_push | generic |  |
| [src/signal_stft_stream.f90](../src/signal_stft_stream.f90) | scifort_signal_stft_stream | stft_stream_finish | subroutine | values: :, :, times: : |
| [src/signal_stft_stream.f90](../src/signal_stft_stream.f90) | scifort_signal_stft_stream | stft_stream_frequencies | subroutine | frequencies: : |
| [src/signal_stft_stream.f90](../src/signal_stft_stream.f90) | scifort_signal_stft_stream | stft_stream_init | subroutine | window_values: : |
| [src/signal_stft_stream.f90](../src/signal_stft_stream.f90) | scifort_signal_stft_stream | stft_stream_push | generic |  |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | istft_stream_multi_finish | generic |  |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | istft_stream_multi_init | subroutine | window_values: : |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | istft_stream_multi_push | generic |  |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | spectrogram_stream_multi_finish | subroutine | power: :, :, :, times: : |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | spectrogram_stream_multi_init | subroutine | window_values: : |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | spectrogram_stream_multi_push | generic |  |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | stft_stream_multi_finish | subroutine | values: :, :, :, times: : |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | stft_stream_multi_frequencies | subroutine | frequencies: : |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | stft_stream_multi_init | subroutine | window_values: : |
| [src/signal_stream_multi.f90](../src/signal_stream_multi.f90) | scifort_signal_stream_multi | stft_stream_multi_push | generic |  |
| [src/signal_symiir.f90](../src/signal_symiir.f90) | scifort_signal_symiir | symiirorder1 | generic |  |
| [src/signal_symiir.f90](../src/signal_symiir.f90) | scifort_signal_symiir | symiirorder2 | generic |  |
| [src/signal_tf_normalize.f90](../src/signal_tf_normalize.f90) | scifort_signal_tf_normalize | normalize | generic |  |
| [src/signal_timefreq_nd.f90](../src/signal_timefreq_nd.f90) | scifort_signal_timefreq_nd | spectrogram_into | generic |  |
| [src/signal_timefreq_nd.f90](../src/signal_timefreq_nd.f90) | scifort_signal_timefreq_nd | stft_into | generic |  |
| [src/signal_unique_roots.f90](../src/signal_unique_roots.f90) | scifort_signal_unique_roots | unique_roots | generic |  |
| [src/signal_var1_taper_spectrum.f90](../src/signal_var1_taper_spectrum.f90) | scifort_signal_var1_taper_spectrum | var1_expected_taper_spectrum | function | a: :, :, innovation_covariance: :, :, taper: :, frequencies: : |
| [src/signal_varp_canonical_target.f90](../src/signal_varp_canonical_target.f90) | scifort_signal_varp_canonical_target | varp_expected_band_canonical_coherence | function | a: :, :, :, innovation_covariance: :, :, taper: :, bands: :, :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_varp_canonical_target.f90](../src/signal_varp_canonical_target.f90) | scifort_signal_varp_canonical_target | varp_expected_canonical_coherence | function | a: :, :, :, innovation_covariance: :, :, taper: :, frequencies: :, group_a: :, group_b: :, conditioned_on: : |
| [src/signal_varp_multitaper_target.f90](../src/signal_varp_multitaper_target.f90) | scifort_signal_varp_multitaper_target | varp_expected_band_multitaper_canonical_coherence | function | a: :, :, :, innovation_covariance: :, :, tapers: :, :, bands: :, :, group_a: :, group_b: :, conditioned_on: :, taper_weights: : |
| [src/signal_varp_multitaper_target.f90](../src/signal_varp_multitaper_target.f90) | scifort_signal_varp_multitaper_target | varp_expected_band_multitaper_spectrum | function | a: :, :, :, innovation_covariance: :, :, tapers: :, :, bands: :, :, taper_weights: : |
| [src/signal_varp_multitaper_target.f90](../src/signal_varp_multitaper_target.f90) | scifort_signal_varp_multitaper_target | varp_expected_multitaper_canonical_coherence | function | a: :, :, :, innovation_covariance: :, :, tapers: :, :, frequencies: :, group_a: :, group_b: :, conditioned_on: :, taper_weights: : |
| [src/signal_varp_multitaper_target.f90](../src/signal_varp_multitaper_target.f90) | scifort_signal_varp_multitaper_target | varp_expected_multitaper_spectrum | function | a: :, :, :, innovation_covariance: :, :, tapers: :, :, frequencies: :, taper_weights: : |
| [src/signal_varp_taper_spectrum.f90](../src/signal_varp_taper_spectrum.f90) | scifort_signal_varp_taper_spectrum | varp_expected_band_taper_spectrum | function | a: :, :, :, innovation_covariance: :, :, taper: :, bands: :, : |
| [src/signal_varp_taper_spectrum.f90](../src/signal_varp_taper_spectrum.f90) | scifort_signal_varp_taper_spectrum | varp_expected_taper_spectrum | function | a: :, :, :, innovation_covariance: :, :, taper: :, frequencies: : |
| [src/signal_waveforms.f90](../src/signal_waveforms.f90) | scifort_signal_waveforms | chirp | function | t: : |
| [src/signal_waveforms.f90](../src/signal_waveforms.f90) | scifort_signal_waveforms | chirp_complex | function | t: : |
| [src/signal_waveforms.f90](../src/signal_waveforms.f90) | scifort_signal_waveforms | gausspulse | function | t: :, quadrature: :, envelope: : |
| [src/signal_waveforms.f90](../src/signal_waveforms.f90) | scifort_signal_waveforms | gausspulse_cutoff | function |  |
| [src/signal_waveforms.f90](../src/signal_waveforms.f90) | scifort_signal_waveforms | sweep_poly | function | t: :, poly: : |
| [src/signal_whittaker.f90](../src/signal_whittaker.f90) | scifort_signal_whittaker | whittaker_henderson | function | signal: :, weights: : |
| [src/signal_windows_extra.f90](../src/signal_windows_extra.f90) | scifort_signal_windows_extra | chebwin | function |  |
| [src/signal_windows_extra.f90](../src/signal_windows_extra.f90) | scifort_signal_windows_extra | general_cosine | function | coefficients: : |
| [src/signal_windows_extra.f90](../src/signal_windows_extra.f90) | scifort_signal_windows_extra | kaiser_bessel_derived | function |  |
| [src/signal_windows_extra.f90](../src/signal_windows_extra.f90) | scifort_signal_windows_extra | taylor | function |  |
| [src/signal_windows_extra.f90](../src/signal_windows_extra.f90) | scifort_signal_windows_extra | window_samples | function |  |
| [src/signal_zpk_conversion.f90](../src/signal_zpk_conversion.f90) | scifort_signal_zpk_conversion | sos2zpk | generic |  |
| [src/signal_zpk_conversion.f90](../src/signal_zpk_conversion.f90) | scifort_signal_zpk_conversion | tf2sos | generic |  |
| [src/signal_zpk_conversion.f90](../src/signal_zpk_conversion.f90) | scifort_signal_zpk_conversion | tf2zpk | generic |  |
| [src/signal_zpk_conversion.f90](../src/signal_zpk_conversion.f90) | scifort_signal_zpk_conversion | zpk2sos | generic |  |
| [src/signal_zpk_conversion.f90](../src/signal_zpk_conversion.f90) | scifort_signal_zpk_conversion | zpk2tf | generic |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | bsr_from_dense | function | dense: :, : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | bsr_matvec | function | x: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | bsr_to_csr | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | bsr_to_dense | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csc_from_coo | function | rows: :, columns: :, values: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csc_from_dense | function | dense: :, : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csc_matvec | function | x: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csc_to_csr | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csc_to_dense | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csc_transpose | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_add | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_assign | generic |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_assign_coo | subroutine | rows: :, columns: :, values: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_block | generic |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_block_diag | function | blocks: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_bmat | function | blocks: :, :, row_sizes: :, col_sizes: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_delete_columns | subroutine | columns: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_delete_entries | subroutine | rows: :, columns: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_delete_rows | subroutine | rows: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_diagonal | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_diags | function | offsets: :, diag_ptr: :, values: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_elementwise_multiply | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_eliminate_zeros | subroutine |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_eye | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_from_coo | function | rows: :, columns: :, values: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_from_dense | function | dense: :, : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_get | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_hstack | function | blocks: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_kron | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_kronsum | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_matmul | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_matvec | function | x: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_reshape | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_scale | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_select | function | rows: :, columns: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_set | subroutine |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_setdiag | subroutine | values: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_slice | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_to_bsr | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_to_coo | subroutine | rows: :, columns: :, values: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_to_csc | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_to_dense | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_to_dia | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_transpose | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_tril | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_triu | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | csr_vstack | function | blocks: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | dia_from_data | function | offsets: :, data: :, : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | dia_from_dense | function | dense: :, : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | dia_matvec | function | x: : |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | dia_to_csr | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | dia_to_dense | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | valid_bsr | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | valid_csc | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | valid_csr | function |  |
| [src/sparse.f90](../src/sparse.f90) | scifort_sparse | valid_dia | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csc_complex_from_coo | function | rows: :, columns: :, values: : |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csc_complex_from_dense | function | dense: :, : |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csc_complex_hermitian | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csc_complex_matvec | function | x: : |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csc_complex_to_csr | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csc_complex_to_dense | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csc_complex_transpose | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_conjugate | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_from_coo | function | rows: :, columns: :, values: : |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_from_coo_nd | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_from_dense | function | dense: :, : |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_from_real | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_hermitian | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_matmat | function | x: :, : |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_matvec | function | x: : |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_to_coo_nd | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_to_csc | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_to_dense | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | csr_complex_transpose | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | valid_csc_complex | function |  |
| [src/sparse_complex.f90](../src/sparse_complex.f90) | scifort_sparse_complex | valid_csr_complex | function |  |
| [src/sparse_complex_ilu.f90](../src/sparse_complex_ilu.f90) | scifort_sparse_complex_ilu | ilu0_complex | subroutine |  |
| [src/sparse_complex_ilu.f90](../src/sparse_complex_ilu.f90) | scifort_sparse_complex_ilu | ilu0_complex_apply | subroutine | b: :, x: : |
| [src/sparse_complex_ilu.f90](../src/sparse_complex_ilu.f90) | scifort_sparse_complex_ilu | ilu0_complex_solve | subroutine | b: :, x: : |
| [src/sparse_complex_ilu.f90](../src/sparse_complex_ilu.f90) | scifort_sparse_complex_ilu | valid_ilu0_complex | function |  |
| [src/sparse_constructors.f90](../src/sparse_constructors.f90) | scifort_sparse_constructors | csr_diags_array | function | diagonals: :, offsets: : |
| [src/sparse_constructors.f90](../src/sparse_constructors.f90) | scifort_sparse_constructors | csr_rand | function |  |
| [src/sparse_constructors.f90](../src/sparse_constructors.f90) | scifort_sparse_constructors | csr_random | function | data_values: : |
| [src/sparse_constructors.f90](../src/sparse_constructors.f90) | scifort_sparse_constructors | csr_random_array | generic |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_eliminate_zeros | subroutine |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_find | subroutine | rows: :, columns: :, values: : |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_from_csc | function |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_from_csr | function |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_from_dense | function | dense: :, : |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_from_triplets | function | rows: :, columns: :, values: : |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_get | function |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_matvec | function | x: : |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_sum_duplicates | subroutine |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_to_csc | function |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_to_csr | function |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_to_dense | function |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | coo_transpose | function |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | csc_find | subroutine | rows: :, columns: :, values: : |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | csr_find | subroutine | rows: :, columns: :, values: : |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | sparse_find | generic |  |
| [src/sparse_coo.f90](../src/sparse_coo.f90) | scifort_sparse_coo | valid_coo | function |  |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_eliminate_zeros | subroutine |  |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_from_coo | function |  |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_from_dense | function | dense: .. |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_from_dense_flat | function | dims: :, flat: : |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_from_triplets | function | dims: :, coordinates: :, :, values: : |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_get | function | indices: : |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_is_canonical | function |  |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_reshape | function | new_shape: : |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_sum_duplicates | subroutine |  |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_to_coo | function |  |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_to_dense | subroutine | dense: .. |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_to_dense_flat | function |  |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | coo_nd_transpose | function | axes: : |
| [src/sparse_coo_nd.f90](../src/sparse_coo_nd.f90) | scifort_sparse_coo_nd | valid_coo_nd | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_and | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_compare_scalar | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_count_true | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_difference | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_filter | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_from_coo | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_from_points | function | dims: :, points: :, : |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_get | function | point: : |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_not | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_or | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_to_coo | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | coo_nd_bool_xor | function |  |
| [src/sparse_coo_nd_bool.f90](../src/sparse_coo_nd_bool.f90) | scifort_sparse_coo_nd_bool | valid_coo_nd_bool_mask | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_all | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_all_axis | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_and_broadcast | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_any | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_any_axis | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_broadcast_to | function | target_shape: : |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_count_axis | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_count_get | function | point: : |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_difference_broadcast | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_or_broadcast | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | coo_nd_bool_xor_broadcast | function |  |
| [src/sparse_coo_nd_bool_reduce.f90](../src/sparse_coo_nd_bool_reduce.f90) | scifort_sparse_coo_nd_bool_reduce | valid_coo_nd_bool_count_array | function |  |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_conjugate | function |  |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_eliminate_zeros | subroutine |  |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_from_dense | function | dense: .. |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_from_dense_flat | function | dims: :, flat: : |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_from_real | function |  |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_from_triplets | function | dims: :, coordinates: :, :, values: : |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_get | function | indices: : |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_hermitian | function |  |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_is_canonical | function |  |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_reshape | function | new_shape: : |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_sum_duplicates | subroutine |  |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_to_dense | subroutine | dense: .. |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_to_dense_flat | function |  |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_to_real | function |  |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | coo_nd_complex_transpose | function | axes: : |
| [src/sparse_coo_nd_complex.f90](../src/sparse_coo_nd_complex.f90) | scifort_sparse_coo_nd_complex | valid_coo_nd_complex | function |  |
| [src/sparse_coo_nd_complex_ops.f90](../src/sparse_coo_nd_complex_ops.f90) | scifort_sparse_coo_nd_complex_ops | coo_nd_complex_add | function |  |
| [src/sparse_coo_nd_complex_ops.f90](../src/sparse_coo_nd_complex_ops.f90) | scifort_sparse_coo_nd_complex_ops | coo_nd_complex_broadcast_to | function | new_shape: : |
| [src/sparse_coo_nd_complex_ops.f90](../src/sparse_coo_nd_complex_ops.f90) | scifort_sparse_coo_nd_complex_ops | coo_nd_complex_multiply | function |  |
| [src/sparse_coo_nd_complex_ops.f90](../src/sparse_coo_nd_complex_ops.f90) | scifort_sparse_coo_nd_complex_ops | coo_nd_complex_sum_all | function |  |
| [src/sparse_coo_nd_complex_ops.f90](../src/sparse_coo_nd_complex_ops.f90) | scifort_sparse_coo_nd_complex_ops | coo_nd_complex_sum_axes | function | axes: : |
| [src/sparse_coo_nd_complex_ops.f90](../src/sparse_coo_nd_complex_ops.f90) | scifort_sparse_coo_nd_complex_ops | coo_nd_complex_sum_axis | function |  |
| [src/sparse_coo_nd_complex_ops.f90](../src/sparse_coo_nd_complex_ops.f90) | scifort_sparse_coo_nd_complex_ops | coo_nd_complex_tensordot | function | axes_a: :, axes_b: : |
| [src/sparse_coo_nd_complex_ops.f90](../src/sparse_coo_nd_complex_ops.f90) | scifort_sparse_coo_nd_complex_ops | coo_nd_complex_vdot | function |  |
| [src/sparse_coo_nd_edit.f90](../src/sparse_coo_nd_edit.f90) | scifort_sparse_coo_nd_edit | coo_nd_mask_assign | subroutine | mask: : |
| [src/sparse_coo_nd_edit.f90](../src/sparse_coo_nd_edit.f90) | scifort_sparse_coo_nd_edit | coo_nd_mask_axis | function | mask: : |
| [src/sparse_coo_nd_edit.f90](../src/sparse_coo_nd_edit.f90) | scifort_sparse_coo_nd_edit | coo_nd_mask_select | function | mask: : |
| [src/sparse_coo_nd_edit.f90](../src/sparse_coo_nd_edit.f90) | scifort_sparse_coo_nd_edit | coo_nd_scatter | subroutine | points: :, :, values: : |
| [src/sparse_coo_nd_filter.f90](../src/sparse_coo_nd_filter.f90) | scifort_sparse_coo_nd_filter | coo_nd_compare_scalar | function |  |
| [src/sparse_coo_nd_filter.f90](../src/sparse_coo_nd_filter.f90) | scifort_sparse_coo_nd_filter | coo_nd_count_nonzero | function |  |
| [src/sparse_coo_nd_filter.f90](../src/sparse_coo_nd_filter.f90) | scifort_sparse_coo_nd_filter | coo_nd_filter_points | function | points: :, : |
| [src/sparse_coo_nd_filter.f90](../src/sparse_coo_nd_filter.f90) | scifort_sparse_coo_nd_filter | coo_nd_filter_sparse | function |  |
| [src/sparse_coo_nd_filter.f90](../src/sparse_coo_nd_filter.f90) | scifort_sparse_coo_nd_filter | coo_nd_filter_value | function |  |
| [src/sparse_coo_nd_index.f90](../src/sparse_coo_nd_index.f90) | scifort_sparse_coo_nd_index | coo_nd_all | function |  |
| [src/sparse_coo_nd_index.f90](../src/sparse_coo_nd_index.f90) | scifort_sparse_coo_nd_index | coo_nd_at | function |  |
| [src/sparse_coo_nd_index.f90](../src/sparse_coo_nd_index.f90) | scifort_sparse_coo_nd_index | coo_nd_gather | function | points: :, : |
| [src/sparse_coo_nd_index.f90](../src/sparse_coo_nd_index.f90) | scifort_sparse_coo_nd_index | coo_nd_indices | function | indices: : |
| [src/sparse_coo_nd_index.f90](../src/sparse_coo_nd_index.f90) | scifort_sparse_coo_nd_index | coo_nd_select | function | selectors: : |
| [src/sparse_coo_nd_index.f90](../src/sparse_coo_nd_index.f90) | scifort_sparse_coo_nd_index | coo_nd_slice | function |  |
| [src/sparse_coo_nd_ops.f90](../src/sparse_coo_nd_ops.f90) | scifort_sparse_coo_nd_ops | coo_nd_add | function |  |
| [src/sparse_coo_nd_ops.f90](../src/sparse_coo_nd_ops.f90) | scifort_sparse_coo_nd_ops | coo_nd_broadcast_to | function | new_shape: : |
| [src/sparse_coo_nd_ops.f90](../src/sparse_coo_nd_ops.f90) | scifort_sparse_coo_nd_ops | coo_nd_multiply | function |  |
| [src/sparse_coo_nd_ops.f90](../src/sparse_coo_nd_ops.f90) | scifort_sparse_coo_nd_ops | coo_nd_sum_all | function |  |
| [src/sparse_coo_nd_ops.f90](../src/sparse_coo_nd_ops.f90) | scifort_sparse_coo_nd_ops | coo_nd_sum_axes | function | axes: : |
| [src/sparse_coo_nd_ops.f90](../src/sparse_coo_nd_ops.f90) | scifort_sparse_coo_nd_ops | coo_nd_sum_axis | function |  |
| [src/sparse_coo_nd_ops.f90](../src/sparse_coo_nd_ops.f90) | scifort_sparse_coo_nd_ops | coo_nd_tensordot | function | axes_a: :, axes_b: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | bellman_ford | subroutine | distances: :, predecessors: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | bipartite_from_csgraph | function |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | bipartite_from_dense | function | a: :, : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | bipartite_from_edges | function | rows: :, columns: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | breadth_first_order | subroutine | order: :, predecessors: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | breadth_first_tree | function |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | connected_components | subroutine | labels: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | csgraph_from_dense | function | a: :, : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | csgraph_from_edges | function | source: :, target: :, weight: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | csgraph_to_dense | function |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | depth_first_order | subroutine | order: :, predecessors: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | depth_first_tree | function |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | dijkstra | subroutine | distances: :, predecessors: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | floyd_warshall | subroutine | distances: :, :, predecessors: :, : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | johnson | subroutine | distances: :, :, predecessors: :, :, indices: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | laplacian | subroutine | lap: :, :, diagonal: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | laplacian_sparse | subroutine | diagonal: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | maximum_bipartite_matching | subroutine | matching: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | maximum_flow | subroutine |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | min_weight_full_bipartite_matching | subroutine | row_ind: :, col_ind: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | minimum_spanning_tree | function |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | minimum_weight_full_bipartite_matching | subroutine | row_ind: :, col_ind: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | path_from_predecessors | subroutine | predecessors: :, path: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | reconstruct_path | function | predecessors: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | reverse_cuthill_mckee | subroutine | permutation: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | shortest_path | subroutine | distances: :, :, predecessors: :, :, indices: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | structural_rank | subroutine |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | valid_bipartite_graph | function |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | valid_csgraph | function |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | valid_weighted_bipartite_graph | function |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | weighted_bipartite_from_csgraph | function |  |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | weighted_bipartite_from_dense | function | a: :, : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | weighted_bipartite_from_edges | function | rows: :, columns: :, weights: : |
| [src/sparse_csgraph.f90](../src/sparse_csgraph.f90) | scifort_sparse_csgraph | yen | subroutine | distances: :, predecessors: :, : |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_add | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_clear | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_delete | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_eliminate_zeros | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_empty | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_from_coo | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_from_csc | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_from_csr | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_from_dense | function | dense: :, : |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_from_lil | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_get | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_matvec | function | x: : |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_nnz | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_set | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_to_coo | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_to_csc | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_to_csr | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_to_dense | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | dok_transpose | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_add | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_clear | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_delete | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_eliminate_zeros | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_empty | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_from_coo | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_from_csc | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_from_csr | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_from_dense | function | dense: :, : |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_from_dok | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_get | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_matvec | function | x: : |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_nnz | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_set | subroutine |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_to_coo | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_to_csc | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_to_csr | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_to_dense | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | lil_transpose | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | valid_dok | function |  |
| [src/sparse_dok_lil.f90](../src/sparse_dok_lil.f90) | scifort_sparse_dok_lil | valid_lil | function |  |
| [src/sparse_laplacian_nd.f90](../src/sparse_laplacian_nd.f90) | scifort_sparse_laplacian_nd | laplacian_nd | function | grid_shape: : |
| [src/sparse_laplacian_nd.f90](../src/sparse_laplacian_nd.f90) | scifort_sparse_laplacian_nd | laplacian_nd_eigenvalues | subroutine | eigenvalues: : |
| [src/sparse_laplacian_nd.f90](../src/sparse_laplacian_nd.f90) | scifort_sparse_laplacian_nd | laplacian_nd_eigenvectors | subroutine | eigenvectors: :, : |
| [src/sparse_laplacian_nd.f90](../src/sparse_laplacian_nd.f90) | scifort_sparse_laplacian_nd | laplacian_nd_matmat | subroutine | x: :, :, y: :, : |
| [src/sparse_laplacian_nd.f90](../src/sparse_laplacian_nd.f90) | scifort_sparse_laplacian_nd | laplacian_nd_matvec | subroutine | x: :, y: : |
| [src/sparse_laplacian_nd.f90](../src/sparse_laplacian_nd.f90) | scifort_sparse_laplacian_nd | laplacian_nd_shape | subroutine | shape: : |
| [src/sparse_laplacian_nd.f90](../src/sparse_laplacian_nd.f90) | scifort_sparse_laplacian_nd | laplacian_nd_tocsr | function |  |
| [src/sparse_laplacian_nd.f90](../src/sparse_laplacian_nd.f90) | scifort_sparse_laplacian_nd | valid_laplacian_nd | function |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | bicg | subroutine | b: :, x: :, x0: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | bicgstab | subroutine | b: :, x: :, x0: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | cg | subroutine | b: :, x: :, x0: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | cgs | subroutine | b: :, x: :, x0: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | eigs | subroutine | eigenvalues: :, eigenvectors: :, :, v0: :, residual_norms: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | eigs_arnoldi | subroutine | eigenvalues: :, eigenvectors: :, :, v0: :, residual_norms: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | eigsh | subroutine | eigenvalues: :, eigenvectors: :, :, v0: :, residual_norms: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | eigsh_lanczos | subroutine | eigenvalues: :, eigenvectors: :, :, v0: :, residual_norms: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | expm | function |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | expm_multiply | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | expm_multiply_interval | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | funm_multiply_krylov | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | gcrotmk | subroutine | b: :, x: :, x0: :, recycle_u: :, : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | gmres | subroutine | b: :, x: :, x0: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | ilu0 | subroutine |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | ilu0_solve | subroutine | b: :, x: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | inv | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | is_sptriangular | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | lgmres | subroutine | b: :, x: :, x0: :, outer_v: :, : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | lobpcg | subroutine | x0: :, :, eigenvalues: :, eigenvectors: :, :, y: :, :, residual_norms: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | lsmr | subroutine | b: :, x: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | lsqr | subroutine | b: :, x: :, x0: :, var: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | matrix_power | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | minres | subroutine | b: :, x: :, x0: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | norm | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | norm_axis | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | onenormest | function | v: :, w: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | qmr | subroutine | b: :, x: :, x0: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | spbandwidth | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | spilu | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | spilu_solve | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | splu | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | splu_solve | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | spsolve | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | spsolve_triangular | generic |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | svds | subroutine | u: :, :, s: :, vt: :, :, v0: :, residual_norms: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | tfqmr | subroutine | b: :, x: :, x0: : |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | valid_ilu0 | function |  |
| [src/sparse_linalg.f90](../src/sparse_linalg.f90) | scifort_sparse_linalg | valid_splu | function |  |
| [src/sparse_linalg_complex.f90](../src/sparse_linalg_complex.f90) | scifort_sparse_linalg_complex | bicg_complex | generic |  |
| [src/sparse_linalg_complex.f90](../src/sparse_linalg_complex.f90) | scifort_sparse_linalg_complex | bicgstab_complex | generic |  |
| [src/sparse_linalg_complex.f90](../src/sparse_linalg_complex.f90) | scifort_sparse_linalg_complex | cg_complex | generic |  |
| [src/sparse_linalg_complex.f90](../src/sparse_linalg_complex.f90) | scifort_sparse_linalg_complex | gmres_complex | generic |  |
| [src/sparse_linalg_complex.f90](../src/sparse_linalg_complex.f90) | scifort_sparse_linalg_complex | qmr_complex | generic |  |
| [src/sparse_linalg_complex_direct.f90](../src/sparse_linalg_complex_direct.f90) | scifort_sparse_linalg_complex_direct | splu_complex | generic |  |
| [src/sparse_linalg_complex_direct.f90](../src/sparse_linalg_complex_direct.f90) | scifort_sparse_linalg_complex_direct | splu_complex_solve | generic |  |
| [src/sparse_linalg_complex_direct.f90](../src/sparse_linalg_complex_direct.f90) | scifort_sparse_linalg_complex_direct | spsolve_complex | generic |  |
| [src/sparse_linalg_complex_direct.f90](../src/sparse_linalg_complex_direct.f90) | scifort_sparse_linalg_complex_direct | valid_splu_complex | function |  |
| [src/sparse_linalg_complex_eigen.f90](../src/sparse_linalg_complex_eigen.f90) | scifort_sparse_linalg_complex_eigen | eigsh_complex | generic |  |
| [src/sparse_linalg_complex_eigs.f90](../src/sparse_linalg_complex_eigs.f90) | scifort_sparse_linalg_complex_eigs | eigs_complex | generic |  |
| [src/sparse_linalg_complex_eigs.f90](../src/sparse_linalg_complex_eigs.f90) | scifort_sparse_linalg_complex_eigs | eigs_complex_operator | subroutine | eigenvalues: :, eigenvectors: :, :, v0: :, residual_norms: : |
| [src/sparse_linalg_complex_eigs.f90](../src/sparse_linalg_complex_eigs.f90) | scifort_sparse_linalg_complex_eigs | eigs_complex_prepare_shift | generic |  |
| [src/sparse_linalg_complex_expm.f90](../src/sparse_linalg_complex_expm.f90) | scifort_sparse_linalg_complex_expm | expm_multiply_complex | generic |  |
| [src/sparse_linalg_complex_expm.f90](../src/sparse_linalg_complex_expm.f90) | scifort_sparse_linalg_complex_expm | expm_multiply_complex_interval | generic |  |
| [src/sparse_linalg_complex_expm.f90](../src/sparse_linalg_complex_expm.f90) | scifort_sparse_linalg_complex_expm | expm_multiply_complex_operator | generic |  |
| [src/sparse_linalg_complex_expm.f90](../src/sparse_linalg_complex_expm.f90) | scifort_sparse_linalg_complex_expm | expm_multiply_complex_operator_interval | generic |  |
| [src/sparse_linalg_complex_funm.f90](../src/sparse_linalg_complex_funm.f90) | scifort_sparse_linalg_complex_funm | funm_multiply_krylov_complex | generic |  |
| [src/sparse_linalg_complex_funm.f90](../src/sparse_linalg_complex_funm.f90) | scifort_sparse_linalg_complex_funm | funm_multiply_krylov_complex_operator | generic |  |
| [src/sparse_linalg_complex_lsmr.f90](../src/sparse_linalg_complex_lsmr.f90) | scifort_sparse_linalg_complex_lsmr | lsmr_complex | generic |  |
| [src/sparse_linalg_complex_lsqr.f90](../src/sparse_linalg_complex_lsqr.f90) | scifort_sparse_linalg_complex_lsqr | lsqr_complex | generic |  |
| [src/sparse_linalg_complex_svds.f90](../src/sparse_linalg_complex_svds.f90) | scifort_sparse_linalg_complex_svds | svds_complex | generic |  |
| [src/sparse_linalg_complex_triangular.f90](../src/sparse_linalg_complex_triangular.f90) | scifort_sparse_linalg_complex_triangular | spsolve_triangular_complex | generic |  |
| [src/spatial_convex_hull.f90](../src/spatial_convex_hull.f90) | scifort_spatial_convex_hull | convex_hull | function | points: :, : |
| [src/spatial_distance.f90](../src/spatial_distance.f90) | scifort_spatial_distance | cdist | function | xa: :, :, xb: :, :, w: :, variance: :, inv_cov: :, : |
| [src/spatial_distance.f90](../src/spatial_distance.f90) | scifort_spatial_distance | pdist | function | x: :, :, w: :, variance: :, inv_cov: :, : |
| [src/spatial_distance.f90](../src/spatial_distance.f90) | scifort_spatial_distance | point_distance | function | u: :, v: :, w: :, variance: :, inv_cov: :, : |
| [src/spatial_distance.f90](../src/spatial_distance.f90) | scifort_spatial_distance | squareform | generic |  |
| [src/spatial_halfspace.f90](../src/spatial_halfspace.f90) | scifort_spatial_halfspace | halfspace_intersection | function | halfspaces: :, :, interior_point: : |
| [src/spatial_hausdorff.f90](../src/spatial_hausdorff.f90) | scifort_spatial_hausdorff | directed_hausdorff | function | u: :, :, v: :, : |
| [src/spatial_hausdorff.f90](../src/spatial_hausdorff.f90) | scifort_spatial_hausdorff | hausdorff_distance | function | u: :, :, v: :, : |
| [src/spatial_procrustes.f90](../src/spatial_procrustes.f90) | scifort_spatial_procrustes | orthogonal_procrustes | subroutine | a: :, :, b: :, :, rotation: :, : |
| [src/spatial_procrustes.f90](../src/spatial_procrustes.f90) | scifort_spatial_procrustes | procrustes | subroutine | data1: :, :, data2: :, :, mtx1: :, :, mtx2: :, : |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_from_components | function | translation: : |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_from_dual_quat | function | dual_quat: : |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_from_exp_coords | function | exp_coords: : |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_from_matrix | function | matrix: :, : |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_from_rotation | function |  |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_from_translation | function | translation: : |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_identity | function |  |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_stack_from_components | function | translations: :, :, rotations: : |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_stack_from_dual_quat | function | dqs: :, : |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_stack_from_exp_coords | function | coords: :, : |
| [src/spatial_rigid_transform.f90](../src/spatial_rigid_transform.f90) | scifort_spatial_rigid_transform | rigid_stack_from_matrix | function | matrices: :, :, : |
| [src/spatial_rigid_transform_grid.f90](../src/spatial_rigid_transform_grid.f90) | scifort_spatial_rigid_transform_grid | rigid_grid_from_components | generic |  |
| [src/spatial_rigid_transform_grid.f90](../src/spatial_rigid_transform_grid.f90) | scifort_spatial_rigid_transform_grid | rigid_grid_from_dual_quat | function | duals: :, :, : |
| [src/spatial_rigid_transform_grid.f90](../src/spatial_rigid_transform_grid.f90) | scifort_spatial_rigid_transform_grid | rigid_grid_from_exp_coords | function | coords: :, :, : |
| [src/spatial_rigid_transform_grid.f90](../src/spatial_rigid_transform_grid.f90) | scifort_spatial_rigid_transform_grid | rigid_grid_from_matrix | function | matrices: :, :, :, : |
| [src/spatial_rigid_transform_grid.f90](../src/spatial_rigid_transform_grid.f90) | scifort_spatial_rigid_transform_grid | rigid_grid_from_rotation | function |  |
| [src/spatial_rigid_transform_grid.f90](../src/spatial_rigid_transform_grid.f90) | scifort_spatial_rigid_transform_grid | rigid_grid_from_transforms | function | transforms: :, : |
| [src/spatial_rigid_transform_grid.f90](../src/spatial_rigid_transform_grid.f90) | scifort_spatial_rigid_transform_grid | rigid_grid_from_translation | function | translations: :, :, : |
| [src/spatial_rigid_transform_grid.f90](../src/spatial_rigid_transform_grid.f90) | scifort_spatial_rigid_transform_grid | rigid_grid_identity | function | dims: 2 |
| [src/spatial_rotation_grid.f90](../src/spatial_rotation_grid.f90) | scifort_spatial_rotation_grid | rotation_grid_from_davenport | function | axes: :, :, angles: :, :, : |
| [src/spatial_rotation_grid.f90](../src/spatial_rotation_grid.f90) | scifort_spatial_rotation_grid | rotation_grid_from_euler | function | angles: :, :, : |
| [src/spatial_rotation_grid.f90](../src/spatial_rotation_grid.f90) | scifort_spatial_rotation_grid | rotation_grid_from_matrix | function | matrices: :, :, :, : |
| [src/spatial_rotation_grid.f90](../src/spatial_rotation_grid.f90) | scifort_spatial_rotation_grid | rotation_grid_from_mrp | function | mrps: :, :, : |
| [src/spatial_rotation_grid.f90](../src/spatial_rotation_grid.f90) | scifort_spatial_rotation_grid | rotation_grid_from_quat | function | quats: :, :, : |
| [src/spatial_rotation_grid.f90](../src/spatial_rotation_grid.f90) | scifort_spatial_rotation_grid | rotation_grid_from_rotations | function | rotations: :, : |
| [src/spatial_rotation_grid.f90](../src/spatial_rotation_grid.f90) | scifort_spatial_rotation_grid | rotation_grid_from_rotvec | function | rotvecs: :, :, : |
| [src/spatial_rotation_grid.f90](../src/spatial_rotation_grid.f90) | scifort_spatial_rotation_grid | rotation_grid_random | function | dims: 2 |
| [src/spatial_rotation_group.f90](../src/spatial_rotation_group.f90) | scifort_spatial_rotation_group | rotation_create_group | function |  |
| [src/spatial_rotation_group.f90](../src/spatial_rotation_group.f90) | scifort_spatial_rotation_group | rotation_reduce | generic |  |
| [src/spatial_rotation_spline.f90](../src/spatial_rotation_spline.f90) | scifort_spatial_rotation_spline | rotation_spline | function | times: :, rotations: : |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_random | function |  |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_rng | function |  |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_concatenate | function | stacks: : |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_from_davenport | function | axes: :, :, angles: :, : |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_from_euler | function | angles: :, : |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_from_matrix | function | matrices: :, :, : |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_from_mrp | function | mrps: :, : |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_from_quat | function | quats: :, : |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_from_rotations | function | rotations: : |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_from_rotvec | function | rotvecs: :, : |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_identity | function |  |
| [src/spatial_rotation_stack.f90](../src/spatial_rotation_stack.f90) | scifort_spatial_rotation_stack | rotation_stack_random | function |  |
| [src/spatial_slerp.f90](../src/spatial_slerp.f90) | scifort_spatial_slerp | geometric_slerp | generic |  |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_align_vectors | function | a: :, :, b: :, :, weights: :, sensitivity: 3, 3 |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_from_davenport | generic |  |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_from_euler | function | angles: : |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_from_matrix | function | matrix: :, : |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_from_mrp | function | mrp: : |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_from_quat | function | quat: : |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_from_rotvec | function | rotvec: : |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_identity | function |  |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_mean | function | rotations: :, weights: : |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_slerp | function |  |
| [src/spatial_transform.f90](../src/spatial_transform.f90) | scifort_spatial_transform | rotation_slerp_path | subroutine | times: :, rotations: :, query_times: :, values: : |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rigid_nd_from_components | function | translations: .. |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rigid_nd_from_dual_quat | function | dual_quats: .. |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rigid_nd_from_exp_coords | function | coords: .. |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rigid_nd_from_matrix | function | matrices: .. |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rigid_nd_from_transforms | function | transforms: :, batch_shape: : |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rigid_nd_identity | function | batch_shape: : |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rotation_nd_from_matrix | function | matrices: .. |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rotation_nd_from_quat | function | quats: .. |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rotation_nd_from_rotations | function | rotations: :, batch_shape: : |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rotation_nd_from_rotvec | function | rotvecs: .. |
| [src/spatial_transform_nd.f90](../src/spatial_transform_nd.f90) | scifort_spatial_transform_nd | rotation_nd_identity | function | batch_shape: : |
| [src/spatial_voronoi.f90](../src/spatial_voronoi.f90) | scifort_spatial_voronoi | spherical_voronoi | function | points: :, :, center: : |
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
| [src/stats/vonmises.f90](../src/stats/vonmises.f90) | scifort_vonmises | vonmises_i1_i0_ratio | function |  |

## Audit-only syntax projections

- `src/bayes_mvs.f90`: assumed_rank, select_rank_all_branches
- `src/descriptive_circular_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches
- `src/descriptive_entropy_1_8.f90`: assumed_rank
- `src/descriptive_entropy_9_15.f90`: assumed_rank
- `src/descriptive_entropy_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches
- `src/descriptive_highrank_weights_10_15.f90`: assumed_rank
- `src/descriptive_highrank_weights_4_9.f90`: assumed_rank
- `src/descriptive_lowrank.f90`: quiet_error_stop
- `src/descriptive_rank_engine.f90`: assumed_rank, quiet_error_stop, select_rank_all_branches
- `src/integrate/ivp.f90`: assumed_rank, select_rank_all_branches
- `src/integrate/ivp_complex.f90`: assumed_rank, select_rank_all_branches
- `src/integrate/odeint.f90`: assumed_rank, select_rank_all_branches
- `src/interpolate_regular_grid.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_chamfer.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_distance.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_measurements.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_morphology.f90`: assumed_rank, select_rank_all_branches
- `src/ndimage_watershed.f90`: assumed_rank, select_rank_all_branches
- `src/optimize/elementwise_batch.f90`: assumed_rank, select_rank_all_branches
- `src/optimize/minimize_scalar.f90`: assumed_rank, select_rank_all_branches
- `src/optimize/root_scalar.f90`: assumed_rank, select_rank_all_branches
- `src/signal_czt_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_envelope.f90`: assumed_rank, select_rank_all_branches
- `src/signal_hilbert_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_irregular_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_istft_nd.f90`: assumed_rank
- `src/signal_multirate_nd_into.f90`: assumed_rank, select_rank_all_branches
- `src/signal_relative_extrema.f90`: assumed_rank, select_rank_all_branches
- `src/signal_spectral_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_spline_nd.f90`: assumed_rank, select_rank_all_branches
- `src/signal_timefreq_nd.f90`: assumed_rank
- `src/sparse_coo_nd.f90`: assumed_rank, select_rank_all_branches
- `src/sparse_coo_nd_complex.f90`: assumed_rank, select_rank_all_branches
- `src/spatial_transform_nd.f90`: assumed_rank, select_rank_all_branches
- `src/special/hankel.f90`: two_argument_atan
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

- `src/descriptive_expectile_sigmaclip.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_frequency_engine.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_highrank_means.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_highrank_stats_engine.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_kstat_engine.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_lmoment_engine.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_proportion_trim_engine.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_standardize_engine.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_summary_engine.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_trimmed_engine.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/descriptive_weighted_engine.f90`: SELECT RANK requires a simple named selector for audit projection
- `src/fft.f90`: unsupported assumed-rank declaration
- `src/fftlog.f90`: unsupported assumed-rank declaration
- `src/interpolate_clough_tocher.f90`: at line 40 >>>procedure, private :: real_one, real_many
- `src/interpolate_legacy.f90`: at line 26 >>>procedure, private :: real_one,real_many
- `src/interpolate_piecewise.f90`: at line 29 >>>procedure, private :: pp_extend_scalar, pp_extend_channels
- `src/interpolate_rbf.f90`: at line 31 >>>procedure, private :: evaluate_one_real, evaluate_many_real
- `src/interpolate_scattered.f90`: at line 54 >>>procedure, private :: nearest_real_one, nearest_real_many
- `src/signal_convolve_nd.f90`: unsupported assumed-rank declaration
- `src/signal_fftconvolve.f90`: unsupported assumed-rank declaration
- `src/signal_filtfilt_nd.f90`: unsupported assumed-rank declaration
- `src/signal_lfilter.f90`: unsupported assumed-rank declaration
- `src/signal_savgol.f90`: unsupported assumed-rank declaration
- `src/signal_short_time_fft.f90`: at line 230 >>>procedure, private :: initialize_real, initialize_complex
- `src/signal_sos.f90`: unsupported assumed-rank declaration

The JSON companion contains every inspected export, observed symbols and source hashes.
