/* SPDX-License-Identifier: MIT */
#include "scifort_generated_association.h"
#include "scifort_rng.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
int main(void) {
    double x[5]={1,2,3,4,5},y[5]={3,1,5,2,4},importance[5]={4,1,3,0,2};
    double table[6]={3,1,1,3,0,2},data[9]={3,2,1,1,3,2,2,1,3};
    int status=-1,predicted_ranks[3]={1,2,3};
    int64_t state[6],before[6];
    double correlation=0;
    double high_slope=0;
    double intercept=0;
    double intercept_stderr=0;
    double low_slope=0;
    int native_status=0;
    double pvalue=0;
    double rvalue=0;
    double slope=0;
    double statistic=0;
    double slope_stderr=0;
    int used_method=0;
    scifort_rng_seed_i64(77,state,&status);
    scifort_kendalltau_slices_f64(
        5, 1, x, y, 2, 0, 0, 0, &statistic, &pvalue,
        &native_status, &status);
    if (status || native_status || !isfinite(statistic)) return 1;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_kendalltau_slices_f64(
        5, 1, x, y, 2, 0, 0, 9, &statistic, &pvalue,
        &native_status, &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 21;
    scifort_rng_seed_i64(77,state,&status);
    scifort_weightedtau_slices_f64(
        5, 1, x, y, importance, 3, 0, 1, 0, &statistic,
        &pvalue, &native_status, &status);
    if (status || native_status || !isfinite(statistic)) return 2;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_weightedtau_slices_f64(
        5, 1, x, y, importance, 3, 0, 1, 9, &statistic,
        &pvalue, &native_status, &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 22;
    scifort_rng_seed_i64(77,state,&status);
    scifort_pointbiserialr_slices_f64(
        5, 1, x, y, 0, &statistic, &pvalue, &native_status, &status);
    if (status || native_status || !isfinite(statistic)) return 3;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_pointbiserialr_slices_f64(
        5, 1, x, y, 9, &statistic, &pvalue, &native_status, &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 23;
    scifort_rng_seed_i64(77,state,&status);
    scifort_linregress_slices_f64(
        5, 1, x, y, 0, 0, &slope, &intercept, &rvalue, &pvalue,
        &slope_stderr, &intercept_stderr, &native_status, &status);
    if (status || native_status || !isfinite(slope)) return 4;
    memcpy(before,state,sizeof(state)); slope=91;
    scifort_linregress_slices_f64(
        5, 1, x, y, 0, 9, &slope, &intercept, &rvalue, &pvalue,
        &slope_stderr, &intercept_stderr, &native_status, &status);
    if (status!=1 || slope!=91 || memcmp(before,state,sizeof(state))) return 24;
    scifort_rng_seed_i64(77,state,&status);
    scifort_theilslopes_slices_f64(
        5, 1, x, y, 0.9, 1, 0, &slope, &intercept, &low_slope,
        &high_slope, &native_status, &status);
    if (status || native_status || !isfinite(slope)) return 5;
    memcpy(before,state,sizeof(state)); slope=91;
    scifort_theilslopes_slices_f64(
        5, 1, x, y, 0.9, 1, 9, &slope, &intercept, &low_slope,
        &high_slope, &native_status, &status);
    if (status!=1 || slope!=91 || memcmp(before,state,sizeof(state))) return 25;
    scifort_rng_seed_i64(77,state,&status);
    scifort_siegelslopes_slices_f64(
        5, 1, x, y, 1, 0, &slope, &intercept, &native_status, &status);
    if (status || native_status || !isfinite(slope)) return 6;
    memcpy(before,state,sizeof(state)); slope=91;
    scifort_siegelslopes_slices_f64(
        5, 1, x, y, 1, 9, &slope, &intercept, &native_status, &status);
    if (status!=1 || slope!=91 || memcmp(before,state,sizeof(state))) return 26;
    scifort_rng_seed_i64(77,state,&status);
    scifort_brunnermunzel_slices_f64(
        5, 5, 1, x, y, 0, 0, 0, &statistic, &pvalue,
        &native_status, &status);
    if (status || native_status || !isfinite(statistic)) return 7;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_brunnermunzel_slices_f64(
        5, 5, 1, x, y, 0, 0, 9, &statistic, &pvalue,
        &native_status, &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 27;
    scifort_rng_seed_i64(77,state,&status);
    scifort_somersd_slices_f64(
        5, 1, x, y, 0, 0, &statistic, &pvalue, &correlation, &native_status,
        &status);
    if (status || native_status || !isfinite(statistic)) return 8;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_somersd_slices_f64(
        5, 1, x, y, 0, 9, &statistic, &pvalue, &correlation, &native_status,
        &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 28;
    scifort_rng_seed_i64(77,state,&status);
    scifort_somersd_table_slices_f64(
        2, 3, 1, table, 0, 0, &statistic, &pvalue, &correlation, &native_status,
        &status);
    if (status || native_status || !isfinite(statistic)) return 9;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_somersd_table_slices_f64(
        2, 3, 1, table, 0, 9, &statistic, &pvalue, &correlation, &native_status,
        &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 29;
    scifort_rng_seed_i64(77,state,&status);
    scifort_spearmanrho_slices_f64(
        5, 1, x, y, 0, 0, &statistic, &pvalue, &native_status, &status);
    if (status || native_status || !isfinite(statistic)) return 10;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_spearmanrho_slices_f64(
        5, 1, x, y, 0, 9, &statistic, &pvalue, &native_status, &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 30;
    scifort_rng_seed_i64(77,state,&status);
    scifort_spearmanrho_random_slices_f64(
        5, 1, x, y, state, 1, 0, 7, 0, &statistic,
        &pvalue, &native_status, &status);
    if (status || native_status || !isfinite(statistic)) return 11;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_spearmanrho_random_slices_f64(
        5, 1, x, y, state, 1, 0, 7, 9, &statistic,
        &pvalue, &native_status, &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 31;
    scifort_rng_seed_i64(77,state,&status);
    scifort_chatterjeexi_slices_f64(
        5, 1, x, y, 1, 0, &statistic, &pvalue, &native_status, &status);
    if (status || native_status || !isfinite(statistic)) return 12;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_chatterjeexi_slices_f64(
        5, 1, x, y, 1, 9, &statistic, &pvalue, &native_status, &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 32;
    scifort_rng_seed_i64(77,state,&status);
    scifort_chatterjeexi_random_slices_f64(
        5, 1, x, y, state, 1, 7, 0, &statistic, &pvalue,
        &native_status, &status);
    if (status || native_status || !isfinite(statistic)) return 13;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_chatterjeexi_random_slices_f64(
        5, 1, x, y, state, 1, 7, 9, &statistic, &pvalue,
        &native_status, &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 33;
    scifort_rng_seed_i64(77,state,&status);
    scifort_page_trend_test_slices_f64(
        3, 3, 1, data, predicted_ranks, 0, 1, 0, &statistic, &pvalue,
        &used_method, &native_status, &status);
    if (status || native_status || !isfinite(statistic)) return 14;
    memcpy(before,state,sizeof(state)); statistic=91;
    scifort_page_trend_test_slices_f64(
        3, 3, 1, data, predicted_ranks, 0, 1, 9, &statistic, &pvalue,
        &used_method, &native_status, &status);
    if (status!=1 || statistic!=91 || memcmp(before,state,sizeof(state))) return 34;
    puts("association C/C++ client: PASS");
    return 0;
}
