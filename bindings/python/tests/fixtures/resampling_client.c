/* SPDX-License-Identifier: MIT */
#include "scifort_generated_resampling.h"
#include "scifort_rng.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
int main(void) {
    double x[4]={.2,1.3,.8,2.1},y[4]={.4,1.7,1.1,2.8},loc[1]={0},scale[1]={1};
    double statistic=0,standard_error=0,confidence_low=0,confidence_high=0,pvalue=0,probability=0;
    double distribution[11];
    int count=0,native_status=0,exact=0,status=-1;
    int64_t state[6],before[6];
    scifort_rng_seed_i64(77,state,&status);
    scifort_bootstrap_one_slices_f64(
        4, 1, 11, x, state, 0, 11, 0, 0.9, 1, 0, &statistic,
        &standard_error, &confidence_low, &confidence_high, &count, &native_status, distribution, &status);
    if (status || native_status || count!=11 || !isfinite(distribution[0])) return 1;
    memcpy(before,state,sizeof(state));
    statistic=91; distribution[10]=92;
    scifort_bootstrap_one_slices_f64(
        4, 1, 10, x, state, 0, 11, 0, 0.9, 1, 0, &statistic,
        &standard_error, &confidence_low, &confidence_high, &count, &native_status, distribution, &status);
    if (status!=1 || statistic!=91 || distribution[10]!=92 || memcmp(before,state,sizeof(state))) return 11;
    scifort_rng_seed_i64(77,state,&status);
    scifort_bootstrap_two_slices_f64(
        4, 4, 1, 11, x, y, state, 0, 11, 0, 0.9, 1,
        0, 0, &statistic, &standard_error, &confidence_low, &confidence_high, &count, &native_status, distribution, &status);
    if (status || native_status || count!=11 || !isfinite(distribution[0])) return 2;
    scifort_rng_seed_i64(77,state,&status);
    scifort_permutation_test_slices_f64(
        4, 4, 1, 11, x, y, state, 0, 11, 0, 0, 0,
        &statistic, &pvalue, &count, &native_status, &exact, distribution, &status);
    if (status || native_status || count!=11 || !isfinite(distribution[0])) return 3;
    scifort_rng_seed_i64(77,state,&status);
    scifort_monte_carlo_one_slices_f64(
        4, 1, 11, x, state, 0, 11, 0, 0, 0.0, 1.0, 0,
        &statistic, &pvalue, &count, &native_status, distribution, &status);
    if (status || native_status || count!=11 || !isfinite(distribution[0])) return 4;
    scifort_rng_seed_i64(77,state,&status);
    scifort_monte_carlo_two_slices_f64(
        4, 4, 1, 11, x, y, state, 0, 11, 0, 0, 0.0,
        1.0, 0, 0.0, 1.0, 0, &statistic, &pvalue, &count, &native_status, distribution, &status);
    if (status || native_status || count!=11 || !isfinite(distribution[0])) return 5;
    scifort_rng_seed_i64(77,state,&status);
    scifort_power_one_slices_f64(
        1, 11, loc, scale, state, 11, 0, 0, 4, 0.0, 0.2, &probability,
        &count, &native_status, distribution, &status);
    if (status || native_status || count!=11 || !isfinite(distribution[0])) return 6;
    scifort_rng_seed_i64(77,state,&status);
    scifort_power_two_slices_f64(
        1, 11, loc, scale, loc, scale, state, 11, 0, 0, 0, 4,
        4, 0, 0.2, &probability, &count, &native_status, distribution, &status);
    if (status || native_status || count!=11 || !isfinite(distribution[0])) return 7;
    puts("resampling C/C++ client: PASS");
    return 0;
}
