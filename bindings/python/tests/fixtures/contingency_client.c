/* SPDX-License-Identifier: MIT */
#include "scifort_generated_contingency.h"
#include <math.h>
#include <stdio.h>
int main(void) {
    int k[1]={3},n[1]={10},ec[1]={3},et[1]={10},cc[1]={2},ct[1]={12};
    int table[4]={1,3,2,4},status=-1,native_status=0,rows_int[2],cols_int[2];
    double p[1]={.4},ps[3]={.01,.2,.05},weights[3]={1,2,1},values[4]={1,3,2,4};
    double statistic=0,pvalue=0,low=0,high=0,risk=0,row_sums[2],column_sums[2],adjusted[3];
    scifort_binomtest_slices_f64(
        1, k, n, p, 0, &statistic, &pvalue, &native_status, &status);
    if (status || !isfinite((double)statistic)) return 1;
    scifort_binomtest_proportion_ci_slices_f64(
        1, k, n, 0, 0.9, 0, &low, &high, &native_status, &status);
    if (status || !isfinite((double)low)) return 2;
    scifort_barnard_exact_slices_f64(
        2, 2, 1, table, 0, 1, 8, &statistic, &pvalue, &native_status,
        &status);
    if (status || !isfinite((double)statistic)) return 3;
    scifort_boschloo_exact_slices_f64(
        2, 2, 1, table, 0, 8, &statistic, &pvalue, &native_status, &status);
    if (status || !isfinite((double)statistic)) return 4;
    scifort_odds_ratio_slices_f64(
        2, 2, 1, table, 1, &statistic, &native_status, &status);
    if (status || !isfinite((double)statistic)) return 5;
    scifort_odds_ratio_confidence_interval_slices_f64(
        2, 2, 1, table, 1, 0.9, 0, &low, &high, &native_status,
        &status);
    if (status || !isfinite((double)low)) return 6;
    scifort_relative_risk_slices_f64(
        1, ec, et, cc, ct, &risk, &native_status, &status);
    if (status || !isfinite((double)risk)) return 7;
    scifort_relative_risk_confidence_interval_slices_f64(
        1, ec, et, cc, ct, 0.9, &low, &high, &native_status, &status);
    if (status || !isfinite((double)low)) return 8;
    scifort_association_slices_f64(
        2, 2, 1, table, 0, 0, 1.0, &statistic, &native_status, &status);
    if (status || !isfinite((double)statistic)) return 9;
    scifort_margins_real_slices_f64(
        2, 2, 1, values, row_sums, column_sums, &status);
    if (status || !isfinite((double)row_sums[0])) return 10;
    scifort_margins_integer_slices_f64(
        2, 2, 1, table, rows_int, cols_int, &status);
    if (status || !isfinite((double)rows_int[0])) return 11;
    scifort_combine_pvalues_slices_f64(
        3, 1, ps, weights, 1, 4, 0, &statistic, &pvalue, &native_status,
        &status);
    if (status || !isfinite((double)statistic)) return 12;
    scifort_false_discovery_control_slices_f64(
        3, 1, ps, 1, 0, adjusted, &native_status, &status);
    if (status || !isfinite((double)adjusted[0])) return 13;
    /* Invalid method preserves all caller-owned outputs. */
    statistic=91;pvalue=92;native_status=93;
    scifort_binomtest_slices_f64(1,k,n,p,9,&statistic,&pvalue,&native_status,&status);
    if (status!=1 || statistic!=91 || pvalue!=92 || native_status!=93) return 31;
    rows_int[0]=91;rows_int[1]=92;cols_int[0]=93;cols_int[1]=94;
    for (int i=0;i<4;++i) table[i]=2147483647;
    scifort_margins_integer_slices_f64(2,2,1,table,rows_int,cols_int,&status);
    if (status!=1 || rows_int[0]!=91 || rows_int[1]!=92 || cols_int[0]!=93 || cols_int[1]!=94) return 32;
    puts("contingency C/C++ client: PASS");
    return 0;
}
