/* SPDX-License-Identifier: MIT */
#include "scifort_generated_multiple_comparisons.h"
#include "scifort_generated.h"
#include <math.h>
#include <stdio.h>
#define REQUIRE(test) do { if (!(test)) { fprintf(stderr,"line %d\n",__LINE__); return 1; } } while (0)
int main(void) {
    const double values[7] = {1,2,4,5,3,4,8}, control[3] = {2,3,5};
    const int lengths[2] = {4,3}, k1[1] = {2}, k2[1] = {1};
    const double n1[1] = {3}, n2[1] = {2}, diff[1] = {0};
    double scalar[1], probability[1], statistic[4], pvalue[4], df[4], stand_err[4], low[4], high[4];
    double dstat[2], dpval[2], rho[4], means[2], pooled_std[1], control_mean[1], dlow[2], dhigh[2];
    int native_status[1], sizes[2], residual_df[1], control_size[1], status;
    scifort_alexandergovern_slices_f64(
        7, 2, 1, values, lengths, 0, scalar, probability, native_status, &status);
    REQUIRE(status == 0 && native_status[0] == 0 && scalar[0] > 0 && probability[0] >= 0);
    scifort_tukey_hsd_slices_f64(
        7, 2, 1, values, lengths, 1, 0, statistic, pvalue, df, stand_err, native_status, &status);
    REQUIRE(status == 0 && native_status[0] == 0);
    REQUIRE(fabs(statistic[1]-2) < 4e-15 && fabs(statistic[2]+2) < 4e-15);
    REQUIRE(pvalue[0] == 1 && df[0] == 5 && stand_err[0] > 0);
    scifort_tukey_hsd_confidence_interval_slices_f64(
        2, 1, statistic, df, stand_err, 0.95, low, high, native_status, &status);
    REQUIRE(status == 0 && native_status[0] == 0 && low[1] < 2 && high[1] > 2);
    scifort_dunnett_slices_f64(
        7, 2, 1, 3, values, lengths, control, 0, 100, 0, dstat, dpval, rho, means, sizes, residual_df, control_size, pooled_std, control_mean, native_status, &status);
    REQUIRE(status == 0 && native_status[0] == 0 && sizes[0] == 4 && sizes[1] == 3);
    REQUIRE(residual_df[0] == 7 && control_size[0] == 3);
    REQUIRE(fabs(means[0]-3) < 4e-15 && fabs(means[1]-5) < 4e-15);
    REQUIRE(rho[0] == 1 && rho[3] == 1 && pooled_std[0] > 0 && dpval[0] >= 0);
    scifort_dunnett_confidence_interval_slices_f64(
        2, 1, dstat, rho, means, sizes, residual_df, control_size, pooled_std, control_mean, 0, 0.95, 100, dlow, dhigh, native_status, &status);
    REQUIRE(status == 0 && native_status[0] == 0 && dlow[0] < 3-control_mean[0]);
    REQUIRE(dhigh[0] > 3-control_mean[0]);
    scifort_poisson_means_test_slices_f64(
        1, k1, n1, k2, n2, diff, 0, scalar, probability, native_status, &status);
    REQUIRE(status == 0 && native_status[0] == 0 && isfinite(scalar[0]) && probability[0] >= 0);
    scalar[0] = probability[0] = -771;
    scifort_alexandergovern_slices_f64(7,2,1,values,lengths,9,scalar,probability,native_status,&status);
    REQUIRE(status == 1 && scalar[0] == -771 && probability[0] == -771);
    puts("multiple C client: PASS");
    return 0;
}
