/* SPDX-License-Identifier: MIT */
#include "scifort_generated_binned_statistic.h"
#include "scifort_generated.h"
#include <stddef.h>

static double statistic(int n, const double *values, void *context) {
    double total = *(const double *)context;
    int i;
    for (i = 0; i < n; ++i) total += values[i];
    return total;
}

int main(void) {
    double sample[4] = {0., 1., 0., 1.}, values[2] = {2., 3.};
    double ranges[4] = {0., 1., 0., 1.}, ignored[1] = {0.}, context = 7.;
    double result[4], edges[6];
    int bins[2] = {2, 2}, input_counts[2] = {0, 0}, flags[2] = {0, 0};
    int counts[2], shape[2], ids[2], expanded[4], native_status[1], status;
    scifort_binned_statistic_2d_callback_f64(2, 2, 2, 1, 2, 0, 4, 3,
        sample, values, bins, ranges, 1, ignored, input_counts, flags, 4, 3,
        statistic, &context, result, edges, counts, shape, ids, expanded, native_status, &status);
    if (status || native_status[0] || result[0] != 9. || result[1] != 7. ||
        result[2] != 7. || result[3] != 10.) return 1;
    result[0] = -99.;
    scifort_binned_statistic_2d_callback_f64(2, 2, 2, 1, 2, 0, 4, 3,
        sample, values, bins, ranges, 1, ignored, input_counts, flags, 4, 3,
        NULL, NULL, result, edges, counts, shape, ids, expanded, native_status, &status);
    if (status != 1 || result[0] != -99.) return 2;
    return 0;
}
