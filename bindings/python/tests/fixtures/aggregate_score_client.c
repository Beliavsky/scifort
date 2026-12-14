/* SPDX-License-Identifier: MIT */
#include "scifort_generated_aggregate_scores.h"
#include <math.h>

int main(void) {
    double x[3] = {-1., .5, 2.}, gradient[2] = {0., 0.};
    double short_gradient[2] = {777., 999.}, empty[1] = {888.};
    int binary[3] = {0, 1, 1}, status = -1;
    double bernoulli[1] = {0.};
    const double sigma = 1.3;
    scifort_aggregate_normal_score_f64(3, 2, x, 1, .2, 1, sigma, gradient, &status);
    if (status || fabs(gradient[0] - .9/(sigma*sigma)) > 1e-13) return 1;
    if (fabs(gradient[1] - (4.77/(sigma*sigma)-3.)/sigma) > 1e-13) return 2;
    scifort_aggregate_normal_score_f64(3, 1, x, 1, .2, 1, sigma, short_gradient, &status);
    if (status != 9 || short_gradient[0] != 0. || short_gradient[1] != 999.) return 3;
    scifort_aggregate_bernoulli_score_int_f64(3, 1, binary, .4, 0, 0., bernoulli, &status);
    if (status || fabs(bernoulli[0] - (2./.4-1./.6)) > 1e-13) return 4;
    scifort_aggregate_randint_score_int_f64(3, 0, binary, 0, 3, 0, 0., empty, &status);
    if (status || empty[0] != 888.) return 5;
    gradient[0] = 555.;
    scifort_aggregate_normal_score_f64(3, 2, x, 2, .2, 1, sigma, gradient, &status);
    if (status != 9 || gradient[0] != 555.) return 6;
    scifort_aggregate_normal_score_f64(3, 2, x, 0, 0., 1, -1., gradient, &status);
    if (status || !isnan(gradient[0]) || !isnan(gradient[1])) return 7;
    scifort_aggregate_normal_score_f64(0, 2, x, 0, 0., 0, 0., gradient, &status);
    if (status || gradient[0] != 0. || gradient[1] != 0.) return 8;
    return 0;
}
