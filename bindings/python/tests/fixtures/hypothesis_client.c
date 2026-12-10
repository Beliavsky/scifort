/* SPDX-License-Identifier: MIT */
#include "scifort_generated_hypothesis.h"
#include <math.h>
#include <stdio.h>

static int near(double x, double y) { return isfinite(x) && fabs(x-y) < 5e-13; }
static int valid(double p) { return isfinite(p) && p >= 0 && p <= 1; }

int main(void) {
    double x[6] = {1,2,2,4,8,16}, y[6] = {3,-1,5,4,9,12};
    double statistic = 0, pvalue = 0, df = 0, popmean = 3;
    double mean1 = 15, std1 = sqrt(87.5), mean2 = 12, std2 = sqrt(39.0);
    int n1 = 13, n2 = 11, status = -1;
    scifort_ttest_1samp_slices_f64(6,1,x,&popmean,0,0,&statistic,&pvalue,&df,&status);
    if (status || !near(statistic,1.0708823421952984) || !near(pvalue,.3331688866712901) || df != 5) return 1;
    scifort_ttest_ind_slices_f64(6,1,6,x,y,0,1,0,&statistic,&pvalue,&df,&status);
    if (status || !near(statistic,.05567597337415254) || !near(pvalue,.9566966323293252) || df != 10) return 2;
    scifort_ttest_ind_from_stats_slices_f64(1,&mean1,&std1,&n1,&mean2,&std2,&n2,0,1,&statistic,&pvalue,&df,&status);
    if (status || !near(statistic,.9051358093310269) || !near(pvalue,.3751996797581489) || df != 22) return 3;
    scifort_ttest_rel_slices_f64(6,1,x,y,0,0,&statistic,&pvalue,&df,&status);
    if (status || !near(statistic,.14648968382726188) || !valid(pvalue) || df != 5) return 4;
    scifort_pearsonr_slices_f64(6,1,x,y,0,0,&statistic,&pvalue,&status);
    if (status || !near(statistic,.8763065299100673) || !near(pvalue,.02200385215791128)) return 5;
    scifort_spearmanr_slices_f64(6,1,x,y,0,0,&statistic,&pvalue,&status);
    if (status || !near(statistic,.8116794499134278) || !valid(pvalue)) return 6;
    scifort_mannwhitneyu_slices_f64(6,1,6,x,y,0,1,0,&statistic,&pvalue,&status);
    if (status || !valid(pvalue) || statistic < 0 || statistic > 36) return 7;
    statistic = 91; pvalue = 92; df = 93;
    scifort_ttest_1samp_slices_f64(-1,1,x,&popmean,0,0,&statistic,&pvalue,&df,&status);
    if (status != 1 || statistic != 91 || pvalue != 92 || df != 93) return 8;
    scifort_ttest_ind_slices_f64(6,1,6,x,y,0,8,0,&statistic,&pvalue,&df,&status);
    if (status != 1 || statistic != 91 || pvalue != 92 || df != 93) return 9;
    x[2] = NAN;
    scifort_ttest_1samp_slices_f64(6,1,x,&popmean,0,2,&statistic,&pvalue,&df,&status);
    if (status != 2 || statistic != 91 || pvalue != 92 || df != 93) return 10;
    scifort_spearmanr_slices_f64(6,1,x,y,0,2,&statistic,&pvalue,&status);
    if (status != 2 || statistic != 91 || pvalue != 92) return 11;
    n1 = 2147483647;
    scifort_ttest_ind_from_stats_slices_f64(1,&mean1,&std1,&n1,&mean2,&std2,&n2,0,1,&statistic,&pvalue,&df,&status);
    if (status != 1 || statistic != 91 || pvalue != 92 || df != 93) return 12;
    puts("hypothesis C/C++: PASS");
    return 0;
}
