/* SPDX-License-Identifier: MIT */
#include "scifort_generated_hypothesis_extended.h"
#include <math.h>
#include <stdio.h>

static int near(double a, double b) { return isfinite(a) && fabs(a-b)<5e-12; }
int main(void) {
    double x[5]={1,3,5,7,9}, y[5]={2,4,6,8,10};
    double obs[6]={16,18,16,14,12,12}, expf[6]={16,16,16,16,16,8};
    double table[4]={6,1,2,4}, expected[4]={0,0,0,0};
    int counts[4]={6,1,2,4}, status=-1, dof=0;
    double statistic=0,pvalue=0,zstatistic=0;
    scifort_ranksums_slices_f64(5,5,1,x,y,0,0,&statistic,&pvalue,&status);
    if (status || !near(statistic,-.5222329678670935) || !near(pvalue,.6015081344405899)) return 1;
    scifort_wilcoxon_slices_f64(5,1,x,y,1,0,0,0,3,0,&statistic,&pvalue,&zstatistic,&status);
    if (status || statistic!=0 || !near(pvalue,.0625) || !isnan(zstatistic)) return 2;
    scifort_chisquare_slices_f64(6,1,obs,expf,0,0,0,&statistic,&pvalue,&status);
    if (status || !near(statistic,2.0) || pvalue<0 || pvalue>1) return 3;
    scifort_power_divergence_slices_f64(6,1,obs,expf,1,0,0.0,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 4;
    scifort_fisher_exact_slices_f64(2,2,1,counts,0,&statistic,&pvalue,&status);
    if (status || !near(statistic,12.0) || !near(pvalue,.10256410256410256)) return 5;
    scifort_chi2_contingency_slices_f64(2,2,1,table,1,1.0,&statistic,&pvalue,&dof,expected,&status);
    if (status || dof!=1 || !near(expected[0],56.0/13.0)) return 6;
    statistic=91;pvalue=92;zstatistic=93;dof=94;
    for (int i=0;i<4;++i) expected[i]=95;
    scifort_chi2_contingency_slices_f64(2,2,1,table,8,1.0,&statistic,&pvalue,&dof,expected,&status);
    if (status!=1 || statistic!=91 || pvalue!=92 || dof!=94 || expected[3]!=95) return 7;
    scifort_wilcoxon_slices_f64(1024,0,x,y,0,0,0,0,2,0,&statistic,&pvalue,&zstatistic,&status);
    if (status!=1 || statistic!=91 || pvalue!=92 || zstatistic!=93) return 8;
    scifort_ranksums_slices_f64(1024,1024,0,x,y,0,0,&statistic,&pvalue,&status);
    if (status!=1 || statistic!=91 || pvalue!=92) return 9;
    counts[0]=1073741824;
    scifort_fisher_exact_slices_f64(2,2,1,counts,0,&statistic,&pvalue,&status);
    if (status!=1 || statistic!=91 || pvalue!=92) return 10;
    obs[2]=NAN;
    scifort_chisquare_slices_f64(6,1,obs,expf,0,0,2,&statistic,&pvalue,&status);
    if (status!=2 || statistic!=91 || pvalue!=92) return 11;
    puts("extended hypothesis C/C++: PASS");
    return 0;
}
