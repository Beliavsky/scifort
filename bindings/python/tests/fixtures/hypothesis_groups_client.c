/* SPDX-License-Identifier: MIT */
#include "scifort_generated_hypothesis_groups.h"
#include <math.h>
#include <stdio.h>

int main(void) {
    double values[18], paired[18], statistic=0, pvalue=0;
    int lengths[3]={6,6,6}, status=-1;
    for (int i=0;i<18;++i) values[i]=sin(i+1)+(i+1)/3.0;
    for (int j=0;j<6;++j)
        for (int g=0;g<3;++g) paired[g+3*j]=values[6*g+j];
    scifort_f_oneway_slices_f64(18,3,1,values,lengths,1,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 1;
    scifort_bartlett_slices_f64(18,3,1,values,lengths,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 2;
    scifort_levene_slices_f64(18,3,1,values,lengths,0,.05,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 3;
    scifort_fligner_slices_f64(18,3,1,values,lengths,0,.05,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 4;
    scifort_kruskal_slices_f64(18,3,1,values,lengths,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 5;
    scifort_friedmanchisquare_slices_f64(3,6,1,paired,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 6;
    statistic=91;pvalue=92;lengths[0]=-1;
    scifort_bartlett_slices_f64(18,3,1,values,lengths,0,&statistic,&pvalue,&status);
    if (status!=1 || statistic!=91 || pvalue!=92) return 7;
    scifort_friedmanchisquare_slices_f64(100,3000,0,paired,0,&statistic,&pvalue,&status);
    if (status!=1 || statistic!=91 || pvalue!=92) return 8;
    puts("multi-sample C/C++: PASS");
    return 0;
}
