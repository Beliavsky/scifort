/* SPDX-License-Identifier: MIT */
#include "scifort_generated_hypothesis_normality.h"
#include <math.h>
#include <stdio.h>

int main(void) {
    double x[32], statistic=0, pvalue=0, critical[6], levels[6], params[2];
    int status=-1, native_status=-1;
    for (int i=0;i<32;++i) x[i]=1+sin(i+1)*sin(i+1)+(i+1)/10.0;
    scifort_skewtest_slices_f64(32,1,x,0,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 1;
    scifort_kurtosistest_slices_f64(32,1,x,0,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 2;
    scifort_normaltest_slices_f64(32,1,x,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 3;
    scifort_jarque_bera_slices_f64(32,1,x,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 4;
    scifort_shapiro_slices_f64(32,1,x,0,&statistic,&pvalue,&native_status,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 5;
    if (native_status) return 6;
    scifort_anderson_slices_f64(32,1,5,2,x,0,1,0,&statistic,&pvalue,&native_status,
        critical,levels,params,&status);
    if (status || native_status || !isfinite(statistic) || pvalue<.01 || pvalue>.15) return 7;
    if (levels[0]!=15 || levels[4]!=1 || params[1]<=0) return 8;
    statistic=91;pvalue=92;native_status=93;
    for (int i=0;i<6;++i) {critical[i]=94;levels[i]=95;}
    params[0]=96;params[1]=96;
    scifort_anderson_slices_f64(32,1,6,2,x,0,0,0,&statistic,&pvalue,&native_status,
        critical,levels,params,&status);
    if (status!=3 || statistic!=91 || pvalue!=92 || native_status!=93 || critical[0]!=94 ||
        levels[5]!=95 || params[1]!=96) return 9;
    scifort_kurtosistest_slices_f64(1291,0,x,0,0,&statistic,&pvalue,&status);
    if (status!=1 || statistic!=91 || pvalue!=92) return 10;
    x[31]=NAN;
    scifort_shapiro_slices_f64(32,1,x,2,&statistic,&pvalue,&native_status,&status);
    if (status!=2 || statistic!=91 || pvalue!=92 || native_status!=93) return 11;
    puts("normality C/C++: PASS");
    return 0;
}
