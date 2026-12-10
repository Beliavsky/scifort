/* SPDX-License-Identifier: MIT */
#include "scifort_generated_hypothesis_edf.h"
#include "scifort_rng.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    double x[8]={.2,.4,.3,.8,1.2,.7,1.1,.9}, y[9]={.1,.3,.5,.7,.9,1.1,1.3,1.5,1.7};
    double statistic=0,pvalue=0,location=0,transformed[8],parameters[6]={0,1,0,1,0,1};
    double fit[3],null[7];
    int sign=0,status=-1,native_status=-1,lengths[1]={8},flags[6]={1,1,0,0,0,0};
    int64_t state[6],before[6];
    scifort_ks_1samp_slices_f64(8,1,x,0,0,1,0,1,0,&statistic,&pvalue,&location,&sign,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1 || !sign) return 1;
    scifort_ks_2samp_slices_f64(8,9,1,x,y,0,1,0,&statistic,&pvalue,&location,&sign,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1 || !sign) return 2;
    scifort_cramervonmises_slices_f64(8,1,x,0,0,1,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 3;
    scifort_cramervonmises_2samp_slices_f64(8,9,1,x,y,1,0,&statistic,&pvalue,&status);
    if (status || !isfinite(statistic) || pvalue<0 || pvalue>1) return 4;
    scifort_obrientransform_slices_f64(8,1,1,x,lengths,0,transformed,&status);
    if (status || !isfinite(transformed[0])) return 5;
    scifort_rng_seed_i64(123,state,&status);
    if (status) return 6;
    memcpy(before,state,sizeof(state));
    scifort_goodness_of_fit_slices_f64(8,1,6,2,7,x,state,0,1,7,flags,parameters,0,2,
        &statistic,&pvalue,&native_status,fit,null,&status);
    if (status || native_status || !isfinite(statistic) || pvalue<.125 || pvalue>1 ||
        fit[0]!=0 || fit[1]!=1 || !memcmp(before,state,sizeof(state))) return 7;
    memcpy(before,state,sizeof(state));statistic=91;pvalue=92;native_status=93;
    fit[0]=94;fit[1]=94;fit[2]=94;
    for (int i=0;i<7;++i) null[i]=95;
    /* Mismatched output extent is rejected before advancing or decoding state. */
    scifort_goodness_of_fit_slices_f64(8,1,6,2,6,x,state,0,1,7,flags,parameters,0,2,
        &statistic,&pvalue,&native_status,fit,null,&status);
    if (status!=1 || memcmp(before,state,sizeof(state)) || statistic!=91 || pvalue!=92 ||
        native_status!=93 || fit[1]!=94 || null[6]!=95) return 8;
    scifort_goodness_of_fit_slices_f64(8,1,6,3,7,x,state,0,1,7,flags,parameters,0,2,
        &statistic,&pvalue,&native_status,fit,null,&status);
    if (status!=1 || memcmp(before,state,sizeof(state)) || statistic!=91 || fit[2]!=94 || null[6]!=95) return 9;
    parameters[1]=0;
    scifort_goodness_of_fit_slices_f64(8,1,6,2,7,x,state,0,1,7,flags,parameters,0,2,
        &statistic,&pvalue,&native_status,fit,null,&status);
    if (status!=1 || memcmp(before,state,sizeof(state)) || statistic!=91 || null[6]!=95) return 10;
    parameters[1]=1;
    for (int i=0;i<6;++i) state[i]=0;
    scifort_goodness_of_fit_slices_f64(8,1,6,2,7,x,state,0,1,7,flags,parameters,0,2,
        &statistic,&pvalue,&native_status,fit,null,&status);
    if (status!=4 || state[0] || statistic!=91 || null[6]!=95) return 11;
    puts("EDF C/C++: PASS");
    return 0;
}
