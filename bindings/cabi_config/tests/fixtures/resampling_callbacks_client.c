/* SPDX-License-Identifier: MIT */
#include "scifort_generated_resampling_callbacks.h"
#include "scifort_generated.h"
#include "scifort_rng.h"
#include <math.h>
#include <stddef.h>
#include <string.h>

static double one(int n, const double *x, void *context) {
    double total=*(const double *)context; int i;
    for(i=0;i<n;i++) total+=x[i]*x[i];
    return total;
}
static double two(int nx, const double *x, int ny, const double *y, void *context) {
    double total=one(nx,x,context); int i;
    for(i=0;i<ny;i++) total-=y[i]*y[i];
    return total;
}
int main(void) {
    double x[2]={1,2},y[2]={3,4},context=0,statistic[1],se[1],low[1],high[1],p[1],draws[20];
    int64_t state[6],before[6]; int status,count[1],native[1],exact[1];
    scifort_rng_seed_i64(77,state,&status);
    if(status) return 1;
    scifort_bootstrap_one_callback_slices_f64(2,1,3,x,state,one,&context,3,0,.9,1,0,0,
        statistic,se,low,high,count,native,draws,&status);
    if(status || native[0] || count[0]!=3 || statistic[0]!=5) return 2;
    scifort_bootstrap_two_callback_slices_f64(2,2,1,3,x,y,state,two,&context,3,0,.9,1,0,0,
        statistic,se,low,high,count,native,draws,&status);
    if(status || native[0] || statistic[0]!=-20) return 3;
    scifort_bootstrap_percentile_callback_slices_f64(1,1,3,x,state,one,&context,3,.9,0,
        statistic,se,low,high,count,native,draws,&status);
    if(status || native[0] || statistic[0]!=1 || low[0]!=1 || high[0]!=1) return 4;
    memcpy(before,state,sizeof(state));
    scifort_permutation_test_callback_slices_f64(2,2,1,20,x,y,state,two,&context,20,0,0,0,
        statistic,p,count,native,exact,draws,&status);
    if(status || native[0] || !exact[0] || count[0]!=6 || memcmp(before,state,sizeof(state))) return 5;
    if(!isnan(draws[6]) || !(p[0]>=0 && p[0]<=1)) return 6;
    statistic[0]=-99;
    scifort_bootstrap_one_callback_slices_f64(2,1,3,x,state,NULL,NULL,3,0,.9,1,0,0,
        statistic,se,low,high,count,native,draws,&status);
    return status!=1 || statistic[0]!=-99 || memcmp(before,state,sizeof(state));
}
