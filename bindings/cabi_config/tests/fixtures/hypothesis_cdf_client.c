/* SPDX-License-Identifier: MIT */
#include "scifort_generated_hypothesis_cdf.h"
#include "scifort_generated.h"
#include <stddef.h>
#include <math.h>
struct context {double offset;int calls;};
static double cdf(double x,void *context) {
    struct context *c=(struct context *)context;c->calls++;return x*x+c->offset;
}
int main(void) {
    struct context c={0,0};double x[4]={.1,.3,.55,.8},stat[1],p[1],location[1];
    double before,previous_p;int sign[1],status;
    scifort_ks_1samp_cdf_callback_slices_f64(4,1,x,cdf,&c,0,1,0,stat,p,location,sign,&status);
    if(status || c.calls!=4 || !(stat[0]>=0 && stat[0]<=1) || !(p[0]>=0 && p[0]<=1)) return 1;
    before=stat[0];previous_p=p[0];
    scifort_kstest_cdf_callback_slices_f64(4,1,x,cdf,&c,0,1,0,stat,p,location,sign,&status);
    if(status || c.calls!=8 || before!=stat[0] || previous_p!=p[0]) return 2;
    scifort_cramervonmises_cdf_callback_slices_f64(4,1,x,cdf,&c,0,stat,p,&status);
    if(status || c.calls!=12 || !(stat[0]>=0) || !(p[0]>=0 && p[0]<=1)) return 3;
    stat[0]=-99;p[0]=-99;location[0]=-99;sign[0]=-99;
    scifort_ks_1samp_cdf_callback_slices_f64(4,1,x,NULL,NULL,0,1,0,stat,p,location,sign,&status);
    if(status!=1 || stat[0]!=-99 || p[0]!=-99 || location[0]!=-99 || sign[0]!=-99) return 4;
    scifort_ks_1samp_cdf_callback_slices_f64(4,1,x,cdf,&c,3,1,0,stat,p,location,sign,&status);
    if(status!=1 || stat[0]!=-99 || c.calls!=12) return 5;
    scifort_ks_1samp_cdf_callback_slices_f64(0,1,x,cdf,&c,0,1,0,stat,p,location,sign,&status);
    if(status || !isnan(stat[0]) || !isnan(p[0]) || sign[0]!=0 || c.calls!=12) return 6;
    scifort_ks_1samp_cdf_callback_slices_f64(4,0,x,cdf,&c,0,1,0,stat,p,location,sign,&status);
    if(status || c.calls!=12) return 7;
    return 0;
}
