/* SPDX-License-Identifier: MIT */
#include "scifort_generated_probability_plot_callbacks.h"
#include "scifort_generated.h"
#include <stddef.h>
#include <math.h>
struct context {int calls,shape_calls;};
static double quantile(double p,int n,const double *params,void *context) {
    struct context *c=(struct context *)context;double value=p;
    c->calls++;if(n==1) c->shape_calls++;
    if(n) value=pow(p,1./params[0]);
    if(n>=3) value*=params[2];
    if(n>=2) value+=params[1];
    return value;
}
int main(void) {
    double x[5]={.1,.25,.5,.75,.9},params[3]={2,.5,1.2},bracket[3]={.5,2,5};
    double q[5],y[5],slope,intercept,r,shape,grid[9],correlations[9];int used,status;
    struct context c={0,0};
    scifort_probplot_callback_f64(5,3,x,params,quantile,&c,1,q,y,&slope,&intercept,&r,&status);
    if(status || c.calls!=5 || !isfinite(slope) || !isfinite(r)) return 1;
    scifort_ppcc_plot_callback_f64(5,9,x,.5,5.,quantile,&c,grid,correlations,&used,&status);
    if(status || used!=9 || c.shape_calls!=45 || grid[0]!=.5 || grid[8]!=5.) return 2;
    scifort_ppcc_max_callback_f64(5,3,x,bracket,quantile,&c,&shape,&status);
    if(status || !(shape>=.5 && shape<=5.)) return 3;
    q[0]=-99;y[0]=-99;slope=-99;
    scifort_probplot_callback_f64(5,3,x,params,NULL,NULL,1,q,y,&slope,&intercept,&r,&status);
    if(status!=1 || q[0]!=-99 || y[0]!=-99 || slope!=-99) return 4;
    scifort_probplot_callback_f64(5,3,x,params,quantile,&c,2,q,y,&slope,&intercept,&r,&status);
    if(status!=2 || q[0]!=-99) return 5;
    shape=-99;bracket[1]=bracket[0];
    scifort_ppcc_max_callback_f64(5,3,x,bracket,quantile,&c,&shape,&status);
    if(status!=2 || shape!=-99) return 6;
    grid[0]=-99;
    scifort_ppcc_plot_callback_f64(5,9,x,1.,1.,quantile,&c,grid,correlations,&used,&status);
    if(status!=2 || grid[0]!=-99) return 7;
    return 0;
}
