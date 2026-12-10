/* SPDX-License-Identifier: MIT */
#include "scifort_generated_multidimensional_integration.h"
#include "scifort_rng.h"
#include "scifort_generated.h"
#include <math.h>
#include <limits.h>
#include <stddef.h>
struct context {int calls,fail;};
static double scalar(double x,void *context) {
    struct context *c=(struct context *)context;c->calls++;return x*x;
}
static double point(int n,const double *x,void *context) {
    struct context *c=(struct context *)context;int i;double value=1.;c->calls++;
    for(i=0;i<n;i++) value*=x[i];
    return value;
}
static int vector(int n,const double *x,int m,double *values,void *context) {
    struct context *c=(struct context *)context;int i;double value=1.;c->calls++;
    for(i=0;i<n;i++) value*=x[i];
    for(i=0;i<m;i++) values[i]=(i+1)*value;
    return c->fail && c->calls==3 ? 7 : 0;
}
int main(void) {
    double a[2]={0,0},b[2]={1,1},points[2]={.25,.75},value,error,values[2],errors[2];
    int count,subdiv,status;int64_t state[6];struct context c={0,0};
    scifort_tanhsinh_f64(scalar,&c,0.,1.,10,2,0.,1.e-12,&value,&error,&count,&status);
    if(status || fabs(value-1./3.)>1.e-12 || count!=c.calls) return 1;
    scifort_rng_seed_i64(17,state,&status);c.calls=0;
    scifort_qmc_quad_f64(2,point,&c,a,b,state,4,64,&value,&error,&count,&status);
    if(status || count!=256 || c.calls!=256 || fabs(value-.25)>.02 || error<0.) return 2;
    scifort_cubature_f64(2,1,point,&c,a,b,points,1,3,1.e-8,0.,100,&value,&error,&count,&subdiv,&status);
    if(status || fabs(value-.25)>1.e-13) return 3;
    scifort_cubature_vec_f64(2,1,2,vector,&c,a,b,points,1,3,1.e-8,0.,100,
                            values,errors,&count,&subdiv,&status);
    if(status || fabs(values[0]-.25)>1.e-13 || fabs(values[1]-.5)>1.e-13) return 4;
    c.calls=0;c.fail=1;values[0]=-99.;errors[0]=-99.;count=-99;subdiv=-99;
    scifort_cubature_vec_f64(2,0,2,vector,&c,a,b,points,0,3,1.e-8,0.,100,
                            values,errors,&count,&subdiv,&status);
    if(status!=8 || c.calls!=3 || values[0]!=-99. || errors[0]!=-99. || count!=-99 || subdiv!=-99) return 5;
    scifort_cubature_vec_f64(2,0,2,NULL,NULL,a,b,points,0,3,1.e-8,0.,100,
                            values,errors,&count,&subdiv,&status);
    if(status!=9 || values[0]!=-99.) return 6;
    value=-99.;state[0]=0;state[1]=0;state[2]=0;state[3]=0;state[4]=0;state[5]=0;
    scifort_qmc_quad_f64(2,point,&c,a,b,state,4,64,&value,&error,&count,&status);
    if(status!=5 || value!=-99.) return 7;
    scifort_tanhsinh_f64(scalar,&c,0.,1.,INT_MAX,2,0.,1.e-12,&value,&error,&count,&status);
    if(status!=2 || count!=0 || !isnan(value)) return 8;
    return 0;
}
