/* SPDX-License-Identifier: MIT */
#include "scifort_generated_adaptive_quadrature.h"
#include "scifort_generated.h"
#include <math.h>
#include <stddef.h>
#include <limits.h>
struct context {int calls,fail;};
static double scalar(double x,void *context) {
    struct context *c=(struct context *)context;c->calls++;return x*x;
}
static int vector(double x,int n,double *values,void *context) {
    struct context *c=(struct context *)context;int i;c->calls++;
    for(i=0;i<n;i++) values[i]=(i+1)*x*x;
    return c->fail && c->calls>=5 ? 7 : 0;
}
int main(void) {
    double points[1]={.5},value,error,values[2];int neval,status;
    struct context context={0,0};
    scifort_quad_f64(1,scalar,&context,0.,1.,points,1.e-10,1.e-10,50,1,0,0.,0.,50,50,
                     &value,&error,&neval,&status);
    if(status || fabs(value-1./3.)>1.e-13 || neval!=context.calls || error<0.) return 1;
    scifort_quad_vec_f64(0,2,vector,&context,0.,1.,points,1.e-12,1.e-8,100,0,1,
                         values,&error,&neval,&status);
    if(status || fabs(values[0]-1./3.)>1.e-13 || fabs(values[1]-2./3.)>1.e-13) return 2;
    context.calls=0;context.fail=1;values[0]=-99.;values[1]=-99.;error=-99.;neval=-99;
    scifort_quad_vec_f64(0,2,vector,&context,0.,1.,points,1.e-12,1.e-8,20,0,0,
                         values,&error,&neval,&status);
    if(status!=8 || context.calls!=5 || values[0]!=-99. || values[1]!=-99. ||
       error!=-99. || neval!=-99) return 3;
    scifort_quad_vec_f64(0,2,NULL,NULL,0.,1.,points,1.e-12,1.e-8,20,0,0,
                         values,&error,&neval,&status);
    if(status!=9 || values[0]!=-99. || error!=-99.) return 4;
    scifort_quad_f64(0,scalar,&context,0.,1.,points,1.e-10,1.e-10,INT_MAX,0,0,0.,0.,50,50,
                     &value,&error,&neval,&status);
    if(status!=6 || neval!=0 || !isnan(value)) return 5;
    return 0;
}
