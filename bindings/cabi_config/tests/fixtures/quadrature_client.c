/* SPDX-License-Identifier: MIT */
#include "scifort_generated_quadrature.h"
#include "scifort_generated.h"
#include <stddef.h>
#include <math.h>
struct context { int calls; double scale; };
static double integrand(double x,void *context) {
    struct context *c=(struct context *)context;
    c->calls++;
    return c->scale*x*x;
}
int main(void) {
    double x[3]={0.,1.,2.},y[3]={0.,1.,4.},values[3],weights[3],value,error;
    int status;struct context context={0,2.};
    scifort_trapezoid_f64(3,3,y,x,1.,&value,&status);
    if(status || value!=3.) return 1;
    scifort_simpson_f64(3,3,y,x,1.,&value,&status);
    if(status || fabs(value-8./3.)>1.e-14) return 2;
    scifort_romb_f64(3,y,1.,&value,&status);
    if(status || fabs(value-8./3.)>1.e-14) return 3;
    scifort_cumulative_trapezoid_f64(3,3,3,y,x,1.,1,0.,values,&status);
    if(status || values[0]!=0. || values[2]!=3.) return 4;
    scifort_cumulative_simpson_f64(3,3,3,y,x,1.,1,2.,values,&status);
    if(status || values[0]!=2. || fabs(values[2]-14./3.)>1.e-14) return 5;
    scifort_fixed_quad_f64(integrand,&context,0.,1.,5,&value,&status);
    if(status || context.calls!=5 || fabs(value-2./3.)>1.e-14) return 6;
    value=-99.;
    scifort_fixed_quad_f64(NULL,NULL,0.,1.,5,&value,&status);
    if(status!=1 || value!=-99.) return 7;
    scifort_newton_cotes_order_f64(3,weights,&error,&status);
    if(status || fabs(weights[1]-4./3.)>1.e-14 || fabs(error+1./90.)>1.e-14) return 8;
    scifort_newton_cotes_nodes_f64(3,x,0,weights,&error,&status);
    if(status || fabs(weights[1]-4./3.)>1.e-14) return 9;
    value=-99.;
    scifort_trapezoid_f64(-1,0,y,x,1.,&value,&status);
    if(status!=1 || value!=-99.) return 10;
    scifort_cumulative_simpson_f64(3,3,3,y,x,1.,2,0.,values,&status);
    if(status!=2) return 11;
    scifort_newton_cotes_nodes_f64(0,x,0,weights,&error,&status);
    if(status!=2) return 12;
    return 0;
}
