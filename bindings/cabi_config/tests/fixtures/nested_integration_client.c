/* SPDX-License-Identifier: MIT */
#include "scifort_generated_nested_integration.h"
#include <math.h>
#include <stddef.h>

struct context { int calls; int fail; double factor; };
static double two(double y,double x,void *context) {
    struct context *c=(struct context *)context;
    c->calls++;
    return c->factor*(x+2*y);
}
static double three(double z,double y,double x,void *context) {
    (void)context;
    return x+2*y+3*z;
}
static double zero(double x,void *context) {
    (void)x; (void)context; return 0;
}
static double one(double x,void *context) {
    (void)x; (void)context; return 1;
}
static double zero2(double x,double y,void *context) {
    (void)x; (void)y; (void)context; return 0;
}
static double one2(double x,double y,void *context) {
    (void)x; (void)y; (void)context; return 1;
}
static double point(int n,const double *x,void *context) {
    int i;
    double value=1;
    struct context *c=(struct context *)context;
    c->calls++;
    for(i=0;i<n;i++)value*=x[i];
    return value;
}
static int bounds(int axis,int n,const double *x,double *lower,double *upper,void *context) {
    struct context *c=(struct context *)context;
    (void)x;
    c->calls++;
    if(n!=2 || axis<1 || axis>n)return 1;
    *lower=0;
    if(c->fail)return 17; /* Fail after a partial write. */
    *upper=1;
    return 0;
}
int main(void) {
    struct context integrand={0,0,2},ranges={0,0,1};
    double value,error,points[18],weights[6],sum=0;
    int status,count,used,i;
    scifort_dblquad_f64(two,&integrand,0,1,zero,NULL,one,NULL,1e-10,1e-10,50,
                       &value,&error,&status);
    if(status || fabs(value-3)>1e-12 || integrand.calls==0)return 1;
    scifort_tplquad_f64(three,NULL,0,1,zero,NULL,one,NULL,zero2,NULL,one2,NULL,
                       1e-10,1e-10,50,&value,&error,&status);
    if(status || fabs(value-3)>1e-12)return 2;
    scifort_nquad_f64(point,&integrand,2,bounds,&ranges,1e-10,1e-10,50,&value,&error,&status);
    if(status || fabs(value-.25)>1e-12 || ranges.calls==0)return 3;
    integrand.calls=0; ranges.fail=1; value=-77; error=-88;
    scifort_nquad_f64(point,&integrand,2,bounds,&ranges,1e-10,1e-10,50,&value,&error,&status);
    if(status!=8 || value!=-77 || error!=-88 || integrand.calls)return 4;
    scifort_nquad_f64(point,&integrand,2,NULL,NULL,1e-10,1e-10,50,&value,&error,&status);
    if(status!=9 || value!=-77 || error!=-88)return 5;
    scifort_lebedev_size(3,&count,&status);
    if(status || count!=6)return 6;
    scifort_lebedev_rule_f64(3,6,3,points,weights,&used,&status);
    if(status || used!=6)return 7;
    for(i=0;i<6;i++) {
        if(fabs(points[3*i]*points[3*i]+points[3*i+1]*points[3*i+1]+
                points[3*i+2]*points[3*i+2]-1)>1e-15)return 8;
        sum+=weights[i];
    }
    if(fabs(sum-4*acos(-1.0))>1e-13)return 9;
    points[0]=-91; weights[0]=-92; used=-93;
    scifort_lebedev_rule_f64(-1,6,3,points,weights,&used,&status);
    if(status!=9 || points[0]!=-91 || weights[0]!=-92 || used!=-93)return 10;
    scifort_lebedev_size(4,&count,&status);
    return status!=2 || count!=0;
}
