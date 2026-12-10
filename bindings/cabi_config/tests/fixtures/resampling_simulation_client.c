/* SPDX-License-Identifier: MIT */
#include "scifort_generated_resampling_simulation.h"
#include "scifort_generated.h"
#include "scifort_rng.h"
#include <stddef.h>
#include <string.h>
#include <math.h>

struct generator_context {int calls, fail_at, invalid; double offset;};
static int generate(int n,int64_t *state,double *values,void *context) {
    struct generator_context *c=(struct generator_context *)context;
    int status,i;c->calls++;
    scifort_rng_uniform_f64(n,state,values,&status);
    if(status) return status;
    for(i=0;i<n;i++) values[i]+=c->offset;
    if(c->invalid) {for(i=0;i<6;i++) state[i]=0;return 0;}
    return c->calls==c->fail_at ? 7 : 0;
}
static double one(int n,const double *x,void *context) {
    double sum=0;int i;(void)context;
    for(i=0;i<n;i++) sum+=x[i];
    return sum/n;
}
static double two(int nx,const double *x,int ny,const double *y,void *context) {
    return one(nx,x,context)-one(ny,y,context);
}
int main(void) {
    int status,count[1],native[1],i,mode;const int nx[1]={3},ny[1]={2};
    int64_t state[6],before[6];
    double x[3]={.2,.5,.7},y[2]={.4,.8},stat[1],p[1],draws[11],power[1];
    struct generator_context a={0,0,0,0},b={0,0,0,0};
    scifort_rng_seed_i64(77,state,&status);if(status) return 1;
    scifort_monte_carlo_one_callbacks_f64(3,1,11,x,state,one,NULL,11,0,
        generate,&a,0,stat,p,count,native,draws,&status);
    if(status || native[0] || count[0]!=11 || a.calls!=11) return 2;
    scifort_monte_carlo_two_callbacks_f64(3,2,1,11,x,y,state,two,NULL,11,0,
        generate,&a,generate,&b,0,stat,p,count,native,draws,&status);
    if(status || native[0] || count[0]!=11 || a.calls!=22 || b.calls!=11) return 3;
    scifort_power_one_callbacks_f64(1,11,nx,state,generate,&a,one,NULL,11,.5,
        power,count,native,draws,&status);
    if(status || native[0] || count[0]!=11 || a.calls!=33) return 4;
    scifort_power_two_callbacks_f64(1,11,nx,ny,state,generate,&a,generate,&b,two,NULL,11,.5,
        power,count,native,draws,&status);
    if(status || native[0] || count[0]!=11 || a.calls!=44 || b.calls!=22) return 5;
    for(mode=0;mode<2;mode++) {
        a.calls=0;a.fail_at=mode==0?3:0;a.invalid=mode;
        stat[0]=-99;p[0]=-99;count[0]=-99;native[0]=-99;
        for(i=0;i<11;i++) draws[i]=-99;
        memcpy(before,state,sizeof state);
        scifort_monte_carlo_one_callbacks_f64(3,1,11,x,state,one,NULL,11,0,
            generate,&a,0,stat,p,count,native,draws,&status);
        if(status!=5 || memcmp(state,before,sizeof state) || stat[0]!=-99 || p[0]!=-99 ||
            count[0]!=-99 || native[0]!=-99) return 6;
        for(i=0;i<11;i++) if(draws[i]!=-99) return 7;
        if(a.calls!=(mode==0?3:1)) return 8;
    }
    scifort_monte_carlo_one_callbacks_f64(3,1,11,x,state,one,NULL,11,0,
        NULL,NULL,0,stat,p,count,native,draws,&status);
    if(status!=1 || memcmp(state,before,sizeof state) || stat[0]!=-99) return 9;
    return 0;
}
