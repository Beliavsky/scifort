/* SPDX-License-Identifier: MIT */
#include "scifort_generated_complex_bessel_values.h"
#include "scifort_generated_hankel_values.h"
#include "scifort_generated_complex_hankel_values.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>
int main(void) {
    int status;
    double v[1]={0},x[1]={1},z[2]={1,0};
    double j[2]={99,99},h1[2],h2[2],scaled[2],complex_h[2];
    scifort_complex_jv_array_f64(1,v,z,j,&status);
    if(status || !isfinite(j[0]) || j[1]!=0) return 1;
    scifort_hankel1_array_f64(1,v,x,h1,&status);
    if(status) return 2;
    scifort_hankel2_array_f64(1,v,x,h2,&status);
    if(status || fabs(h1[0]+h2[0]-2*j[0])>1e-12 || fabs(h1[1]+h2[1])>1e-12) return 3;
    scifort_hankel1e_array_f64(1,v,x,scaled,&status);
    if(status || fabs(scaled[0]-(h1[0]*cos(1)+h1[1]*sin(1)))>1e-12 ||
       fabs(scaled[1]-(h1[1]*cos(1)-h1[0]*sin(1)))>1e-12) return 4;
    scifort_complex_hankel1_array_f64(1,v,z,complex_h,&status);
    if(status || complex_h[0]!=h1[0] || complex_h[1]!=h1[1]) return 5;
    scifort_complex_h1vp_array_f64(1,v,z,0,complex_h,&status);
    if(status || complex_h[0]!=h1[0] || complex_h[1]!=h1[1]) return 6;
    j[0]=99; j[1]=99;
    scifort_complex_jv_array_f64(-1,v,z,j,&status);
    if(status!=1 || j[0]!=99 || j[1]!=99) return 7;
    scifort_h1vp_array_f64(1,v,x,INT_MAX,j,&status);
    if(status!=1 || j[0]!=99 || j[1]!=99) return 8;
    scifort_complex_h2vp_array_f64(1,v,z,INT_MAX,j,&status);
    if(status!=1 || j[0]!=99 || j[1]!=99) return 9;
    scifort_complex_hankel1_array_f64(0,v,z,j,&status);
    if(status || j[0]!=99 || j[1]!=99) return 10;
    scifort_complex_h1vp_array_f64(1,v,z,-1,j,&status);
    if(status || !isnan(j[0]) || !isnan(j[1])) return 11;
    puts("cylindrical C/C++ client: PASS");
    return 0;
}
