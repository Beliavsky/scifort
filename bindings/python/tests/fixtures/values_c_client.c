/* SPDX-License-Identifier: MIT */
#include "scifort_generated_airy_values.h"
#include "scifort_generated_bessel_derivatives.h"
#include "scifort_generated_complex_bessel_derivatives.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>
int main(void) {
    int status;
    double a=99,b=99,c=99,d=99;
    double v[2]={0,1},x[2]={0,0},y[2]={99,99};
    double z[4]={0,0,0,0},cy[4]={99,99,99,99};
    scifort_itairy_f64(0,&a,&b,&c,&d,&status);
    if(status || a!=0 || b!=0 || c!=0 || d!=0) return 1;
    scifort_jvp_f64(0,0,0,&a,&status);
    if(status || a!=1) return 2;
    scifort_jvp_array_f64(2,v,x,0,y,&status);
    if(status || y[0]!=1 || y[1]!=0) return 3;
    scifort_complex_jvp_array_f64(2,v,z,0,cy,&status);
    if(status || cy[0]!=1 || cy[1]!=0 || cy[2]!=0 || cy[3]!=0) return 4;
    y[0]=99; cy[0]=99;
    scifort_jvp_array_f64(-1,v,x,1,y,&status);
    if(status!=1 || y[0]!=99) return 5;
    scifort_complex_jvp_array_f64(2,v,z,INT_MAX,cy,&status);
    if(status!=1 || cy[0]!=99) return 6;
    scifort_jvp_array_f64(0,v,x,1,y,&status);
    if(status || y[0]!=99) return 7;
    scifort_complex_jvp_array_f64(0,v,z,1,cy,&status);
    if(status || cy[0]!=99) return 8;
    scifort_jvp_f64(0,1,-1,&a,&status);
    if(status || !isnan(a)) return 9;
    puts("values C/C++ client: PASS");
    return 0;
}
