/* SPDX-License-Identifier: MIT */
#include "scifort_generated_spherical_bessel_values.h"
#include "scifort_generated_complex_spherical_bessel_values.h"
#include "scifort_generated_riccati_bessel.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>
int main(void) {
 int status,n[2]={0,1}; double x[2]={0,0},y[2]={99,99};
 double z[4]={0,0,0,0},cy[4]={99,99,99,99},v[2]={99,99},d[2]={99,99};
 scifort_spherical_jn_array_f64(2,n,x,0,y,&status);
 if(status || y[0]!=1 || y[1]!=0) return 1;
 scifort_spherical_jn_array_f64(2,n,x,1,y,&status);
 if(status || y[0]!=0 || fabs(y[1]-1.0/3)>1e-15) return 2;
 scifort_complex_spherical_jn_array_f64(2,n,z,1,cy,&status);
 if(status || cy[0]!=0 || cy[1]!=0 || fabs(cy[2]-1.0/3)>1e-15 || cy[3]!=0) return 3;
 scifort_riccati_jn_f64(1,0,2,v,d,&status);
 if(status || fabs(v[0]-sin(2))>1e-14 || fabs(d[0]-cos(2))>1e-14) return 4;
 scifort_riccati_yn_f64(1,0,2,v,d,&status);
 if(status || fabs(v[0]+cos(2))>1e-14 || fabs(d[0]-sin(2))>1e-14) return 5;
 v[0]=99; d[0]=99;
 scifort_riccati_jn_f64(1,1,2,v,d,&status);
 if(status!=1 || v[0]!=99 || d[0]!=99) return 6;
 scifort_riccati_jn_f64(1,0,NAN,v,d,&status);
 if(status!=1 || v[0]!=99 || d[0]!=99) return 7;
 scifort_riccati_jn_f64(INT_MAX,INT_MAX,2,v,d,&status);
 if(status!=1 || v[0]!=99 || d[0]!=99) return 8;
 y[0]=99; cy[0]=99;
 scifort_spherical_jn_array_f64(2,n,x,2,y,&status);
 if(status!=1 || y[0]!=99) return 9;
 scifort_complex_spherical_jn_array_f64(2,n,z,2,cy,&status);
 if(status!=1 || cy[0]!=99) return 10;
 n[0]=1073741824;
 scifort_spherical_jn_array_f64(2,n,x,0,y,&status);
 if(status!=1 || y[0]!=99) return 11;
 n[0]=0;
 scifort_spherical_jn_array_f64(0,n,x,0,y,&status);
 if(status || y[0]!=99) return 12;
 puts("spherical C/C++ client: PASS"); return 0;
}
