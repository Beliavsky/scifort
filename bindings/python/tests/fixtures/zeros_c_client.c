/* SPDX-License-Identifier: MIT */
#include "scifort_generated_airy_zeros.h"
#include "scifort_generated_bessel_zeros.h"
#include "scifort_generated_complex_bessel_zeros.h"
#include <math.h>
#include <stdio.h>
#define REQUIRE(x) do { if (!(x)) { fprintf(stderr,"zeros ABI failure at %d\n",__LINE__); return 1; } } while (0)
int main(void) {
    double a[4],b[4],c[4],d[4],z[8],v[8]; int status;
    scifort_ai_zeros_f64(4,4,a,b,c,d,&status);
    REQUIRE(status==0 && fabs(a[0]+2.338107410459767)<1e-11 && a[3]<a[0]);
    for(int i=0;i<4;i++) a[i]=b[i]=c[i]=d[i]=99.;
    scifort_ai_zeros_f64(4,3,a,b,c,d,&status);
    REQUIRE(status==1 && a[0]==99. && b[0]==99. && c[0]==99. && d[0]==99.);
    scifort_jn_zeros_f64(4,0,4,a,&status);
    REQUIRE(status==0 && fabs(a[0]-2.404825557695773)<1e-11 && a[3]>a[0]);
    for(int i=0;i<8;i++) z[i]=v[i]=99.;
    scifort_complex_y0_zeros_f64(4,3,z,v,&status);
    REQUIRE(status==1 && z[0]==99. && v[0]==99.);
    scifort_complex_y0_zeros_f64(4,4,z,v,&status);
    REQUIRE(status==0 && z[0]<0. && z[1]>0. && isfinite(v[0]) && isfinite(v[1]));
    puts("special zeros C/C++ client: PASS");
    return 0;
}
