/* SPDX-License-Identifier: MIT */
#include "scifort_generated_associated_legendre_values.h"
#include "scifort_generated_complex_associated_legendre_values.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    double values[162], q[3], dq[3], z[2]={0.3,0.2};
    int status;
    scifort_legendre_p_derivatives_f64(3,2,0.3,2,values,&status);
    if(status || fabs(values[0]+0.365)>1e-14 || fabs(values[1]-0.9)>1e-14 ||
       fabs(values[2]-3)>1e-14) return 1;
    scifort_lqn_f64(3,2,0.3,q,dq,&status);
    if(status || fabs(q[0]-0.5*log(1.3/0.7))>1e-14 || fabs(dq[0]-1/0.91)>1e-14) return 2;
    scifort_sph_harm_y_all_f64(3,3,3,2,1,0.7,0.4,2,values,&status);
    /* Real/imaginary axis, theta derivative, phi derivative, degree, signed order. */
    if(status || fabs(values[2*3*3*3]-1/sqrt(4*acos(-1.0)))>1e-14 ||
       values[2*3*3*3+1]!=0) return 3;
    values[0]=99;
    scifort_sph_harm_y_all_f64(3,3,2,2,1,0.7,0.4,2,values,&status);
    if(status!=1 || values[0]!=99) return 4;
    scifort_sph_harm_y_all_f64(3,3,INT_MAX,2,INT_MAX,0.7,0.4,2,values,&status);
    if(status!=1 || values[0]!=99) return 5;
    scifort_assoc_legendre_p_all_f64(1,3,3,2,1,0.3,0,7,0,values,&status);
    if(status!=1 || values[0]!=99) return 6;
    scifort_complex_legendre_p_f64(1,2,z,values,&status);
    if(status || fabs(values[0]+0.425)>1e-14 || fabs(values[1]-0.18)>1e-14) return 7;
    values[0]=99;
    scifort_legendre_p_f64(1,INT_MIN,0.3,values,&status);
    if(status!=1 || values[0]!=99) return 8;
    puts("associated_legendre_c_client: PASS");
    return 0;
}
