/* SPDX-License-Identifier: MIT */
#include "scifort_generated_polynomial_coefficients.h"
#include "scifort_generated_polynomial_quadrature.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    double coefficients[3]={91,91,91}, x[2]={91,91}, w[2]={91,91}, mu=91;
    int status;
    scifort_coefficients_legendre_f64(3,2,0,coefficients,&status);
    if(status || coefficients[0]!=1.5 || coefficients[1]!=0 || coefficients[2]!=-0.5) return 1;
    scifort_roots_legendre_f64(2,2,x,w,&mu,&status);
    if(status || fabs(x[0]+1/sqrt(3.0))>1e-14 || fabs(x[1]-1/sqrt(3.0))>1e-14) return 2;
    if(fabs(w[0]-1)>1e-14 || fabs(w[1]-1)>1e-14 || mu!=2) return 3;
    x[0]=w[0]=mu=91;
    scifort_roots_legendre_f64(1,2,x,w,&mu,&status);
    if(status!=1 || x[0]!=91 || w[0]!=91 || mu!=91) return 4;
    coefficients[0]=91;
    scifort_coefficients_legendre_f64(2,2,0,coefficients,&status);
    if(status!=1 || coefficients[0]!=91) return 5;
    scifort_coefficients_legendre_f64(3,2,2,coefficients,&status);
    if(status!=1 || coefficients[0]!=91) return 6;
    scifort_coefficients_gegenbauer_f64(3,2,NAN,0,coefficients,&status);
    if(status!=1 || coefficients[0]!=91) return 7;
    scifort_roots_jacobi_f64(2,2,-1,0,x,w,&mu,&status);
    if(status!=1 || x[0]!=91 || w[0]!=91 || !isnan(mu)) return 8;
    mu=91;
    scifort_roots_chebyt_f64(1,INT_MAX,x,w,&mu,&status);
    if(status!=1 || x[0]!=91 || w[0]!=91 || mu!=91) return 9;
    scifort_coefficients_legendre_f64(1,INT_MIN,0,coefficients,&status);
    if(status!=1 || coefficients[0]!=91) return 10;
    scifort_coefficients_legendre_f64(1,0,0,coefficients,&status);
    if(status || coefficients[0]!=1) return 11;
    puts("orthogonal_construction_c_client: PASS");
    return 0;
}
