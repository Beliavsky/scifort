/* SPDX-License-Identifier: MIT */
#include "scifort_generated_polynomial_values.h"
#include "scifort_generated_complex_polynomial_values.h"
#include <math.h>
#include <stdio.h>
int main(void) {
 int status,n[1]={2}; double x[1]={0.3},value=99,q[2]={1,1},out[2]={99,99};
 scifort_eval_legendre_f64(2,0.3,&value,&status);
 if(status || fabs(value-(3*.3*.3-1)/2)>1e-14) return 1;
 scifort_eval_hermite_f64(2,0.3,&value,&status);
 if(status || fabs(value-(4*.3*.3-2))>1e-14) return 2;
 scifort_eval_hermitenorm_f64(2,0.3,&value,&status);
 if(status || fabs(value-(.3*.3-1))>1e-14) return 3;
 scifort_eval_chebyc_f64(0,0.3,&value,&status);
 if(status || value!=2) return 4;
 scifort_assoc_laguerre_f64(.3,1,.6,&value,&status);
 if(status || fabs(value-(1+.6-.3))>1e-14) return 5;
 scifort_eval_jacobi_f64(1,.2,.4,.3,&value,&status);
 if(status || fabs(value-(.2-.4+(.2+.4+2)*.3)/2)>1e-14) return 6;
 scifort_eval_sh_legendre_f64(1,.3,&value,&status);
 if(status || fabs(value-(2*.3-1))>1e-14) return 7;
 scifort_complex_eval_legendre_array_f64(1,n,q,out,&status);
 if(status || out[0]!=-.5 || out[1]!=3) return 8;
 value=99;
 scifort_eval_legendre_array_f64(-1,n,x,&value,&status);
 if(status!=1 || value!=99) return 9;
 scifort_eval_legendre_array_f64(0,n,x,&value,&status);
 if(status || value!=99) return 10;
 n[0]=1073741824; out[0]=99;out[1]=99;
 scifort_complex_eval_legendre_array_f64(1,n,q,out,&status);
 if(status!=1 || out[0]!=99 || out[1]!=99) return 11;
 scifort_eval_jacobi_f64(1,-1,.4,.3,&value,&status);
 if(status || !isnan(value)) return 12;
 puts("polynomial C/C++ client: PASS"); return 0;
}
