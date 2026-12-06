/* SPDX-License-Identifier: MIT */
#include "scifort_generated_parabolic_cylinder_values.h"
#include "scifort_generated_complex_hypergeometric_values.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    double value, derivative, values[6], derivatives[6], z[2]={0.0,0.0};
    int status;
    scifort_pbdv_f64(0.0,0.7,&value,&derivative,&status);
    if(status || fabs(value-exp(-0.7*0.7/4))>1e-14 ||
       fabs(derivative+0.35*value)>1e-14) return 1;
    scifort_pbdv_seq_f64(3,2.0,0.0,values,derivatives,&status);
    if(status || fabs(values[0]-1)>1e-14 || fabs(values[2]+1)>1e-14 ||
       fabs(derivatives[1]-1)>1e-14) return 2;
    values[0]=99; derivatives[0]=99;
    scifort_pbdv_seq_f64(4,2.0,0.0,values,derivatives,&status);
    if(status!=3 || values[0]!=99 || derivatives[0]!=99) return 3;
    scifort_pbvv_seq_f64(2,NAN,0.0,values,derivatives,&status);
    if(status!=1 || values[0]!=99 || derivatives[0]!=99) return 4;
    scifort_pbdn_seq_f64(3,1,2,z,values,derivatives,&status);
    if(status || values[0]!=1 || values[1]!=0 || values[4]!=-1 || derivatives[2]!=1) return 5;
    values[0]=99;
    scifort_pbdn_seq_f64(3,1,INT_MIN,z,values,derivatives,&status);
    if(status!=1 || values[0]!=99) return 6;
    z[0]=0.3; z[1]=0.2;
    scifort_complex_hyp1f1_f64(1,1.0,1.0,z,values,&status);
    if(status || fabs(values[0]-exp(0.3)*cos(0.2))>1e-14 ||
       fabs(values[1]-exp(0.3)*sin(0.2))>1e-14) return 7;
    values[0]=99;
    scifort_complex_hyp0f1_array_f64(-1,&value,z,values,&status);
    if(status!=1 || values[0]!=99) return 8;
    scifort_pbdv_array_f64(0,&value,&value,values,derivatives,&status);
    if(status || values[0]!=99) return 9;
    puts("cylinder_hypergeometric_c_client: PASS");
    return 0;
}
