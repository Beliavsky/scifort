/* SPDX-License-Identifier: MIT */
#include "scifort_generated_bessel_integrals.h"
#include "scifort_generated_complex_zeros.h"
#include "scifort_generated_integer_sequences.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    double a,b,value,values[3]={91,91,91};
    double sine[4]={91,91,91,91},cosine[4]={92,92,92,92};
    int status;
    scifort_itj0y0_f64(0,&a,&b,&status);
    if(status || a!=0 || b!=0) return 1;
    scifort_it2i0k0_f64(0,&a,&b,&status);
    if(status || a!=0 || !isinf(b) || b<0) return 2;
    scifort_it2j0y0_f64(0,&a,&b,&status);
    if(status || a!=0 || !isinf(b) || b>0) return 3;
    scifort_bernoulli_numbers_f64(3,2,values,&status);
    if(status || values[0]!=1 || values[1]!=-0.5 || fabs(values[2]-1.0/6)>1e-14) return 4;
    values[0]=91;
    scifort_euler_numbers_f64(2,2,values,&status);
    if(status!=1 || values[0]!=91) return 5;
    scifort_stirling2_f64(10,3,&value,&status);
    if(status || value!=9330) return 6;
    scifort_stirling2_f64(-1,0,&value,&status);
    if(status || value!=0) return 7;
    scifort_fresnel_zeros_f64(2,1,sine,cosine,&status);
    if(status!=1 || sine[0]!=91 || cosine[0]!=92) return 8;
    scifort_fresnel_zeros_f64(0,0,sine,cosine,&status);
    if(status!=1 || sine[0]!=91 || cosine[0]!=92) return 9;
    scifort_erf_zeros_f64(1,1,sine,&status);
    if(status || fabs(sine[0]-1.4506161632436756)>1e-13 || fabs(sine[1]-1.8809430001533154)>1e-13) return 10;
    value=91;
    scifort_stirling2_f64(INT_MIN,0,&value,&status);
    if(status!=1 || value!=91) return 11;
    scifort_bernoulli_numbers_f64(1,INT_MAX,values,&status);
    if(status!=1 || values[0]!=91) return 12;
    puts("integral_sequence_c_client: PASS");
    return 0;
}
