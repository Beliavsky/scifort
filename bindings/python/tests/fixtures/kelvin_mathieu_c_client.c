/* SPDX-License-Identifier: MIT */
#include "scifort_generated_kelvin_values.h"
#include "scifort_generated_mathieu_values.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    double be[2],ke[2],bep[2],kep[2],roots[8][2],value,derivative;
    double coeff[256],q[2]={1.0,1e300},x[2]={30.0,30.0},out[2]={99,99},dout[2]={99,99};
    int status,n_coeff,m[2]={1,2};
    scifort_kelvin_f64(1,0.0,be,ke,bep,kep,&status);
    if(status || be[0]!=1 || be[1]!=0 || !isinf(ke[0]) || ke[0]<0 ||
       fabs(ke[1]+acos(-1.0)/4)>1e-14 || !isinf(kep[0]) || kep[0]>0) return 1;
    scifort_kelvin_zeros_f64(2,2,roots[0],roots[1],roots[2],roots[3],
                           roots[4],roots[5],roots[6],roots[7],&status);
    if(status) return 2;
    for(int j=0;j<8;j++) if(roots[j][0]<=0 || roots[j][1]<=roots[j][0]) return 3;
    scifort_ber_f64(roots[0][0],&value,&status);
    if(status || fabs(value)>1e-11) return 4;
    roots[0][0]=99;
    scifort_kelvin_zeros_f64(1,2,roots[0],roots[1],roots[2],roots[3],
                           roots[4],roots[5],roots[6],roots[7],&status);
    if(status!=1 || roots[0][0]!=99) return 5;
    scifort_mathieu_a_f64(2,0.0,&value,&status);
    if(status || value!=4) return 6;
    scifort_mathieu_cem_f64(2,0.0,30.0,&value,&derivative,&status);
    if(status || fabs(value-0.5)>1e-13 || fabs(derivative+sqrt(3.0))>1e-13) return 7;
    coeff[0]=99;
    scifort_mathieu_even_coef_f64(4,2,1.0,coeff,&n_coeff,&status);
    if(status!=3 || n_coeff!=32 || coeff[0]!=99) return 8;
    scifort_mathieu_even_coef_f64(256,2,1.0,coeff,&n_coeff,&status);
    if(status || n_coeff!=32 || coeff[32]!=0 || coeff[255]!=0) return 9;
    scifort_mathieu_cem_array_f64(2,m,q,x,out,dout,&status);
    if(status!=1 || out[0]!=99 || out[1]!=99 || dout[0]!=99) return 10;
    value=99;
    scifort_mathieu_a_f64(INT_MAX,1.0,&value,&status);
    if(status!=1 || value!=99) return 11;
    scifort_ber_array_f64(0,&value,&derivative,&status);
    if(status) return 12;
    puts("kelvin_mathieu_c_client: PASS");
    return 0;
}
