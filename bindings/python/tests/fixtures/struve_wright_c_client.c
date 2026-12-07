/* SPDX-License-Identifier: MIT */
#include "scifort_generated_struve_values.h"
#include "scifort_generated_wright_bessel_values.h"
#include "scifort_generated_bessel_misc_values.h"
#include <math.h>
#include <stdio.h>

int main(void) {
    double value, values[3]={91,91,91}, derivatives[3]={92,92,92};
    int status;
    scifort_it2struve0_f64(0,&value,&status);
    if(status || fabs(value-acos(-1.0)/2)>1e-14) return 1;
    scifort_log_wright_bessel_f64(0,2,3,&value,&status);
    if(status || value!=3) return 2;
    scifort_besselpoly_f64(0,1,0,&value,&status);
    if(status || value!=0.5) return 3;
    scifort_lmbda_f64(3,2.3,0,values,derivatives,&status);
    if(status || values[0]!=1 || values[2]!=1 || derivatives[0]!=0 || derivatives[2]!=0) return 4;
    values[0]=91; derivatives[0]=92;
    scifort_lmbda_f64(2,2.3,1,values,derivatives,&status);
    if(status!=3 || values[0]!=91 || derivatives[0]!=92) return 5;
    scifort_lmbda_f64(3,-1,1,values,derivatives,&status);
    if(status!=1 || values[0]!=91 || derivatives[0]!=92) return 6;
    scifort_lmbda_f64(1,0,0,values,derivatives,&status);
    if(status || values[0]!=1 || derivatives[0]!=0) return 7;
    scifort_struve_f64(-1e20,1,&value,&status);
    if(status!=1 || !isnan(value)) return 8;
    scifort_besselpoly_f64(1,1,-1e20,&value,&status);
    if(status!=1 || !isnan(value)) return 9;
    scifort_itstruve0_f64(1e20,&value,&status);
    if(status!=1 || !isnan(value)) return 10;
    scifort_struve_f64(0.5,-1,&value,&status);
    if(status || !isnan(value)) return 11;
    value=91;
    scifort_struve_array_f64(-1,values,derivatives,&value,&status);
    if(status!=1 || value!=91) return 12;
    puts("struve_wright_c_client: PASS");
    return 0;
}
