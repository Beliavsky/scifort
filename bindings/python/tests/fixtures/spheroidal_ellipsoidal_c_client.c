/* SPDX-License-Identifier: MIT */
#include "scifort_generated_spheroidal_values.h"
#include "scifort_generated_ellipsoidal_values.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    double value,derivative,values[3]={99,99,99};
    int status;
    scifort_pro_cv_f64(1,3,0.0,&value,&status);
    if(status || value!=12) return 1;
    scifort_obl_cv_seq_f64(3,1,3,0.0,values,&status);
    if(status || values[0]!=2 || values[1]!=6 || values[2]!=12) return 2;
    values[0]=99;
    scifort_pro_cv_seq_f64(2,0,2,1.0,values,&status);
    if(status!=3 || values[0]!=99) return 3;
    scifort_pro_cv_seq_f64(0,2,1,1.0,values,&status);
    if(status || values[0]!=99) return 4;
    scifort_pro_ang1_cv_f64(0,1,0.0,2.0,0.3,&value,&derivative,&status);
    if(status || fabs(value-0.3)>1e-14 || fabs(derivative-1)>1e-14) return 5;
    scifort_pro_rad1_f64(0,0,0.0,2.0,&value,&derivative,&status);
    if(status || value!=1 || derivative!=0) return 6;
    scifort_ellip_harm_f64(5.0,8.0,1,1,2.5,1,1,&value,&status);
    if(status || value!=2.5) return 7;
    scifort_ellip_normal_f64(5.0,8.0,0,1,&value,&status);
    if(status || fabs(value-4*acos(-1.0))>1e-12) return 8;
    scifort_ellip_harm_2_f64(5.0,8.0,0,1,3.2,&value,&status);
    if(status || fabs(value-0.43338468774846045)>1e-12) return 9;
    value=99;
    scifort_ellip_harm_f64(5.0,8.0,1,1,2.5,INT_MIN,1,&value,&status);
    if(status!=1 || value!=99) return 10;
    scifort_pro_cv_f64(0,INT_MAX,1.0,&value,&status);
    if(status!=1 || value!=99) return 11;
    scifort_ellip_harm_f64(5.0,8.0,1,1,2.5,0,1,&value,&status);
    if(status || !isnan(value)) return 12;
    puts("spheroidal_ellipsoidal_c_client: PASS");
    return 0;
}
