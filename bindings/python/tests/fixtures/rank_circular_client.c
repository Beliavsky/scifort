/* SPDX-License-Identifier: MIT */
#include <math.h>
#include <stdio.h>
#include "scifort_generated_rank_circular_kstat.h"

int main(void) {
    double x[4]={1,2,3,4}, ties[4]={1,1,2,2}, z[4], y[1]={91};
    const double tau=8*atan(1.0);
    int status;
    scifort_descriptive_rankdata_slices_f64(4,1,ties,5,0,z,&status);
    if (status || z[0]!=1 || z[1]!=2 || z[2]!=3 || z[3]!=4) return 1;
    scifort_descriptive_tiecorrect_slices_f64(4,1,ties,0,y,&status);
    if (status || fabs(y[0]-.8)>1e-14) return 2;
    scifort_descriptive_circmean_slices_f64(4,1,x,tau,0,0,y,&status);
    if (status || fabs(y[0]-2.5)>1e-14) return 3;
    scifort_descriptive_circvar_slices_f64(4,1,x,tau,0,0,y,&status);
    if (status || fabs(y[0]-(1-fabs(cos(1.)*cos(.5))))>1e-14) return 4;
    scifort_descriptive_circstd_slices_f64(4,1,x,tau,0,1,0,y,&status);
    if (status || fabs(y[0]-sqrt(-2*log(fabs(cos(1.)*cos(.5)))))>1e-14) return 5;
    scifort_descriptive_kstat_slices_f64(4,1,x,2,0,y,&status);
    if (status || fabs(y[0]-5./3)>1e-14) return 6;
    scifort_descriptive_kstatvar_slices_f64(4,1,x,1,0,y,&status);
    if (status || fabs(y[0]-5./12)>1e-14) return 7;
    y[0]=92;
    scifort_descriptive_circmean_slices_f64(4,1,x,0,0,0,y,&status);
    if (status!=1 || y[0]!=92) return 8;
    scifort_descriptive_kstat_slices_f64(-1,1,x,2,0,y,&status);
    if (status!=1 || y[0]!=92) return 9;
    x[0]=NAN;
    scifort_descriptive_tiecorrect_slices_f64(4,1,x,2,y,&status);
    if (status!=2 || y[0]!=92) return 10;
    scifort_descriptive_rankdata_slices_f64(4,1,x,1,2,z,&status);
    if (status!=2 || z[0]!=1 || z[3]!=4) return 11;
    puts("rank circular kstat C client: PASS");
    return 0;
}
