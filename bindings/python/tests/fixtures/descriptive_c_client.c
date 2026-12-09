/* SPDX-License-Identifier: MIT */
#include <math.h>
#include <stdio.h>
#include "scifort_generated_descriptive_slices.h"

int main(void) {
    double x[8] = {1,2,3,4,3,4,5,6}, y[2] = {91,92};
    int status;
    double weights[8] = {1,2,3,4,1,2,3,4};
    scifort_descriptive_sem_slices_f64(4,2,x,1,0,y,&status);
    if (status || fabs(y[0]-sqrt(5./12.)) > 1e-14) return 1;
    scifort_descriptive_variation_slices_f64(4,2,x,0,0,y,&status);
    if (status || fabs(y[0]-sqrt(1.25)/2.5) > 1e-14) return 2;
    scifort_descriptive_iqr_slices_f64(4,2,x,25,75,1,0,0,y,&status);
    if (status || y[0]!=1.5 || y[1]!=1.5) return 3;
    scifort_descriptive_median_abs_deviation_slices_f64(4,2,x,1,0,0,y,&status);
    if (status || y[0]!=1 || y[1]!=1) return 4;
    scifort_descriptive_moment_slices_f64(4,2,x,2,0,0,0,y,&status);
    if (status || y[0]!=1.25 || y[1]!=1.25) return 5;
    scifort_descriptive_skew_slices_f64(4,2,x,1,0,y,&status);
    if (status || fabs(y[0])>1e-14 || fabs(y[1])>1e-14) return 6;
    scifort_descriptive_kurtosis_slices_f64(4,2,x,1,1,0,y,&status);
    if (status || fabs(y[0]+1.36)>1e-14 || fabs(y[1]+1.36)>1e-14) return 7;
    scifort_descriptive_gmean_slices_f64(4,2,x,weights,1,0,y,&status);
    if (status || fabs(y[0]-exp((2*log(2.)+3*log(3.)+4*log(4.))/10.))>1e-14) return 12;
    scifort_descriptive_hmean_slices_f64(4,2,x,weights,1,0,y,&status);
    if (status || fabs(y[0]-2.5)>1e-14) return 13;
    scifort_descriptive_pmean_slices_f64(4,2,x,weights,1,2,0,y,&status);
    if (status || fabs(y[0]-sqrt(10.))>1e-14) return 14;
    y[0]=91; y[1]=92;
    scifort_descriptive_sem_slices_f64(-1,2,x,1,0,y,&status);
    if (status!=1 || y[0]!=91 || y[1]!=92) return 8;
    x[5]=NAN;
    scifort_descriptive_sem_slices_f64(4,2,x,1,2,y,&status);
    if (status!=2 || y[0]!=91 || y[1]!=92) return 9;
    scifort_descriptive_sem_slices_f64(4,0,x,1,0,y,&status);
    if (status || y[0]!=91 || y[1]!=92) return 10;
    scifort_descriptive_iqr_slices_f64(4,2,x,-1,75,1,0,0,y,&status);
    if (status!=1 || y[0]!=91 || y[1]!=92) return 11;
    puts("descriptive C client: PASS");
    return 0;
}
