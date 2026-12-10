/* SPDX-License-Identifier: MIT */
#include <math.h>
#include <stdio.h>
#include "scifort_generated_descriptive_results.h"

int main(void) {
    double x[8]={1,1,2,4,2,3,3,5}, modal[2], lo[2], hi[2], mu[2], var[2], sk[2], ku[2];
    double both[4], one[6], wrong[8];
    int counts[2], nobs[2], status, i;
    scifort_descriptive_mode_slices_f64(4,2,x,0,modal,counts,&status);
    if (status || modal[0]!=1 || modal[1]!=3 || counts[0]!=2 || counts[1]!=2) return 1;
    scifort_descriptive_describe_slices_f64(4,2,x,1,1,0,nobs,lo,hi,mu,var,sk,ku,&status);
    if (status || nobs[0]!=4 || lo[0]!=1 || hi[0]!=4 || mu[0]!=2 || fabs(var[0]-2)>1e-14) return 2;
    scifort_descriptive_trimboth_slices_f64(4,2,2,x,.25,both,&status);
    if (status || both[0]!=1 || both[1]!=2 || both[2]!=3 || both[3]!=3) return 3;
    scifort_descriptive_trim1_slices_f64(4,2,3,x,.25,2,one,&status);
    if (status || one[0]!=1 || one[1]!=1 || one[2]!=2) return 4;
    for (i=0;i<8;i++) wrong[i]=91;
    scifort_descriptive_trimboth_slices_f64(4,2,4,x,.25,wrong,&status);
    if (status!=3) return 5;
    for (i=0;i<8;i++) if (wrong[i]!=91) return 6;
    for (i=0;i<2;i++) {nobs[i]=92;lo[i]=92;hi[i]=92;mu[i]=92;var[i]=92;sk[i]=92;ku[i]=92;}
    x[7]=NAN;
    scifort_descriptive_describe_slices_f64(4,2,x,1,1,2,nobs,lo,hi,mu,var,sk,ku,&status);
    if (status!=2) return 7;
    for (i=0;i<2;i++) if(nobs[i]!=92 || lo[i]!=92 || hi[i]!=92 || mu[i]!=92 || var[i]!=92 || sk[i]!=92 || ku[i]!=92) return 8;
    scifort_descriptive_describe_slices_f64(0,2,x,1,1,0,nobs,lo,hi,mu,var,sk,ku,&status);
    if (status!=1 || nobs[0]!=92 || mu[0]!=92) return 9;
    scifort_descriptive_mode_slices_f64(-1,2,x,0,modal,counts,&status);
    if (status!=1 || modal[0]!=1 || counts[0]!=2) return 10;
    puts("descriptive result C client: PASS");
    return 0;
}
