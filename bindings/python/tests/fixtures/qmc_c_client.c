/* SPDX-License-Identifier: MIT */
#include "scifort_generated_qmc.h"
#include "scifort_generated_qmc_engine.h"
#include <math.h>
#include <limits.h>
#include <stdio.h>

#define REQUIRE(x) do { if (!(x)) { fprintf(stderr,"QMC ABI failure at %d\n",__LINE__); return 1; } } while (0)
int main(void) {
    const double sample[6]={.1,.4,.8,.2,.7,.9}; /* n=3, d=2, column-major */
    const double lower[2]={-2.,1.}, upper[2]={3.,5.}, point[2]={.3,.6};
    double output[6], sequence[8], value=0., initial=0.;
    int64_t state[6]={123,456,789,111,222,333}, bad_state[6]={0,0,0,0,0,0};
    int status=-1, accepted=-1, performed=-1;
    void *engine=NULL;
    scifort_qmc_engine_create_f64(1,2,0,3,1,state,&engine,&status);
    REQUIRE(status==0 && engine!=NULL);
    scifort_qmc_engine_random_f64(4,2,engine,state,2,sequence,&status);
    REQUIRE(status==0 && sequence[0]==0. && sequence[1]==.5 && sequence[6]==.25);
    scifort_qmc_engine_reset_f64(engine,&status);
    REQUIRE(status==0);
    scifort_qmc_engine_fast_forward_f64(engine,8,&status);
    REQUIRE(status==0);
    scifort_qmc_engine_random_f64(1,2,engine,state,-1,sequence,&status);
    REQUIRE(status==2 && isnan(sequence[0]));
    scifort_qmc_engine_destroy_f64(&engine,&status);
    REQUIRE(status==0 && engine==NULL);
    scifort_qmc_engine_destroy_f64(&engine,&status);
    REQUIRE(status==0);
    scifort_qmc_scale_f64(3,2,sample,lower,upper,0,output,&status);
    REQUIRE(status==0 && fabs(output[0]+1.5)<1e-14 && fabs(output[3]-1.8)<1e-14);
    scifort_qmc_discrepancy_f64(3,2,sample,1,1,&initial,&status);
    REQUIRE(status==0 && isfinite(initial));
    scifort_qmc_update_discrepancy_f64(3,2,point,sample,initial,&value,&status);
    REQUIRE(status==0 && isfinite(value));
    scifort_qmc_geometric_discrepancy_f64(3,2,sample,2,1,&value,&status);
    REQUIRE(status==0 && value>0.);
    scifort_qmc_van_der_corput_f64(8,2,0,0,state,sequence,&status);
    REQUIRE(status==0 && sequence[0]==0. && sequence[1]==.5 && sequence[7]==.875);
    scifort_qmc_random_cd_f64(3,2,sample,output,state,5,3,&accepted,&performed,&status);
    REQUIRE(status==0 && performed<=5 && accepted<=performed);
    scifort_qmc_lloyd_f64(3,2,sample,output,1e-5,0,&performed,&status);
    REQUIRE(status==0 && performed==0 && output[2]==sample[2]);
    value=42.;
    scifort_qmc_discrepancy_f64(-1,2,sample,1,0,&value,&status);
    REQUIRE(status==1 && value==42.);
    scifort_qmc_discrepancy_f64(3,2,sample,1,2,&value,&status);
    REQUIRE(status==1 && value==42.);
    scifort_qmc_discrepancy_f64(INT_MAX,2,sample,1,0,&value,&status);
    REQUIRE(status==1 && isnan(value));
    sequence[0]=42.;
    scifort_qmc_van_der_corput_f64(0,2,0,1,bad_state,sequence,&status);
    REQUIRE(status==4 && sequence[0]==42.);
    puts("qmc C/C++ client: PASS");
    return 0;
}
