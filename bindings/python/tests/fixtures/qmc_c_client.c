/* SPDX-License-Identifier: MIT */
#include "scifort_generated_qmc.h"
#include "scifort_generated_qmc_engine.h"
#include "scifort_generated_qmc_sampler.h"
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
    {
        void *sampler=NULL;
        const double pvals[3]={0.,.5,.5}, mean[2]={1.,2.}, matrix[4]={1.,0.,0.,1.};
        const int ilower[2]={-2,3}, iupper[2]={2,6};
        int counts[6], mapped[6], drawn=-1;
        scifort_qmc_sampler_multinomial_create_f64(3,pvals,4,0,4,state,&sampler,&status);
        REQUIRE(status==0 && sampler!=NULL);
        scifort_qmc_sampler_counts_f64(2,3,sampler,counts,&status);
        REQUIRE(status==0 && counts[0]==0 && counts[1]==0 && counts[2]+counts[4]==4);
        scifort_qmc_sampler_reset_f64(sampler,&status);
        REQUIRE(status==0);
        scifort_qmc_sampler_destroy_f64(&sampler,&status);
        REQUIRE(status==0 && sampler==NULL);
        scifort_qmc_sampler_normal_create_f64(2,mean,matrix,1,1,1,4,state,&sampler,&status);
        REQUIRE(status==0);
        scifort_qmc_sampler_points_f64(2,2,sampler,state,output,&drawn,&status);
        REQUIRE(status==0 && drawn==2 && isfinite(output[0]));
        scifort_qmc_sampler_destroy_f64(&sampler,&status);
        REQUIRE(status==0);
        scifort_qmc_sampler_disk_create_f64(2,lower,upper,20.,0,10,&sampler,&status);
        REQUIRE(status==0);
        scifort_qmc_sampler_points_f64(2,2,sampler,state,output,&drawn,&status);
        REQUIRE(status==0 && drawn==1 && isnan(output[1]));
        scifort_qmc_sampler_destroy_f64(&sampler,&status);
        REQUIRE(status==0);
        scifort_qmc_sampler_integers_i32(3,2,sample,ilower,iupper,0,mapped,&status);
        REQUIRE(status==0 && mapped[0]==-2 && mapped[5]==5);
    }
    scifort_qmc_engine_create_f64(1,2,0,3,1,state,&engine,&status);
    REQUIRE(status==0 && engine!=NULL);
    scifort_qmc_engine_random_f64(4,2,engine,state,2,sequence,&status);
    REQUIRE(status==0 && sequence[0]==0. && sequence[1]==.5 && sequence[6]==.25);
    {
        int64_t count=-1, values[3];
        const int64_t lo[1]={INT64_MIN}, hi[1]={INT64_MIN+INT64_C(8)};
        const double unit[3]={0.,.5,1.};
        scifort_qmc_engine_count_i64(engine,&count,&status);
        REQUIRE(status==0 && count==4);
        scifort_qmc_sampler_integers_i64(3,1,unit,lo,hi,0,values,&status);
        REQUIRE(status==0 && values[0]==INT64_MIN && values[1]==INT64_MIN+4 && values[2]==INT64_MIN+7);
    }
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
