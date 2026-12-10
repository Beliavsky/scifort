/* SPDX-License-Identifier: MIT */
#include "scifort_generated_resampling_helpers.h"
#include "scifort_generated.h"
#include "scifort_rng.h"
#include <math.h>
#include <string.h>

int main(void) {
    int status,code;int64_t state[6],before[6],reference[6];
    double x[4]={1,2,3,4},samples[4],expected[4],value;
    const double results[4]={2.5,2.5,1.2909944487358056,1.6666666666666667};
    scifort_rng_seed_i64(91,state,&status);if(status) return 1;
    memcpy(before,state,sizeof state);memcpy(reference,state,sizeof state);
    scifort_rng_uniform_f64(4,reference,expected,&status);if(status) return 2;
    scifort_resampling_generate_f64(4,state,2,0.,1.,samples,&status);
    if(status || memcmp(state,reference,sizeof state) || memcmp(samples,expected,sizeof samples)) return 3;
    for(code=0;code<4;code++) {
        scifort_resampling_statistic_f64(4,x,code,&value,&status);
        if(status || fabs(value-results[code])>1e-14) return 4;
    }
    scifort_resampling_pvalue_one_f64(4,x,2.5,0,&value,&status);
    if(status || value!=1.) return 5;
    for(code=0;code<3;code++) {
        scifort_resampling_pvalue_two_f64(4,4,x,x,code,0,&value,&status);
        if(status || (code!=2 && value!=1.)) return 6;
    }
    scifort_resampling_pvalue_two_f64(4,3,x,x,2,0,&value,&status);
    if(status!=1 || !isnan(value)) return 7;
    scifort_resampling_statistic_f64(4,x,4,&value,&status);
    if(status!=1 || !isnan(value)) return 8;
    scifort_resampling_pvalue_one_f64(4,x,2.5,3,&value,&status);
    if(status!=1 || !isnan(value)) return 9;
    memcpy(before,state,sizeof state);
    scifort_resampling_generate_f64(0,state,2,0.,1.,samples,&status);
    if(status || memcmp(state,before,sizeof state)) return 10;
    scifort_resampling_generate_f64(4,state,2,0.,0.,samples,&status);
    if(status!=1 || memcmp(state,before,sizeof state)) return 11;
    samples[0]=-99;
    scifort_resampling_generate_f64(-1,state,2,0.,1.,samples,&status);
    if(status!=1 || memcmp(state,before,sizeof state) || samples[0]!=-99) return 12;
    memset(state,0,sizeof state);samples[0]=-99;
    scifort_resampling_generate_f64(4,state,2,0.,1.,samples,&status);
    if(status!=4 || samples[0]!=-99) return 13;
    return 0;
}
