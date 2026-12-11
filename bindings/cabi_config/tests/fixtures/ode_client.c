/* SPDX-License-Identifier: MIT */
#include "scifort_generated_ode.h"
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
struct context {int calls,fail;};
static int rhs(double t,int n,const double *y,int m,double *out,void *context){
 struct context *c=(struct context *)context;int i;(void)t;c->calls++;
 if(m!=n)return 1;
 if(m)out[0]=12345;
 if(c->fail)return 17;
 for(i=0;i<n;i++)out[i]=-y[i];
 return 0;
}
static int jac(double t,int n,const double *y,int nr,int nc,double *out,void *context){
 (void)t;(void)n;(void)y;(void)nr;(void)nc;(void)out;(void)context;return 1;
}
static int columns(double t,int nr,int nc,const double *y,int mr,int mc,double *out,void *context){
 (void)t;(void)nr;(void)nc;(void)y;(void)mr;(void)mc;(void)out;(void)context;return 1;
}
static int event(double t,int n,const double *y,int m,double *out,void *context){
 (void)t;(void)context;if(n!=1 || m!=1)return 1;out[0]=y[0]-.8;return 0;
}
int main(void){
 double span[2]={0,1},initial[1]={1},times[3]={0,.5,1};
 double relative=1e-8,absolute=1e-11,dummy=0,query=.25,dense_y;
 struct context ctx={0,0};void *handle=NULL,*old;
 int status,zero=0,family,n,m,e,k,d,message_size,native_status,success,dense;
 int nfev,njev,nlu,nsteps,naccepted,nrejected,imxer,lenrw,leniw;
 double *states,*events,*event_states,*copied_times,*real_info;int *indices,*counts,*codes,*integer_info;
scifort_ode_solve_f64(2, 1, 3, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, rhs, &ctx, jac, NULL, columns,
NULL, event, &ctx, span, initial, times, &relative, &absolute, &zero, &dummy, &zero, &dummy,
&zero, &zero, &zero, &dummy, &dummy, 1, 1, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 100000, 0, 0, 12, 5,
0, 0, 0, 1, 0, 0, HUGE_VAL, 0, &handle, &status);
scifort_ode_info_f64(handle, &family, &n, &m, &e, &k, &d, &message_size, &native_status,
&success, &dense, &nfev, &njev, &nlu, &nsteps, &naccepted, &nrejected, &imxer, &lenrw, &leniw,
&status);
 if(status || !handle || !success || native_status || n!=1 || m!=3 || e!=1 || k!=1 || !dense)return 1;
 if(ctx.calls==0 || nfev<=0 || message_size<=0)return 2;
 states=(double *)malloc(sizeof(double)*(size_t)m);
 copied_times=(double *)malloc(sizeof(double)*(size_t)m);
 events=(double *)malloc(sizeof(double)*(size_t)e);
 event_states=(double *)malloc(sizeof(double)*(size_t)e);
 indices=(int *)malloc(sizeof(int)*(size_t)e);counts=(int *)malloc(sizeof(int)*(size_t)k);
 codes=(int *)malloc(sizeof(int)*(size_t)message_size);
 real_info=(double *)malloc(sizeof(double)*(size_t)(4*(d+1)));
 integer_info=(int *)malloc(sizeof(int)*(size_t)(5*(d+1)));
 if(!states || !copied_times || !events || !event_states || !indices || !counts || !codes ||
    !real_info || !integer_info)return 3;
 scifort_ode_arrays_f64(m,n,e,k,handle,copied_times,states,events,event_states,indices,counts,&status);
 if(status || fabs(states[2]-exp(-1.))>2e-8 || indices[0]!=1 || counts[0]!=1)return 4;
 scifort_ode_message_f64(message_size,handle,codes,&status);
 if(status || codes[0]!='T')return 5;
 scifort_ode_diagnostics_f64(4,d,5,handle,real_info,integer_info,&status);if(status)return 6;
 scifort_ode_dense_f64(1,n,handle,&query,&dense_y,&status);
 if(status || fabs(dense_y-exp(-query))>2e-8)return 7;
 scifort_ode_event_f64(e,n,handle,1,events,event_states,&status);
 if(status || fabs(events[0]+log(.8))>3e-8 || fabs(event_states[0]-.8)>1e-10)return 8;
 old=handle;ctx.fail=1;
scifort_ode_solve_f64(2, 1, 3, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, rhs, &ctx, jac, NULL, columns,
NULL, event, &ctx, span, initial, times, &relative, &absolute, &zero, &dummy, &zero, &dummy,
&zero, &zero, &zero, &dummy, &dummy, 1, 1, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 100000, 0, 0, 12, 5,
0, 0, 0, 1, 0, 0, HUGE_VAL, 0, &handle, &status);
 if(status!=8 || handle!=old)return 9;
 scifort_ode_destroy_f64(&handle,&status);if(status || handle)return 10;
 scifort_ode_destroy_f64(&handle,&status);if(status || handle)return 11;
 scifort_ode_info_f64(handle, &family, &n, &m, &e, &k, &d, &message_size, &native_status,
&success, &dense, &nfev, &njev, &nlu, &nsteps, &naccepted, &nrejected, &imxer, &lenrw, &leniw,
&status);
 if(status!=5)return 12;
 free(states);free(copied_times);free(events);free(event_states);free(indices);free(counts);free(codes);
 free(real_info);free(integer_info);
 return 0;
}
