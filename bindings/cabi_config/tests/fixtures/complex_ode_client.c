/* SPDX-License-Identifier: MIT */
#include "scifort_generated_complex_ode.h"
#include <math.h>
#include <stddef.h>
struct context {int calls,fail;};
static int rhs(double t,int n,const double *y,int m,double *out,void *context){
 struct context *c=(struct context *)context;int i;(void)t;c->calls++;
 if(n!=m)return 1;
 if(m)out[0]=12345;
 if(c->fail)return 17;
 for(i=0;i<n;i++){out[2*i]=-y[2*i+1];out[2*i+1]=y[2*i];}
 return 0;
}
static int jac(double t,int n,const double *y,int nr,int nc,double *out,void *context){
 (void)t;(void)n;(void)y;(void)nr;(void)nc;(void)out;(void)context;return 1;
}
static int columns(double t,int nr,int nc,const double *y,int mr,int mc,double *out,void *context){
 (void)t;(void)nr;(void)nc;(void)y;(void)mr;(void)mc;(void)out;(void)context;return 1;
}
static int event(double t,int n,const double *y,int m,double *out,void *context){
 (void)t;(void)context;if(n<1 || m!=1)return 1;out[0]=y[0];return 0;
}
static void solve(struct context *context,void **handle,int *status){
 double span[2]={0,2},initial[2]={1,0},output_times[2]={0,2};
 double relative=1e-9,absolute=1e-12,dummy=0;int zero=0;
 scifort_complex_ode_solve_f64(
  2,
  1,
  2,
  1,
  1,
  1,
  0,
  0,
  0,
  0,
  0,
  0,
  rhs,
  context,
  jac,
  NULL,
  columns,
  NULL,
  event,
  context,
  span,
  initial,
  output_times,
  &relative,
  &absolute,
  &zero,
  &dummy,
  &zero,
  &dummy,
  &zero,
  &zero,
  &zero,
  &dummy,
  1,
  1,
  1,
  0,
  1,
  0,
  0,
  0,
  100000,
  0.,
  .2,
  handle,
  status);
}
int main(void){
 struct context c={0,0};void *handle=NULL,*old;
 int status,n,m,e,k,l,native_status,success,dense,nfev,njev,nlu,nsteps,naccepted,nrejected,i;
 int event_indices[1],event_counts[1],codes[256];
 double times[2],states[4],et[1],es[2],group_times[1],group_states[2],q=.3,dense_state[2];
 solve(&c,&handle,&status);if(status || !handle || c.calls<1)return 1;
 scifort_complex_ode_info_f64(handle,&n,&m,&e,&k,&l,&native_status,&success,&dense,
  &nfev,&njev,&nlu,&nsteps,&naccepted,&nrejected,&status);
 if(status || native_status || !success || !dense || n!=1 || m!=2 || e!=1 || k!=1)return 2;
 if(nfev<1 || nsteps<1 || naccepted<1 || l<1 || l>256)return 3;
 scifort_complex_ode_arrays_f64(m,n,e,k,handle,times,states,et,es,event_indices,event_counts,&status);
 if(status || times[0]!=0 || times[1]!=2 || event_indices[0]!=1 || event_counts[0]!=1)return 4;
 if(fabs(states[2]-cos(2.))>2e-7 || fabs(states[3]-sin(2.))>2e-7)return 5;
 if(fabs(et[0]-acos(-1.)/2)>2e-7 || fabs(es[0])>2e-7 || fabs(es[1]-1)>2e-7)return 6;
 scifort_complex_ode_message_f64(l,handle,codes,&status);if(status)return 7;
 for(i=0;i<l;i++)if(codes[i]<0 || codes[i]>127)return 8;
 scifort_complex_ode_dense_f64(1,n,handle,&q,dense_state,&status);
 if(status || fabs(dense_state[0]-cos(q))>2e-7 || fabs(dense_state[1]-sin(q))>2e-7)return 9;
 scifort_complex_ode_event_f64(e,n,handle,1,group_times,group_states,&status);
 if(status || group_times[0]!=et[0] || group_states[0]!=es[0] || group_states[1]!=es[1])return 10;
 old=handle;c.fail=1;c.calls=0;
 solve(&c,&handle,&status);if(status!=8 || handle!=old || c.calls!=1)return 11;
 scifort_complex_ode_destroy_f64(&handle,&status);if(status || handle)return 12;
 scifort_complex_ode_destroy_f64(&handle,&status);if(status || handle)return 13;
 scifort_complex_ode_info_f64(NULL,&n,&m,&e,&k,&l,&native_status,&success,&dense,
  &nfev,&njev,&nlu,&nsteps,&naccepted,&nrejected,&status);
 return status==5 ? 0 : 14;
}
