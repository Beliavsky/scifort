/* SPDX-License-Identifier: MIT */
#include "scifort_generated_ode.h"
#include "scifort_generated_complex_ode.h"
#include <math.h>
#include <stddef.h>
struct context {int complex_state,calls,fail;};
static int rhs(double t,int n,const double *y,int m,double *out,void *context){
 struct context *c=(struct context *)context;int i;(void)t;
 if(n!=m)return 1;
 for(i=0;i<n*(c->complex_state?2:1);i++)out[i]=-y[i];
 return 0;
}
static int jac(double t,int n,const double *y,int r,int c,double *out,void *context){
 (void)t;(void)n;(void)y;(void)r;(void)c;(void)out;(void)context;return 1;
}
static int columns(double t,int r,int c,const double *y,int mr,int mc,double *out,void *context){
 (void)t;(void)r;(void)c;(void)y;(void)mr;(void)mc;(void)out;(void)context;return 1;
}
static int events(double t,int n,const double *y,int m,double *out,void *context){
 (void)t;(void)n;(void)y;(void)m;(void)out;(void)context;return 1;
}
static int sparse_jac(double t,int n,const double *y,void **owner,void *context){
 struct context *c=(struct context *)context;int pointers[2]={1,2},indices[1]={1},status;
 double data[2]={-1,0};(void)t;(void)y;c->calls++;
 if(n!=1 || *owner)return 19;
 if(c->fail==2)return 0;
 if(c->complex_state)scifort_complex_ode_csc_make_f64(2,1,1,1,1,pointers,indices,data,owner,&status);
 else scifort_ode_csc_make_f64(2,1,1,1,1,pointers,indices,data,owner,&status);
 if(status)return status;
 return c->fail ? 17 : 0;
}
static void solve_ode(struct context *context,int method,void **owner,int *status){
 double span[2]={0,1},initial[2]={1,1},relative=1e-8,absolute=1e-11,dummy=0;int zero=0;
 scifort_ode_solve_sparse_f64(
  2,1,2,1,1,0,0,
  0,0,0,0,0,0,rhs,
  context,jac,NULL,columns,NULL,events,NULL,
  sparse_jac,context,span,initial,span,&relative,&absolute,
  &zero,&dummy,&zero,&dummy,&zero,&zero,&zero,
  &dummy,&dummy,method,1,1,0,0,
  4,0,0,0,0,0,0,
  100000,0,0,12,5,0,0,
  0,1,0,0.,.1,0.,owner,
  status);
}
static int test_ode(int method){
 struct context c={0,0,0};void *owner=NULL,*old,*record=NULL;
 int status,n,m,e,k,l,native_status,success,dense,nfev,njev,nlu,nsteps,naccepted,nrejected;
 int rows,cols,pc,ic,dc,valid,pointers[2]={1,2},indices[1]={1},copied_p[2],copied_i[1];
 double data[2]={-1,0},copied_data[2],times[2],states[4],dummy=0;int zero=0;
 int family,d,imxer,lenrw,leniw;
 scifort_ode_csc_make_f64(2,1,1,1,1,pointers,indices,data,&record,&status);
 if(status || !record)return 20;
 scifort_ode_csc_info_f64(record,&rows,&cols,&pc,&ic,&dc,&valid,&status);
 if(status || rows!=1 || cols!=1 || pc!=2 || ic!=1 || dc!=1 || valid!=1)return 21;
 scifort_ode_csc_arrays_f64(2,1,1,record,copied_p,copied_i,copied_data,&status);
 if(status || copied_p[1]!=2 || copied_i[0]!=1 || copied_data[0]!=-1)return 22;
 if(0 && copied_data[1]!=0)return 23;
 scifort_ode_csc_release_f64(&record,&status);if(status || record)return 24;
 scifort_ode_csc_release_f64(&record,&status);if(status || record)return 25;
 scifort_ode_csc_info_f64(NULL,&rows,&cols,&pc,&ic,&dc,&valid,&status);if(status!=5)return 26;
 solve_ode(&c,method,&owner,&status);if(status || !owner || c.calls<1)return 27;
 scifort_ode_info_f64(owner,&family,&n,&m,&e,&k,&d,&l,&native_status,&success,&dense,
  &nfev,&njev,&nlu,&nsteps,&naccepted,&nrejected,&imxer,&lenrw,&leniw,&status);
 if(status || !success || native_status || n!=1 || m!=2 || e || k || !dense)return 28;
 if(njev!=c.calls || nlu<1 || nfev<1 || nsteps<1 || naccepted<1)return 29;
 scifort_ode_arrays_f64(m,n,e,k,owner,times,states,&dummy,&dummy,&zero,&zero,&status);
 if(status || times[0]!=0 || times[1]!=1)return 30;
 if(fabs(states[0?2:1]-exp(-1.))>2e-7)return 31;
 if(0 && fabs(states[3]-exp(-1.))>2e-7)return 32;
 old=owner;c.fail=1;c.calls=0;
 solve_ode(&c,method,&owner,&status);if(status!=8 || owner!=old || c.calls!=1)return 33;
 c.fail=2;c.calls=0;
 solve_ode(&c,method,&owner,&status);if(status!=8 || owner!=old || c.calls!=1)return 34;
 scifort_ode_destroy_f64(&owner,&status);if(status || owner)return 35;
 return 0;
}
static void solve_complex_ode(struct context *context,int method,void **owner,int *status){
 double span[2]={0,1},initial[2]={1,1},relative=1e-8,absolute=1e-11,dummy=0;int zero=0;
 scifort_complex_ode_solve_sparse_f64(
  2,1,2,1,1,0,0,
  0,0,0,0,0,rhs,context,
  jac,NULL,columns,NULL,events,NULL,sparse_jac,
  context,span,initial,span,&relative,&absolute,&zero,
  &dummy,&zero,&dummy,&zero,&zero,&zero,&dummy,
  method,1,1,0,0,4,0,
  0,100000,0.,.1,owner,status);
}
static int test_complex_ode(int method){
 struct context c={1,0,0};void *owner=NULL,*old,*record=NULL;
 int status,n,m,e,k,l,native_status,success,dense,nfev,njev,nlu,nsteps,naccepted,nrejected;
 int rows,cols,pc,ic,dc,valid,pointers[2]={1,2},indices[1]={1},copied_p[2],copied_i[1];
 double data[2]={-1,0},copied_data[2],times[2],states[4],dummy=0;int zero=0;

 scifort_complex_ode_csc_make_f64(2,1,1,1,1,pointers,indices,data,&record,&status);
 if(status || !record)return 20;
 scifort_complex_ode_csc_info_f64(record,&rows,&cols,&pc,&ic,&dc,&valid,&status);
 if(status || rows!=1 || cols!=1 || pc!=2 || ic!=1 || dc!=1 || valid!=1)return 21;
 scifort_complex_ode_csc_arrays_f64(2,1,1,record,copied_p,copied_i,copied_data,&status);
 if(status || copied_p[1]!=2 || copied_i[0]!=1 || copied_data[0]!=-1)return 22;
 if(1 && copied_data[1]!=0)return 23;
 scifort_complex_ode_csc_release_f64(&record,&status);if(status || record)return 24;
 scifort_complex_ode_csc_release_f64(&record,&status);if(status || record)return 25;
 scifort_complex_ode_csc_info_f64(NULL,&rows,&cols,&pc,&ic,&dc,&valid,&status);if(status!=5)return 26;
 solve_complex_ode(&c,method,&owner,&status);if(status || !owner || c.calls<1)return 27;
 scifort_complex_ode_info_f64(owner,&n,&m,&e,&k,&l,&native_status,&success,&dense,
  &nfev,&njev,&nlu,&nsteps,&naccepted,&nrejected,&status);
 if(status || !success || native_status || n!=1 || m!=2 || e || k || !dense)return 28;
 if(njev!=c.calls || nlu<1 || nfev<1 || nsteps<1 || naccepted<1)return 29;
 scifort_complex_ode_arrays_f64(m,n,e,k,owner,times,states,&dummy,&dummy,&zero,&zero,&status);
 if(status || times[0]!=0 || times[1]!=1)return 30;
 if(fabs(states[1?2:1]-exp(-1.))>2e-7)return 31;
 if(1 && fabs(states[3]-exp(-1.))>2e-7)return 32;
 old=owner;c.fail=1;c.calls=0;
 solve_complex_ode(&c,method,&owner,&status);if(status!=8 || owner!=old || c.calls!=1)return 33;
 c.fail=2;c.calls=0;
 solve_complex_ode(&c,method,&owner,&status);if(status!=8 || owner!=old || c.calls!=1)return 34;
 scifort_complex_ode_destroy_f64(&owner,&status);if(status || owner)return 35;
 return 0;
}
int main(void){
 int status=test_ode(3);if(status)return status;
 status=test_ode(4);if(status)return status;
 return test_complex_ode(3);
}
