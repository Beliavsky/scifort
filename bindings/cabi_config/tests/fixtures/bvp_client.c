/* SPDX-License-Identifier: MIT */
#include "scifort_generated_bvp.h"
#include "scifort_generated_complex_bvp.h"
#include <math.h>
#include <stddef.h>
struct context {int complex_state,calls,fail;};
static int bvp_fun(int xn1,const double *x,int yn1,int yn2,const double *y,int pn1,const double *p,int fn1,int fn2,double *f,void *context){
(void)xn1; (void)x; (void)yn1; (void)yn2; (void)y; (void)pn1; (void)p; (void)fn1; (void)fn2; (void)f;
struct context *c=(struct context *)context;int j;c->calls++;
for(j=0;j<fn1*fn2*(c->complex_state?2:1);j++)f[j]=0;
if(c->fail){if(fn1>0 && fn2>0)f[0]=12345;return 17;}
return 0;
}
static int bvp_bc(int yan1,const double *ya,int ybn1,const double *yb,int pn1,const double *p,int residualn1,double *residual,void *context){
(void)yan1; (void)ya; (void)ybn1; (void)yb; (void)pn1; (void)p; (void)residualn1; (void)residual;
struct context *c=(struct context *)context;
if(residualn1!=1 || yan1!=1 || ybn1!=1 || pn1!=0)return 17;
residual[0]=ya[0]-1;
if(c->complex_state)residual[1]=ya[1];
return 0;
}
static int bvp_fun_jac(int xn1,const double *x,int yn1,int yn2,const double *y,int pn1,const double *p,int df_dyn1,int df_dyn2,int df_dyn3,double *df_dy,int df_dpn1,int df_dpn2,int df_dpn3,double *df_dp,void *context){
(void)xn1; (void)x; (void)yn1; (void)yn2; (void)y; (void)pn1; (void)p; (void)df_dyn1; (void)df_dyn2; (void)df_dyn3; (void)df_dy; (void)df_dpn1; (void)df_dpn2; (void)df_dpn3; (void)df_dp;
(void)context;return 17;
}
static int bvp_bc_jac(int yan1,const double *ya,int ybn1,const double *yb,int pn1,const double *p,int dyan1,int dyan2,double *dya,int dybn1,int dybn2,double *dyb,int dp_bcn1,int dp_bcn2,double *dp_bc,void *context){
(void)yan1; (void)ya; (void)ybn1; (void)yb; (void)pn1; (void)p; (void)dyan1; (void)dyan2; (void)dya; (void)dybn1; (void)dybn2; (void)dyb; (void)dp_bcn1; (void)dp_bcn2; (void)dp_bc;
(void)context;return 17;
}
static int complex_bvp_fun(int xn1,const double *x,int yn1,int yn2,const double *y,int pn1,const double *p,int fn1,int fn2,double *f,void *context){
(void)xn1; (void)x; (void)yn1; (void)yn2; (void)y; (void)pn1; (void)p; (void)fn1; (void)fn2; (void)f;
struct context *c=(struct context *)context;int j;c->calls++;
for(j=0;j<fn1*fn2*(c->complex_state?2:1);j++)f[j]=0;
if(c->fail){if(fn1>0 && fn2>0)f[0]=12345;return 17;}
return 0;
}
static int complex_bvp_bc(int yan1,const double *ya,int ybn1,const double *yb,int pn1,const double *p,int residualn1,double *residual,void *context){
(void)yan1; (void)ya; (void)ybn1; (void)yb; (void)pn1; (void)p; (void)residualn1; (void)residual;
struct context *c=(struct context *)context;
if(residualn1!=1 || yan1!=1 || ybn1!=1 || pn1!=0)return 17;
residual[0]=ya[0]-1;
if(c->complex_state)residual[1]=ya[1];
return 0;
}
static int complex_bvp_fun_jac(int xn1,const double *x,int yn1,int yn2,const double *y,int pn1,const double *p,int df_dyn1,int df_dyn2,int df_dyn3,double *df_dy,int df_dpn1,int df_dpn2,int df_dpn3,double *df_dp,void *context){
(void)xn1; (void)x; (void)yn1; (void)yn2; (void)y; (void)pn1; (void)p; (void)df_dyn1; (void)df_dyn2; (void)df_dyn3; (void)df_dy; (void)df_dpn1; (void)df_dpn2; (void)df_dpn3; (void)df_dp;
(void)context;return 17;
}
static int complex_bvp_bc_jac(int yan1,const double *ya,int ybn1,const double *yb,int pn1,const double *p,int dyan1,int dyan2,double *dya,int dybn1,int dybn2,double *dyb,int dp_bcn1,int dp_bcn2,double *dp_bc,void *context){
(void)yan1; (void)ya; (void)ybn1; (void)yb; (void)pn1; (void)p; (void)dyan1; (void)dyan2; (void)dya; (void)dybn1; (void)dybn2; (void)dyb; (void)dp_bcn1; (void)dp_bcn2; (void)dp_bc;
(void)context;return 17;
}
static int test_bvp(void){
struct context c={0,0,0};
void *owner=NULL,*old;int status,n,m,k,d,r,b,l,native_status,success,dense,niter,nfev,njev,j;
double mesh[2]={0,1},initial[4]={0,0,0,0},dummy=0,tolerance,query=.3,values[2],
 x[2],y[4],yp[4],p[1],rms[1],boundary[2];int codes[256];
scifort_bvp_solve_f64(2,
  1,
  2,
  0,
  0,
  0,
  bvp_fun,
  &c,
  bvp_bc,
  &c,
  bvp_fun_jac,
  NULL,
  bvp_bc_jac,
  NULL,
  mesh,
  initial,
  &dummy,
  &dummy,
  0,
  0,
  0,
  0,
  0,
  1e-7,
  1e-7,
  1000,
  &owner,
  &status);
if(status || !owner || c.calls<1)return 1;
scifort_bvp_info_f64(owner,&n,&m,&k,&d,&r,&b,&l,&native_status,&success,&dense,
 &niter,&nfev,&njev,&tolerance,&status);
if(status || native_status || !success || !dense || n!=1 || m!=2 || k || d!=2 || r!=1 || b!=1)return 2;
if(l<1 || l>256 || niter<1 || nfev<1 || njev<1 || tolerance!=1e-7)return 3;
scifort_bvp_arrays_f64(m,n,d,k,r,b,owner,x,y,yp,p,rms,boundary,&status);
if(status || x[0]!=0 || x[1]!=1 || fabs(y[0]-1)>1e-13 || fabs(boundary[0])>1e-13)return 4;
if(fabs(y[c.complex_state?2:1]-1)>1e-13)return 5;
scifort_bvp_message_f64(l,owner,codes,&status);if(status)return 6;
for(j=0;j<l;j++)if(codes[j]<0 || codes[j]>127)return 7;
scifort_bvp_dense_f64(1,n,owner,&query,values,0,1,&status);
if(status || fabs(values[0]-1)>1e-13 || (c.complex_state && fabs(values[1])>1e-13))return 8;
scifort_bvp_dense_f64(1,n,owner,&query,values,4,1,&status);
if(status || values[0]!=0 || (c.complex_state && values[1]!=0))return 9;
old=owner;c.fail=1;c.calls=0;
scifort_bvp_solve_f64(2,
  1,
  2,
  0,
  0,
  0,
  bvp_fun,
  &c,
  bvp_bc,
  &c,
  bvp_fun_jac,
  NULL,
  bvp_bc_jac,
  NULL,
  mesh,
  initial,
  &dummy,
  &dummy,
  0,
  0,
  0,
  0,
  0,
  1e-7,
  1e-7,
  1000,
  &owner,
  &status);
if(status!=8 || owner!=old || c.calls!=1)return 10;
scifort_bvp_destroy_f64(&owner,&status);if(status || owner)return 11;
scifort_bvp_destroy_f64(&owner,&status);if(status || owner)return 12;
scifort_bvp_info_f64(NULL,&n,&m,&k,&d,&r,&b,&l,&native_status,&success,&dense,
 &niter,&nfev,&njev,&tolerance,&status);
return status==5 && n==0 && m==0?0:13;
}
static int test_complex_bvp(void){
struct context c={1,0,0};
void *owner=NULL,*old;int status,n,m,k,d,r,b,l,native_status,success,dense,niter,nfev,njev,j;
double mesh[2]={0,1},initial[4]={0,0,0,0},dummy=0,tolerance,query=.3,values[2],
 x[2],y[4],yp[4],p[1],rms[1],boundary[2];int codes[256];
scifort_complex_bvp_solve_f64(2,
  1,
  2,
  0,
  0,
  0,
  complex_bvp_fun,
  &c,
  complex_bvp_bc,
  &c,
  complex_bvp_fun_jac,
  NULL,
  complex_bvp_bc_jac,
  NULL,
  mesh,
  initial,
  &dummy,
  &dummy,
  0,
  0,
  0,
  0,
  0,
  1e-7,
  1e-7,
  1000,
  &owner,
  &status);
if(status || !owner || c.calls<1)return 1;
scifort_complex_bvp_info_f64(owner,&n,&m,&k,&d,&r,&b,&l,&native_status,&success,&dense,
 &niter,&nfev,&njev,&tolerance,&status);
if(status || native_status || !success || !dense || n!=1 || m!=2 || k || d!=2 || r!=1 || b!=1)return 2;
if(l<1 || l>256 || niter<1 || nfev<1 || njev<1 || tolerance!=1e-7)return 3;
scifort_complex_bvp_arrays_f64(m,n,d,k,r,b,owner,x,y,yp,p,rms,boundary,&status);
if(status || x[0]!=0 || x[1]!=1 || fabs(y[0]-1)>1e-13 || fabs(boundary[0])>1e-13)return 4;
if(fabs(y[c.complex_state?2:1]-1)>1e-13)return 5;
scifort_complex_bvp_message_f64(l,owner,codes,&status);if(status)return 6;
for(j=0;j<l;j++)if(codes[j]<0 || codes[j]>127)return 7;
scifort_complex_bvp_dense_f64(1,n,owner,&query,values,0,1,&status);
if(status || fabs(values[0]-1)>1e-13 || (c.complex_state && fabs(values[1])>1e-13))return 8;
scifort_complex_bvp_dense_f64(1,n,owner,&query,values,4,1,&status);
if(status || values[0]!=0 || (c.complex_state && values[1]!=0))return 9;
old=owner;c.fail=1;c.calls=0;
scifort_complex_bvp_solve_f64(2,
  1,
  2,
  0,
  0,
  0,
  complex_bvp_fun,
  &c,
  complex_bvp_bc,
  &c,
  complex_bvp_fun_jac,
  NULL,
  complex_bvp_bc_jac,
  NULL,
  mesh,
  initial,
  &dummy,
  &dummy,
  0,
  0,
  0,
  0,
  0,
  1e-7,
  1e-7,
  1000,
  &owner,
  &status);
if(status!=8 || owner!=old || c.calls!=1)return 10;
scifort_complex_bvp_destroy_f64(&owner,&status);if(status || owner)return 11;
scifort_complex_bvp_destroy_f64(&owner,&status);if(status || owner)return 12;
scifort_complex_bvp_info_f64(NULL,&n,&m,&k,&d,&r,&b,&l,&native_status,&success,&dense,
 &niter,&nfev,&njev,&tolerance,&status);
return status==5 && n==0 && m==0?0:13;
}
int main(void){int status=test_bvp();return status?status:test_complex_bvp();}
