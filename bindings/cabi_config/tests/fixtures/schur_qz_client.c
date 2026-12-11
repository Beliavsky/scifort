/* SPDX-License-Identifier: MIT */
#include "scifort_generated_schur_real.h"
#include "scifort_generated_schur_real_complex.h"
#include "scifort_generated_schur_complex.h"
#include "scifort_generated_qz_rr.h"
#include "scifort_generated_qz_rc.h"
#include "scifort_generated_qz_cr.h"
#include "scifort_generated_qz_cc.h"
#include "scifort_generated_ordqz_rr.h"
#include "scifort_generated_ordqz_rc.h"
#include "scifort_generated_ordqz_cr.h"
#include "scifort_generated_ordqz_cc.h"
#include "scifort_generated_qz_real.h"
#include "scifort_generated_ordqz_real.h"
#include "scifort_generated_schur_factors_real.h"
#include "scifort_generated_schur_factors_complex.h"
#include <stddef.h>
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
struct number { double r,i; };
static struct number readz(const double *v,int w,int i) {
 struct number z={v[w*i],w==2?v[w*i+1]:0.};return z;
}
static struct number mul(struct number a,struct number b) {
 struct number z={a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};return z;
}
static int verify(const double *expected,int we,const double *a,int wa,
                  const double *q,int wq,const double *z,int wz) {
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){
  struct number total={0.,0.};
  for(int k=0;k<3;k++)for(int l=0;l<3;l++){
   struct number right=readz(z,wz,j+3*l);right.i=-right.i;
   struct number term=mul(mul(readz(q,wq,i+3*k),readz(a,wa,k+3*l)),right);
   total.r+=term.r;total.i+=term.i;
  }
  struct number target=readz(expected,we,i+3*j);
  if(fabs(total.r-target.r)>3e-8 || fabs(total.i-target.i)>3e-8)return 0;
 }return 1;
}
int main(void){
{ /* schur_real.rsf2csf */
 double v_tr[9];
 for(int i=0;i<9;i++)v_tr[i]=0;
 for(int i=0;i<3;i++)v_tr[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_zr[9];
 for(int i=0;i<9;i++)v_zr[i]=0;
 for(int i=0;i<3;i++)v_zr[1*(i+3*i)]=1.;
 double v_tc[18];
 for(int i=0;i<18;i++)v_tc[i]=0;
 double v_zc[18];
 for(int i=0;i<18;i++)v_zc[i]=0;
 int v_status=0;
 scifort_schur_real_rsf2csf_f64(
  3,
  v_tr,
  v_zr,
  v_tc,
  v_zc,
  &v_status);
 CHECK(v_status==0);
 CHECK(verify(v_tr,1,v_tc,2,v_zc,2,v_zc,2));
}
{ /* schur_real.schur */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_t[9];
 for(int i=0;i<9;i++)v_t[i]=0;
 double v_z[9];
 for(int i=0;i<9;i++)v_z[i]=0;
 int v_status=0;
 int v_sort=0;
 int v_sdim=0;
 scifort_schur_real_schur_f64(
  3,
  v_a,
  v_t,
  v_z,
  &v_status,
  v_sort,
  &v_sdim,
  NULL,
  NULL);
 CHECK(v_status==0);
 CHECK(verify(v_a,1,v_t,1,v_z,1,v_z,1));
 CHECK(v_sdim==0);
}
{ /* schur_real_complex.schur */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_t[18];
 for(int i=0;i<18;i++)v_t[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 int v_sort=0;
 int v_sdim=0;
 scifort_schur_real_complex_schur_f64(
  3,
  v_a,
  v_t,
  v_z,
  &v_status,
  v_sort,
  &v_sdim,
  NULL,
  NULL);
 CHECK(v_status==0);
 CHECK(verify(v_a,1,v_t,2,v_z,2,v_z,2));
 CHECK(v_sdim==0);
}
{ /* schur_complex.schur */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_t[18];
 for(int i=0;i<18;i++)v_t[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 int v_sort=0;
 int v_sdim=0;
 scifort_schur_complex_schur_f64(
  3,
  v_a,
  v_t,
  v_z,
  &v_status,
  v_sort,
  &v_sdim,
  NULL,
  NULL);
 CHECK(v_status==0);
 CHECK(verify(v_a,2,v_t,2,v_z,2,v_z,2));
 CHECK(v_sdim==0);
}
{ /* qz_rr.qz */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_aa[18];
 for(int i=0;i<18;i++)v_aa[i]=0;
 double v_bb[18];
 for(int i=0;i<18;i++)v_bb[i]=0;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_qz_rr_qz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,1,v_aa,2,v_q,2,v_z,2));
 CHECK(verify(v_b,1,v_bb,2,v_q,2,v_z,2));
}
{ /* qz_rc.qz */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1.;
 double v_aa[18];
 for(int i=0;i<18;i++)v_aa[i]=0;
 double v_bb[18];
 for(int i=0;i<18;i++)v_bb[i]=0;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_qz_rc_qz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,1,v_aa,2,v_q,2,v_z,2));
 CHECK(verify(v_b,2,v_bb,2,v_q,2,v_z,2));
}
{ /* qz_cr.qz */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_aa[18];
 for(int i=0;i<18;i++)v_aa[i]=0;
 double v_bb[18];
 for(int i=0;i<18;i++)v_bb[i]=0;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_qz_cr_qz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,2,v_aa,2,v_q,2,v_z,2));
 CHECK(verify(v_b,1,v_bb,2,v_q,2,v_z,2));
}
{ /* qz_cc.qz */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1.;
 double v_aa[18];
 for(int i=0;i<18;i++)v_aa[i]=0;
 double v_bb[18];
 for(int i=0;i<18;i++)v_bb[i]=0;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_qz_cc_qz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,2,v_aa,2,v_q,2,v_z,2));
 CHECK(verify(v_b,2,v_bb,2,v_q,2,v_z,2));
}
{ /* ordqz_rr.ordqz */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_aa[18];
 for(int i=0;i<18;i++)v_aa[i]=0;
 double v_bb[18];
 for(int i=0;i<18;i++)v_bb[i]=0;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_sort=1;
 int v_sdim=0;
 int v_method=0;
 scifort_ordqz_rr_ordqz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_sort,
  &v_sdim,
  NULL,
  NULL,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,1,v_aa,2,v_q,2,v_z,2));
 CHECK(verify(v_b,1,v_bb,2,v_q,2,v_z,2));
 CHECK(v_sdim==2);
}
{ /* ordqz_rc.ordqz */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1.;
 double v_aa[18];
 for(int i=0;i<18;i++)v_aa[i]=0;
 double v_bb[18];
 for(int i=0;i<18;i++)v_bb[i]=0;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_sort=1;
 int v_sdim=0;
 int v_method=0;
 scifort_ordqz_rc_ordqz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_sort,
  &v_sdim,
  NULL,
  NULL,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,1,v_aa,2,v_q,2,v_z,2));
 CHECK(verify(v_b,2,v_bb,2,v_q,2,v_z,2));
 CHECK(v_sdim==2);
}
{ /* ordqz_cr.ordqz */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_aa[18];
 for(int i=0;i<18;i++)v_aa[i]=0;
 double v_bb[18];
 for(int i=0;i<18;i++)v_bb[i]=0;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_sort=1;
 int v_sdim=0;
 int v_method=0;
 scifort_ordqz_cr_ordqz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_sort,
  &v_sdim,
  NULL,
  NULL,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,2,v_aa,2,v_q,2,v_z,2));
 CHECK(verify(v_b,1,v_bb,2,v_q,2,v_z,2));
 CHECK(v_sdim==2);
}
{ /* ordqz_cc.ordqz */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1.;
 double v_aa[18];
 for(int i=0;i<18;i++)v_aa[i]=0;
 double v_bb[18];
 for(int i=0;i<18;i++)v_bb[i]=0;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_sort=1;
 int v_sdim=0;
 int v_method=0;
 scifort_ordqz_cc_ordqz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_sort,
  &v_sdim,
  NULL,
  NULL,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,2,v_aa,2,v_q,2,v_z,2));
 CHECK(verify(v_b,2,v_bb,2,v_q,2,v_z,2));
 CHECK(v_sdim==2);
}
{ /* qz_real.real_qz */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_aa[9];
 for(int i=0;i<9;i++)v_aa[i]=0;
 double v_bb[9];
 for(int i=0;i<9;i++)v_bb[i]=0;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 double v_z[9];
 for(int i=0;i<9;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[3];
 for(int i=0;i<3;i++)v_beta[i]=0;
 int v_method=0;
 scifort_qz_real_real_qz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,1,v_aa,1,v_q,1,v_z,1));
 CHECK(verify(v_b,1,v_bb,1,v_q,1,v_z,1));
}
{ /* qz_real.real_qz_check */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_aa[9];
 for(int i=0;i<9;i++)v_aa[i]=0;
 for(int i=0;i<3;i++)v_aa[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_bb[9];
 for(int i=0;i<9;i++)v_bb[i]=0;
 for(int i=0;i<3;i++)v_bb[1*(i+3*i)]=1.;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_z[9];
 for(int i=0;i<9;i++)v_z[i]=0;
 for(int i=0;i<3;i++)v_z[1*(i+3*i)]=1.;
 int v_status=0;
 scifort_qz_real_real_qz_check_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status);
 CHECK(v_status==0);
}
{ /* qz_real.real_qz_eigenvalues */
 double v_aa[9];
 for(int i=0;i<9;i++)v_aa[i]=0;
 for(int i=0;i<3;i++)v_aa[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_bb[9];
 for(int i=0;i<9;i++)v_bb[i]=0;
 for(int i=0;i<3;i++)v_bb[1*(i+3*i)]=1.;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[3];
 for(int i=0;i<3;i++)v_beta[i]=0;
 int v_status=0;
 scifort_qz_real_real_qz_eigenvalues_f64(
  3,
  v_aa,
  v_bb,
  v_alpha,
  v_beta,
  &v_status);
 CHECK(v_status==0);
 CHECK(v_alpha[0]==-1. && v_alpha[2]==2. && v_alpha[4]==-3.);
 CHECK(v_beta[0]==1. && v_beta[1]==1. && v_beta[2]==1.);
}
{ /* ordqz_real.ordqz */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_aa[9];
 for(int i=0;i<9;i++)v_aa[i]=0;
 double v_bb[9];
 for(int i=0;i<9;i++)v_bb[i]=0;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 double v_z[9];
 for(int i=0;i<9;i++)v_z[i]=0;
 int v_status=0;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 double v_beta[3];
 for(int i=0;i<3;i++)v_beta[i]=0;
 int v_sort=1;
 int v_sdim=0;
 int v_method=0;
 scifort_ordqz_real_ordqz_f64(
  3,
  v_a,
  v_b,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_alpha,
  v_beta,
  v_sort,
  &v_sdim,
  NULL,
  NULL,
  v_method);
 CHECK(v_status==0);
 CHECK(verify(v_a,1,v_aa,1,v_q,1,v_z,1));
 CHECK(verify(v_b,1,v_bb,1,v_q,1,v_z,1));
 CHECK(v_sdim==2);
}
{ /* schur_factors_real.reorder_real */
 double v_a_in[9];
 for(int i=0;i<9;i++)v_a_in[i]=0;
 for(int i=0;i<3;i++)v_a_in[1*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b_in[9];
 for(int i=0;i<9;i++)v_b_in[i]=0;
 for(int i=0;i<3;i++)v_b_in[1*(i+3*i)]=1.;
 double v_q_in[9];
 for(int i=0;i<9;i++)v_q_in[i]=0;
 for(int i=0;i<3;i++)v_q_in[1*(i+3*i)]=1.;
 double v_z_in[9];
 for(int i=0;i<9;i++)v_z_in[i]=0;
 for(int i=0;i<3;i++)v_z_in[1*(i+3*i)]=1.;
 double v_aa[9];
 for(int i=0;i<9;i++)v_aa[i]=0;
 double v_bb[9];
 for(int i=0;i<9;i++)v_bb[i]=0;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 double v_z[9];
 for(int i=0;i<9;i++)v_z[i]=0;
 int v_status=0;
 int v_sort=1;
 int v_sdim=0;
 scifort_schur_factors_real_reorder_real_f64(
  3,
  v_a_in,
  v_b_in,
  v_q_in,
  v_z_in,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_sort,
  &v_sdim,
  NULL,
  NULL);
 CHECK(v_status==0);
 CHECK(verify(v_a_in,1,v_aa,1,v_q,1,v_z,1));
 CHECK(verify(v_b_in,1,v_bb,1,v_q,1,v_z,1));
 CHECK(v_sdim==2);
}
{ /* schur_factors_complex.reorder_complex */
 double v_a_in[18];
 for(int i=0;i<18;i++)v_a_in[i]=0;
 for(int i=0;i<3;i++)v_a_in[2*(i+3*i)]=(i%2==0?-(i+1.):i+1.);
 double v_b_in[18];
 for(int i=0;i<18;i++)v_b_in[i]=0;
 for(int i=0;i<3;i++)v_b_in[2*(i+3*i)]=1.;
 double v_q_in[18];
 for(int i=0;i<18;i++)v_q_in[i]=0;
 for(int i=0;i<3;i++)v_q_in[2*(i+3*i)]=1.;
 double v_z_in[18];
 for(int i=0;i<18;i++)v_z_in[i]=0;
 for(int i=0;i<3;i++)v_z_in[2*(i+3*i)]=1.;
 double v_aa[18];
 for(int i=0;i<18;i++)v_aa[i]=0;
 double v_bb[18];
 for(int i=0;i<18;i++)v_bb[i]=0;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 int v_sort=1;
 int v_sdim=0;
 scifort_schur_factors_complex_reorder_complex_f64(
  3,
  v_a_in,
  v_b_in,
  v_q_in,
  v_z_in,
  v_aa,
  v_bb,
  v_q,
  v_z,
  &v_status,
  v_sort,
  &v_sdim,
  NULL,
  NULL);
 CHECK(v_status==0);
 CHECK(verify(v_a_in,2,v_aa,2,v_q,2,v_z,2));
 CHECK(verify(v_b_in,2,v_bb,2,v_q,2,v_z,2));
 CHECK(v_sdim==2);
}
puts("Schur/QZ C/C++ clients passed for 18 methods");
return 0;
}
