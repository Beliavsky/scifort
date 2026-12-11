/* SPDX-License-Identifier: MIT */
#include "scifort_generated_lu_real.h"
#include "scifort_generated_eig_real.h"
#include "scifort_generated_lu_complex.h"
#include "scifort_generated_eig_complex.h"
#include "scifort_generated_generalized_eig_rr.h"
#include "scifort_generated_generalized_eig_rc.h"
#include "scifort_generated_generalized_eig_cr.h"
#include "scifort_generated_generalized_eig_cc.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* lu_real.lu */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1;
 double v_p[9];
 for(int i=0;i<9;i++)v_p[i]=0;
 double v_l[9];
 for(int i=0;i<9;i++)v_l[i]=0;
 double v_u[9];
 for(int i=0;i<9;i++)v_u[i]=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_lu_f64(
  3,
  3,
  3,
  v_a,
  v_p,
  v_l,
  v_u,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double total=0;
  for(int k=0;k<3;k++)total+=v_l[1*(i+3*k)]*v_u[1*(k+3*j)];
  CHECK(fabs(total-(i==j?i+1.:0.))<1e-12);
 }
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(v_p[1*(i+3*j)]==(i==j?1:0));
}
{ /* lu_real.lu_indices */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1;
 int v_perm[3];
 for(int i=0;i<3;i++)v_perm[i]=0;
 double v_l[9];
 for(int i=0;i<9;i++)v_l[i]=0;
 double v_u[9];
 for(int i=0;i<9;i++)v_u[i]=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_lu_indices_f64(
  3,
  3,
  3,
  v_a,
  v_perm,
  v_l,
  v_u,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 CHECK(v_perm[0]==1 && v_perm[1]==2 && v_perm[2]==3);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double total=0;
  for(int k=0;k<3;k++)total+=v_l[1*(i+3*k)]*v_u[1*(k+3*j)];
  CHECK(fabs(total-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* lu_real.lu_permuted */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1;
 double v_pl[9];
 for(int i=0;i<9;i++)v_pl[i]=0;
 double v_u[9];
 for(int i=0;i<9;i++)v_u[i]=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_lu_permuted_f64(
  3,
  3,
  3,
  v_a,
  v_pl,
  v_u,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double total=0;
  for(int k=0;k<3;k++)total+=v_pl[1*(i+3*k)]*v_u[1*(k+3*j)];
  CHECK(fabs(total-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* eig_real.eig */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_vr=1;
 double v_vr[18];
 for(int i=0;i<18;i++)v_vr[i]=0;
 int v_want_vl=1;
 double v_vl[18];
 for(int i=0;i<18;i++)v_vl[i]=0;
 scifort_eig_f64(
  3,
  v_a,
  v_w,
  &v_status,
  v_want_vr,
  v_vr,
  v_want_vl,
  v_vl);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vr[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vl[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
}
{ /* eig_real.eigvals */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 scifort_eigvals_f64(
  3,
  v_a,
  v_w,
  &v_status);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
}
{ /* lu_complex.lu */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1;
 double v_p[18];
 for(int i=0;i<18;i++)v_p[i]=0;
 double v_l[18];
 for(int i=0;i<18;i++)v_l[i]=0;
 double v_u[18];
 for(int i=0;i<18;i++)v_u[i]=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_complex_lu_f64(
  3,
  3,
  3,
  v_a,
  v_p,
  v_l,
  v_u,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double total=0;
  for(int k=0;k<3;k++)total+=v_l[2*(i+3*k)]*v_u[2*(k+3*j)];
  CHECK(fabs(total-(i==j?i+1.:0.))<1e-12);
 }
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(v_p[2*(i+3*j)]==(i==j?1:0));
}
{ /* lu_complex.lu_indices */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1;
 int v_perm[3];
 for(int i=0;i<3;i++)v_perm[i]=0;
 double v_l[18];
 for(int i=0;i<18;i++)v_l[i]=0;
 double v_u[18];
 for(int i=0;i<18;i++)v_u[i]=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_complex_lu_indices_f64(
  3,
  3,
  3,
  v_a,
  v_perm,
  v_l,
  v_u,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 CHECK(v_perm[0]==1 && v_perm[1]==2 && v_perm[2]==3);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double total=0;
  for(int k=0;k<3;k++)total+=v_l[2*(i+3*k)]*v_u[2*(k+3*j)];
  CHECK(fabs(total-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* lu_complex.lu_permuted */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1;
 double v_pl[18];
 for(int i=0;i<18;i++)v_pl[i]=0;
 double v_u[18];
 for(int i=0;i<18;i++)v_u[i]=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_complex_lu_permuted_f64(
  3,
  3,
  3,
  v_a,
  v_pl,
  v_u,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double total=0;
  for(int k=0;k<3;k++)total+=v_pl[2*(i+3*k)]*v_u[2*(k+3*j)];
  CHECK(fabs(total-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* eig_complex.eig */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_vr=1;
 double v_vr[18];
 for(int i=0;i<18;i++)v_vr[i]=0;
 int v_want_vl=1;
 double v_vl[18];
 for(int i=0;i<18;i++)v_vl[i]=0;
 scifort_complex_eig_f64(
  3,
  v_a,
  v_w,
  &v_status,
  v_want_vr,
  v_vr,
  v_want_vl,
  v_vl);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vr[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vl[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
}
{ /* eig_complex.eigvals */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 scifort_complex_eigvals_f64(
  3,
  v_a,
  v_w,
  &v_status);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
}
{ /* generalized_eig_rr.eig */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_vr=1;
 double v_vr[18];
 for(int i=0;i<18;i++)v_vr[i]=0;
 int v_want_vl=1;
 double v_vl[18];
 for(int i=0;i<18;i++)v_vl[i]=0;
 int v_want_alpha=1;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 int v_want_beta=1;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_generalized_eig_rr_f64(
  3,
  v_a,
  v_b,
  v_w,
  &v_status,
  v_want_vr,
  v_vr,
  v_want_vl,
  v_vl,
  v_want_alpha,
  v_alpha,
  v_want_beta,
  v_beta,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vr[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vl[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int i=0;i<3;i++){CHECK(fabs(v_alpha[2*i]-(i+1))<1e-12);CHECK(v_beta[2*i]==1);}
}
{ /* generalized_eig_rr.eigvals */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_alpha=1;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 int v_want_beta=1;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_generalized_eigvals_rr_f64(
  3,
  v_a,
  v_b,
  v_w,
  &v_status,
  v_want_alpha,
  v_alpha,
  v_want_beta,
  v_beta,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int i=0;i<3;i++){CHECK(fabs(v_alpha[2*i]-(i+1))<1e-12);CHECK(v_beta[2*i]==1);}
}
{ /* generalized_eig_rc.eig */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_vr=1;
 double v_vr[18];
 for(int i=0;i<18;i++)v_vr[i]=0;
 int v_want_vl=1;
 double v_vl[18];
 for(int i=0;i<18;i++)v_vl[i]=0;
 int v_want_alpha=1;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 int v_want_beta=1;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_generalized_eig_rc_f64(
  3,
  v_a,
  v_b,
  v_w,
  &v_status,
  v_want_vr,
  v_vr,
  v_want_vl,
  v_vl,
  v_want_alpha,
  v_alpha,
  v_want_beta,
  v_beta,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vr[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vl[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int i=0;i<3;i++){CHECK(fabs(v_alpha[2*i]-(i+1))<1e-12);CHECK(v_beta[2*i]==1);}
}
{ /* generalized_eig_rc.eigvals */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_alpha=1;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 int v_want_beta=1;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_generalized_eigvals_rc_f64(
  3,
  v_a,
  v_b,
  v_w,
  &v_status,
  v_want_alpha,
  v_alpha,
  v_want_beta,
  v_beta,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int i=0;i<3;i++){CHECK(fabs(v_alpha[2*i]-(i+1))<1e-12);CHECK(v_beta[2*i]==1);}
}
{ /* generalized_eig_cr.eig */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_vr=1;
 double v_vr[18];
 for(int i=0;i<18;i++)v_vr[i]=0;
 int v_want_vl=1;
 double v_vl[18];
 for(int i=0;i<18;i++)v_vl[i]=0;
 int v_want_alpha=1;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 int v_want_beta=1;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_generalized_eig_cr_f64(
  3,
  v_a,
  v_b,
  v_w,
  &v_status,
  v_want_vr,
  v_vr,
  v_want_vl,
  v_vl,
  v_want_alpha,
  v_alpha,
  v_want_beta,
  v_beta,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vr[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vl[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int i=0;i<3;i++){CHECK(fabs(v_alpha[2*i]-(i+1))<1e-12);CHECK(v_beta[2*i]==1);}
}
{ /* generalized_eig_cr.eigvals */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_alpha=1;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 int v_want_beta=1;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_generalized_eigvals_cr_f64(
  3,
  v_a,
  v_b,
  v_w,
  &v_status,
  v_want_alpha,
  v_alpha,
  v_want_beta,
  v_beta,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int i=0;i<3;i++){CHECK(fabs(v_alpha[2*i]-(i+1))<1e-12);CHECK(v_beta[2*i]==1);}
}
{ /* generalized_eig_cc.eig */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_vr=1;
 double v_vr[18];
 for(int i=0;i<18;i++)v_vr[i]=0;
 int v_want_vl=1;
 double v_vl[18];
 for(int i=0;i<18;i++)v_vl[i]=0;
 int v_want_alpha=1;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 int v_want_beta=1;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_generalized_eig_cc_f64(
  3,
  v_a,
  v_b,
  v_w,
  &v_status,
  v_want_vr,
  v_vr,
  v_want_vl,
  v_vl,
  v_want_alpha,
  v_alpha,
  v_want_beta,
  v_beta,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vr[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(fabs(v_vl[2*(i+3*j)])-(i==j?1.:0.))<1e-12);
 for(int i=0;i<3;i++){CHECK(fabs(v_alpha[2*i]-(i+1))<1e-12);CHECK(v_beta[2*i]==1);}
}
{ /* generalized_eig_cc.eigvals */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1;
 double v_w[6];
 for(int i=0;i<6;i++)v_w[i]=0;
 int v_status=0;
 int v_want_alpha=1;
 double v_alpha[6];
 for(int i=0;i<6;i++)v_alpha[i]=0;
 int v_want_beta=1;
 double v_beta[6];
 for(int i=0;i<6;i++)v_beta[i]=0;
 int v_method=0;
 scifort_generalized_eigvals_cc_f64(
  3,
  v_a,
  v_b,
  v_w,
  &v_status,
  v_want_alpha,
  v_alpha,
  v_want_beta,
  v_beta,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(fabs(v_w[2*i]-(i+1))<1e-12 && v_w[2*i+1]==0);
 for(int i=0;i<3;i++){CHECK(fabs(v_alpha[2*i]-(i+1))<1e-12);CHECK(v_beta[2*i]==1);}
}
return 0;}
