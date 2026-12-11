/* SPDX-License-Identifier: MIT */
#include "scifort_generated_balance_real.h"
#include "scifort_generated_subspaces_real.h"
#include "scifort_generated_balance_complex.h"
#include "scifort_generated_subspaces_complex.h"
#include "scifort_generated_procrustes_rr.h"
#include "scifort_generated_subspace_angles_rr.h"
#include "scifort_generated_procrustes_rc.h"
#include "scifort_generated_subspace_angles_rc.h"
#include "scifort_generated_procrustes_cr.h"
#include "scifort_generated_subspace_angles_cr.h"
#include "scifort_generated_procrustes_cc.h"
#include "scifort_generated_subspace_angles_cc.h"
#include "scifort_generated_funm_real_complex.h"
#include "scifort_generated_funm_complex.h"
#include "scifort_generated_funm_real.h"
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
static int balance(const double *a,const double *b,const double *t,int w) {
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){
  struct number left={0.,0.},right={0.,0.};
  for(int k=0;k<3;k++){
   struct number x=mul(readz(a,w,i+3*k),readz(t,w,k+3*j));
   struct number y=mul(readz(t,w,i+3*k),readz(b,w,k+3*j));
   left.r+=x.r;left.i+=x.i;right.r+=y.r;right.i+=y.i;
  }if(fabs(left.r-right.r)>1e-10 || fabs(left.i-right.i)>1e-10)return 0;
 }return 1;
}
static int projector(const double *a,int w,int count,int null_basis) {
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){
  struct number total={0.,0.};
  for(int k=0;k<count;k++){
   struct number y=readz(a,w,j+3*k);y.i=-y.i;
   struct number term=mul(readz(a,w,i+3*k),y);total.r+=term.r;total.i+=term.i;
  }double target=(i==j && (null_basis?i==2:i<2))?1.:0.;
  if(fabs(total.r-target)>1e-10 || fabs(total.i)>1e-10)return 0;
 }return 1;
}
static int poly(double r,double i,double *yr,double *yi,void *context) {
 (void)context;*yr=r*r-i*i+1.;*yi=2*r*i;return 0;
}
static int derivative(double r,double i,int order,double *yr,double *yi,void *context) {
 (void)context;*yr=order==1?2*r:order==2?2.:0.;*yi=order==1?2*i:0.;return 0;
}
int main(void){
{ /* balance_real.matrix_balance option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1.;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 int v_status=0;
 double v_t[9];
 for(int i=0;i<9;i++)v_t[i]=0;
 int v_permute=1;
 int v_scale=1;
 double v_scale_factors[3];
 for(int i=0;i<3;i++)v_scale_factors[i]=0;
 int v_permutation[3];
 for(int i=0;i<3;i++)v_permutation[i]=0;
 scifort_balance_real_matrix_balance_f64(
  3,
  v_a,
  v_b,
  &v_status,
  v_t,
  v_permute,
  v_scale,
  v_scale_factors,
  v_permutation);
 CHECK(v_status==0);
 CHECK(balance(v_a,v_b,v_t,1));
 for(int i=0;i<3;i++)CHECK(v_scale_factors[i]>0. && v_permutation[i]>=1 && v_permutation[i]<=3);
}
{ /* subspaces_real.null_space_bounded option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i<2?i+1.:0.);
 double v_z[9];
 for(int i=0;i<9;i++)v_z[i]=0;
 int v_count=0;
 int v_status=0;
 double v_rcond=0;
 int v_max_sweeps=0;
 scifort_subspaces_real_null_space_bounded_f64(
  3,
  3,
  3,
  v_a,
  v_z,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_count==1);
 CHECK(projector(v_z,1,v_count,1));
 scifort_subspaces_real_null_space_bounded_f64(
  3,
  3,
  0,
  v_a,
  v_z,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==9 && v_count==1);
}
{ /* subspaces_real.orth_bounded option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i<2?i+1.:0.);
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 int v_count=0;
 int v_status=0;
 double v_rcond=0;
 int v_max_sweeps=0;
 scifort_subspaces_real_orth_bounded_f64(
  3,
  3,
  3,
  v_a,
  v_q,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_count==2);
 CHECK(projector(v_q,1,v_count,0));
 scifort_subspaces_real_orth_bounded_f64(
  3,
  3,
  0,
  v_a,
  v_q,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==9 && v_count==2);
}
{ /* balance_complex.matrix_balance option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1.;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 int v_status=0;
 double v_t[18];
 for(int i=0;i<18;i++)v_t[i]=0;
 int v_permute=1;
 int v_scale=1;
 double v_scale_factors[3];
 for(int i=0;i<3;i++)v_scale_factors[i]=0;
 int v_permutation[3];
 for(int i=0;i<3;i++)v_permutation[i]=0;
 scifort_balance_complex_matrix_balance_f64(
  3,
  v_a,
  v_b,
  &v_status,
  v_t,
  v_permute,
  v_scale,
  v_scale_factors,
  v_permutation);
 CHECK(v_status==0);
 CHECK(balance(v_a,v_b,v_t,2));
 for(int i=0;i<3;i++)CHECK(v_scale_factors[i]>0. && v_permutation[i]>=1 && v_permutation[i]<=3);
}
{ /* subspaces_complex.null_space_bounded option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=(i<2?i+1.:0.);
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_count=0;
 int v_status=0;
 double v_rcond=0;
 int v_max_sweeps=0;
 scifort_subspaces_complex_null_space_bounded_f64(
  3,
  3,
  3,
  v_a,
  v_z,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_count==1);
 CHECK(projector(v_z,2,v_count,1));
 scifort_subspaces_complex_null_space_bounded_f64(
  3,
  3,
  0,
  v_a,
  v_z,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==9 && v_count==1);
}
{ /* subspaces_complex.orth_bounded option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=(i<2?i+1.:0.);
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 int v_count=0;
 int v_status=0;
 double v_rcond=0;
 int v_max_sweeps=0;
 scifort_subspaces_complex_orth_bounded_f64(
  3,
  3,
  3,
  v_a,
  v_q,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_count==2);
 CHECK(projector(v_q,2,v_count,0));
 scifort_subspaces_complex_orth_bounded_f64(
  3,
  3,
  0,
  v_a,
  v_q,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==9 && v_count==2);
}
{ /* procrustes_rr.orthogonal_procrustes option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=1.;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=i+2.;
 double v_r[9];
 for(int i=0;i<9;i++)v_r[i]=0;
 double v_scale_factor=0;
 int v_status=0;
 int v_max_sweeps=0;
 scifort_procrustes_rr_orthogonal_procrustes_f64(
  3,
  3,
  v_a,
  v_b,
  v_r,
  &v_scale_factor,
  &v_status,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(fabs(v_scale_factor-9.)<1e-10);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_r[1*(i+3*j)]-(i==j?1.:0.))<1e-10);
}
{ /* subspace_angles_rr.subspace_angles_bounded option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i<2?i+1.:0.);
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=(i>0?i+1.:0.);
 double v_angles[3];
 for(int i=0;i<3;i++)v_angles[i]=0;
 int v_count=0;
 int v_status=0;
 double v_rcond=0;
 int v_max_sweeps=0;
 scifort_subspace_angles_rr_subspace_angles_bounded_f64(
  3,
  3,
  3,
  3,
  v_a,
  v_b,
  v_angles,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_count==2);
 CHECK(fabs(v_angles[0]-acos(0.))<1e-10 && fabs(v_angles[1])<1e-10 && v_angles[2]==0.);
 scifort_subspace_angles_rr_subspace_angles_bounded_f64(
  3,
  3,
  3,
  0,
  v_a,
  v_b,
  v_angles,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==9 && v_count==2);
}
{ /* procrustes_rc.orthogonal_procrustes option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=1.;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=i+2.;
 double v_r[18];
 for(int i=0;i<18;i++)v_r[i]=0;
 double v_scale_factor=0;
 int v_status=0;
 int v_max_sweeps=0;
 scifort_procrustes_rc_orthogonal_procrustes_f64(
  3,
  3,
  v_a,
  v_b,
  v_r,
  &v_scale_factor,
  &v_status,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(fabs(v_scale_factor-9.)<1e-10);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_r[2*(i+3*j)]-(i==j?1.:0.))<1e-10);
}
{ /* subspace_angles_rc.subspace_angles_bounded option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=(i<2?i+1.:0.);
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=(i>0?i+1.:0.);
 double v_angles[3];
 for(int i=0;i<3;i++)v_angles[i]=0;
 int v_count=0;
 int v_status=0;
 double v_rcond=0;
 int v_max_sweeps=0;
 scifort_subspace_angles_rc_subspace_angles_bounded_f64(
  3,
  3,
  3,
  3,
  v_a,
  v_b,
  v_angles,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_count==2);
 CHECK(fabs(v_angles[0]-acos(0.))<1e-10 && fabs(v_angles[1])<1e-10 && v_angles[2]==0.);
 scifort_subspace_angles_rc_subspace_angles_bounded_f64(
  3,
  3,
  3,
  0,
  v_a,
  v_b,
  v_angles,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==9 && v_count==2);
}
{ /* procrustes_cr.orthogonal_procrustes option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=1.;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=i+2.;
 double v_r[18];
 for(int i=0;i<18;i++)v_r[i]=0;
 double v_scale_factor=0;
 int v_status=0;
 int v_max_sweeps=0;
 scifort_procrustes_cr_orthogonal_procrustes_f64(
  3,
  3,
  v_a,
  v_b,
  v_r,
  &v_scale_factor,
  &v_status,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(fabs(v_scale_factor-9.)<1e-10);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_r[2*(i+3*j)]-(i==j?1.:0.))<1e-10);
}
{ /* subspace_angles_cr.subspace_angles_bounded option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=(i<2?i+1.:0.);
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=(i>0?i+1.:0.);
 double v_angles[3];
 for(int i=0;i<3;i++)v_angles[i]=0;
 int v_count=0;
 int v_status=0;
 double v_rcond=0;
 int v_max_sweeps=0;
 scifort_subspace_angles_cr_subspace_angles_bounded_f64(
  3,
  3,
  3,
  3,
  v_a,
  v_b,
  v_angles,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_count==2);
 CHECK(fabs(v_angles[0]-acos(0.))<1e-10 && fabs(v_angles[1])<1e-10 && v_angles[2]==0.);
 scifort_subspace_angles_cr_subspace_angles_bounded_f64(
  3,
  3,
  3,
  0,
  v_a,
  v_b,
  v_angles,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==9 && v_count==2);
}
{ /* procrustes_cc.orthogonal_procrustes option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=1.;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=i+2.;
 double v_r[18];
 for(int i=0;i<18;i++)v_r[i]=0;
 double v_scale_factor=0;
 int v_status=0;
 int v_max_sweeps=0;
 scifort_procrustes_cc_orthogonal_procrustes_f64(
  3,
  3,
  v_a,
  v_b,
  v_r,
  &v_scale_factor,
  &v_status,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(fabs(v_scale_factor-9.)<1e-10);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_r[2*(i+3*j)]-(i==j?1.:0.))<1e-10);
}
{ /* subspace_angles_cc.subspace_angles_bounded option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=(i<2?i+1.:0.);
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=(i>0?i+1.:0.);
 double v_angles[3];
 for(int i=0;i<3;i++)v_angles[i]=0;
 int v_count=0;
 int v_status=0;
 double v_rcond=0;
 int v_max_sweeps=0;
 scifort_subspace_angles_cc_subspace_angles_bounded_f64(
  3,
  3,
  3,
  3,
  v_a,
  v_b,
  v_angles,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_count==2);
 CHECK(fabs(v_angles[0]-acos(0.))<1e-10 && fabs(v_angles[1])<1e-10 && v_angles[2]==0.);
 scifort_subspace_angles_cc_subspace_angles_bounded_f64(
  3,
  3,
  3,
  0,
  v_a,
  v_b,
  v_angles,
  &v_count,
  &v_status,
  0,
  v_rcond,
  0,
  v_max_sweeps);
 CHECK(v_status==9 && v_count==2);
}
{ /* funm_real_complex.funm option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 double v_commutator_residual=0;
 double v_separation_tol=0;
 int v_taylor_max_order=0;
 scifort_funm_real_complex_funm_f64(
  3,
  v_a,
  poly,
  NULL,
  v_x,
  &v_status,
  &v_commutator_residual,
  0,
  v_separation_tol,
  NULL,
  NULL,
  0,
  v_taylor_max_order);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(i==j?(i+1.)*(i+1.)+1.:0.))<1e-10);
 CHECK(v_commutator_residual<1e-9);
}
{ /* funm_real_complex.funm option 1 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 double v_commutator_residual=0;
 double v_separation_tol=0;
 int v_taylor_max_order=0;
 scifort_funm_real_complex_funm_f64(
  3,
  v_a,
  poly,
  NULL,
  v_x,
  &v_status,
  &v_commutator_residual,
  0,
  v_separation_tol,
  derivative,
  NULL,
  0,
  v_taylor_max_order);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(i==j?(i+1.)*(i+1.)+1.:0.))<1e-10);
 CHECK(v_commutator_residual<1e-9);
}
{ /* funm_complex.funm option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 double v_commutator_residual=0;
 double v_separation_tol=0;
 int v_taylor_max_order=0;
 scifort_funm_complex_funm_f64(
  3,
  v_a,
  poly,
  NULL,
  v_x,
  &v_status,
  &v_commutator_residual,
  0,
  v_separation_tol,
  NULL,
  NULL,
  0,
  v_taylor_max_order);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(i==j?(i+1.)*(i+1.)+1.:0.))<1e-10);
 CHECK(v_commutator_residual<1e-9);
}
{ /* funm_complex.funm option 1 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 double v_commutator_residual=0;
 double v_separation_tol=0;
 int v_taylor_max_order=0;
 scifort_funm_complex_funm_f64(
  3,
  v_a,
  poly,
  NULL,
  v_x,
  &v_status,
  &v_commutator_residual,
  0,
  v_separation_tol,
  derivative,
  NULL,
  0,
  v_taylor_max_order);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(i==j?(i+1.)*(i+1.)+1.:0.))<1e-10);
 CHECK(v_commutator_residual<1e-9);
}
{ /* funm_real.funm_real option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 double v_commutator_residual=0;
 double v_separation_tol=0;
 int v_taylor_max_order=0;
 scifort_funm_real_funm_real_f64(
  3,
  v_a,
  poly,
  NULL,
  v_x,
  &v_status,
  &v_commutator_residual,
  0,
  v_separation_tol,
  NULL,
  NULL,
  0,
  v_taylor_max_order);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(i==j?(i+1.)*(i+1.)+1.:0.))<1e-10);
 CHECK(v_commutator_residual<1e-9);
}
{ /* funm_real.funm_real option 1 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 double v_commutator_residual=0;
 double v_separation_tol=0;
 int v_taylor_max_order=0;
 scifort_funm_real_funm_real_f64(
  3,
  v_a,
  poly,
  NULL,
  v_x,
  &v_status,
  &v_commutator_residual,
  0,
  v_separation_tol,
  derivative,
  NULL,
  0,
  v_taylor_max_order);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(i==j?(i+1.)*(i+1.)+1.:0.))<1e-10);
 CHECK(v_commutator_residual<1e-9);
}
puts("Analytic linalg C/C++ clients passed for 17 methods");
return 0;
}
