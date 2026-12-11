/* SPDX-License-Identifier: MIT */
#include "scifort_generated_svd_real.h"
#include "scifort_generated_svd_complex.h"
#include "scifort_generated_qr_real.h"
#include "scifort_generated_qr_complex.h"
#include "scifort_generated_qr_real_matrix.h"
#include "scifort_generated_qr_complex_matrix.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL at line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* svd_real.cond2 */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 double v_condition=-71;
 int v_status=-71;
 int v_has_max_sweeps=0;
 int v_max_sweeps=-7;
 scifort_cond2_f64(
  3,
  3,
  v_a,
  &v_condition,
  &v_status,
  v_has_max_sweeps,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(fabs(v_condition-3)<1e-12);
}
{ /* svd_real.diagsvd */
 double v_s[3];
 for(int z=0;z<3;z++)v_s[z]=-71;
 for(int z=0;z<3;z++)v_s[z]=0;
 v_s[0]=3;v_s[1]=2;v_s[2]=1;
 int v_m=3;
 int v_n=3;
 double v_d[9];
 for(int z=0;z<9;z++)v_d[z]=-71;
 int v_status=-71;
 scifort_diagsvd_f64(
  3,
  3,
  3,
  v_s,
  v_m,
  v_n,
  v_d,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(v_d[i+3*j]==(i==j?3-i:0));
}
{ /* svd_real.matrix_rank */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 int v_rank=-71;
 int v_status=-71;
 int v_has_tol=0;
 double v_tol=-7;
 int v_has_max_sweeps=0;
 int v_max_sweeps=-7;
 scifort_matrix_rank_f64(
  3,
  3,
  v_a,
  &v_rank,
  &v_status,
  v_has_tol,
  v_tol,
  v_has_max_sweeps,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_rank==3);
}
{ /* svd_real.pinv */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 double v_ap[9];
 for(int z=0;z<9;z++)v_ap[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 scifort_pinv_f64(
  3,
  3,
  v_a,
  v_ap,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_ap[1*(i+3*j)]-(i==j?1./(i+1):0))<1e-12);
}
{ /* svd_real.svd */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 double v_u[9];
 for(int z=0;z<9;z++)v_u[z]=-71;
 double v_s[3];
 for(int z=0;z<3;z++)v_s[z]=-71;
 double v_vh[9];
 for(int z=0;z<9;z++)v_vh[z]=-71;
 int v_status=-71;
 int v_has_max_sweeps=0;
 int v_max_sweeps=-7;
 int v_full_matrices=0;
 scifort_svd_f64(
  3,
  3,
  3,
  3,
  3,
  v_a,
  v_u,
  v_s,
  v_vh,
  &v_status,
  v_has_max_sweeps,
  v_max_sweeps,
  v_full_matrices);
 CHECK(v_status==0);
 CHECK(fabs(v_s[0]-3)<1e-12 && fabs(v_s[1]-2)<1e-12 && fabs(v_s[2]-1)<1e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double sum=0;
  for(int z=0;z<3;z++)sum+=v_u[1*(i+3*z)]*v_s[z]*v_vh[1*(z+3*j)];
  CHECK(fabs(sum-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* svd_real.svd_lstsq */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 double v_b[6];
 for(int z=0;z<6;z++)v_b[z]=-71;
 for(int z=0;z<6;z++)v_b[z]=0;
 for(int col=0;col<2;col++)for(int row=0;row<3;row++)v_b[1*(row+3*col)]=col+1;
 double v_x[6];
 for(int z=0;z<6;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 scifort_svd_lstsq_f64(
  3,
  3,
  2,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+1))<1e-12);
}
{ /* svd_real.svdvals */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 double v_s[3];
 for(int z=0;z<3;z++)v_s[z]=-71;
 int v_status=-71;
 int v_has_max_sweeps=0;
 int v_max_sweeps=-7;
 scifort_svdvals_f64(
  3,
  3,
  3,
  v_a,
  v_s,
  &v_status,
  v_has_max_sweeps,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(fabs(v_s[0]-3)<1e-12 && fabs(v_s[1]-2)<1e-12 && fabs(v_s[2]-1)<1e-12);
}
{ /* svd_complex.cond2 */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 double v_condition=-71;
 int v_status=-71;
 int v_has_max_sweeps=0;
 int v_max_sweeps=-7;
 scifort_complex_cond2_f64(
  3,
  3,
  v_a,
  &v_condition,
  &v_status,
  v_has_max_sweeps,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(fabs(v_condition-3)<1e-12);
}
{ /* svd_complex.matrix_rank */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 int v_rank=-71;
 int v_status=-71;
 int v_has_tol=0;
 double v_tol=-7;
 int v_has_max_sweeps=0;
 int v_max_sweeps=-7;
 scifort_complex_matrix_rank_f64(
  3,
  3,
  v_a,
  &v_rank,
  &v_status,
  v_has_tol,
  v_tol,
  v_has_max_sweeps,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(v_rank==3);
}
{ /* svd_complex.pinv */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 double v_ap[18];
 for(int z=0;z<18;z++)v_ap[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 scifort_complex_pinv_f64(
  3,
  3,
  v_a,
  v_ap,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_ap[2*(i+3*j)]-(i==j?1./(i+1):0))<1e-12);
}
{ /* svd_complex.svd */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 double v_u[18];
 for(int z=0;z<18;z++)v_u[z]=-71;
 double v_s[3];
 for(int z=0;z<3;z++)v_s[z]=-71;
 double v_vh[18];
 for(int z=0;z<18;z++)v_vh[z]=-71;
 int v_status=-71;
 int v_has_max_sweeps=0;
 int v_max_sweeps=-7;
 int v_full_matrices=0;
 scifort_complex_svd_f64(
  3,
  3,
  3,
  3,
  3,
  v_a,
  v_u,
  v_s,
  v_vh,
  &v_status,
  v_has_max_sweeps,
  v_max_sweeps,
  v_full_matrices);
 CHECK(v_status==0);
 CHECK(fabs(v_s[0]-3)<1e-12 && fabs(v_s[1]-2)<1e-12 && fabs(v_s[2]-1)<1e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double sum=0;
  for(int z=0;z<3;z++)sum+=v_u[2*(i+3*z)]*v_s[z]*v_vh[2*(z+3*j)];
  CHECK(fabs(sum-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* svd_complex.svd_lstsq */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 double v_b[12];
 for(int z=0;z<12;z++)v_b[z]=-71;
 for(int z=0;z<12;z++)v_b[z]=0;
 for(int col=0;col<2;col++)for(int row=0;row<3;row++)v_b[2*(row+3*col)]=col+1;
 double v_x[12];
 for(int z=0;z<12;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 scifort_complex_svd_lstsq_f64(
  3,
  3,
  2,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+1))<1e-12);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)+1])<1e-12);
}
{ /* svd_complex.svdvals */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 double v_s[3];
 for(int z=0;z<3;z++)v_s[z]=-71;
 int v_status=-71;
 int v_has_max_sweeps=0;
 int v_max_sweeps=-7;
 scifort_complex_svdvals_f64(
  3,
  3,
  3,
  v_a,
  v_s,
  &v_status,
  v_has_max_sweeps,
  v_max_sweeps);
 CHECK(v_status==0);
 CHECK(fabs(v_s[0]-3)<1e-12 && fabs(v_s[1]-2)<1e-12 && fabs(v_s[2]-1)<1e-12);
}
{ /* qr_real.lstsq */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 double v_b[3];
 for(int z=0;z<3;z++)v_b[z]=-71;
 for(int z=0;z<3;z++)v_b[z]=0;
 for(int col=0;col<1;col++)for(int row=0;row<3;row++)v_b[1*(row+3*col)]=col+1;
 double v_x[3];
 for(int z=0;z<3;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 int v_method=0;
 scifort_lstsq_vector_f64(
  3,
  3,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond,
  v_method);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+1))<1e-12);
}
{ /* qr_real.qr */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 double v_q[9];
 for(int z=0;z<9;z++)v_q[z]=-71;
 double v_r[9];
 for(int z=0;z<9;z++)v_r[z]=-71;
 int v_status=-71;
 int v_want_pivots=0;
 int v_pivots[3];
 for(int z=0;z<3;z++)v_pivots[z]=-71;
 scifort_qr_f64(
  3,
  3,
  3,
  v_a,
  v_q,
  v_r,
  &v_status,
  v_want_pivots,
  v_pivots);
 CHECK(v_status==0);
 CHECK(v_pivots[0]==-71 && v_pivots[1]==-71 && v_pivots[2]==-71);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double sum=0;
  for(int z=0;z<3;z++)sum+=v_q[1*(i+3*z)]*v_r[1*(z+3*j)];
  CHECK(fabs(sum-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* qr_real.qr_factor */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 double v_af[9];
 for(int z=0;z<9;z++)v_af[z]=-71;
 double v_tau[3];
 for(int z=0;z<3;z++)v_tau[z]=-71;
 int v_status=-71;
 int v_want_pivots=0;
 int v_pivots[3];
 for(int z=0;z<3;z++)v_pivots[z]=-71;
 scifort_qr_factor_f64(
  3,
  3,
  3,
  v_a,
  v_af,
  v_tau,
  &v_status,
  v_want_pivots,
  v_pivots);
 CHECK(v_status==0);
 CHECK(v_pivots[0]==-71 && v_pivots[1]==-71 && v_pivots[2]==-71);
}
{ /* qr_real.qr_solve */
 double v_af[9];
 for(int z=0;z<9;z++)v_af[z]=-71;
 for(int z=0;z<9;z++)v_af[z]=0;
 for(int z=0;z<3;z++)v_af[1*(z+3*z)]=z+1;
 double v_tau[3];
 for(int z=0;z<3;z++)v_tau[z]=-71;
 for(int z=0;z<3;z++)v_tau[z]=0;
 int v_pivots[3];
 for(int z=0;z<3;z++)v_pivots[z]=-71;
 for(int z=0;z<3;z++)v_pivots[z]=0;
 v_pivots[0]=1;v_pivots[1]=2;v_pivots[2]=3;
 double v_b[3];
 for(int z=0;z<3;z++)v_b[z]=-71;
 for(int z=0;z<3;z++)v_b[z]=0;
 for(int col=0;col<1;col++)for(int row=0;row<3;row++)v_b[1*(row+3*col)]=col+1;
 double v_x[3];
 for(int z=0;z<3;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 scifort_qr_solve_vector_f64(
  3,
  3,
  3,
  3,
  v_af,
  v_tau,
  v_pivots,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+1))<1e-12);
}
{ /* qr_real.qr_unpack */
 double v_af[9];
 for(int z=0;z<9;z++)v_af[z]=-71;
 for(int z=0;z<9;z++)v_af[z]=0;
 for(int z=0;z<3;z++)v_af[1*(z+3*z)]=z+1;
 double v_tau[3];
 for(int z=0;z<3;z++)v_tau[z]=-71;
 for(int z=0;z<3;z++)v_tau[z]=0;
 double v_q[9];
 for(int z=0;z<9;z++)v_q[z]=-71;
 double v_r[9];
 for(int z=0;z<9;z++)v_r[z]=-71;
 int v_status=-71;
 scifort_qr_unpack_f64(
  3,
  3,
  3,
  3,
  v_af,
  v_tau,
  v_q,
  v_r,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double sum=0;
  for(int z=0;z<3;z++)sum+=v_q[1*(i+3*z)]*v_r[1*(z+3*j)];
  CHECK(fabs(sum-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* qr_complex.lstsq */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 double v_b[6];
 for(int z=0;z<6;z++)v_b[z]=-71;
 for(int z=0;z<6;z++)v_b[z]=0;
 for(int col=0;col<1;col++)for(int row=0;row<3;row++)v_b[2*(row+3*col)]=col+1;
 double v_x[6];
 for(int z=0;z<6;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 int v_method=0;
 scifort_complex_lstsq_vector_f64(
  3,
  3,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond,
  v_method);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+1))<1e-12);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)+1])<1e-12);
}
{ /* qr_complex.qr */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 double v_q[18];
 for(int z=0;z<18;z++)v_q[z]=-71;
 double v_r[18];
 for(int z=0;z<18;z++)v_r[z]=-71;
 int v_status=-71;
 int v_want_pivots=0;
 int v_pivots[3];
 for(int z=0;z<3;z++)v_pivots[z]=-71;
 scifort_complex_qr_f64(
  3,
  3,
  3,
  v_a,
  v_q,
  v_r,
  &v_status,
  v_want_pivots,
  v_pivots);
 CHECK(v_status==0);
 CHECK(v_pivots[0]==-71 && v_pivots[1]==-71 && v_pivots[2]==-71);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double sum=0;
  for(int z=0;z<3;z++)sum+=v_q[2*(i+3*z)]*v_r[2*(z+3*j)];
  CHECK(fabs(sum-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* qr_complex.qr_factor */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 double v_af[18];
 for(int z=0;z<18;z++)v_af[z]=-71;
 double v_tau[6];
 for(int z=0;z<6;z++)v_tau[z]=-71;
 int v_status=-71;
 int v_want_pivots=0;
 int v_pivots[3];
 for(int z=0;z<3;z++)v_pivots[z]=-71;
 scifort_complex_qr_factor_f64(
  3,
  3,
  3,
  v_a,
  v_af,
  v_tau,
  &v_status,
  v_want_pivots,
  v_pivots);
 CHECK(v_status==0);
 CHECK(v_pivots[0]==-71 && v_pivots[1]==-71 && v_pivots[2]==-71);
}
{ /* qr_complex.qr_solve */
 double v_af[18];
 for(int z=0;z<18;z++)v_af[z]=-71;
 for(int z=0;z<18;z++)v_af[z]=0;
 for(int z=0;z<3;z++)v_af[2*(z+3*z)]=z+1;
 double v_tau[6];
 for(int z=0;z<6;z++)v_tau[z]=-71;
 for(int z=0;z<6;z++)v_tau[z]=0;
 int v_pivots[3];
 for(int z=0;z<3;z++)v_pivots[z]=-71;
 for(int z=0;z<3;z++)v_pivots[z]=0;
 v_pivots[0]=1;v_pivots[1]=2;v_pivots[2]=3;
 double v_b[6];
 for(int z=0;z<6;z++)v_b[z]=-71;
 for(int z=0;z<6;z++)v_b[z]=0;
 for(int col=0;col<1;col++)for(int row=0;row<3;row++)v_b[2*(row+3*col)]=col+1;
 double v_x[6];
 for(int z=0;z<6;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 scifort_complex_qr_solve_vector_f64(
  3,
  3,
  3,
  3,
  v_af,
  v_tau,
  v_pivots,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+1))<1e-12);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)+1])<1e-12);
}
{ /* qr_complex.qr_unpack */
 double v_af[18];
 for(int z=0;z<18;z++)v_af[z]=-71;
 for(int z=0;z<18;z++)v_af[z]=0;
 for(int z=0;z<3;z++)v_af[2*(z+3*z)]=z+1;
 double v_tau[6];
 for(int z=0;z<6;z++)v_tau[z]=-71;
 for(int z=0;z<6;z++)v_tau[z]=0;
 double v_q[18];
 for(int z=0;z<18;z++)v_q[z]=-71;
 double v_r[18];
 for(int z=0;z<18;z++)v_r[z]=-71;
 int v_status=-71;
 scifort_complex_qr_unpack_f64(
  3,
  3,
  3,
  3,
  v_af,
  v_tau,
  v_q,
  v_r,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++){double sum=0;
  for(int z=0;z<3;z++)sum+=v_q[2*(i+3*z)]*v_r[2*(z+3*j)];
  CHECK(fabs(sum-(i==j?i+1.:0.))<1e-12);
 }
}
{ /* qr_real_matrix.lstsq */
 double v_a[9];
 for(int z=0;z<9;z++)v_a[z]=-71;
 for(int z=0;z<9;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[1*(z+3*z)]=z+1;
 double v_b[6];
 for(int z=0;z<6;z++)v_b[z]=-71;
 for(int z=0;z<6;z++)v_b[z]=0;
 for(int col=0;col<2;col++)for(int row=0;row<3;row++)v_b[1*(row+3*col)]=col+1;
 double v_x[6];
 for(int z=0;z<6;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 int v_method=0;
 scifort_lstsq_matrix_f64(
  3,
  3,
  2,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond,
  v_method);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+1))<1e-12);
}
{ /* qr_real_matrix.qr_solve */
 double v_af[9];
 for(int z=0;z<9;z++)v_af[z]=-71;
 for(int z=0;z<9;z++)v_af[z]=0;
 for(int z=0;z<3;z++)v_af[1*(z+3*z)]=z+1;
 double v_tau[3];
 for(int z=0;z<3;z++)v_tau[z]=-71;
 for(int z=0;z<3;z++)v_tau[z]=0;
 int v_pivots[3];
 for(int z=0;z<3;z++)v_pivots[z]=-71;
 for(int z=0;z<3;z++)v_pivots[z]=0;
 v_pivots[0]=1;v_pivots[1]=2;v_pivots[2]=3;
 double v_b[6];
 for(int z=0;z<6;z++)v_b[z]=-71;
 for(int z=0;z<6;z++)v_b[z]=0;
 for(int col=0;col<2;col++)for(int row=0;row<3;row++)v_b[1*(row+3*col)]=col+1;
 double v_x[6];
 for(int z=0;z<6;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 scifort_qr_solve_matrix_f64(
  3,
  3,
  3,
  3,
  2,
  v_af,
  v_tau,
  v_pivots,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+1))<1e-12);
}
{ /* qr_complex_matrix.lstsq */
 double v_a[18];
 for(int z=0;z<18;z++)v_a[z]=-71;
 for(int z=0;z<18;z++)v_a[z]=0;
 for(int z=0;z<3;z++)v_a[2*(z+3*z)]=z+1;
 double v_b[12];
 for(int z=0;z<12;z++)v_b[z]=-71;
 for(int z=0;z<12;z++)v_b[z]=0;
 for(int col=0;col<2;col++)for(int row=0;row<3;row++)v_b[2*(row+3*col)]=col+1;
 double v_x[12];
 for(int z=0;z<12;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 int v_method=0;
 scifort_complex_lstsq_matrix_f64(
  3,
  3,
  2,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond,
  v_method);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+1))<1e-12);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)+1])<1e-12);
}
{ /* qr_complex_matrix.qr_solve */
 double v_af[18];
 for(int z=0;z<18;z++)v_af[z]=-71;
 for(int z=0;z<18;z++)v_af[z]=0;
 for(int z=0;z<3;z++)v_af[2*(z+3*z)]=z+1;
 double v_tau[6];
 for(int z=0;z<6;z++)v_tau[z]=-71;
 for(int z=0;z<6;z++)v_tau[z]=0;
 int v_pivots[3];
 for(int z=0;z<3;z++)v_pivots[z]=-71;
 for(int z=0;z<3;z++)v_pivots[z]=0;
 v_pivots[0]=1;v_pivots[1]=2;v_pivots[2]=3;
 double v_b[12];
 for(int z=0;z<12;z++)v_b[z]=-71;
 for(int z=0;z<12;z++)v_b[z]=0;
 for(int col=0;col<2;col++)for(int row=0;row<3;row++)v_b[2*(row+3*col)]=col+1;
 double v_x[12];
 for(int z=0;z<12;z++)v_x[z]=-71;
 int v_status=-71;
 int v_want_rank=1;
 int v_rank=-71;
 int v_has_rcond=0;
 double v_rcond=-7;
 scifort_complex_qr_solve_matrix_f64(
  3,
  3,
  3,
  3,
  2,
  v_af,
  v_tau,
  v_pivots,
  v_b,
  v_x,
  &v_status,
  v_want_rank,
  &v_rank,
  v_has_rcond,
  v_rcond);
 CHECK(v_status==0);
 CHECK(v_rank==3);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+1))<1e-12);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)+1])<1e-12);
}
return 0;}
