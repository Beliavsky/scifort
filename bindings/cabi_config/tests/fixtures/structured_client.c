/* SPDX-License-Identifier: MIT */
#include "scifort_generated_toeplitz_rr.h"
#include "scifort_generated_toeplitz_rr_matrix.h"
#include "scifort_generated_toeplitz_rc.h"
#include "scifort_generated_toeplitz_rc_matrix.h"
#include "scifort_generated_toeplitz_cr.h"
#include "scifort_generated_toeplitz_cr_matrix.h"
#include "scifort_generated_toeplitz_cc.h"
#include "scifort_generated_toeplitz_cc_matrix.h"
#include "scifort_generated_tridiagonal_eigen.h"
#include "scifort_generated_banded_eigen_real.h"
#include "scifort_generated_banded_eigen_complex.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* toeplitz_rr.solve_toeplitz */
 double v_c[3];
 for(int i=0;i<3;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_b[3];
 for(int i=0;i<3;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1.;
 double v_x[3];
 for(int i=0;i<3;i++)v_x[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[3];
 for(int i=0;i<3;i++)v_r[i]=0;
 v_r[0]=99.;
 int v_check_finite=1;
 int v_used_dense=0;
 scifort_toeplitz_rr_solve_toeplitz_f64(
  3,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_has_row,
  v_r,
  v_check_finite,
  &v_used_dense);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/2)<2e-14);
 CHECK(v_used_dense==0);
}
{ /* toeplitz_rr.toeplitz */
 double v_c[3];
 for(int i=0;i<3;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_t[12];
 for(int i=0;i<12;i++)v_t[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[4];
 for(int i=0;i<4;i++)v_r[i]=0;
 v_r[0]=99.;
 scifort_toeplitz_rr_toeplitz_f64(
  3,
  4,
  v_c,
  v_t,
  &v_status,
  v_has_row,
  v_r);
 CHECK(v_status==0);
 for(int j=0;j<4;j++)for(int i=0;i<3;i++)CHECK(v_t[1*(i+3*j)]==((i==j)?2.:0.));
}
{ /* toeplitz_rr_matrix.solve_toeplitz */
 double v_c[3];
 for(int i=0;i<3;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1.;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[3];
 for(int i=0;i<3;i++)v_r[i]=0;
 v_r[0]=99.;
 int v_check_finite=1;
 int v_used_dense=0;
 scifort_toeplitz_rr_matrix_solve_toeplitz_f64(
  3,
  2,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_has_row,
  v_r,
  v_check_finite,
  &v_used_dense);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/2)<2e-14);
 CHECK(v_used_dense==0);
}
{ /* toeplitz_rc.solve_toeplitz */
 double v_c[3];
 for(int i=0;i<3;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1.;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[3];
 for(int i=0;i<3;i++)v_r[i]=0;
 v_r[0]=99.;
 int v_check_finite=1;
 int v_used_dense=0;
 scifort_toeplitz_rc_solve_toeplitz_f64(
  3,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_has_row,
  v_r,
  v_check_finite,
  &v_used_dense);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/2)<2e-14);
 CHECK(v_used_dense==0);
}
{ /* toeplitz_rc_matrix.solve_toeplitz */
 double v_c[3];
 for(int i=0;i<3;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_b[12];
 for(int i=0;i<12;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1.;
 double v_x[12];
 for(int i=0;i<12;i++)v_x[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[3];
 for(int i=0;i<3;i++)v_r[i]=0;
 v_r[0]=99.;
 int v_check_finite=1;
 int v_used_dense=0;
 scifort_toeplitz_rc_matrix_solve_toeplitz_f64(
  3,
  2,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_has_row,
  v_r,
  v_check_finite,
  &v_used_dense);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/2)<2e-14);
 CHECK(v_used_dense==0);
}
{ /* toeplitz_cr.solve_toeplitz */
 double v_c[6];
 for(int i=0;i<6;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_b[3];
 for(int i=0;i<3;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1.;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[6];
 for(int i=0;i<6;i++)v_r[i]=0;
 v_r[0]=99.;
 int v_check_finite=1;
 int v_used_dense=0;
 scifort_toeplitz_cr_solve_toeplitz_f64(
  3,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_has_row,
  v_r,
  v_check_finite,
  &v_used_dense);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/2)<2e-14);
 CHECK(v_used_dense==0);
}
{ /* toeplitz_cr_matrix.solve_toeplitz */
 double v_c[6];
 for(int i=0;i<6;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1.;
 double v_x[12];
 for(int i=0;i<12;i++)v_x[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[6];
 for(int i=0;i<6;i++)v_r[i]=0;
 v_r[0]=99.;
 int v_check_finite=1;
 int v_used_dense=0;
 scifort_toeplitz_cr_matrix_solve_toeplitz_f64(
  3,
  2,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_has_row,
  v_r,
  v_check_finite,
  &v_used_dense);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/2)<2e-14);
 CHECK(v_used_dense==0);
}
{ /* toeplitz_cc.solve_toeplitz */
 double v_c[6];
 for(int i=0;i<6;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1.;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[6];
 for(int i=0;i<6;i++)v_r[i]=0;
 v_r[0]=99.;
 int v_check_finite=1;
 int v_used_dense=0;
 scifort_toeplitz_cc_solve_toeplitz_f64(
  3,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_has_row,
  v_r,
  v_check_finite,
  &v_used_dense);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/2)<2e-14);
 CHECK(v_used_dense==0);
}
{ /* toeplitz_cc.toeplitz */
 double v_c[6];
 for(int i=0;i<6;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_t[24];
 for(int i=0;i<24;i++)v_t[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[8];
 for(int i=0;i<8;i++)v_r[i]=0;
 v_r[0]=99.;
 scifort_toeplitz_cc_toeplitz_f64(
  3,
  4,
  v_c,
  v_t,
  &v_status,
  v_has_row,
  v_r);
 CHECK(v_status==0);
 for(int j=0;j<4;j++)for(int i=0;i<3;i++)CHECK(v_t[2*(i+3*j)]==((i==j)?2.:0.));
}
{ /* toeplitz_cc_matrix.solve_toeplitz */
 double v_c[6];
 for(int i=0;i<6;i++)v_c[i]=0;
 v_c[0]=2.;
 double v_b[12];
 for(int i=0;i<12;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1.;
 double v_x[12];
 for(int i=0;i<12;i++)v_x[i]=0;
 int v_status=0;
 int v_has_row=1;
 double v_r[6];
 for(int i=0;i<6;i++)v_r[i]=0;
 v_r[0]=99.;
 int v_check_finite=1;
 int v_used_dense=0;
 scifort_toeplitz_cc_matrix_solve_toeplitz_f64(
  3,
  2,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_has_row,
  v_r,
  v_check_finite,
  &v_used_dense);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/2)<2e-14);
 CHECK(v_used_dense==0);
}
{ /* tridiagonal_eigen.eigh_tridiagonal */
 double v_d[3];
 for(int i=0;i<3;i++)v_d[i]=0;
 for(int i=0;i<3;i++)v_d[i]=i+2.;
 double v_e[2];
 for(int i=0;i<2;i++)v_e[i]=0;
 double v_w[3];
 for(int i=0;i<3;i++)v_w[i]=0;
 int v_status=0;
 int v_want_z=1;
 double v_z[9];
 for(int i=0;i<9;i++)v_z[i]=0;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 int v_has_subset_index=0;
 int v_subset_by_index[2];
 for(int i=0;i<2;i++)v_subset_by_index[i]=0;
 int v_has_subset_value=0;
 double v_subset_by_value[2];
 for(int i=0;i<2;i++)v_subset_by_value[i]=0;
 int v_num_selected=0;
 int v_has_tol=0;
 int v_tol=0;
 int v_eigenvector_method=0;
 scifort_tridiagonal_eigen_eigh_tridiagonal_f64(
  3,
  2,
  3,
  3,
  2,
  2,
  v_d,
  v_e,
  v_w,
  &v_status,
  v_want_z,
  v_z,
  v_has_max_iterations,
  v_max_iterations,
  v_has_subset_index,
  v_subset_by_index,
  v_has_subset_value,
  v_subset_by_value,
  &v_num_selected,
  v_has_tol,
  v_tol,
  v_eigenvector_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(v_w[i]==i+2.);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_z[1*(i+3*j)])==((i==j)?1.:0.));
 CHECK(v_num_selected==3);
}
{ /* tridiagonal_eigen.eigvalsh_tridiagonal */
 double v_d[3];
 for(int i=0;i<3;i++)v_d[i]=0;
 for(int i=0;i<3;i++)v_d[i]=i+2.;
 double v_e[2];
 for(int i=0;i<2;i++)v_e[i]=0;
 double v_w[3];
 for(int i=0;i<3;i++)v_w[i]=0;
 int v_status=0;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 int v_has_subset_index=0;
 int v_subset_by_index[2];
 for(int i=0;i<2;i++)v_subset_by_index[i]=0;
 int v_has_subset_value=0;
 double v_subset_by_value[2];
 for(int i=0;i<2;i++)v_subset_by_value[i]=0;
 int v_num_selected=0;
 int v_has_tol=0;
 int v_tol=0;
 scifort_tridiagonal_eigen_eigvalsh_tridiagonal_f64(
  3,
  2,
  3,
  2,
  2,
  v_d,
  v_e,
  v_w,
  &v_status,
  v_has_max_iterations,
  v_max_iterations,
  v_has_subset_index,
  v_subset_by_index,
  v_has_subset_value,
  v_subset_by_value,
  &v_num_selected,
  v_has_tol,
  v_tol);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(v_w[i]==i+2.);
 CHECK(v_num_selected==3);
}
{ /* banded_eigen_real.eig_banded */
 double v_ab[6];
 for(int i=0;i<6;i++)v_ab[i]=0;
 for(int i=0;i<3;i++)v_ab[1*(1+2*i)]=i+2.;
 double v_w[3];
 for(int i=0;i<3;i++)v_w[i]=0;
 int v_status=0;
 int v_want_z=1;
 double v_z[9];
 for(int i=0;i<9;i++)v_z[i]=0;
 int v_lower=0;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 int v_has_subset_index=0;
 int v_subset_by_index[2];
 for(int i=0;i<2;i++)v_subset_by_index[i]=0;
 int v_has_subset_value=0;
 double v_subset_by_value[2];
 for(int i=0;i<2;i++)v_subset_by_value[i]=0;
 int v_num_selected=0;
 int v_has_tol=0;
 int v_tol=0;
 int v_method=0;
 scifort_banded_eigen_real_eig_banded_f64(
  2,
  3,
  3,
  3,
  2,
  2,
  v_ab,
  v_w,
  &v_status,
  v_want_z,
  v_z,
  v_lower,
  v_has_max_iterations,
  v_max_iterations,
  v_has_subset_index,
  v_subset_by_index,
  v_has_subset_value,
  v_subset_by_value,
  &v_num_selected,
  v_has_tol,
  v_tol,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(v_w[i]==i+2.);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_z[1*(i+3*j)])==((i==j)?1.:0.));
 CHECK(v_num_selected==3);
}
{ /* banded_eigen_real.eigvals_banded */
 double v_ab[6];
 for(int i=0;i<6;i++)v_ab[i]=0;
 for(int i=0;i<3;i++)v_ab[1*(1+2*i)]=i+2.;
 double v_w[3];
 for(int i=0;i<3;i++)v_w[i]=0;
 int v_status=0;
 int v_lower=0;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 int v_has_subset_index=0;
 int v_subset_by_index[2];
 for(int i=0;i<2;i++)v_subset_by_index[i]=0;
 int v_has_subset_value=0;
 double v_subset_by_value[2];
 for(int i=0;i<2;i++)v_subset_by_value[i]=0;
 int v_num_selected=0;
 int v_has_tol=0;
 int v_tol=0;
 int v_method=0;
 scifort_banded_eigen_real_eigvals_banded_f64(
  2,
  3,
  3,
  2,
  2,
  v_ab,
  v_w,
  &v_status,
  v_lower,
  v_has_max_iterations,
  v_max_iterations,
  v_has_subset_index,
  v_subset_by_index,
  v_has_subset_value,
  v_subset_by_value,
  &v_num_selected,
  v_has_tol,
  v_tol,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(v_w[i]==i+2.);
 CHECK(v_num_selected==3);
}
{ /* banded_eigen_complex.eig_banded */
 double v_ab[12];
 for(int i=0;i<12;i++)v_ab[i]=0;
 for(int i=0;i<3;i++)v_ab[2*(1+2*i)]=i+2.;
 double v_w[3];
 for(int i=0;i<3;i++)v_w[i]=0;
 int v_status=0;
 int v_want_z=1;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_lower=0;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 int v_has_subset_index=0;
 int v_subset_by_index[2];
 for(int i=0;i<2;i++)v_subset_by_index[i]=0;
 int v_has_subset_value=0;
 double v_subset_by_value[2];
 for(int i=0;i<2;i++)v_subset_by_value[i]=0;
 int v_num_selected=0;
 int v_has_tol=0;
 int v_tol=0;
 int v_method=0;
 scifort_banded_eigen_complex_eig_banded_f64(
  2,
  3,
  3,
  3,
  2,
  2,
  v_ab,
  v_w,
  &v_status,
  v_want_z,
  v_z,
  v_lower,
  v_has_max_iterations,
  v_max_iterations,
  v_has_subset_index,
  v_subset_by_index,
  v_has_subset_value,
  v_subset_by_value,
  &v_num_selected,
  v_has_tol,
  v_tol,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(v_w[i]==i+2.);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_z[2*(i+3*j)])==((i==j)?1.:0.));
 CHECK(v_num_selected==3);
}
{ /* banded_eigen_complex.eigvals_banded */
 double v_ab[12];
 for(int i=0;i<12;i++)v_ab[i]=0;
 for(int i=0;i<3;i++)v_ab[2*(1+2*i)]=i+2.;
 double v_w[3];
 for(int i=0;i<3;i++)v_w[i]=0;
 int v_status=0;
 int v_lower=0;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 int v_has_subset_index=0;
 int v_subset_by_index[2];
 for(int i=0;i<2;i++)v_subset_by_index[i]=0;
 int v_has_subset_value=0;
 double v_subset_by_value[2];
 for(int i=0;i<2;i++)v_subset_by_value[i]=0;
 int v_num_selected=0;
 int v_has_tol=0;
 int v_tol=0;
 int v_method=0;
 scifort_banded_eigen_complex_eigvals_banded_f64(
  2,
  3,
  3,
  2,
  2,
  v_ab,
  v_w,
  &v_status,
  v_lower,
  v_has_max_iterations,
  v_max_iterations,
  v_has_subset_index,
  v_subset_by_index,
  v_has_subset_value,
  v_subset_by_value,
  &v_num_selected,
  v_has_tol,
  v_tol,
  v_method);
 CHECK(v_status==0);
 for(int i=0;i<3;i++)CHECK(v_w[i]==i+2.);
 CHECK(v_num_selected==3);
}
puts("Structured C/C++ clients passed for 16 overloads");
return 0;
}
