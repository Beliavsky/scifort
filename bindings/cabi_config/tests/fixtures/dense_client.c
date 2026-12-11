/* SPDX-License-Identifier: MIT */
#include "scifort_generated_dense_real.h"
#include "scifort_generated_dense_real_matrix.h"
#include "scifort_generated_det_inv_real.h"
#include "scifort_generated_dense_complex.h"
#include "scifort_generated_dense_complex_matrix.h"
#include "scifort_generated_det_inv_complex.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* dense_real.cho_factor */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+2.;
 double v_f[9];
 for(int i=0;i<9;i++)v_f[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_cho_factor_f64(
  3,
  v_a,
  v_f,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_f[1*(i+3*j)]-(i==j?sqrt(i+2.):0.))<1e-12);
}
{ /* dense_real.cho_solve */
 double v_f[9];
 for(int i=0;i<9;i++)v_f[i]=0;
 for(int i=0;i<3;i++)v_f[1*(i+3*i)]=sqrt(i+2.);
 double v_b[3];
 for(int i=0;i<3;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1;
 double v_x[3];
 for(int i=0;i<3;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_cho_solve_vector_f64(
  3,
  v_f,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_real.cholesky */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+2.;
 double v_f[9];
 for(int i=0;i<9;i++)v_f[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_cholesky_f64(
  3,
  v_a,
  v_f,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_f[1*(i+3*j)]-(i==j?sqrt(i+2.):0.))<1e-12);
}
{ /* dense_real.lu_factor */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+2.;
 double v_lu[9];
 for(int i=0;i<9;i++)v_lu[i]=0;
 int v_ipiv[3];
 for(int i=0;i<3;i++)v_ipiv[i]=0;
 int v_status=0;
 scifort_lu_factor_f64(
  3,
  v_a,
  v_lu,
  v_ipiv,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_lu[1*(i+3*j)]-(i==j?i+2.:0.))<1e-12);
 CHECK(v_ipiv[0]==1 && v_ipiv[1]==2 && v_ipiv[2]==3);
}
{ /* dense_real.lu_solve */
 double v_lu[9];
 for(int i=0;i<9;i++)v_lu[i]=0;
 for(int i=0;i<3;i++)v_lu[1*(i+3*i)]=i+2.;
 int v_ipiv[3];
 for(int i=0;i<3;i++)v_ipiv[i]=0;
 v_ipiv[0]=1;v_ipiv[1]=2;v_ipiv[2]=3;
 double v_b[3];
 for(int i=0;i<3;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1;
 double v_x[3];
 for(int i=0;i<3;i++)v_x[i]=0;
 int v_status=0;
 int v_trans=0;
 scifort_lu_solve_vector_f64(
  3,
  v_lu,
  v_ipiv,
  v_b,
  v_x,
  &v_status,
  v_trans);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_real.solve_triangular */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+2.;
 double v_b[3];
 for(int i=0;i<3;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1;
 double v_x[3];
 for(int i=0;i<3;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 int v_trans=0;
 int v_unit_diagonal=0;
 scifort_solve_triangular_vector_f64(
  3,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_lower,
  v_trans,
  v_unit_diagonal);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_real_matrix.cho_solve */
 double v_f[9];
 for(int i=0;i<9;i++)v_f[i]=0;
 for(int i=0;i<3;i++)v_f[1*(i+3*i)]=sqrt(i+2.);
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_cho_solve_matrix_f64(
  3,
  2,
  v_f,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_real_matrix.lu_solve */
 double v_lu[9];
 for(int i=0;i<9;i++)v_lu[i]=0;
 for(int i=0;i<3;i++)v_lu[1*(i+3*i)]=i+2.;
 int v_ipiv[3];
 for(int i=0;i<3;i++)v_ipiv[i]=0;
 v_ipiv[0]=1;v_ipiv[1]=2;v_ipiv[2]=3;
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_trans=0;
 scifort_lu_solve_matrix_f64(
  3,
  2,
  v_lu,
  v_ipiv,
  v_b,
  v_x,
  &v_status,
  v_trans);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_real_matrix.solve_triangular */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+2.;
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[1*(i+3*j)]=j+1;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 int v_trans=0;
 int v_unit_diagonal=0;
 scifort_solve_triangular_matrix_f64(
  3,
  2,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_lower,
  v_trans,
  v_unit_diagonal);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* det_inv_real.det */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+2.;
 double v_value=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_det_f64(
  3,
  v_a,
  &v_value,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 CHECK(fabs(v_value-24)<1e-12);
}
{ /* det_inv_real.inv */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=i+2.;
 double v_inverse[9];
 for(int i=0;i<9;i++)v_inverse[i]=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_inv_f64(
  3,
  v_a,
  v_inverse,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_inverse[1*(i+3*j)]-(i==j?1./(i+2):0.))<1e-12);
}
{ /* dense_complex.cho_factor */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+2.;
 double v_f[18];
 for(int i=0;i<18;i++)v_f[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_complex_cho_factor_f64(
  3,
  v_a,
  v_f,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_f[2*(i+3*j)]-(i==j?sqrt(i+2.):0.))<1e-12);
}
{ /* dense_complex.cho_solve */
 double v_f[18];
 for(int i=0;i<18;i++)v_f[i]=0;
 for(int i=0;i<3;i++)v_f[2*(i+3*i)]=sqrt(i+2.);
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_complex_cho_solve_vector_f64(
  3,
  v_f,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_complex.cholesky */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+2.;
 double v_f[18];
 for(int i=0;i<18;i++)v_f[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_complex_cholesky_f64(
  3,
  v_a,
  v_f,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_f[2*(i+3*j)]-(i==j?sqrt(i+2.):0.))<1e-12);
}
{ /* dense_complex.lu_factor */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+2.;
 double v_lu[18];
 for(int i=0;i<18;i++)v_lu[i]=0;
 int v_ipiv[3];
 for(int i=0;i<3;i++)v_ipiv[i]=0;
 int v_status=0;
 scifort_complex_lu_factor_f64(
  3,
  v_a,
  v_lu,
  v_ipiv,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_lu[2*(i+3*j)]-(i==j?i+2.:0.))<1e-12);
 CHECK(v_ipiv[0]==1 && v_ipiv[1]==2 && v_ipiv[2]==3);
}
{ /* dense_complex.lu_solve */
 double v_lu[18];
 for(int i=0;i<18;i++)v_lu[i]=0;
 for(int i=0;i<3;i++)v_lu[2*(i+3*i)]=i+2.;
 int v_ipiv[3];
 for(int i=0;i<3;i++)v_ipiv[i]=0;
 v_ipiv[0]=1;v_ipiv[1]=2;v_ipiv[2]=3;
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_trans=0;
 scifort_complex_lu_solve_vector_f64(
  3,
  v_lu,
  v_ipiv,
  v_b,
  v_x,
  &v_status,
  v_trans);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_complex.solve_triangular */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+2.;
 double v_b[6];
 for(int i=0;i<6;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1;
 double v_x[6];
 for(int i=0;i<6;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 int v_trans=0;
 int v_unit_diagonal=0;
 scifort_complex_solve_triangular_vector_f64(
  3,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_lower,
  v_trans,
  v_unit_diagonal);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_complex_matrix.cho_solve */
 double v_f[18];
 for(int i=0;i<18;i++)v_f[i]=0;
 for(int i=0;i<3;i++)v_f[2*(i+3*i)]=sqrt(i+2.);
 double v_b[12];
 for(int i=0;i<12;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1;
 double v_x[12];
 for(int i=0;i<12;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_complex_cho_solve_matrix_f64(
  3,
  2,
  v_f,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_complex_matrix.lu_solve */
 double v_lu[18];
 for(int i=0;i<18;i++)v_lu[i]=0;
 for(int i=0;i<3;i++)v_lu[2*(i+3*i)]=i+2.;
 int v_ipiv[3];
 for(int i=0;i<3;i++)v_ipiv[i]=0;
 v_ipiv[0]=1;v_ipiv[1]=2;v_ipiv[2]=3;
 double v_b[12];
 for(int i=0;i<12;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1;
 double v_x[12];
 for(int i=0;i<12;i++)v_x[i]=0;
 int v_status=0;
 int v_trans=0;
 scifort_complex_lu_solve_matrix_f64(
  3,
  2,
  v_lu,
  v_ipiv,
  v_b,
  v_x,
  &v_status,
  v_trans);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* dense_complex_matrix.solve_triangular */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+2.;
 double v_b[12];
 for(int i=0;i<12;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_b[2*(i+3*j)]=j+1;
 double v_x[12];
 for(int i=0;i<12;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 int v_trans=0;
 int v_unit_diagonal=0;
 scifort_complex_solve_triangular_matrix_f64(
  3,
  2,
  v_a,
  v_b,
  v_x,
  &v_status,
  v_lower,
  v_trans,
  v_unit_diagonal);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-(j+1.)/(i+2))<1e-12);
}
{ /* det_inv_complex.det */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+2.;
 double v_value[2];
 for(int i=0;i<2;i++)v_value[i]=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_complex_det_f64(
  3,
  v_a,
  v_value,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 CHECK(fabs(v_value[0]-24)<1e-12);
 CHECK(v_value[1]==0);
}
{ /* det_inv_complex.inv */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=i+2.;
 double v_inverse[18];
 for(int i=0;i<18;i++)v_inverse[i]=0;
 int v_status=0;
 int v_check_finite=1;
 scifort_complex_inv_f64(
  3,
  v_a,
  v_inverse,
  &v_status,
  v_check_finite);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_inverse[2*(i+3*j)]-(i==j?1./(i+2):0.))<1e-12);
}
return 0;}
