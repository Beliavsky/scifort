/* SPDX-License-Identifier: MIT */
#include "scifort_generated_banded_real.h"
#include "scifort_generated_banded_real_matrix.h"
#include "scifort_generated_banded_complex.h"
#include "scifort_generated_banded_complex_matrix.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* banded_real.cho_solve_banded */
 double v_cb[12];
 for(int i=0;i<12;i++)v_cb[i]=0;
 for(int i=0;i<4;i++)v_cb[1*(2+3*i)]=sqrt(i+3.);
 double v_b[4];
 for(int i=0;i<4;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)v_b[1*(i+4*j)]=j+1.;
 double v_x[4];
 for(int i=0;i<4;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_cho_solve_banded_vector_f64(
  3,
  4,
  v_cb,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[1*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_real.cholesky_banded */
 double v_ab[12];
 for(int i=0;i<12;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[1*(2+3*i)]=i+3.;
 double v_cb[12];
 for(int i=0;i<12;i++)v_cb[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_cholesky_banded_f64(
  3,
  4,
  v_ab,
  v_cb,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int i=0;i<4;i++)CHECK(fabs(v_cb[1*(2+3*i)]-(sqrt(i+3.)))<2e-14);
}
{ /* banded_real.lu_factor_banded */
 double v_ab[12];
 for(int i=0;i<12;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[1*(1+3*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 double v_lu[16];
 for(int i=0;i<16;i++)v_lu[i]=0;
 int v_ipiv[4];
 for(int i=0;i<4;i++)v_ipiv[i]=0;
 int v_status=0;
 scifort_lu_factor_banded_f64(
  3,
  4,
  4,
  v_ab,
  v_lower,
  v_upper,
  v_lu,
  v_ipiv,
  &v_status);
 CHECK(v_status==0);
 for(int i=0;i<4;i++)CHECK(fabs(v_lu[1*(2+4*i)]-(i+3.))<2e-14);
 for(int i=0;i<4;i++)CHECK(v_ipiv[i]==i+1);
}
{ /* banded_real.lu_solve_banded */
 double v_lu[16];
 for(int i=0;i<16;i++)v_lu[i]=0;
 for(int i=0;i<4;i++)v_lu[1*(2+4*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 int v_ipiv[4];
 for(int i=0;i<4;i++)v_ipiv[i]=0;
 for(int i=0;i<4;i++)v_ipiv[i]=i+1;
 double v_b[4];
 for(int i=0;i<4;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)v_b[1*(i+4*j)]=j+1.;
 double v_x[4];
 for(int i=0;i<4;i++)v_x[i]=0;
 int v_status=0;
 int v_trans=0;
 scifort_lu_solve_banded_vector_f64(
  4,
  4,
  v_lu,
  v_lower,
  v_upper,
  v_ipiv,
  v_b,
  v_x,
  &v_status,
  v_trans);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[1*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_real.solve_banded */
 double v_ab[12];
 for(int i=0;i<12;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[1*(1+3*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 double v_b[4];
 for(int i=0;i<4;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)v_b[1*(i+4*j)]=j+1.;
 double v_x[4];
 for(int i=0;i<4;i++)v_x[i]=0;
 int v_status=0;
 scifort_solve_banded_vector_f64(
  3,
  4,
  v_ab,
  v_lower,
  v_upper,
  v_b,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[1*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_real.solveh_banded */
 double v_ab[12];
 for(int i=0;i<12;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[1*(2+3*i)]=i+3.;
 double v_b[4];
 for(int i=0;i<4;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)v_b[1*(i+4*j)]=j+1.;
 double v_x[4];
 for(int i=0;i<4;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_solveh_banded_vector_f64(
  3,
  4,
  v_ab,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[1*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_real_matrix.cho_solve_banded */
 double v_cb[12];
 for(int i=0;i<12;i++)v_cb[i]=0;
 for(int i=0;i<4;i++)v_cb[1*(2+3*i)]=sqrt(i+3.);
 double v_b[8];
 for(int i=0;i<8;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)v_b[1*(i+4*j)]=j+1.;
 double v_x[8];
 for(int i=0;i<8;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_cho_solve_banded_matrix_f64(
  3,
  4,
  2,
  v_cb,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[1*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_real_matrix.lu_solve_banded */
 double v_lu[16];
 for(int i=0;i<16;i++)v_lu[i]=0;
 for(int i=0;i<4;i++)v_lu[1*(2+4*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 int v_ipiv[4];
 for(int i=0;i<4;i++)v_ipiv[i]=0;
 for(int i=0;i<4;i++)v_ipiv[i]=i+1;
 double v_b[8];
 for(int i=0;i<8;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)v_b[1*(i+4*j)]=j+1.;
 double v_x[8];
 for(int i=0;i<8;i++)v_x[i]=0;
 int v_status=0;
 int v_trans=0;
 scifort_lu_solve_banded_matrix_f64(
  4,
  4,
  2,
  v_lu,
  v_lower,
  v_upper,
  v_ipiv,
  v_b,
  v_x,
  &v_status,
  v_trans);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[1*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_real_matrix.solve_banded */
 double v_ab[12];
 for(int i=0;i<12;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[1*(1+3*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 double v_b[8];
 for(int i=0;i<8;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)v_b[1*(i+4*j)]=j+1.;
 double v_x[8];
 for(int i=0;i<8;i++)v_x[i]=0;
 int v_status=0;
 scifort_solve_banded_matrix_f64(
  3,
  4,
  2,
  v_ab,
  v_lower,
  v_upper,
  v_b,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[1*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_real_matrix.solveh_banded */
 double v_ab[12];
 for(int i=0;i<12;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[1*(2+3*i)]=i+3.;
 double v_b[8];
 for(int i=0;i<8;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)v_b[1*(i+4*j)]=j+1.;
 double v_x[8];
 for(int i=0;i<8;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_solveh_banded_matrix_f64(
  3,
  4,
  2,
  v_ab,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[1*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_complex.cho_solve_banded */
 double v_cb[24];
 for(int i=0;i<24;i++)v_cb[i]=0;
 for(int i=0;i<4;i++)v_cb[2*(2+3*i)]=sqrt(i+3.);
 double v_b[8];
 for(int i=0;i<8;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)v_b[2*(i+4*j)]=j+1.;
 double v_x[8];
 for(int i=0;i<8;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_complex_cho_solve_banded_vector_f64(
  3,
  4,
  v_cb,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[2*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_complex.cholesky_banded */
 double v_ab[24];
 for(int i=0;i<24;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[2*(2+3*i)]=i+3.;
 double v_cb[24];
 for(int i=0;i<24;i++)v_cb[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_complex_cholesky_banded_f64(
  3,
  4,
  v_ab,
  v_cb,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int i=0;i<4;i++)CHECK(fabs(v_cb[2*(2+3*i)]-(sqrt(i+3.)))<2e-14);
}
{ /* banded_complex.lu_factor_banded */
 double v_ab[24];
 for(int i=0;i<24;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[2*(1+3*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 double v_lu[32];
 for(int i=0;i<32;i++)v_lu[i]=0;
 int v_ipiv[4];
 for(int i=0;i<4;i++)v_ipiv[i]=0;
 int v_status=0;
 scifort_complex_lu_factor_banded_f64(
  3,
  4,
  4,
  v_ab,
  v_lower,
  v_upper,
  v_lu,
  v_ipiv,
  &v_status);
 CHECK(v_status==0);
 for(int i=0;i<4;i++)CHECK(fabs(v_lu[2*(2+4*i)]-(i+3.))<2e-14);
 for(int i=0;i<4;i++)CHECK(v_ipiv[i]==i+1);
}
{ /* banded_complex.lu_solve_banded */
 double v_lu[32];
 for(int i=0;i<32;i++)v_lu[i]=0;
 for(int i=0;i<4;i++)v_lu[2*(2+4*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 int v_ipiv[4];
 for(int i=0;i<4;i++)v_ipiv[i]=0;
 for(int i=0;i<4;i++)v_ipiv[i]=i+1;
 double v_b[8];
 for(int i=0;i<8;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)v_b[2*(i+4*j)]=j+1.;
 double v_x[8];
 for(int i=0;i<8;i++)v_x[i]=0;
 int v_status=0;
 int v_trans=0;
 scifort_complex_lu_solve_banded_vector_f64(
  4,
  4,
  v_lu,
  v_lower,
  v_upper,
  v_ipiv,
  v_b,
  v_x,
  &v_status,
  v_trans);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[2*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_complex.solve_banded */
 double v_ab[24];
 for(int i=0;i<24;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[2*(1+3*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 double v_b[8];
 for(int i=0;i<8;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)v_b[2*(i+4*j)]=j+1.;
 double v_x[8];
 for(int i=0;i<8;i++)v_x[i]=0;
 int v_status=0;
 scifort_complex_solve_banded_vector_f64(
  3,
  4,
  v_ab,
  v_lower,
  v_upper,
  v_b,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[2*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_complex.solveh_banded */
 double v_ab[24];
 for(int i=0;i<24;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[2*(2+3*i)]=i+3.;
 double v_b[8];
 for(int i=0;i<8;i++)v_b[i]=0;
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)v_b[2*(i+4*j)]=j+1.;
 double v_x[8];
 for(int i=0;i<8;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_complex_solveh_banded_vector_f64(
  3,
  4,
  v_ab,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<1;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[2*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_complex_matrix.cho_solve_banded */
 double v_cb[24];
 for(int i=0;i<24;i++)v_cb[i]=0;
 for(int i=0;i<4;i++)v_cb[2*(2+3*i)]=sqrt(i+3.);
 double v_b[16];
 for(int i=0;i<16;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)v_b[2*(i+4*j)]=j+1.;
 double v_x[16];
 for(int i=0;i<16;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_complex_cho_solve_banded_matrix_f64(
  3,
  4,
  2,
  v_cb,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[2*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_complex_matrix.lu_solve_banded */
 double v_lu[32];
 for(int i=0;i<32;i++)v_lu[i]=0;
 for(int i=0;i<4;i++)v_lu[2*(2+4*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 int v_ipiv[4];
 for(int i=0;i<4;i++)v_ipiv[i]=0;
 for(int i=0;i<4;i++)v_ipiv[i]=i+1;
 double v_b[16];
 for(int i=0;i<16;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)v_b[2*(i+4*j)]=j+1.;
 double v_x[16];
 for(int i=0;i<16;i++)v_x[i]=0;
 int v_status=0;
 int v_trans=0;
 scifort_complex_lu_solve_banded_matrix_f64(
  4,
  4,
  2,
  v_lu,
  v_lower,
  v_upper,
  v_ipiv,
  v_b,
  v_x,
  &v_status,
  v_trans);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[2*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_complex_matrix.solve_banded */
 double v_ab[24];
 for(int i=0;i<24;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[2*(1+3*i)]=i+3.;
 int v_lower=1;
 int v_upper=1;
 double v_b[16];
 for(int i=0;i<16;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)v_b[2*(i+4*j)]=j+1.;
 double v_x[16];
 for(int i=0;i<16;i++)v_x[i]=0;
 int v_status=0;
 scifort_complex_solve_banded_matrix_f64(
  3,
  4,
  2,
  v_ab,
  v_lower,
  v_upper,
  v_b,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[2*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
{ /* banded_complex_matrix.solveh_banded */
 double v_ab[24];
 for(int i=0;i<24;i++)v_ab[i]=0;
 for(int i=0;i<4;i++)v_ab[2*(2+3*i)]=i+3.;
 double v_b[16];
 for(int i=0;i<16;i++)v_b[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)v_b[2*(i+4*j)]=j+1.;
 double v_x[16];
 for(int i=0;i<16;i++)v_x[i]=0;
 int v_status=0;
 int v_lower=0;
 scifort_complex_solveh_banded_matrix_f64(
  3,
  4,
  2,
  v_ab,
  v_b,
  v_x,
  &v_status,
  v_lower);
 CHECK(v_status==0);
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)CHECK(fabs(v_x[2*(i+4*j)]-(j+1.)/(i+3.))<2e-14);
}
puts("Banded C/C++ clients passed for 20 overloads");
return 0;
}
