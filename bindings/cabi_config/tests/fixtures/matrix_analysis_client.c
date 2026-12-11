/* SPDX-License-Identifier: MIT */
#include "scifort_generated_matrix_functions_real.h"
#include "scifort_generated_matrix_functions_complex.h"
#include "scifort_generated_logarithm_real.h"
#include "scifort_generated_logarithm_complex.h"
#include "scifort_generated_expm_condition_real.h"
#include "scifort_generated_expm_condition_complex.h"
#include "scifort_generated_polar_limits.h"
#include "scifort_generated_frechet_limits.h"
#include "scifort_generated_matrix_function_limits.h"
#include "scifort_generated_logarithm_limits.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* matrix_functions_real.signm */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_has_tol=0;
 double v_tol=0;
 int v_has_max_iter=0;
 int v_max_iter=0;
 int v_iterations=0;
 double v_residual=0;
 scifort_matrix_functions_real_signm_f64(
  3,
  v_a,
  v_x,
  &v_status,
  v_has_tol,
  v_tol,
  v_has_max_iter,
  v_max_iter,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(1.):0.))<3e-9);
 CHECK(v_iterations>=0);
 CHECK(v_residual<1e-8);
}
{ /* matrix_functions_real.sqrtm */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 double v_residual=0;
 scifort_matrix_functions_real_sqrtm_f64(
  3,
  v_a,
  v_x,
  &v_status,
  &v_residual);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(sqrt(2.)):0.))<3e-9);
 CHECK(v_residual<1e-8);
}
{ /* matrix_functions_real.sqrtm_real */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 double v_residual=0;
 scifort_matrix_functions_real_sqrtm_real_f64(
  3,
  v_a,
  v_x,
  &v_status,
  &v_residual);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(sqrt(2.)):0.))<3e-9);
 CHECK(v_residual<1e-8);
}
{ /* matrix_functions_complex.dense_complex_schur */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_t[18];
 for(int i=0;i<18;i++)v_t[i]=0;
 double v_z[18];
 for(int i=0;i<18;i++)v_z[i]=0;
 int v_status=0;
 scifort_matrix_functions_complex_dense_complex_schur_f64(
  3,
  v_a,
  v_t,
  v_z,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_t[2*(i+3*j)]-((i==j)?(2.):0.))<3e-9);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_z[2*(i+3*j)]-((i==j)?(1.):0.))<3e-9);
}
{ /* matrix_functions_complex.dense_inverse */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_inverse[18];
 for(int i=0;i<18;i++)v_inverse[i]=0;
 int v_status=0;
 scifort_matrix_functions_complex_dense_inverse_f64(
  3,
  v_a,
  v_inverse,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_inverse[2*(i+3*j)]-((i==j)?(.5):0.))<3e-9);
}
{ /* matrix_functions_complex.signm */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_has_tol=0;
 double v_tol=0;
 int v_has_max_iter=0;
 int v_max_iter=0;
 int v_iterations=0;
 double v_residual=0;
 scifort_matrix_functions_complex_signm_f64(
  3,
  v_a,
  v_x,
  &v_status,
  v_has_tol,
  v_tol,
  v_has_max_iter,
  v_max_iter,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(1.):0.))<3e-9);
 CHECK(v_iterations>=0);
 CHECK(v_residual<1e-8);
}
{ /* matrix_functions_complex.sqrtm */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 double v_residual=0;
 int v_real_input=0;
 scifort_matrix_functions_complex_sqrtm_f64(
  3,
  v_a,
  v_x,
  &v_status,
  &v_residual,
  v_real_input);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(sqrt(2.)):0.))<3e-9);
 CHECK(v_residual<1e-8);
}
{ /* logarithm_real.fractional_matrix_power */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_t=.5;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 scifort_logarithm_real_fractional_matrix_power_f64(
  3,
  v_a,
  v_t,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(sqrt(2.)):0.))<3e-9);
}
{ /* logarithm_real.fractional_matrix_power_real */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_t=.5;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 scifort_logarithm_real_fractional_matrix_power_real_f64(
  3,
  v_a,
  v_t,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(sqrt(2.)):0.))<3e-9);
}
{ /* logarithm_real.logm */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 double v_residual=0;
 int v_square_roots=0;
 int v_terms=0;
 int v_has_tol=0;
 double v_tol=0;
 int v_has_max_sqrt=0;
 int v_max_sqrt=0;
 int v_has_max_terms=0;
 int v_max_terms=0;
 scifort_logarithm_real_logm_f64(
  3,
  v_a,
  v_x,
  &v_status,
  &v_residual,
  &v_square_roots,
  &v_terms,
  v_has_tol,
  v_tol,
  v_has_max_sqrt,
  v_max_sqrt,
  v_has_max_terms,
  v_max_terms);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(log(2.)):0.))<3e-9);
 CHECK(v_residual<1e-8);
 CHECK(v_square_roots>=0);
 CHECK(v_terms>=0);
}
{ /* logarithm_real.logm_real */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 double v_residual=0;
 scifort_logarithm_real_logm_real_f64(
  3,
  v_a,
  v_x,
  &v_status,
  &v_residual);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(log(2.)):0.))<3e-9);
 CHECK(v_residual<1e-8);
}
{ /* logarithm_complex.fractional_matrix_power */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_t=.5;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_real_input=0;
 scifort_logarithm_complex_fractional_matrix_power_f64(
  3,
  v_a,
  v_t,
  v_x,
  &v_status,
  v_real_input);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(sqrt(2.)):0.))<3e-9);
}
{ /* logarithm_complex.logm */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 double v_residual=0;
 int v_square_roots=0;
 int v_terms=0;
 int v_has_tol=0;
 double v_tol=0;
 int v_has_max_sqrt=0;
 int v_max_sqrt=0;
 int v_has_max_terms=0;
 int v_max_terms=0;
 scifort_logarithm_complex_logm_f64(
  3,
  v_a,
  v_x,
  &v_status,
  &v_residual,
  &v_square_roots,
  &v_terms,
  v_has_tol,
  v_tol,
  v_has_max_sqrt,
  v_max_sqrt,
  v_has_max_terms,
  v_max_terms);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(log(2.)):0.))<3e-9);
 CHECK(v_residual<1e-8);
 CHECK(v_square_roots>=0);
 CHECK(v_terms>=0);
}
{ /* expm_condition_real.expm_cond */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_condition=0;
 int v_status=0;
 int v_has_tol=0;
 double v_tol=0;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 int v_iterations=0;
 scifort_expm_condition_real_expm_cond_f64(
  3,
  v_a,
  &v_condition,
  &v_status,
  v_has_tol,
  v_tol,
  v_has_max_iterations,
  v_max_iterations,
  &v_iterations);
 CHECK(v_status==0);
 CHECK(fabs(v_condition-2.)<3e-9);
 CHECK(v_iterations>=0);
}
{ /* expm_condition_complex.expm_cond */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_condition=0;
 int v_status=0;
 int v_has_tol=0;
 double v_tol=0;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 int v_iterations=0;
 scifort_expm_condition_complex_expm_cond_f64(
  3,
  v_a,
  &v_condition,
  &v_status,
  v_has_tol,
  v_tol,
  v_has_max_iterations,
  v_max_iterations,
  &v_iterations);
 CHECK(v_status==0);
 CHECK(fabs(v_condition-2.)<3e-9);
 CHECK(v_iterations>=0);
}
{ int value,status;
 scifort_polar_max_min_dimension_i32(&value,&status);
 CHECK(status==0 && value==64);
}
{ int value,status;
 scifort_polar_max_max_dimension_i32(&value,&status);
 CHECK(status==0 && value==256);
}
{ int value,status;
 scifort_expm_frechet_max_order_i32(&value,&status);
 CHECK(status==0 && value==48);
}
{ int value,status;
 scifort_matrix_function_max_order_i32(&value,&status);
 CHECK(status==0 && value==40);
}
{ int value,status;
 scifort_logm_max_order_i32(&value,&status);
 CHECK(status==0 && value==40);
}
puts("Matrix analysis C/C++ clients passed for 15 overloads and 5 constants");
return 0;
}
