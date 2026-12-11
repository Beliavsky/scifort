/* SPDX-License-Identifier: MIT */
#include "scifort_generated_trigonometric_real.h"
#include "scifort_generated_matrix_equations_real.h"
#include "scifort_generated_riccati_real.h"
#include "scifort_generated_trigonometric_complex.h"
#include "scifort_generated_matrix_equations_complex.h"
#include "scifort_generated_riccati_complex.h"
#include "scifort_generated_matrix_equation_limits.h"
#include "scifort_generated_riccati_limits.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* trigonometric_real.coshm option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.2;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_real_coshm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(cosh(.2)):0.))<3e-9);
}
{ /* trigonometric_real.cosm option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.2;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_real_cosm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(cos(.2)):0.))<3e-9);
}
{ /* trigonometric_real.sinhm option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.2;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_real_sinhm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(sinh(.2)):0.))<3e-9);
}
{ /* trigonometric_real.sinm option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.2;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_real_sinm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(sin(.2)):0.))<3e-9);
}
{ /* trigonometric_real.tanhm option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.2;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_real_tanhm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(tanh(.2)):0.))<3e-9);
}
{ /* trigonometric_real.tanm option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.2;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_real_tanm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(tan(.2)):0.))<3e-9);
}
{ /* matrix_equations_real.solve_continuous_lyapunov option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_method=0;
 scifort_matrix_equations_real_solve_continuous_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(-1.):0.))<3e-9);
}
{ /* matrix_equations_real.solve_continuous_lyapunov option 1 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_method=1;
 scifort_matrix_equations_real_solve_continuous_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(-1.):0.))<3e-9);
}
{ /* matrix_equations_real.solve_continuous_lyapunov option 2 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_method=2;
 scifort_matrix_equations_real_solve_continuous_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(-1.):0.))<3e-9);
}
{ /* matrix_equations_real.solve_discrete_lyapunov option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_method=0;
 scifort_matrix_equations_real_solve_discrete_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(4./3.):0.))<3e-9);
}
{ /* matrix_equations_real.solve_discrete_lyapunov option 1 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_method=1;
 scifort_matrix_equations_real_solve_discrete_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(4./3.):0.))<3e-9);
}
{ /* matrix_equations_real.solve_discrete_lyapunov option 2 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_method=2;
 scifort_matrix_equations_real_solve_discrete_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(4./3.):0.))<3e-9);
}
{ /* matrix_equations_real.solve_sylvester option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=3.;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_method=0;
 scifort_matrix_equations_real_solve_sylvester_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(.2):0.))<3e-9);
}
{ /* matrix_equations_real.solve_sylvester option 1 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=3.;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_method=1;
 scifort_matrix_equations_real_solve_sylvester_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(.2):0.))<3e-9);
}
{ /* matrix_equations_real.solve_sylvester option 2 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=2.;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=3.;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_method=2;
 scifort_matrix_equations_real_solve_sylvester_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(.2):0.))<3e-9);
}
{ /* riccati_real.solve_continuous_are option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_r[9];
 for(int i=0;i<9;i++)v_r[i]=0;
 for(int i=0;i<3;i++)v_r[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_has_e=0;
 double v_e[9];
 for(int i=0;i<9;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[1*(i+3*i)]=1.1;
 int v_has_s=0;
 double v_s[9];
 for(int i=0;i<9;i++)v_s[i]=0;
 for(int i=0;i<3;i++)v_s[1*(i+3*i)]=.01;
 int v_has_max_iter=0;
 int v_max_iter=100;
 int v_has_tol=0;
 double v_tol=1.e-11;
 int v_iterations=0;
 double v_residual=0;
 scifort_riccati_real_solve_continuous_are_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_r,
  v_x,
  &v_status,
  v_has_e,
  v_e,
  v_has_s,
  v_s,
  v_has_max_iter,
  v_max_iter,
  v_has_tol,
  v_tol,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(sqrt(1.25)-.5):0.))<3e-9);
 CHECK(v_iterations>=0 && v_residual<1e-8);
}
{ /* riccati_real.solve_continuous_are option 1 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_r[9];
 for(int i=0;i<9;i++)v_r[i]=0;
 for(int i=0;i<3;i++)v_r[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_has_e=1;
 double v_e[9];
 for(int i=0;i<9;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[1*(i+3*i)]=1.1;
 int v_has_s=1;
 double v_s[9];
 for(int i=0;i<9;i++)v_s[i]=0;
 for(int i=0;i<3;i++)v_s[1*(i+3*i)]=.01;
 int v_has_max_iter=1;
 int v_max_iter=100;
 int v_has_tol=1;
 double v_tol=1.e-11;
 int v_iterations=0;
 double v_residual=0;
 scifort_riccati_real_solve_continuous_are_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_r,
  v_x,
  &v_status,
  v_has_e,
  v_e,
  v_has_s,
  v_s,
  v_has_max_iter,
  v_max_iter,
  v_has_tol,
  v_tol,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int i=0;i<3;i++){double x=v_x[1*(i+3*i)];CHECK(fabs(-1.1*x-pow(1.1*x+.01,2)+1.)<3e-9);}
 CHECK(v_iterations>=0 && v_residual<1e-8);
}
{ /* riccati_real.solve_discrete_are option 0 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_r[9];
 for(int i=0;i<9;i++)v_r[i]=0;
 for(int i=0;i<3;i++)v_r[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_has_e=0;
 double v_e[9];
 for(int i=0;i<9;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[1*(i+3*i)]=1.1;
 int v_has_s=0;
 double v_s[9];
 for(int i=0;i<9;i++)v_s[i]=0;
 for(int i=0;i<3;i++)v_s[1*(i+3*i)]=.01;
 int v_has_max_iter=0;
 int v_max_iter=100;
 int v_has_tol=0;
 double v_tol=1.e-11;
 int v_iterations=0;
 double v_residual=0;
 scifort_riccati_real_solve_discrete_are_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_r,
  v_x,
  &v_status,
  v_has_e,
  v_e,
  v_has_s,
  v_s,
  v_has_max_iter,
  v_max_iter,
  v_has_tol,
  v_tol,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?((.25+sqrt(4.0625))/2.):0.))<3e-9);
 CHECK(v_iterations>=0 && v_residual<1e-8);
}
{ /* riccati_real.solve_discrete_are option 1 */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=-.5;
 double v_b[9];
 for(int i=0;i<9;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[1*(i+3*i)]=1.;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[1*(i+3*i)]=1.;
 double v_r[9];
 for(int i=0;i<9;i++)v_r[i]=0;
 for(int i=0;i<3;i++)v_r[1*(i+3*i)]=1.;
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_has_e=1;
 double v_e[9];
 for(int i=0;i<9;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[1*(i+3*i)]=1.1;
 int v_has_s=1;
 double v_s[9];
 for(int i=0;i<9;i++)v_s[i]=0;
 for(int i=0;i<3;i++)v_s[1*(i+3*i)]=.01;
 int v_has_max_iter=1;
 int v_max_iter=100;
 int v_has_tol=1;
 double v_tol=1.e-11;
 int v_iterations=0;
 double v_residual=0;
 scifort_riccati_real_solve_discrete_are_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_r,
  v_x,
  &v_status,
  v_has_e,
  v_e,
  v_has_s,
  v_s,
  v_has_max_iter,
  v_max_iter,
  v_has_tol,
  v_tol,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int i=0;i<3;i++){double x=v_x[1*(i+3*i)];CHECK(fabs(.25*x-1.21*x-pow(-.5*x+.01,2)/(1.+x)+1.)<3e-9);}
 CHECK(v_iterations>=0 && v_residual<1e-8);
}
{ /* trigonometric_complex.coshm option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.2;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_complex_coshm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(cosh(.2)):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* trigonometric_complex.cosm option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.2;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_complex_cosm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(cos(.2)):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* trigonometric_complex.sinhm option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.2;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_complex_sinhm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(sinh(.2)):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* trigonometric_complex.sinm option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.2;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_complex_sinm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(sin(.2)):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* trigonometric_complex.tanhm option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.2;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_complex_tanhm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(tanh(.2)):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* trigonometric_complex.tanm option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.2;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 scifort_trigonometric_complex_tanm_f64(
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(tan(.2)):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* matrix_equations_complex.solve_continuous_lyapunov option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_method=0;
 scifort_matrix_equations_complex_solve_continuous_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(-1.):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* matrix_equations_complex.solve_continuous_lyapunov option 1 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_method=1;
 scifort_matrix_equations_complex_solve_continuous_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(-1.):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* matrix_equations_complex.solve_continuous_lyapunov option 2 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_method=2;
 scifort_matrix_equations_complex_solve_continuous_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(-1.):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* matrix_equations_complex.solve_discrete_lyapunov option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_method=0;
 scifort_matrix_equations_complex_solve_discrete_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(4./3.):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* matrix_equations_complex.solve_discrete_lyapunov option 1 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_method=1;
 scifort_matrix_equations_complex_solve_discrete_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(4./3.):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* matrix_equations_complex.solve_discrete_lyapunov option 2 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_method=2;
 scifort_matrix_equations_complex_solve_discrete_lyapunov_f64(
  3,
  v_a,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(4./3.):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* matrix_equations_complex.solve_sylvester option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=3.;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_method=0;
 scifort_matrix_equations_complex_solve_sylvester_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(.2):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* matrix_equations_complex.solve_sylvester option 1 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=3.;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_method=1;
 scifort_matrix_equations_complex_solve_sylvester_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(.2):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* matrix_equations_complex.solve_sylvester option 2 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=2.;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=3.;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_method=2;
 scifort_matrix_equations_complex_solve_sylvester_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_x,
  &v_status,
  v_method);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(.2):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
}
{ /* riccati_complex.solve_continuous_are option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1.;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_r[18];
 for(int i=0;i<18;i++)v_r[i]=0;
 for(int i=0;i<3;i++)v_r[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_has_e=0;
 double v_e[18];
 for(int i=0;i<18;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[2*(i+3*i)]=1.1;
 int v_has_s=0;
 double v_s[18];
 for(int i=0;i<18;i++)v_s[i]=0;
 for(int i=0;i<3;i++)v_s[2*(i+3*i)]=.01;
 int v_has_max_iter=0;
 int v_max_iter=100;
 int v_has_tol=0;
 double v_tol=1.e-11;
 int v_iterations=0;
 double v_residual=0;
 scifort_riccati_complex_solve_continuous_are_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_r,
  v_x,
  &v_status,
  v_has_e,
  v_e,
  v_has_s,
  v_s,
  v_has_max_iter,
  v_max_iter,
  v_has_tol,
  v_tol,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(sqrt(1.25)-.5):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
 CHECK(v_iterations>=0 && v_residual<1e-8);
}
{ /* riccati_complex.solve_continuous_are option 1 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1.;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_r[18];
 for(int i=0;i<18;i++)v_r[i]=0;
 for(int i=0;i<3;i++)v_r[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_has_e=1;
 double v_e[18];
 for(int i=0;i<18;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[2*(i+3*i)]=1.1;
 int v_has_s=1;
 double v_s[18];
 for(int i=0;i<18;i++)v_s[i]=0;
 for(int i=0;i<3;i++)v_s[2*(i+3*i)]=.01;
 int v_has_max_iter=1;
 int v_max_iter=100;
 int v_has_tol=1;
 double v_tol=1.e-11;
 int v_iterations=0;
 double v_residual=0;
 scifort_riccati_complex_solve_continuous_are_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_r,
  v_x,
  &v_status,
  v_has_e,
  v_e,
  v_has_s,
  v_s,
  v_has_max_iter,
  v_max_iter,
  v_has_tol,
  v_tol,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int i=0;i<3;i++){double x=v_x[2*(i+3*i)];CHECK(fabs(-1.1*x-pow(1.1*x+.01,2)+1.)<3e-9);}
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
 CHECK(v_iterations>=0 && v_residual<1e-8);
}
{ /* riccati_complex.solve_discrete_are option 0 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1.;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_r[18];
 for(int i=0;i<18;i++)v_r[i]=0;
 for(int i=0;i<3;i++)v_r[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_has_e=0;
 double v_e[18];
 for(int i=0;i<18;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[2*(i+3*i)]=1.1;
 int v_has_s=0;
 double v_s[18];
 for(int i=0;i<18;i++)v_s[i]=0;
 for(int i=0;i<3;i++)v_s[2*(i+3*i)]=.01;
 int v_has_max_iter=0;
 int v_max_iter=100;
 int v_has_tol=0;
 double v_tol=1.e-11;
 int v_iterations=0;
 double v_residual=0;
 scifort_riccati_complex_solve_discrete_are_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_r,
  v_x,
  &v_status,
  v_has_e,
  v_e,
  v_has_s,
  v_s,
  v_has_max_iter,
  v_max_iter,
  v_has_tol,
  v_tol,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?((.25+sqrt(4.0625))/2.):0.))<3e-9);
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
 CHECK(v_iterations>=0 && v_residual<1e-8);
}
{ /* riccati_complex.solve_discrete_are option 1 */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=-.5;
 double v_b[18];
 for(int i=0;i<18;i++)v_b[i]=0;
 for(int i=0;i<3;i++)v_b[2*(i+3*i)]=1.;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 for(int i=0;i<3;i++)v_q[2*(i+3*i)]=1.;
 double v_r[18];
 for(int i=0;i<18;i++)v_r[i]=0;
 for(int i=0;i<3;i++)v_r[2*(i+3*i)]=1.;
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_has_e=1;
 double v_e[18];
 for(int i=0;i<18;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[2*(i+3*i)]=1.1;
 int v_has_s=1;
 double v_s[18];
 for(int i=0;i<18;i++)v_s[i]=0;
 for(int i=0;i<3;i++)v_s[2*(i+3*i)]=.01;
 int v_has_max_iter=1;
 int v_max_iter=100;
 int v_has_tol=1;
 double v_tol=1.e-11;
 int v_iterations=0;
 double v_residual=0;
 scifort_riccati_complex_solve_discrete_are_f64(
  3,
  3,
  v_a,
  v_b,
  v_q,
  v_r,
  v_x,
  &v_status,
  v_has_e,
  v_e,
  v_has_s,
  v_s,
  v_has_max_iter,
  v_max_iter,
  v_has_tol,
  v_tol,
  &v_iterations,
  &v_residual);
 CHECK(v_status==0);
 for(int i=0;i<3;i++){double x=v_x[2*(i+3*i)];CHECK(fabs(.25*x-1.21*x-pow(-.5*x+.01,2)/(1.+x)+1.)<3e-9);}
 for(int i=0;i<9;i++)CHECK(fabs(v_x[2*i+1])<3e-12);
 CHECK(v_iterations>=0 && v_residual<1e-8);
}
{ int value,status;
 scifort_matrix_equation_max_unknowns_i32(&value,&status);
 CHECK(status==0 && value==400);
}
{ int value,status;
 scifort_matrix_equation_schur_max_order_i32(&value,&status);
 CHECK(status==0 && value==40);
}
{ int value,status;
 scifort_riccati_max_states_i32(&value,&status);
 CHECK(status==0 && value==20);
}
{ /* Raw validation preserves all outputs before native execution. */
 double a=-1.,b=1.,q=1.,r=1.,x=-71.,e=1.,s=0.,residual=-71.;
 int status=-71,iterations=-71;
 scifort_riccati_real_solve_continuous_are_f64(1,1,&a,&b,&q,&r,&x,&status,
     2,&e,0,&s,0,0,0,0.,&iterations,&residual);
 CHECK(status==9 && x==-71. && iterations==-71 && residual==-71.);
 scifort_riccati_real_solve_continuous_are_f64(-1,1,&a,&b,&q,&r,&x,&status,
     0,&e,0,&s,0,0,0,0.,&iterations,&residual);
 CHECK(status==9 && x==-71. && iterations==-71 && residual==-71.);
}
{ /* Complex storage has exactly two doubles per element. */
 double a[2]={.2,.1},x[4]={-71.,-71.,-71.,-71.};int status;
 scifort_trigonometric_complex_sinm_f64(1,a,x+1,&status);
 CHECK(status==0 && x[0]==-71. && x[3]==-71.);
 CHECK(fabs(x[1]-sin(.2)*cosh(.1))<3e-12);
 CHECK(fabs(x[2]-cos(.2)*sinh(.1))<3e-12);
 scifort_trigonometric_complex_sinm_f64(-1,a,x+1,&status);
 CHECK(status==9 && x[0]==-71. && x[3]==-71.);
}
puts("Matrix solvers C/C++ clients passed for 22 overloads and 3 constants");
return 0;
}
