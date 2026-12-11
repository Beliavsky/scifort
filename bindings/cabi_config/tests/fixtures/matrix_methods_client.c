/* SPDX-License-Identifier: MIT */
#include "scifort_generated_hessenberg_real.h"
#include "scifort_generated_hessenberg_complex.h"
#include "scifort_generated_polar_real.h"
#include "scifort_generated_polar_complex.h"
#include "scifort_generated_pinvh_real.h"
#include "scifort_generated_pinvh_real_batch.h"
#include "scifort_generated_pinvh_complex.h"
#include "scifort_generated_pinvh_complex_batch.h"
#include "scifort_generated_expm_real.h"
#include "scifort_generated_expm_real_batch.h"
#include "scifort_generated_expm_complex.h"
#include "scifort_generated_expm_complex_batch.h"
#include "scifort_generated_expm_frechet_real.h"
#include "scifort_generated_expm_frechet_complex.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* hessenberg_real.hessenberg */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.1*(i+1);
 double v_h[9];
 for(int i=0;i<9;i++)v_h[i]=0;
 int v_status=0;
 int v_want_q=1;
 double v_q[9];
 for(int i=0;i<9;i++)v_q[i]=0;
 scifort_hessenberg_real_f64(
  3,
  v_a,
  v_h,
  &v_status,
  v_want_q,
  v_q);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_h[1*(i+3*j)]-((i==j)?(.1*(i+1)):0.))<3e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_q[1*(i+3*j)]-((i==j)?(1.):0.))<3e-12);
}
{ /* hessenberg_complex.hessenberg */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.1*(i+1);
 double v_h[18];
 for(int i=0;i<18;i++)v_h[i]=0;
 int v_status=0;
 int v_want_q=1;
 double v_q[18];
 for(int i=0;i<18;i++)v_q[i]=0;
 scifort_hessenberg_complex_f64(
  3,
  v_a,
  v_h,
  &v_status,
  v_want_q,
  v_q);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_h[2*(i+3*j)]-((i==j)?(.1*(i+1)):0.))<3e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_q[2*(i+3*j)]-((i==j)?(1.):0.))<3e-12);
}
{ /* polar_real.polar */
 double v_a[12];
 for(int i=0;i<12;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+4*i)]=.1*(i+1);
 double v_u[12];
 for(int i=0;i<12;i++)v_u[i]=0;
 double v_p[9];
 for(int i=0;i<9;i++)v_p[i]=0;
 int v_status=0;
 int v_side=0;
 double v_residual=0;
 double v_orthogonality=0;
 int v_has_max_sweeps=0;
 int v_max_sweeps=0;
 scifort_polar_real_f64(
  4,
  3,
  3,
  v_a,
  v_u,
  v_p,
  &v_status,
  v_side,
  &v_residual,
  &v_orthogonality,
  v_has_max_sweeps,
  v_max_sweeps);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<4;i++)CHECK(fabs(v_u[1*(i+4*j)]-((i==j)?(1.):0.))<3e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_p[1*(i+3*j)]-((i==j)?(.1*(i+1)):0.))<3e-12);
 CHECK(v_residual<1e-10);
 CHECK(v_orthogonality<1e-10);
}
{ /* polar_complex.polar */
 double v_a[24];
 for(int i=0;i<24;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+4*i)]=.1*(i+1);
 double v_u[24];
 for(int i=0;i<24;i++)v_u[i]=0;
 double v_p[18];
 for(int i=0;i<18;i++)v_p[i]=0;
 int v_status=0;
 int v_side=0;
 double v_residual=0;
 double v_orthogonality=0;
 int v_has_max_sweeps=0;
 int v_max_sweeps=0;
 scifort_polar_complex_f64(
  4,
  3,
  3,
  v_a,
  v_u,
  v_p,
  &v_status,
  v_side,
  &v_residual,
  &v_orthogonality,
  v_has_max_sweeps,
  v_max_sweeps);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<4;i++)CHECK(fabs(v_u[2*(i+4*j)]-((i==j)?(1.):0.))<3e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_p[2*(i+3*j)]-((i==j)?(.1*(i+1)):0.))<3e-12);
 CHECK(v_residual<1e-10);
 CHECK(v_orthogonality<1e-10);
}
{ /* pinvh_real.pinvh */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.1*(i+1);
 double v_inverse[9];
 for(int i=0;i<9;i++)v_inverse[i]=0;
 int v_status=0;
 int v_rank=0;
 int v_has_atol=0;
 double v_atol=0;
 int v_has_rtol=0;
 double v_rtol=0;
 int v_lower=1;
 int v_check_finite=1;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 scifort_pinvh_real_f64(
  3,
  v_a,
  v_inverse,
  &v_status,
  &v_rank,
  v_has_atol,
  v_atol,
  v_has_rtol,
  v_rtol,
  v_lower,
  v_check_finite,
  v_has_max_iterations,
  v_max_iterations);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_inverse[1*(i+3*j)]-((i==j)?(1./(.1*(i+1))):0.))<3e-12);
 CHECK(v_rank==3);
}
{ /* pinvh_real_batch.pinvh */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_a[1*(j+2*(i+3*i))]=.1*(i+1);
 double v_inverse[18];
 for(int i=0;i<18;i++)v_inverse[i]=0;
 int v_status=0;
 int v_rank[2];
 for(int i=0;i<2;i++)v_rank[i]=0;
 int v_has_atol=0;
 double v_atol=0;
 int v_has_rtol=0;
 double v_rtol=0;
 int v_lower=1;
 int v_check_finite=1;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 scifort_pinvh_real_batch_f64(
  2,
  3,
  v_a,
  v_inverse,
  &v_status,
  v_rank,
  v_has_atol,
  v_atol,
  v_has_rtol,
  v_rtol,
  v_lower,
  v_check_finite,
  v_has_max_iterations,
  v_max_iterations);
 CHECK(v_status==0);
 for(int k=0;k<2;k++)for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_inverse[1*(k+2*(i+3*j))]-((i==j)?(1./(.1*(i+1))):0.))<3e-12);
 for(int i=0;i<2;i++)CHECK(v_rank[i]==3);
}
{ /* pinvh_complex.pinvh */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.1*(i+1);
 double v_inverse[18];
 for(int i=0;i<18;i++)v_inverse[i]=0;
 int v_status=0;
 int v_rank=0;
 int v_has_atol=0;
 double v_atol=0;
 int v_has_rtol=0;
 double v_rtol=0;
 int v_lower=1;
 int v_check_finite=1;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 scifort_pinvh_complex_f64(
  3,
  v_a,
  v_inverse,
  &v_status,
  &v_rank,
  v_has_atol,
  v_atol,
  v_has_rtol,
  v_rtol,
  v_lower,
  v_check_finite,
  v_has_max_iterations,
  v_max_iterations);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_inverse[2*(i+3*j)]-((i==j)?(1./(.1*(i+1))):0.))<3e-12);
 CHECK(v_rank==3);
}
{ /* pinvh_complex_batch.pinvh */
 double v_a[36];
 for(int i=0;i<36;i++)v_a[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_a[2*(j+2*(i+3*i))]=.1*(i+1);
 double v_inverse[36];
 for(int i=0;i<36;i++)v_inverse[i]=0;
 int v_status=0;
 int v_rank[2];
 for(int i=0;i<2;i++)v_rank[i]=0;
 int v_has_atol=0;
 double v_atol=0;
 int v_has_rtol=0;
 double v_rtol=0;
 int v_lower=1;
 int v_check_finite=1;
 int v_has_max_iterations=0;
 int v_max_iterations=0;
 scifort_pinvh_complex_batch_f64(
  2,
  3,
  v_a,
  v_inverse,
  &v_status,
  v_rank,
  v_has_atol,
  v_atol,
  v_has_rtol,
  v_rtol,
  v_lower,
  v_check_finite,
  v_has_max_iterations,
  v_max_iterations);
 CHECK(v_status==0);
 for(int k=0;k<2;k++)for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_inverse[2*(k+2*(i+3*j))]-((i==j)?(1./(.1*(i+1))):0.))<3e-12);
 for(int i=0;i<2;i++)CHECK(v_rank[i]==3);
}
{ /* expm_real.expm */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.1*(i+1);
 double v_x[9];
 for(int i=0;i<9;i++)v_x[i]=0;
 int v_status=0;
 int v_scalings=0;
 scifort_expm_real_f64(
  3,
  v_a,
  v_x,
  &v_status,
  &v_scalings);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(i+3*j)]-((i==j)?(exp(.1*(i+1))):0.))<3e-12);
 CHECK(v_scalings==0);
}
{ /* expm_real_batch.expm */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_a[1*(j+2*(i+3*i))]=.1*(i+1);
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 scifort_expm_real_batch_f64(
  2,
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int k=0;k<2;k++)for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[1*(k+2*(i+3*j))]-((i==j)?(exp(.1*(i+1))):0.))<3e-12);
}
{ /* expm_complex.expm */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.1*(i+1);
 double v_x[18];
 for(int i=0;i<18;i++)v_x[i]=0;
 int v_status=0;
 int v_scalings=0;
 scifort_expm_complex_f64(
  3,
  v_a,
  v_x,
  &v_status,
  &v_scalings);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(i+3*j)]-((i==j)?(exp(.1*(i+1))):0.))<3e-12);
 CHECK(v_scalings==0);
}
{ /* expm_complex_batch.expm */
 double v_a[36];
 for(int i=0;i<36;i++)v_a[i]=0;
 for(int j=0;j<2;j++)for(int i=0;i<3;i++)v_a[2*(j+2*(i+3*i))]=.1*(i+1);
 double v_x[36];
 for(int i=0;i<36;i++)v_x[i]=0;
 int v_status=0;
 scifort_expm_complex_batch_f64(
  2,
  3,
  v_a,
  v_x,
  &v_status);
 CHECK(v_status==0);
 for(int k=0;k<2;k++)for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_x[2*(k+2*(i+3*j))]-((i==j)?(exp(.1*(i+1))):0.))<3e-12);
}
{ /* expm_frechet_real.expm_frechet */
 double v_a[9];
 for(int i=0;i<9;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[1*(i+3*i)]=.1*(i+1);
 double v_e[9];
 for(int i=0;i<9;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[1*(i+3*i)]=.5;
 double v_exp_a[9];
 for(int i=0;i<9;i++)v_exp_a[i]=0;
 double v_frechet[9];
 for(int i=0;i<9;i++)v_frechet[i]=0;
 int v_status=0;
 int v_has_tol=0;
 double v_tol=0;
 int v_has_max_terms=0;
 int v_max_terms=0;
 int v_terms=0;
 int v_scalings=0;
 scifort_expm_frechet_real_f64(
  3,
  v_a,
  v_e,
  v_exp_a,
  v_frechet,
  &v_status,
  v_has_tol,
  v_tol,
  v_has_max_terms,
  v_max_terms,
  &v_terms,
  &v_scalings);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_exp_a[1*(i+3*j)]-((i==j)?(exp(.1*(i+1))):0.))<3e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_frechet[1*(i+3*j)]-((i==j)?(.5*exp(.1*(i+1))):0.))<3e-12);
 CHECK(v_terms>0);
 CHECK(v_scalings==0);
}
{ /* expm_frechet_complex.expm_frechet */
 double v_a[18];
 for(int i=0;i<18;i++)v_a[i]=0;
 for(int i=0;i<3;i++)v_a[2*(i+3*i)]=.1*(i+1);
 double v_e[18];
 for(int i=0;i<18;i++)v_e[i]=0;
 for(int i=0;i<3;i++)v_e[2*(i+3*i)]=.5;
 double v_exp_a[18];
 for(int i=0;i<18;i++)v_exp_a[i]=0;
 double v_frechet[18];
 for(int i=0;i<18;i++)v_frechet[i]=0;
 int v_status=0;
 int v_has_tol=0;
 double v_tol=0;
 int v_has_max_terms=0;
 int v_max_terms=0;
 int v_terms=0;
 int v_scalings=0;
 scifort_expm_frechet_complex_f64(
  3,
  v_a,
  v_e,
  v_exp_a,
  v_frechet,
  &v_status,
  v_has_tol,
  v_tol,
  v_has_max_terms,
  v_max_terms,
  &v_terms,
  &v_scalings);
 CHECK(v_status==0);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_exp_a[2*(i+3*j)]-((i==j)?(exp(.1*(i+1))):0.))<3e-12);
 for(int j=0;j<3;j++)for(int i=0;i<3;i++)CHECK(fabs(v_frechet[2*(i+3*j)]-((i==j)?(.5*exp(.1*(i+1))):0.))<3e-12);
 CHECK(v_terms>0);
 CHECK(v_scalings==0);
}
puts("Matrix methods C/C++ clients passed for 14 overloads");
return 0;
}
