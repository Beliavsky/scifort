/* SPDX-License-Identifier: MIT */
#include "scifort_generated_matrix_hilbert_real.h"
#include "scifort_generated_matrix_hilbert_i64.h"
#include "scifort_generated_matrix_pascal_real.h"
#include "scifort_generated_matrix_pascal_i64.h"
#include "scifort_generated_matrix_hadamard_i32.h"
#include "scifort_generated_matrix_hadamard_i64.h"
#include "scifort_generated_matrix_hadamard_real.h"
#include "scifort_generated_matrix_hadamard_complex.h"
#include "scifort_generated_matrix_dft.h"
#include "scifort_generated_matrix_companion_real.h"
#include "scifort_generated_matrix_fiedler_real.h"
#include "scifort_generated_matrix_companion_real_batch.h"
#include "scifort_generated_matrix_fiedler_real_batch.h"
#include "scifort_generated_matrix_companion_complex.h"
#include "scifort_generated_matrix_fiedler_complex.h"
#include "scifort_generated_matrix_companion_complex_batch.h"
#include "scifort_generated_matrix_fiedler_complex_batch.h"
#include "scifort_generated_matrix_companion_integer.h"
#include "scifort_generated_matrix_fiedler_integer.h"
#include "scifort_generated_matrix_companion_integer_batch.h"
#include "scifort_generated_matrix_fiedler_integer_batch.h"
#include "scifort_generated_matrix_hankel_rr.h"
#include "scifort_generated_matrix_circulant_real.h"
#include "scifort_generated_matrix_circulant_real_matrix.h"
#include "scifort_generated_matrix_hankel_rc.h"
#include "scifort_generated_matrix_circulant_rc.h"
#include "scifort_generated_matrix_circulant_rc_matrix.h"
#include "scifort_generated_matrix_hankel_cr.h"
#include "scifort_generated_matrix_circulant_cr.h"
#include "scifort_generated_matrix_circulant_cr_matrix.h"
#include "scifort_generated_matrix_hankel_cc.h"
#include "scifort_generated_matrix_circulant_complex.h"
#include "scifort_generated_matrix_circulant_complex_matrix.h"
#include "scifort_generated_matrix_leslie_rr.h"
#include "scifort_generated_matrix_leslie_rc.h"
#include "scifort_generated_matrix_leslie_cr.h"
#include "scifort_generated_matrix_leslie_cc.h"
#include "scifort_generated_matrix_leslie_i32.h"
#include "scifort_generated_matrix_leslie_i64.h"
#include "scifort_generated_matrix_leslie_rr_batch.h"
#include "scifort_generated_matrix_leslie_rc_batch.h"
#include "scifort_generated_matrix_leslie_cr_batch.h"
#include "scifort_generated_matrix_leslie_cc_batch.h"
#include "scifort_generated_matrix_helmert.h"
#include "scifort_generated_matrix_convolution_real.h"
#include "scifort_generated_matrix_convolution_real_batch.h"
#include "scifort_generated_matrix_convolution_complex.h"
#include "scifort_generated_matrix_convolution_complex_batch.h"
#include "scifort_generated_matrix_convolution_integer.h"
#include "scifort_generated_matrix_convolution_integer_batch.h"
#include "scifort_generated_matrix_mm_toeplitz_rr.h"
#include "scifort_generated_matrix_mm_toeplitz_rr_matrix.h"
#include "scifort_generated_matrix_mm_toeplitz_rc.h"
#include "scifort_generated_matrix_mm_toeplitz_rc_matrix.h"
#include "scifort_generated_matrix_mm_toeplitz_cr.h"
#include "scifort_generated_matrix_mm_toeplitz_cr_matrix.h"
#include "scifort_generated_matrix_mm_toeplitz_cc.h"
#include "scifort_generated_matrix_mm_toeplitz_cc_matrix.h"
#include "scifort_generated_matrix_mm_hankel_rr.h"
#include "scifort_generated_matrix_mm_hankel_rr_matrix.h"
#include "scifort_generated_matrix_mm_hankel_rc.h"
#include "scifort_generated_matrix_mm_hankel_rc_matrix.h"
#include "scifort_generated_matrix_mm_hankel_cr.h"
#include "scifort_generated_matrix_mm_hankel_cr_matrix.h"
#include "scifort_generated_matrix_mm_hankel_cc.h"
#include "scifort_generated_matrix_mm_hankel_cc_matrix.h"
#include "scifort_generated_matrix_mm_conv_rr.h"
#include "scifort_generated_matrix_mm_conv_rr_matrix.h"
#include "scifort_generated_matrix_mm_conv_rc.h"
#include "scifort_generated_matrix_mm_conv_rc_matrix.h"
#include "scifort_generated_matrix_mm_conv_cr.h"
#include "scifort_generated_matrix_mm_conv_cr_matrix.h"
#include "scifort_generated_matrix_mm_conv_cc.h"
#include "scifort_generated_matrix_mm_conv_cc_matrix.h"
#include "scifort_generated_matrix_convolution_geometry.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* matrix_hilbert_real.hilbert */
 int v_n=3;
 double v_h[9];
 int v_status=0;
 scifort_matrix_hilbert_real_hilbert_f64(
  3,
  v_n,
  v_h,
  &v_status);
 CHECK(v_status==0);
 const double expected[9]={1.,0.5,0.33333333333333331,0.5,0.33333333333333331,0.25,0.33333333333333331,0.25,0.20000000000000001};
 for(int i=0;i<9;i++)CHECK(fabs(v_h[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_hilbert_real.invhilbert */
 int v_n=3;
 double v_h[9];
 int v_status=0;
 scifort_matrix_hilbert_real_invhilbert_f64(
  3,
  v_n,
  v_h,
  &v_status);
 CHECK(v_status==0);
 const double expected[9]={9.,-36.,30.,-36.,192.,-180.,30.,-180.,180.};
 for(int i=0;i<9;i++)CHECK(fabs(v_h[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_hilbert_i64.invhilbert */
 int v_n=3;
 int64_t v_h[9];
 int v_status=0;
 scifort_matrix_hilbert_i64_invhilbert_i64(
  3,
  v_n,
  v_h,
  &v_status);
 CHECK(v_status==0);
 const int64_t expected[9]={9,-36,30,-36,192,-180,30,-180,180};
 for(int i=0;i<9;i++)CHECK(v_h[i]==expected[i]);
}
{ /* matrix_pascal_real.invpascal */
 int v_n=3;
 double v_p[9];
 int v_status=0;
 int v_kind=0;
 scifort_matrix_pascal_real_invpascal_f64(
  3,
  v_n,
  v_p,
  &v_status,
  v_kind);
 CHECK(v_status==0);
 const double expected[9]={3.,-3.,1.,-3.,5.,-2.,1.,-2.,1.};
 for(int i=0;i<9;i++)CHECK(fabs(v_p[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_pascal_real.pascal */
 int v_n=3;
 double v_p[9];
 int v_status=0;
 int v_kind=0;
 scifort_matrix_pascal_real_pascal_f64(
  3,
  v_n,
  v_p,
  &v_status,
  v_kind);
 CHECK(v_status==0);
 const double expected[9]={1.,1.,1.,1.,2.,3.,1.,3.,6.};
 for(int i=0;i<9;i++)CHECK(fabs(v_p[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_pascal_i64.invpascal */
 int v_n=3;
 int64_t v_p[9];
 int v_status=0;
 int v_kind=0;
 scifort_matrix_pascal_i64_invpascal_i64(
  3,
  v_n,
  v_p,
  &v_status,
  v_kind);
 CHECK(v_status==0);
 const int64_t expected[9]={3,-3,1,-3,5,-2,1,-2,1};
 for(int i=0;i<9;i++)CHECK(v_p[i]==expected[i]);
}
{ /* matrix_pascal_i64.pascal */
 int v_n=3;
 int64_t v_p[9];
 int v_status=0;
 int v_kind=0;
 scifort_matrix_pascal_i64_pascal_i64(
  3,
  v_n,
  v_p,
  &v_status,
  v_kind);
 CHECK(v_status==0);
 const int64_t expected[9]={1,1,1,1,2,3,1,3,6};
 for(int i=0;i<9;i++)CHECK(v_p[i]==expected[i]);
}
{ /* matrix_hadamard_i32.hadamard */
 int v_n=4;
 int32_t v_h[16];
 int v_status=0;
 scifort_matrix_hadamard_i32_hadamard_i32(
  4,
  v_n,
  v_h,
  &v_status);
 CHECK(v_status==0);
 const int64_t expected[16]={1,1,1,1,1,-1,1,-1,1,1,-1,-1,1,-1,-1,1};
 for(int i=0;i<16;i++)CHECK(v_h[i]==expected[i]);
}
{ /* matrix_hadamard_i64.hadamard */
 int v_n=4;
 int64_t v_h[16];
 int v_status=0;
 scifort_matrix_hadamard_i64_hadamard_i64(
  4,
  v_n,
  v_h,
  &v_status);
 CHECK(v_status==0);
 const int64_t expected[16]={1,1,1,1,1,-1,1,-1,1,1,-1,-1,1,-1,-1,1};
 for(int i=0;i<16;i++)CHECK(v_h[i]==expected[i]);
}
{ /* matrix_hadamard_real.hadamard */
 int v_n=4;
 double v_h[16];
 int v_status=0;
 scifort_matrix_hadamard_real_hadamard_f64(
  4,
  v_n,
  v_h,
  &v_status);
 CHECK(v_status==0);
 const double expected[16]={1.,1.,1.,1.,1.,-1.,1.,-1.,1.,1.,-1.,-1.,1.,-1.,-1.,1.};
 for(int i=0;i<16;i++)CHECK(fabs(v_h[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_hadamard_complex.hadamard */
 int v_n=4;
 double v_h[32];
 int v_status=0;
 scifort_matrix_hadamard_complex_hadamard_f64(
  4,
  v_n,
  v_h,
  &v_status);
 CHECK(v_status==0);
 const double expected[32]={1.,0.,1.,0.,1.,0.,1.,0.,1.,0.,-1.,-0.,1.,0.,-1.,-0.,1.,0.,1.,0.,-1.,-0.,-1.,-0.,1.,0.,-1.,-0.,-1.,-0.,1.,0.};
 for(int i=0;i<32;i++)CHECK(fabs(v_h[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_dft.dft */
 int v_n=3;
 double v_a[18];
 int v_status=0;
 int v_scale=0;
 scifort_matrix_dft_dft_f64(
  3,
  v_n,
  v_a,
  &v_status,
  v_scale);
 CHECK(v_status==0);
 const double expected[18]={1.,0.,1.,0.,1.,0.,1.,0.,-0.49999999999999978,-0.86602540378443871,-0.50000000000000044,0.86602540378443849,1.,0.,-0.50000000000000033,0.86602540378443837,-0.49999999999999922,-0.86602540378443926};
 for(int i=0;i<18;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_real.companion */
 double v_a[3]={1.,-3.,2.};
 double v_c[4];
 int v_status=0;
 scifort_matrix_companion_real_companion_f64(
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[4]={3.,1.,-2.,0.};
 for(int i=0;i<4;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_real.fiedler_companion */
 double v_a[3]={1.,-3.,2.};
 double v_c[4];
 int v_status=0;
 scifort_matrix_companion_real_fiedler_companion_f64(
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[4]={3.,1.,-2.,0.};
 for(int i=0;i<4;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_fiedler_real.fiedler */
 double v_a[3]={1.,2.,4.};
 double v_f[9];
 int v_status=0;
 scifort_matrix_fiedler_real_fiedler_f64(
  3,
  v_a,
  v_f,
  &v_status);
 CHECK(v_status==0);
 const double expected[9]={0.,1.,3.,1.,0.,2.,3.,2.,0.};
 for(int i=0;i<9;i++)CHECK(fabs(v_f[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_real_batch.companion */
 double v_a[6]={1.,2.,-3.,-4.,2.,-6.};
 double v_c[8];
 int v_status=0;
 scifort_matrix_companion_real_batch_companion_f64(
  2,
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[8]={3.,2.,1.,1.,-2.,3.,0.,0.};
 for(int i=0;i<8;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_real_batch.fiedler_companion */
 double v_a[6]={1.,2.,-3.,-4.,2.,-6.};
 double v_c[8];
 int v_status=0;
 scifort_matrix_companion_real_batch_fiedler_companion_f64(
  2,
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[8]={3.,2.,1.,1.,-2.,3.,0.,0.};
 for(int i=0;i<8;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_fiedler_real_batch.fiedler */
 double v_a[6]={1.,-1.,2.,3.,4.,7.};
 double v_f[18];
 int v_status=0;
 scifort_matrix_fiedler_real_batch_fiedler_f64(
  2,
  3,
  v_a,
  v_f,
  &v_status);
 CHECK(v_status==0);
 const double expected[18]={0.,0.,1.,4.,3.,8.,1.,4.,0.,0.,2.,4.,3.,8.,2.,4.,0.,0.};
 for(int i=0;i<18;i++)CHECK(fabs(v_f[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_complex.companion */
 double v_a[6]={1.,0.,-3.,0.,2.,0.};
 double v_c[8];
 int v_status=0;
 scifort_matrix_companion_complex_companion_f64(
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[8]={3.,-0.,1.,0.,-2.,0.,0.,0.};
 for(int i=0;i<8;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_complex.fiedler_companion */
 double v_a[6]={1.,0.,-3.,0.,2.,0.};
 double v_c[8];
 int v_status=0;
 scifort_matrix_companion_complex_fiedler_companion_f64(
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[8]={3.,-0.,1.,0.,-2.,-0.,0.,0.};
 for(int i=0;i<8;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_fiedler_complex.fiedler */
 double v_a[6]={1.,0.,2.,0.,4.,0.};
 double v_f[9];
 int v_status=0;
 scifort_matrix_fiedler_complex_fiedler_f64(
  3,
  v_a,
  v_f,
  &v_status);
 CHECK(v_status==0);
 const double expected[9]={0.,1.,3.,1.,0.,2.,3.,2.,0.};
 for(int i=0;i<9;i++)CHECK(fabs(v_f[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_complex_batch.companion */
 double v_a[12]={1.,0.,2.,0.,-3.,0.,-4.,0.,2.,0.,-6.,0.};
 double v_c[16];
 int v_status=0;
 scifort_matrix_companion_complex_batch_companion_f64(
  2,
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[16]={3.,-0.,2.,-0.,1.,0.,1.,0.,-2.,0.,3.,-0.,0.,0.,0.,0.};
 for(int i=0;i<16;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_complex_batch.fiedler_companion */
 double v_a[12]={1.,0.,2.,0.,-3.,0.,-4.,0.,2.,0.,-6.,0.};
 double v_c[16];
 int v_status=0;
 scifort_matrix_companion_complex_batch_fiedler_companion_f64(
  2,
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[16]={3.,-0.,2.,-0.,1.,0.,1.,0.,-2.,-0.,3.,-0.,0.,0.,0.,0.};
 for(int i=0;i<16;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_fiedler_complex_batch.fiedler */
 double v_a[12]={1.,0.,-1.,0.,2.,0.,3.,0.,4.,0.,7.,0.};
 double v_f[18];
 int v_status=0;
 scifort_matrix_fiedler_complex_batch_fiedler_f64(
  2,
  3,
  v_a,
  v_f,
  &v_status);
 CHECK(v_status==0);
 const double expected[18]={0.,0.,1.,4.,3.,8.,1.,4.,0.,0.,2.,4.,3.,8.,2.,4.,0.,0.};
 for(int i=0;i<18;i++)CHECK(fabs(v_f[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_integer.companion */
 int v_a[3]={1,-3,2};
 double v_c[4];
 int v_status=0;
 scifort_matrix_companion_integer_companion_f64(
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[4]={3.,1.,-2.,0.};
 for(int i=0;i<4;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_integer.fiedler_companion */
 int v_a[3]={1,-3,2};
 double v_c[4];
 int v_status=0;
 scifort_matrix_companion_integer_fiedler_companion_f64(
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[4]={3.,1.,-2.,0.};
 for(int i=0;i<4;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_fiedler_integer.fiedler */
 int v_a[3]={1,2,4};
 int v_f[9];
 int v_status=0;
 scifort_matrix_fiedler_integer_fiedler_i32(
  3,
  v_a,
  v_f,
  &v_status);
 CHECK(v_status==0);
 const int64_t expected[9]={0,1,3,1,0,2,3,2,0};
 for(int i=0;i<9;i++)CHECK(v_f[i]==expected[i]);
}
{ /* matrix_companion_integer_batch.companion */
 int v_a[6]={1,2,-3,-4,2,-6};
 double v_c[8];
 int v_status=0;
 scifort_matrix_companion_integer_batch_companion_f64(
  2,
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[8]={3.,2.,1.,1.,-2.,3.,0.,0.};
 for(int i=0;i<8;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_companion_integer_batch.fiedler_companion */
 int v_a[6]={1,2,-3,-4,2,-6};
 double v_c[8];
 int v_status=0;
 scifort_matrix_companion_integer_batch_fiedler_companion_f64(
  2,
  3,
  2,
  v_a,
  v_c,
  &v_status);
 CHECK(v_status==0);
 const double expected[8]={3.,2.,1.,1.,-2.,3.,0.,0.};
 for(int i=0;i<8;i++)CHECK(fabs(v_c[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_fiedler_integer_batch.fiedler */
 int v_a[6]={1,-1,2,3,4,7};
 int v_f[18];
 int v_status=0;
 scifort_matrix_fiedler_integer_batch_fiedler_i32(
  2,
  3,
  v_a,
  v_f,
  &v_status);
 CHECK(v_status==0);
 const int64_t expected[18]={0,0,1,4,3,8,1,4,0,0,2,4,3,8,2,4,0,0};
 for(int i=0;i<18;i++)CHECK(v_f[i]==expected[i]);
}
{ /* matrix_hankel_rr.hankel */
 double v_c[3]={1.,2.,4.};
 double v_h[6];
 int v_status=0;
 double v_r[2]={99.,5.};
 scifort_matrix_hankel_rr_hankel_f64(
  3,
  2,
  v_c,
  v_h,
  &v_status,
  1,
  v_r);
 CHECK(v_status==0);
 const double expected[6]={1.,2.,4.,2.,4.,5.};
 for(int i=0;i<6;i++)CHECK(fabs(v_h[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_real.circulant */
 double v_c[3]={2.,1.,0.};
 double v_a[9];
 int v_status=0;
 scifort_matrix_circulant_real_circulant_f64(
  3,
  v_c,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[9]={2.,1.,0.,0.,2.,1.,1.,0.,2.};
 for(int i=0;i<9;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_real.solve_circulant */
 double v_c[3]={2.,1.,0.};
 double v_b[3]={1.,2.,3.};
 double v_x[3];
 int v_status=0;
 int v_singular=0;
 double v_tol=0.;
 double v_check_finite=1.;
 scifort_matrix_circulant_real_solve_circulant_f64(
  3,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_singular,
  0,
  v_tol,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[3]={0.,1.,1.};
 for(int i=0;i<3;i++)CHECK(fabs(v_x[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_real_matrix.solve_circulant */
 double v_c[3]={2.,1.,0.};
 double v_b[6]={1.,2.,3.,4.,5.,6.};
 double v_x[6];
 int v_status=0;
 int v_singular=0;
 double v_tol=0.;
 double v_check_finite=1.;
 int v_baxis=0;
 int v_outaxis=0;
 scifort_matrix_circulant_real_matrix_solve_circulant_f64(
  3,
  3,
  2,
  3,
  2,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_singular,
  0,
  v_tol,
  v_check_finite,
  0,
  v_baxis,
  0,
  v_outaxis);
 CHECK(v_status==0);
 const double expected[6]={0.,1.,1.,1.,2.,2.};
 for(int i=0;i<6;i++)CHECK(fabs(v_x[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_hankel_rc.hankel */
 double v_c[3]={1.,2.,4.};
 double v_h[12];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 scifort_matrix_hankel_rc_hankel_f64(
  3,
  2,
  v_c,
  v_h,
  &v_status,
  v_r);
 CHECK(v_status==0);
 const double expected[12]={1.,0.,2.,0.,4.,0.,2.,0.,4.,0.,5.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_h[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_rc.solve_circulant */
 double v_c[3]={2.,1.,0.};
 double v_b[6]={1.,0.,2.,0.,3.,0.};
 double v_x[6];
 int v_status=0;
 int v_singular=0;
 double v_tol=0.;
 double v_check_finite=1.;
 scifort_matrix_circulant_rc_solve_circulant_f64(
  3,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_singular,
  0,
  v_tol,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={0.,0.,1.,0.,1.,0.};
 for(int i=0;i<6;i++)CHECK(fabs(v_x[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_rc_matrix.solve_circulant */
 double v_c[3]={2.,1.,0.};
 double v_b[12]={1.,0.,2.,0.,3.,0.,4.,0.,5.,0.,6.,0.};
 double v_x[12];
 int v_status=0;
 int v_singular=0;
 double v_tol=0.;
 double v_check_finite=1.;
 int v_baxis=0;
 int v_outaxis=0;
 scifort_matrix_circulant_rc_matrix_solve_circulant_f64(
  3,
  3,
  2,
  3,
  2,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_singular,
  0,
  v_tol,
  v_check_finite,
  0,
  v_baxis,
  0,
  v_outaxis);
 CHECK(v_status==0);
 const double expected[12]={0.,0.,1.,0.,1.,0.,1.,0.,2.,0.,2.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_x[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_hankel_cr.hankel */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_h[12];
 int v_status=0;
 double v_r[2]={99.,5.};
 scifort_matrix_hankel_cr_hankel_f64(
  3,
  2,
  v_c,
  v_h,
  &v_status,
  v_r);
 CHECK(v_status==0);
 const double expected[12]={1.,0.,2.,0.,4.,0.,2.,0.,4.,0.,5.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_h[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_cr.solve_circulant */
 double v_c[6]={2.,0.,1.,0.,0.,0.};
 double v_b[3]={1.,2.,3.};
 double v_x[6];
 int v_status=0;
 int v_singular=0;
 double v_tol=0.;
 double v_check_finite=1.;
 scifort_matrix_circulant_cr_solve_circulant_f64(
  3,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_singular,
  0,
  v_tol,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={0.,0.,1.,0.,1.,0.};
 for(int i=0;i<6;i++)CHECK(fabs(v_x[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_cr_matrix.solve_circulant */
 double v_c[6]={2.,0.,1.,0.,0.,0.};
 double v_b[6]={1.,2.,3.,4.,5.,6.};
 double v_x[12];
 int v_status=0;
 int v_singular=0;
 double v_tol=0.;
 double v_check_finite=1.;
 int v_baxis=0;
 int v_outaxis=0;
 scifort_matrix_circulant_cr_matrix_solve_circulant_f64(
  3,
  3,
  2,
  3,
  2,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_singular,
  0,
  v_tol,
  v_check_finite,
  0,
  v_baxis,
  0,
  v_outaxis);
 CHECK(v_status==0);
 const double expected[12]={0.,0.,1.,0.,1.,0.,1.,0.,2.,0.,2.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_x[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_hankel_cc.hankel */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_h[12];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 scifort_matrix_hankel_cc_hankel_f64(
  3,
  2,
  v_c,
  v_h,
  &v_status,
  1,
  v_r);
 CHECK(v_status==0);
 const double expected[12]={1.,0.,2.,0.,4.,0.,2.,0.,4.,0.,5.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_h[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_complex.circulant */
 double v_c[6]={2.,0.,1.,0.,0.,0.};
 double v_a[18];
 int v_status=0;
 scifort_matrix_circulant_complex_circulant_f64(
  3,
  v_c,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[18]={2.,0.,1.,0.,0.,0.,0.,0.,2.,0.,1.,0.,1.,0.,0.,0.,2.,0.};
 for(int i=0;i<18;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_complex.solve_circulant */
 double v_c[6]={2.,0.,1.,0.,0.,0.};
 double v_b[6]={1.,0.,2.,0.,3.,0.};
 double v_x[6];
 int v_status=0;
 int v_singular=0;
 double v_tol=0.;
 double v_check_finite=1.;
 scifort_matrix_circulant_complex_solve_circulant_f64(
  3,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_singular,
  0,
  v_tol,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={0.,0.,1.,0.,1.,0.};
 for(int i=0;i<6;i++)CHECK(fabs(v_x[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_circulant_complex_matrix.solve_circulant */
 double v_c[6]={2.,0.,1.,0.,0.,0.};
 double v_b[12]={1.,0.,2.,0.,3.,0.,4.,0.,5.,0.,6.,0.};
 double v_x[12];
 int v_status=0;
 int v_singular=0;
 double v_tol=0.;
 double v_check_finite=1.;
 int v_baxis=0;
 int v_outaxis=0;
 scifort_matrix_circulant_complex_matrix_solve_circulant_f64(
  3,
  3,
  2,
  3,
  2,
  v_c,
  v_b,
  v_x,
  &v_status,
  v_singular,
  0,
  v_tol,
  v_check_finite,
  0,
  v_baxis,
  0,
  v_outaxis);
 CHECK(v_status==0);
 const double expected[12]={0.,0.,1.,0.,1.,0.,1.,0.,2.,0.,2.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_x[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_leslie_rr.leslie */
 double v_f[3]={1.,3.,5.};
 double v_s[2]={2.,4.};
 double v_a[9];
 int v_status=0;
 scifort_matrix_leslie_rr_leslie_f64(
  3,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[9]={1.,2.,0.,3.,0.,4.,5.,0.,0.};
 for(int i=0;i<9;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_leslie_rc.leslie */
 double v_f[3]={1.,3.,5.};
 double v_s[4]={2.,0.,4.,0.};
 double v_a[18];
 int v_status=0;
 scifort_matrix_leslie_rc_leslie_f64(
  3,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[18]={1.,0.,2.,0.,0.,0.,3.,0.,0.,0.,4.,0.,5.,0.,0.,0.,0.,0.};
 for(int i=0;i<18;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_leslie_cr.leslie */
 double v_f[6]={1.,0.,3.,0.,5.,0.};
 double v_s[2]={2.,4.};
 double v_a[18];
 int v_status=0;
 scifort_matrix_leslie_cr_leslie_f64(
  3,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[18]={1.,0.,2.,0.,0.,0.,3.,0.,0.,0.,4.,0.,5.,0.,0.,0.,0.,0.};
 for(int i=0;i<18;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_leslie_cc.leslie */
 double v_f[6]={1.,0.,3.,0.,5.,0.};
 double v_s[4]={2.,0.,4.,0.};
 double v_a[18];
 int v_status=0;
 scifort_matrix_leslie_cc_leslie_f64(
  3,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[18]={1.,0.,2.,0.,0.,0.,3.,0.,0.,0.,4.,0.,5.,0.,0.,0.,0.,0.};
 for(int i=0;i<18;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_leslie_i32.leslie */
 int32_t v_f[3]={1,3,5};
 int32_t v_s[2]={2,4};
 int32_t v_a[9];
 int v_status=0;
 scifort_matrix_leslie_i32_leslie_i32(
  3,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const int64_t expected[9]={1,2,0,3,0,4,5,0,0};
 for(int i=0;i<9;i++)CHECK(v_a[i]==expected[i]);
}
{ /* matrix_leslie_i64.leslie */
 int64_t v_f[3]={1,3,5};
 int64_t v_s[2]={2,4};
 int64_t v_a[9];
 int v_status=0;
 scifort_matrix_leslie_i64_leslie_i64(
  3,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const int64_t expected[9]={1,2,0,3,0,4,5,0,0};
 for(int i=0;i<9;i++)CHECK(v_a[i]==expected[i]);
}
{ /* matrix_leslie_rr_batch.leslie */
 double v_f[3]={1.,3.,5.};
 double v_s[4]={2.,2.,4.,4.};
 double v_a[18];
 int v_status=0;
 scifort_matrix_leslie_rr_batch_leslie_f64(
  1,
  3,
  2,
  2,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[18]={1.,1.,2.,2.,0.,0.,3.,3.,0.,0.,4.,4.,5.,5.,0.,0.,0.,0.};
 for(int i=0;i<18;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_leslie_rc_batch.leslie */
 double v_f[3]={1.,3.,5.};
 double v_s[8]={2.,0.,2.,0.,4.,0.,4.,0.};
 double v_a[36];
 int v_status=0;
 scifort_matrix_leslie_rc_batch_leslie_f64(
  1,
  3,
  2,
  2,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[36]={1.,0.,1.,0.,2.,0.,2.,0.,0.,0.,0.,0.,3.,0.,3.,0.,0.,0.,0.,0.,4.,0.,4.,0.,5.,0.,5.,0.,0.,0.,0.,0.,0.,0.,0.,0.};
 for(int i=0;i<36;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_leslie_cr_batch.leslie */
 double v_f[6]={1.,0.,3.,0.,5.,0.};
 double v_s[4]={2.,2.,4.,4.};
 double v_a[36];
 int v_status=0;
 scifort_matrix_leslie_cr_batch_leslie_f64(
  1,
  3,
  2,
  2,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[36]={1.,0.,1.,0.,2.,0.,2.,0.,0.,0.,0.,0.,3.,0.,3.,0.,0.,0.,0.,0.,4.,0.,4.,0.,5.,0.,5.,0.,0.,0.,0.,0.,0.,0.,0.,0.};
 for(int i=0;i<36;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_leslie_cc_batch.leslie */
 double v_f[6]={1.,0.,3.,0.,5.,0.};
 double v_s[8]={2.,0.,2.,0.,4.,0.,4.,0.};
 double v_a[36];
 int v_status=0;
 scifort_matrix_leslie_cc_batch_leslie_f64(
  1,
  3,
  2,
  2,
  2,
  v_f,
  v_s,
  v_a,
  &v_status);
 CHECK(v_status==0);
 const double expected[36]={1.,0.,1.,0.,2.,0.,2.,0.,0.,0.,0.,0.,3.,0.,3.,0.,0.,0.,0.,0.,4.,0.,4.,0.,5.,0.,5.,0.,0.,0.,0.,0.,0.,0.,0.,0.};
 for(int i=0;i<36;i++)CHECK(fabs(v_a[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_helmert.helmert */
 int v_n=3;
 double v_h[6];
 int v_status=0;
 double v_full=0.;
 scifort_matrix_helmert_helmert_f64(
  2,
  3,
  v_n,
  v_h,
  &v_status,
  v_full);
 CHECK(v_status==0);
 const double expected[6]={0.70710678118654746,0.40824829046386307,-0.70710678118654746,0.40824829046386307,0.,-0.81649658092772615};
 for(int i=0;i<6;i++)CHECK(fabs(v_h[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_convolution_real.convolution_matrix */
 double v_a[3]={1.,2.,3.};
 double v_matrix[15];
 int v_status=0;
 int v_mode=0;
 scifort_matrix_convolution_real_convolution_matrix_f64(
  3,
  5,
  3,
  v_a,
  v_matrix,
  &v_status,
  v_mode);
 CHECK(v_status==0);
 const double expected[15]={1.,2.,3.,0.,0.,0.,1.,2.,3.,0.,0.,0.,1.,2.,3.};
 for(int i=0;i<15;i++)CHECK(fabs(v_matrix[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_convolution_real_batch.convolution_matrix */
 double v_a[6]={1.,1.,2.,2.,3.,3.};
 double v_matrix[30];
 int v_status=0;
 int v_mode=0;
 scifort_matrix_convolution_real_batch_convolution_matrix_f64(
  2,
  3,
  5,
  3,
  v_a,
  v_matrix,
  &v_status,
  v_mode);
 CHECK(v_status==0);
 const double expected[30]={1.,1.,2.,2.,3.,3.,0.,0.,0.,0.,0.,0.,1.,1.,2.,2.,3.,3.,0.,0.,0.,0.,0.,0.,1.,1.,2.,2.,3.,3.};
 for(int i=0;i<30;i++)CHECK(fabs(v_matrix[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_convolution_complex.convolution_matrix */
 double v_a[6]={1.,0.,2.,0.,3.,0.};
 double v_matrix[30];
 int v_status=0;
 int v_mode=0;
 scifort_matrix_convolution_complex_convolution_matrix_f64(
  3,
  5,
  3,
  v_a,
  v_matrix,
  &v_status,
  v_mode);
 CHECK(v_status==0);
 const double expected[30]={1.,0.,2.,0.,3.,0.,0.,0.,0.,0.,0.,0.,1.,0.,2.,0.,3.,0.,0.,0.,0.,0.,0.,0.,1.,0.,2.,0.,3.,0.};
 for(int i=0;i<30;i++)CHECK(fabs(v_matrix[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_convolution_complex_batch.convolution_matrix */
 double v_a[12]={1.,0.,1.,0.,2.,0.,2.,0.,3.,0.,3.,0.};
 double v_matrix[60];
 int v_status=0;
 int v_mode=0;
 scifort_matrix_convolution_complex_batch_convolution_matrix_f64(
  2,
  3,
  5,
  3,
  v_a,
  v_matrix,
  &v_status,
  v_mode);
 CHECK(v_status==0);
 const double expected[60]={1.,0.,1.,0.,2.,0.,2.,0.,3.,0.,3.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,1.,0.,1.,0.,2.,0.,2.,0.,3.,0.,3.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,1.,0.,1.,0.,2.,0.,2.,0.,3.,0.,3.,0.};
 for(int i=0;i<60;i++)CHECK(fabs(v_matrix[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_convolution_integer.convolution_matrix */
 int v_a[3]={1,2,3};
 int v_matrix[15];
 int v_status=0;
 int v_mode=0;
 scifort_matrix_convolution_integer_convolution_matrix_i32(
  3,
  5,
  3,
  v_a,
  v_matrix,
  &v_status,
  v_mode);
 CHECK(v_status==0);
 const int64_t expected[15]={1,2,3,0,0,0,1,2,3,0,0,0,1,2,3};
 for(int i=0;i<15;i++)CHECK(v_matrix[i]==expected[i]);
}
{ /* matrix_convolution_integer_batch.convolution_matrix */
 int v_a[6]={1,1,2,2,3,3};
 int v_matrix[30];
 int v_status=0;
 int v_mode=0;
 scifort_matrix_convolution_integer_batch_convolution_matrix_i32(
  2,
  3,
  5,
  3,
  v_a,
  v_matrix,
  &v_status,
  v_mode);
 CHECK(v_status==0);
 const int64_t expected[30]={1,1,2,2,3,3,0,0,0,0,0,0,1,1,2,2,3,3,0,0,0,0,0,0,1,1,2,2,3,3};
 for(int i=0;i<30;i++)CHECK(v_matrix[i]==expected[i]);
}
{ /* matrix_mm_toeplitz_rr.matmul_toeplitz */
 double v_c[3]={1.,2.,4.};
 double v_x[2]={1.,2.};
 double v_y[3];
 int v_status=0;
 double v_r[2]={99.,5.};
 double v_check_finite=1.;
 scifort_matrix_mm_toeplitz_rr_matmul_toeplitz_f64(
  3,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[3]={11.,4.,8.};
 for(int i=0;i<3;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_toeplitz_rr_matrix.matmul_toeplitz */
 double v_c[3]={1.,2.,4.};
 double v_x[4]={1.,2.,3.,4.};
 double v_y[6];
 int v_status=0;
 double v_r[2]={99.,5.};
 double v_check_finite=1.;
 scifort_matrix_mm_toeplitz_rr_matrix_matmul_toeplitz_f64(
  3,
  2,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={11.,4.,8.,23.,10.,20.};
 for(int i=0;i<6;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_toeplitz_rc.matmul_toeplitz */
 double v_c[3]={1.,2.,4.};
 double v_x[4]={1.,0.,2.,0.};
 double v_y[6];
 int v_status=0;
 double v_r[2]={99.,5.};
 double v_check_finite=1.;
 scifort_matrix_mm_toeplitz_rc_matmul_toeplitz_f64(
  3,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={11.,0.,4.,0.,8.,0.};
 for(int i=0;i<6;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_toeplitz_rc_matrix.matmul_toeplitz */
 double v_c[3]={1.,2.,4.};
 double v_x[8]={1.,0.,2.,0.,3.,0.,4.,0.};
 double v_y[12];
 int v_status=0;
 double v_r[2]={99.,5.};
 double v_check_finite=1.;
 scifort_matrix_mm_toeplitz_rc_matrix_matmul_toeplitz_f64(
  3,
  2,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[12]={11.,0.,4.,0.,8.,0.,23.,0.,10.,0.,20.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_toeplitz_cr.matmul_toeplitz */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_x[2]={1.,2.};
 double v_y[6];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 double v_check_finite=1.;
 scifort_matrix_mm_toeplitz_cr_matmul_toeplitz_f64(
  3,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={11.,0.,4.,0.,8.,0.};
 for(int i=0;i<6;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_toeplitz_cr_matrix.matmul_toeplitz */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_x[4]={1.,2.,3.,4.};
 double v_y[12];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 double v_check_finite=1.;
 scifort_matrix_mm_toeplitz_cr_matrix_matmul_toeplitz_f64(
  3,
  2,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[12]={11.,0.,4.,0.,8.,0.,23.,0.,10.,0.,20.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_toeplitz_cc.matmul_toeplitz */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_x[4]={1.,0.,2.,0.};
 double v_y[6];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 double v_check_finite=1.;
 scifort_matrix_mm_toeplitz_cc_matmul_toeplitz_f64(
  3,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={11.,0.,4.,0.,8.,0.};
 for(int i=0;i<6;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_toeplitz_cc_matrix.matmul_toeplitz */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_x[8]={1.,0.,2.,0.,3.,0.,4.,0.};
 double v_y[12];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 double v_check_finite=1.;
 scifort_matrix_mm_toeplitz_cc_matrix_matmul_toeplitz_f64(
  3,
  2,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[12]={11.,0.,4.,0.,8.,0.,23.,0.,10.,0.,20.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_hankel_rr.matmul_hankel */
 double v_c[3]={1.,2.,4.};
 double v_x[2]={1.,2.};
 double v_y[3];
 int v_status=0;
 double v_r[2]={99.,5.};
 double v_check_finite=1.;
 scifort_matrix_mm_hankel_rr_matmul_hankel_f64(
  3,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[3]={5.,10.,14.};
 for(int i=0;i<3;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_hankel_rr_matrix.matmul_hankel */
 double v_c[3]={1.,2.,4.};
 double v_x[4]={1.,2.,3.,4.};
 double v_y[6];
 int v_status=0;
 double v_r[2]={99.,5.};
 double v_check_finite=1.;
 scifort_matrix_mm_hankel_rr_matrix_matmul_hankel_f64(
  3,
  2,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={5.,10.,14.,11.,22.,32.};
 for(int i=0;i<6;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_hankel_rc.matmul_hankel */
 double v_c[3]={1.,2.,4.};
 double v_x[4]={1.,0.,2.,0.};
 double v_y[6];
 int v_status=0;
 double v_r[2]={99.,5.};
 double v_check_finite=1.;
 scifort_matrix_mm_hankel_rc_matmul_hankel_f64(
  3,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={5.,0.,10.,0.,14.,0.};
 for(int i=0;i<6;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_hankel_rc_matrix.matmul_hankel */
 double v_c[3]={1.,2.,4.};
 double v_x[8]={1.,0.,2.,0.,3.,0.,4.,0.};
 double v_y[12];
 int v_status=0;
 double v_r[2]={99.,5.};
 double v_check_finite=1.;
 scifort_matrix_mm_hankel_rc_matrix_matmul_hankel_f64(
  3,
  2,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[12]={5.,0.,10.,0.,14.,0.,11.,0.,22.,0.,32.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_hankel_cr.matmul_hankel */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_x[2]={1.,2.};
 double v_y[6];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 double v_check_finite=1.;
 scifort_matrix_mm_hankel_cr_matmul_hankel_f64(
  3,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={5.,0.,10.,0.,14.,0.};
 for(int i=0;i<6;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_hankel_cr_matrix.matmul_hankel */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_x[4]={1.,2.,3.,4.};
 double v_y[12];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 double v_check_finite=1.;
 scifort_matrix_mm_hankel_cr_matrix_matmul_hankel_f64(
  3,
  2,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[12]={5.,0.,10.,0.,14.,0.,11.,0.,22.,0.,32.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_hankel_cc.matmul_hankel */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_x[4]={1.,0.,2.,0.};
 double v_y[6];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 double v_check_finite=1.;
 scifort_matrix_mm_hankel_cc_matmul_hankel_f64(
  3,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[6]={5.,0.,10.,0.,14.,0.};
 for(int i=0;i<6;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_hankel_cc_matrix.matmul_hankel */
 double v_c[6]={1.,0.,2.,0.,4.,0.};
 double v_x[8]={1.,0.,2.,0.,3.,0.,4.,0.};
 double v_y[12];
 int v_status=0;
 double v_r[4]={99.,0.,5.,0.};
 double v_check_finite=1.;
 scifort_matrix_mm_hankel_cc_matrix_matmul_hankel_f64(
  3,
  2,
  2,
  v_c,
  v_x,
  v_y,
  &v_status,
  1,
  v_r,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[12]={5.,0.,10.,0.,14.,0.,11.,0.,22.,0.,32.,0.};
 for(int i=0;i<12;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_conv_rr.matmul_convolution_matrix */
 double v_a[3]={1.,2.,3.};
 double v_x[3]={1.,2.,3.};
 double v_y[5];
 int v_status=0;
 int v_mode=0;
 double v_check_finite=1.;
 scifort_matrix_mm_conv_rr_matmul_convolution_matrix_f64(
  3,
  3,
  5,
  v_a,
  v_x,
  v_y,
  &v_status,
  v_mode,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[5]={1.,4.,10.,12.,9.};
 for(int i=0;i<5;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_conv_rr_matrix.matmul_convolution_matrix */
 double v_a[3]={1.,2.,3.};
 double v_x[6]={1.,2.,3.,4.,5.,6.};
 double v_y[10];
 int v_status=0;
 int v_mode=0;
 double v_check_finite=1.;
 scifort_matrix_mm_conv_rr_matrix_matmul_convolution_matrix_f64(
  3,
  3,
  2,
  5,
  v_a,
  v_x,
  v_y,
  &v_status,
  v_mode,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[10]={1.,4.,10.,12.,9.,4.,13.,28.,27.,18.};
 for(int i=0;i<10;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_conv_rc.matmul_convolution_matrix */
 double v_a[3]={1.,2.,3.};
 double v_x[6]={1.,0.,2.,0.,3.,0.};
 double v_y[10];
 int v_status=0;
 int v_mode=0;
 double v_check_finite=1.;
 scifort_matrix_mm_conv_rc_matmul_convolution_matrix_f64(
  3,
  3,
  5,
  v_a,
  v_x,
  v_y,
  &v_status,
  v_mode,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[10]={1.,0.,4.,0.,10.,0.,12.,0.,9.,0.};
 for(int i=0;i<10;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_conv_rc_matrix.matmul_convolution_matrix */
 double v_a[3]={1.,2.,3.};
 double v_x[12]={1.,0.,2.,0.,3.,0.,4.,0.,5.,0.,6.,0.};
 double v_y[20];
 int v_status=0;
 int v_mode=0;
 double v_check_finite=1.;
 scifort_matrix_mm_conv_rc_matrix_matmul_convolution_matrix_f64(
  3,
  3,
  2,
  5,
  v_a,
  v_x,
  v_y,
  &v_status,
  v_mode,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[20]={1.,0.,4.,0.,10.,0.,12.,0.,9.,0.,4.,0.,13.,0.,28.,0.,27.,0.,18.,0.};
 for(int i=0;i<20;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_conv_cr.matmul_convolution_matrix */
 double v_a[6]={1.,0.,2.,0.,3.,0.};
 double v_x[3]={1.,2.,3.};
 double v_y[10];
 int v_status=0;
 int v_mode=0;
 double v_check_finite=1.;
 scifort_matrix_mm_conv_cr_matmul_convolution_matrix_f64(
  3,
  3,
  5,
  v_a,
  v_x,
  v_y,
  &v_status,
  v_mode,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[10]={1.,0.,4.,0.,10.,0.,12.,0.,9.,0.};
 for(int i=0;i<10;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_conv_cr_matrix.matmul_convolution_matrix */
 double v_a[6]={1.,0.,2.,0.,3.,0.};
 double v_x[6]={1.,2.,3.,4.,5.,6.};
 double v_y[20];
 int v_status=0;
 int v_mode=0;
 double v_check_finite=1.;
 scifort_matrix_mm_conv_cr_matrix_matmul_convolution_matrix_f64(
  3,
  3,
  2,
  5,
  v_a,
  v_x,
  v_y,
  &v_status,
  v_mode,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[20]={1.,0.,4.,0.,10.,0.,12.,0.,9.,0.,4.,0.,13.,0.,28.,0.,27.,0.,18.,0.};
 for(int i=0;i<20;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_conv_cc.matmul_convolution_matrix */
 double v_a[6]={1.,0.,2.,0.,3.,0.};
 double v_x[6]={1.,0.,2.,0.,3.,0.};
 double v_y[10];
 int v_status=0;
 int v_mode=0;
 double v_check_finite=1.;
 scifort_matrix_mm_conv_cc_matmul_convolution_matrix_f64(
  3,
  3,
  5,
  v_a,
  v_x,
  v_y,
  &v_status,
  v_mode,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[10]={1.,0.,4.,0.,10.,0.,12.,0.,9.,0.};
 for(int i=0;i<10;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_mm_conv_cc_matrix.matmul_convolution_matrix */
 double v_a[6]={1.,0.,2.,0.,3.,0.};
 double v_x[12]={1.,0.,2.,0.,3.,0.,4.,0.,5.,0.,6.,0.};
 double v_y[20];
 int v_status=0;
 int v_mode=0;
 double v_check_finite=1.;
 scifort_matrix_mm_conv_cc_matrix_matmul_convolution_matrix_f64(
  3,
  3,
  2,
  5,
  v_a,
  v_x,
  v_y,
  &v_status,
  v_mode,
  v_check_finite);
 CHECK(v_status==0);
 const double expected[20]={1.,0.,4.,0.,10.,0.,12.,0.,9.,0.,4.,0.,13.,0.,28.,0.,27.,0.,18.,0.};
 for(int i=0;i<20;i++)CHECK(fabs(v_y[i]-expected[i])<=3e-10*(1.+fabs(expected[i])));
}
{ /* matrix_convolution_geometry.convolution_rows */
 int v_m=3;
 int v_n=3;
 int v_mode=0;
 int v_rows=0;
 int v_status=0;
 scifort_matrix_convolution_geometry_convolution_rows_f64(
  v_m,
  v_n,
  v_mode,
  &v_rows,
  &v_status);
 CHECK(v_status==0);
 const int64_t expected[1]={5};
 CHECK(v_rows==expected[0]);
}
puts("Structured matrices C/C++ clients passed for 86 methods");
return 0;
}
