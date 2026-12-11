/* SPDX-License-Identifier: MIT */
#include "scifort_generated_matrix_inspect_i32.h"
#include "scifort_generated_matrix_inspect_i32_batch.h"
#include "scifort_generated_matrix_inspect_i64.h"
#include "scifort_generated_matrix_inspect_i64_batch.h"
#include "scifort_generated_matrix_inspect_r.h"
#include "scifort_generated_matrix_inspect_r_batch.h"
#include "scifort_generated_matrix_inspect_c.h"
#include "scifort_generated_matrix_inspect_c_batch.h"
#include "scifort_generated_indefinite_real_matrix.h"
#include "scifort_generated_indefinite_real_vector.h"
#include "scifort_generated_band_reduce_real.h"
#include "scifort_generated_indefinite_complex_matrix.h"
#include "scifort_generated_indefinite_complex_vector.h"
#include "scifort_generated_band_reduce_complex.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* matrix_inspect_i32.bandwidth */
 int status;
 int32_t a[9]={2,1,0,1,3,0,0,0,4};
 int lower;
 int upper;
 scifort_matrix_inspect_i32_bandwidth(3,3,a,&lower,&upper,&status);
 CHECK(status==0);
 CHECK(lower==1);
 CHECK(upper==1);
}
{ /* matrix_inspect_i32.issymmetric */
 int status;
 int32_t a[9]={2,1,0,1,3,0,0,0,4};
 int result_value;
 scifort_matrix_inspect_i32_issymmetric(3,a,&result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value==1);
}
{ /* matrix_inspect_i32.ishermitian */
 int status;
 int32_t a[9]={2,1,0,1,3,0,0,0,4};
 int result_value;
 scifort_matrix_inspect_i32_ishermitian(3,a,&result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value==1);
}
{ /* matrix_inspect_i32_batch.bandwidth */
 int status;
 int32_t a[18]={2,2,1,0,0,1,1,1,3,3,0,0,0,0,0,1,4,4};
 int lower[2];
 int upper[2];
 scifort_matrix_inspect_i32_batch_bandwidth(2,3,3,a,lower,upper,&status);
 CHECK(status==0);
 CHECK(lower[0]==1);
 CHECK(lower[1]==2);
 CHECK(upper[0]==1);
 CHECK(upper[1]==1);
}
{ /* matrix_inspect_i32_batch.issymmetric */
 int status;
 int32_t a[18]={2,2,1,0,0,1,1,1,3,3,0,0,0,0,0,1,4,4};
 int result_value[2];
 scifort_matrix_inspect_i32_batch_issymmetric(2,3,a,result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value[0]==1);
 CHECK(result_value[1]==0);
}
{ /* matrix_inspect_i32_batch.ishermitian */
 int status;
 int32_t a[18]={2,2,1,0,0,1,1,1,3,3,0,0,0,0,0,1,4,4};
 int result_value[2];
 scifort_matrix_inspect_i32_batch_ishermitian(2,3,a,result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value[0]==1);
 CHECK(result_value[1]==0);
}
{ /* matrix_inspect_i64.bandwidth */
 int status;
 int64_t a[9]={2,9007199254740994,0,9007199254740993,3,0,0,0,4};
 int lower;
 int upper;
 scifort_matrix_inspect_i64_bandwidth(3,3,a,&lower,&upper,&status);
 CHECK(status==0);
 CHECK(lower==1);
 CHECK(upper==1);
}
{ /* matrix_inspect_i64.issymmetric */
 int status;
 int64_t a[9]={2,9007199254740994,0,9007199254740993,3,0,0,0,4};
 int result_value;
 scifort_matrix_inspect_i64_issymmetric(3,a,&result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value==0);
}
{ /* matrix_inspect_i64.ishermitian */
 int status;
 int64_t a[9]={2,9007199254740994,0,9007199254740993,3,0,0,0,4};
 int result_value;
 scifort_matrix_inspect_i64_ishermitian(3,a,&result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value==0);
}
{ /* matrix_inspect_i64_batch.bandwidth */
 int status;
 int64_t a[18]={2,2,9007199254740994,0,0,1,9007199254740993,1,3,3,0,0,0,0,0,1,4,4};
 int lower[2];
 int upper[2];
 scifort_matrix_inspect_i64_batch_bandwidth(2,3,3,a,lower,upper,&status);
 CHECK(status==0);
 CHECK(lower[0]==1);
 CHECK(lower[1]==2);
 CHECK(upper[0]==1);
 CHECK(upper[1]==1);
}
{ /* matrix_inspect_i64_batch.issymmetric */
 int status;
 int64_t a[18]={2,2,9007199254740994,0,0,1,9007199254740993,1,3,3,0,0,0,0,0,1,4,4};
 int result_value[2];
 scifort_matrix_inspect_i64_batch_issymmetric(2,3,a,result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value[0]==0);
 CHECK(result_value[1]==0);
}
{ /* matrix_inspect_i64_batch.ishermitian */
 int status;
 int64_t a[18]={2,2,9007199254740994,0,0,1,9007199254740993,1,3,3,0,0,0,0,0,1,4,4};
 int result_value[2];
 scifort_matrix_inspect_i64_batch_ishermitian(2,3,a,result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value[0]==0);
 CHECK(result_value[1]==0);
}
{ /* matrix_inspect_r.bandwidth */
 int status;
 double a[9]={2.,1.,0.,1.,3.,0.,0.,0.,4.};
 int lower;
 int upper;
 scifort_matrix_inspect_r_bandwidth(3,3,a,&lower,&upper,&status);
 CHECK(status==0);
 CHECK(lower==1);
 CHECK(upper==1);
}
{ /* matrix_inspect_r.issymmetric */
 int status;
 double a[9]={2.,1.,0.,1.,3.,0.,0.,0.,4.};
 int result_value;
 scifort_matrix_inspect_r_issymmetric(3,a,&result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value==1);
}
{ /* matrix_inspect_r.ishermitian */
 int status;
 double a[9]={2.,1.,0.,1.,3.,0.,0.,0.,4.};
 int result_value;
 scifort_matrix_inspect_r_ishermitian(3,a,&result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value==1);
}
{ /* matrix_inspect_r_batch.bandwidth */
 int status;
 double a[18]={2.,2.,1.,0.,0.,1.,1.,1.,3.,3.,0.,0.,0.,0.,0.,1.,4.,4.};
 int lower[2];
 int upper[2];
 scifort_matrix_inspect_r_batch_bandwidth(2,3,3,a,lower,upper,&status);
 CHECK(status==0);
 CHECK(lower[0]==1);
 CHECK(lower[1]==2);
 CHECK(upper[0]==1);
 CHECK(upper[1]==1);
}
{ /* matrix_inspect_r_batch.issymmetric */
 int status;
 double a[18]={2.,2.,1.,0.,0.,1.,1.,1.,3.,3.,0.,0.,0.,0.,0.,1.,4.,4.};
 int result_value[2];
 scifort_matrix_inspect_r_batch_issymmetric(2,3,a,result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value[0]==1);
 CHECK(result_value[1]==0);
}
{ /* matrix_inspect_r_batch.ishermitian */
 int status;
 double a[18]={2.,2.,1.,0.,0.,1.,1.,1.,3.,3.,0.,0.,0.,0.,0.,1.,4.,4.};
 int result_value[2];
 scifort_matrix_inspect_r_batch_ishermitian(2,3,a,result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value[0]==1);
 CHECK(result_value[1]==0);
}
{ /* matrix_inspect_c.bandwidth */
 int status;
 double a[18]={2.,0.,1.,0.20000000000000001,0.,0.,1.,0.20000000000000001,3.,0.,0.,0.,0.,0.,0.,0.,4.,0.};
 int lower;
 int upper;
 scifort_matrix_inspect_c_bandwidth(3,3,a,&lower,&upper,&status);
 CHECK(status==0);
 CHECK(lower==1);
 CHECK(upper==1);
}
{ /* matrix_inspect_c.issymmetric */
 int status;
 double a[18]={2.,0.,1.,0.20000000000000001,0.,0.,1.,0.20000000000000001,3.,0.,0.,0.,0.,0.,0.,0.,4.,0.};
 int result_value;
 scifort_matrix_inspect_c_issymmetric(3,a,&result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value==1);
}
{ /* matrix_inspect_c.ishermitian */
 int status;
 double a[18]={2.,0.,1.,0.20000000000000001,0.,0.,1.,0.20000000000000001,3.,0.,0.,0.,0.,0.,0.,0.,4.,0.};
 int result_value;
 scifort_matrix_inspect_c_ishermitian(3,a,&result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value==0);
}
{ /* matrix_inspect_c_batch.bandwidth */
 int status;
 double a[36]={2.,0.,2.,0.,1.,0.20000000000000001,0.,0.,0.,0.,1.,0.,1.,0.20000000000000001,1.,0.20000000000000001,3.,0.,3.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,1.,0.,4.,0.,4.,0.};
 int lower[2];
 int upper[2];
 scifort_matrix_inspect_c_batch_bandwidth(2,3,3,a,lower,upper,&status);
 CHECK(status==0);
 CHECK(lower[0]==1);
 CHECK(lower[1]==2);
 CHECK(upper[0]==1);
 CHECK(upper[1]==1);
}
{ /* matrix_inspect_c_batch.issymmetric */
 int status;
 double a[36]={2.,0.,2.,0.,1.,0.20000000000000001,0.,0.,0.,0.,1.,0.,1.,0.20000000000000001,1.,0.20000000000000001,3.,0.,3.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,1.,0.,4.,0.,4.,0.};
 int result_value[2];
 scifort_matrix_inspect_c_batch_issymmetric(2,3,a,result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value[0]==1);
 CHECK(result_value[1]==0);
}
{ /* matrix_inspect_c_batch.ishermitian */
 int status;
 double a[36]={2.,0.,2.,0.,1.,0.20000000000000001,0.,0.,0.,0.,1.,0.,1.,0.20000000000000001,1.,0.20000000000000001,3.,0.,3.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,1.,0.,4.,0.,4.,0.};
 int result_value[2];
 scifort_matrix_inspect_c_batch_ishermitian(2,3,a,result_value,&status,1,0.,1,0.);
 CHECK(status==0);
 CHECK(result_value[0]==0);
 CHECK(result_value[1]==0);
}
{ /* indefinite_real_matrix.ldl_solve */
 int status;
 double b[4]={2.,1.,4.,2.};
 double lu[4]={1.,0.,0.,1.};
 double d[4]={0.,1.,1.,0.};
 int perm[2]={1,2};
 double x[4];
 scifort_indefinite_real_matrix_ldl_solve(2,2,lu,d,perm,b,x,&status,1);
 CHECK(status==0);
 CHECK(fabs(x[0]-(1.))<3e-10);
 CHECK(fabs(x[1]-(2.))<3e-10);
 CHECK(fabs(x[2]-(2.))<3e-10);
 CHECK(fabs(x[3]-(4.))<3e-10);
}
{ /* indefinite_real_matrix.solve_indefinite */
 int status;
 double b[4]={2.,1.,4.,2.};
 double a[4]={0.,1.,1.,0.};
 double x[4];
 scifort_indefinite_real_matrix_solve_indefinite(2,2,a,b,x,&status,1);
 CHECK(status==0);
 CHECK(fabs(x[0]-(1.))<3e-10);
 CHECK(fabs(x[1]-(2.))<3e-10);
 CHECK(fabs(x[2]-(2.))<3e-10);
 CHECK(fabs(x[3]-(4.))<3e-10);
}
{ /* indefinite_real_vector.ldl_solve */
 int status;
 double b[2]={2.,1.};
 double lu[4]={1.,0.,0.,1.};
 double d[4]={0.,1.,1.,0.};
 int perm[2]={1,2};
 double x[2];
 scifort_indefinite_real_vector_ldl_solve(2,lu,d,perm,b,x,&status,1);
 CHECK(status==0);
 CHECK(fabs(x[0]-(1.))<3e-10);
 CHECK(fabs(x[1]-(2.))<3e-10);
}
{ /* indefinite_real_vector.solve_indefinite */
 int status;
 double b[2]={2.,1.};
 double a[4]={0.,1.,1.,0.};
 double x[2];
 scifort_indefinite_real_vector_solve_indefinite(2,a,b,x,&status,1);
 CHECK(status==0);
 CHECK(fabs(x[0]-(1.))<3e-10);
 CHECK(fabs(x[1]-(2.))<3e-10);
}
{ /* band_reduce_real.band_to_tridiagonal */
 int status;
 double ab[4]={2.,1.,3.,0.};
 double d[2];
 double e[1];
 double q[4];
 scifort_band_reduce_real_band_to_tridiagonal(2,2,1,ab,d,e,&status,1,q,1);
 CHECK(status==0);
 CHECK(fabs(d[0]-(2.))<3e-10);
 CHECK(fabs(d[1]-(3.))<3e-10);
 CHECK(fabs(e[0]-(1.))<3e-10);
}
{ /* indefinite_complex_matrix.ldl_solve */
 int status;
 double b[8]={1.8999999999999999,-0.90000000000000002,0.94999999999999996,0.45000000000000001,3.7999999999999998,-1.8,1.8999999999999999,0.90000000000000002};
 double lu[8]={1.,0.,0.,0.,0.,0.,1.,0.};
 double d[8]={0.,0.,1.,0.20000000000000001,1.,-0.20000000000000001,0.,0.};
 int perm[2]={1,2};
 double x[8];
 scifort_indefinite_complex_matrix_ldl_solve(2,2,lu,d,perm,b,x,&status,1,1);
 CHECK(status==0);
 CHECK(fabs(x[0]-(1.))<3e-10);
 CHECK(fabs(x[1]-(0.25))<3e-10);
 CHECK(fabs(x[2]-(2.))<3e-10);
 CHECK(fabs(x[3]-(-0.5))<3e-10);
 CHECK(fabs(x[4]-(2.))<3e-10);
 CHECK(fabs(x[5]-(0.5))<3e-10);
 CHECK(fabs(x[6]-(4.))<3e-10);
 CHECK(fabs(x[7]-(-1.))<3e-10);
}
{ /* indefinite_complex_matrix.solve_indefinite */
 int status;
 double b[8]={1.8999999999999999,-0.90000000000000002,0.94999999999999996,0.45000000000000001,3.7999999999999998,-1.8,1.8999999999999999,0.90000000000000002};
 double a[8]={0.,0.,1.,0.20000000000000001,1.,-0.20000000000000001,0.,0.};
 double x[8];
 scifort_indefinite_complex_matrix_solve_indefinite(2,2,a,b,x,&status,1,1);
 CHECK(status==0);
 CHECK(fabs(x[0]-(1.))<3e-10);
 CHECK(fabs(x[1]-(0.25))<3e-10);
 CHECK(fabs(x[2]-(2.))<3e-10);
 CHECK(fabs(x[3]-(-0.5))<3e-10);
 CHECK(fabs(x[4]-(2.))<3e-10);
 CHECK(fabs(x[5]-(0.5))<3e-10);
 CHECK(fabs(x[6]-(4.))<3e-10);
 CHECK(fabs(x[7]-(-1.))<3e-10);
}
{ /* indefinite_complex_vector.ldl_solve */
 int status;
 double b[4]={1.8999999999999999,-0.90000000000000002,0.94999999999999996,0.45000000000000001};
 double lu[8]={1.,0.,0.,0.,0.,0.,1.,0.};
 double d[8]={0.,0.,1.,0.20000000000000001,1.,-0.20000000000000001,0.,0.};
 int perm[2]={1,2};
 double x[4];
 scifort_indefinite_complex_vector_ldl_solve(2,lu,d,perm,b,x,&status,1,1);
 CHECK(status==0);
 CHECK(fabs(x[0]-(1.))<3e-10);
 CHECK(fabs(x[1]-(0.25))<3e-10);
 CHECK(fabs(x[2]-(2.))<3e-10);
 CHECK(fabs(x[3]-(-0.5))<3e-10);
}
{ /* indefinite_complex_vector.solve_indefinite */
 int status;
 double b[4]={1.8999999999999999,-0.90000000000000002,0.94999999999999996,0.45000000000000001};
 double a[8]={0.,0.,1.,0.20000000000000001,1.,-0.20000000000000001,0.,0.};
 double x[4];
 scifort_indefinite_complex_vector_solve_indefinite(2,a,b,x,&status,1,1);
 CHECK(status==0);
 CHECK(fabs(x[0]-(1.))<3e-10);
 CHECK(fabs(x[1]-(0.25))<3e-10);
 CHECK(fabs(x[2]-(2.))<3e-10);
 CHECK(fabs(x[3]-(-0.5))<3e-10);
}
{ /* band_reduce_complex.band_to_tridiagonal */
 int status;
 double ab[8]={2.,0.,1.,0.20000000000000001,3.,0.,0.,0.};
 double d[2];
 double e[1];
 double q[8];
 scifort_band_reduce_complex_band_to_tridiagonal(2,2,1,ab,d,e,&status,1,q,1);
 CHECK(status==0);
 CHECK(fabs(d[0]-(2.))<3e-10);
 CHECK(fabs(d[1]-(3.))<3e-10);
 CHECK(fabs(e[0]-(1.019803902718557))<3e-10);
}
puts("C/C++ clients: 34 structure/solve methods");return 0;}
