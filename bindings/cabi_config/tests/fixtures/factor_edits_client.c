/* SPDX-License-Identifier: MIT */
#include "scifort_generated_ldl_real.h"
#include "scifort_generated_rq_real.h"
#include "scifort_generated_rq_real_batch.h"
#include "scifort_generated_qr_edit_real_vector.h"
#include "scifort_generated_qr_edit_real_matrix.h"
#include "scifort_generated_ldl_complex.h"
#include "scifort_generated_rq_complex.h"
#include "scifort_generated_rq_complex_batch.h"
#include "scifort_generated_qr_edit_complex_vector.h"
#include "scifort_generated_qr_edit_complex_matrix.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
static void multiply(const double *a,const double *b,double *out,int m,int k,int n,int z){
 for(int j=0;j<n;j++)for(int i=0;i<m;i++){double re=0,im=0;
  for(int s=0;s<k;s++){int ai=z*(i+m*s),bi=z*(s+k*j);double ar=a[ai],br=b[bi];
   double av=z==2?a[ai+1]:0,bv=z==2?b[bi+1]:0;re+=ar*br-av*bv;im+=ar*bv+av*br;}
  out[z*(i+m*j)]=re;if(z==2)out[z*(i+m*j)+1]=im;
 }}
static int close_values(const double *a,const double *b,int count){
 for(int i=0;i<count;i++){if(fabs(a[i]-b[i])>3e-10*(1.+fabs(b[i])))return 0;}return 1;
}
int main(void){
{ /* ldl_real.ldl */
 int status;
 double a[4]={0.,1.,1.,0.};
 double lu[4];
 double d[4];
 int perm[2];
 scifort_ldl_real_ldl(2,a,lu,d,perm,&status,1);
 CHECK(status==0);
 const double expected[4]={0.,1.,1.,0.};
 double temp[8],adjoint[8],reconstructed[8];
 multiply(lu,d,temp,2,2,2,1);
 for(int j=0;j<2;j++)for(int i=0;i<2;i++){
  adjoint[1*(i+2*j)]=lu[1*(j+2*i)];
 }
 multiply(temp,adjoint,reconstructed,2,2,2,1);
 CHECK(close_values(reconstructed,expected,4));
 CHECK(perm[0]>=1 && perm[0]<=2 && perm[1]>=1 && perm[1]<=2 && perm[0]!=perm[1]);
}
{ /* rq_real.rq */
 int status;
 double a[6]={1.,4.,2.,2.,3.,1.};
 double r[4];
 double q[6];
 scifort_rq_real_rq(2,3,2,a,r,q,&status,1,1);
 CHECK(status==0);
 const double expected[6]={1.,4.,2.,2.,3.,1.};
 double reconstructed[6];
 multiply(r,q,reconstructed,2,2,3,1);
 CHECK(close_values(reconstructed,expected,6));
}
{ /* rq_real.rq_r */
 int status;
 double a[6]={1.,4.,2.,2.,3.,1.};
 double r[6];
 scifort_rq_real_rq_r(2,3,a,r,&status,1);
 CHECK(status==0);
 const double expected[6]={1.,4.,2.,2.,3.,1.};
 for(int t=0;t<1;t++)for(int i=0;i<2;i++)for(int j=0;j<2;j++){
  double ar=0,ai=0,rr=0,ri=0;
  for(int s=0;s<3;s++){
   int ii=1*(t+1*(i+2*s)),jj=1*(t+1*(j+2*s));
   double ax=a[ii],ay=a[jj],rx=r[ii],ry=r[jj];
   double av=0,bv=0,rv=0,sv=0;
   ar+=ax*ay+av*bv;ai+=av*ay-ax*bv;rr+=rx*ry+rv*sv;ri+=rv*ry-rx*sv;
  }
  CHECK(fabs(ar-rr)<3e-10*(1.+fabs(ar)) && fabs(ai-ri)<3e-10*(1.+fabs(ai)));
 }
 CHECK(close_values(a,expected,6));
}
{ /* rq_real_batch.rq */
 int status;
 double a[12]={1.,2.,4.,8.,2.,4.,2.,4.,3.,6.,1.,2.};
 double r[8];
 double q[12];
 scifort_rq_real_batch_rq(2,2,3,2,a,r,q,&status,1,1);
 CHECK(status==0);
 const double expected[12]={1.,2.,4.,8.,2.,4.,2.,4.,3.,6.,1.,2.};
 for(int t=0;t<2;t++){
 double l[4],rr[6],e[6],out[6];
 for(int i=0;i<4;i++)for(int part=0;part<1;part++)l[1*i+part]=r[1*(t+2*i)+part];
 for(int i=0;i<6;i++)for(int part=0;part<1;part++)rr[1*i+part]=q[1*(t+2*i)+part];
 for(int i=0;i<6;i++)for(int part=0;part<1;part++)e[1*i+part]=expected[1*(t+2*i)+part];
 multiply(l,rr,out,2,2,3,1);CHECK(close_values(out,e,6));
 }
}
{ /* rq_real_batch.rq_r */
 int status;
 double a[12]={1.,2.,4.,8.,2.,4.,2.,4.,3.,6.,1.,2.};
 double r[12];
 scifort_rq_real_batch_rq_r(2,2,3,a,r,&status,1);
 CHECK(status==0);
 const double expected[12]={1.,2.,4.,8.,2.,4.,2.,4.,3.,6.,1.,2.};
 for(int t=0;t<2;t++)for(int i=0;i<2;i++)for(int j=0;j<2;j++){
  double ar=0,ai=0,rr=0,ri=0;
  for(int s=0;s<3;s++){
   int ii=1*(t+2*(i+2*s)),jj=1*(t+2*(j+2*s));
   double ax=a[ii],ay=a[jj],rx=r[ii],ry=r[jj];
   double av=0,bv=0,rv=0,sv=0;
   ar+=ax*ay+av*bv;ai+=av*ay-ax*bv;rr+=rx*ry+rv*sv;ri+=rv*ry-rx*sv;
  }
  CHECK(fabs(ar-rr)<3e-10*(1.+fabs(ar)) && fabs(ai-ri)<3e-10*(1.+fabs(ai)));
 }
 CHECK(close_values(a,expected,12));
}
{ /* qr_edit_real_vector.qr_update */
 int status;
 double q[6]={1.,0.,0.,0.,1.,0.};
 double r[4]={2.,0.,1.,3.};
 double u[3]={0.10000000000000001,0.20000000000000001,0.29999999999999999};
 double v[2]={0.20000000000000001,-0.10000000000000001};
 double qnew[6];
 double rnew[4];
 scifort_qr_edit_real_vector_qr_update(3,2,2,q,r,u,v,qnew,rnew,&status);
 CHECK(status==0);
 const double expected[6]={2.02,0.040000000000000008,0.059999999999999998,0.98999999999999999,2.98,-0.029999999999999999};
 double reconstructed[6];
 multiply(qnew,rnew,reconstructed,3,2,2,1);
 CHECK(close_values(reconstructed,expected,6));
}
{ /* qr_edit_real_vector.qr_insert */
 int status;
 double q[6]={1.,0.,0.,0.,1.,0.};
 double r[4]={2.,0.,1.,3.};
 double u[3]={0.10000000000000001,0.20000000000000001,0.29999999999999999};
 double qnew[9];
 double rnew[9];
 scifort_qr_edit_real_vector_qr_insert(3,2,2,3,3,3,3,q,r,u,2,qnew,rnew,&status,1);
 CHECK(status==0);
 const double expected[9]={2.,0.,0.,0.10000000000000001,0.20000000000000001,0.29999999999999999,1.,3.,0.};
 double reconstructed[9];
 multiply(qnew,rnew,reconstructed,3,3,3,1);
 CHECK(close_values(reconstructed,expected,9));
}
{ /* qr_edit_real_vector.qr_delete */
 int status;
 double q[6]={1.,0.,0.,0.,1.,0.};
 double r[4]={2.,0.,1.,3.};
 double qnew[4];
 double rnew[4];
 scifort_qr_edit_real_vector_qr_delete(3,2,2,2,2,2,q,r,2,qnew,rnew,&status,0,0,0);
 CHECK(status==0);
 const double expected[4]={2.,0.,1.,0.};
 double reconstructed[4];
 multiply(qnew,rnew,reconstructed,2,2,2,1);
 CHECK(close_values(reconstructed,expected,4));
}
{ /* qr_edit_real_matrix.qr_update */
 int status;
 double q[6]={1.,0.,0.,0.,1.,0.};
 double r[4]={2.,0.,1.,3.};
 double u[6]={0.10000000000000001,0.20000000000000001,0.29999999999999999,0.29999999999999999,-0.20000000000000001,0.10000000000000001};
 double v[4]={0.20000000000000001,-0.10000000000000001,0.10000000000000001,0.20000000000000001};
 double qnew[6];
 double rnew[4];
 scifort_qr_edit_real_matrix_qr_update(3,2,2,2,q,r,u,v,qnew,rnew,&status);
 CHECK(status==0);
 const double expected[6]={2.0499999999999998,0.020000000000000004,0.069999999999999993,1.05,2.9399999999999999,-0.0099999999999999967};
 double reconstructed[6];
 multiply(qnew,rnew,reconstructed,3,2,2,1);
 CHECK(close_values(reconstructed,expected,6));
}
{ /* qr_edit_real_matrix.qr_insert */
 int status;
 double q[6]={1.,0.,0.,0.,1.,0.};
 double r[4]={2.,0.,1.,3.};
 double u[6]={0.10000000000000001,0.20000000000000001,0.29999999999999999,0.29999999999999999,-0.20000000000000001,0.10000000000000001};
 double qnew[9];
 double rnew[12];
 scifort_qr_edit_real_matrix_qr_insert(3,2,2,3,2,3,3,4,q,r,u,2,qnew,rnew,&status,1);
 CHECK(status==0);
 const double expected[12]={2.,0.,0.,0.10000000000000001,0.20000000000000001,0.29999999999999999,0.29999999999999999,-0.20000000000000001,0.10000000000000001,1.,3.,0.};
 double reconstructed[12];
 multiply(qnew,rnew,reconstructed,3,3,4,1);
 CHECK(close_values(reconstructed,expected,12));
}
{ /* ldl_complex.ldl */
 int status;
 double a[8]={0.,0.,1.,-1.,1.,1.,0.,0.};
 double lu[8];
 double d[8];
 int perm[2];
 scifort_ldl_complex_ldl(2,a,lu,d,perm,&status,1,1);
 CHECK(status==0);
 const double expected[8]={0.,0.,1.,-1.,1.,1.,0.,0.};
 double temp[8],adjoint[8],reconstructed[8];
 multiply(lu,d,temp,2,2,2,2);
 for(int j=0;j<2;j++)for(int i=0;i<2;i++){
  adjoint[2*(i+2*j)]=lu[2*(j+2*i)];
  adjoint[2*(i+2*j)+1]=-lu[2*(j+2*i)+1];
 }
 multiply(temp,adjoint,reconstructed,2,2,2,2);
 CHECK(close_values(reconstructed,expected,8));
 CHECK(perm[0]>=1 && perm[0]<=2 && perm[1]>=1 && perm[1]<=2 && perm[0]!=perm[1]);
}
{ /* rq_complex.rq */
 int status;
 double a[12]={1.,0.20000000000000001,4.,0.40000000000000002,2.,-0.29999999999999999,2.,0.20000000000000001,3.,0.10000000000000001,1.,-0.10000000000000001};
 double r[8];
 double q[12];
 scifort_rq_complex_rq(2,3,2,a,r,q,&status,1,1);
 CHECK(status==0);
 const double expected[12]={1.,0.20000000000000001,4.,0.40000000000000002,2.,-0.29999999999999999,2.,0.20000000000000001,3.,0.10000000000000001,1.,-0.10000000000000001};
 double reconstructed[12];
 multiply(r,q,reconstructed,2,2,3,2);
 CHECK(close_values(reconstructed,expected,12));
}
{ /* rq_complex.rq_r */
 int status;
 double a[12]={1.,0.20000000000000001,4.,0.40000000000000002,2.,-0.29999999999999999,2.,0.20000000000000001,3.,0.10000000000000001,1.,-0.10000000000000001};
 double r[12];
 scifort_rq_complex_rq_r(2,3,a,r,&status,1);
 CHECK(status==0);
 const double expected[12]={1.,0.20000000000000001,4.,0.40000000000000002,2.,-0.29999999999999999,2.,0.20000000000000001,3.,0.10000000000000001,1.,-0.10000000000000001};
 for(int t=0;t<1;t++)for(int i=0;i<2;i++)for(int j=0;j<2;j++){
  double ar=0,ai=0,rr=0,ri=0;
  for(int s=0;s<3;s++){
   int ii=2*(t+1*(i+2*s)),jj=2*(t+1*(j+2*s));
   double ax=a[ii],ay=a[jj],rx=r[ii],ry=r[jj];
   double av=a[ii+1],bv=a[jj+1],rv=r[ii+1],sv=r[jj+1];
   ar+=ax*ay+av*bv;ai+=av*ay-ax*bv;rr+=rx*ry+rv*sv;ri+=rv*ry-rx*sv;
  }
  CHECK(fabs(ar-rr)<3e-10*(1.+fabs(ar)) && fabs(ai-ri)<3e-10*(1.+fabs(ai)));
 }
 CHECK(close_values(a,expected,12));
}
{ /* rq_complex_batch.rq */
 int status;
 double a[24]={1.,0.20000000000000001,2.,0.40000000000000002,4.,0.40000000000000002,8.,0.80000000000000004,2.,-0.29999999999999999,4.,-0.59999999999999998,2.,0.20000000000000001,4.,0.40000000000000002,3.,0.10000000000000001,6.,0.20000000000000001,1.,-0.10000000000000001,2.,-0.20000000000000001};
 double r[16];
 double q[24];
 scifort_rq_complex_batch_rq(2,2,3,2,a,r,q,&status,1,1);
 CHECK(status==0);
 const double expected[24]={1.,0.20000000000000001,2.,0.40000000000000002,4.,0.40000000000000002,8.,0.80000000000000004,2.,-0.29999999999999999,4.,-0.59999999999999998,2.,0.20000000000000001,4.,0.40000000000000002,3.,0.10000000000000001,6.,0.20000000000000001,1.,-0.10000000000000001,2.,-0.20000000000000001};
 for(int t=0;t<2;t++){
 double l[8],rr[12],e[12],out[12];
 for(int i=0;i<4;i++)for(int part=0;part<2;part++)l[2*i+part]=r[2*(t+2*i)+part];
 for(int i=0;i<6;i++)for(int part=0;part<2;part++)rr[2*i+part]=q[2*(t+2*i)+part];
 for(int i=0;i<6;i++)for(int part=0;part<2;part++)e[2*i+part]=expected[2*(t+2*i)+part];
 multiply(l,rr,out,2,2,3,2);CHECK(close_values(out,e,12));
 }
}
{ /* rq_complex_batch.rq_r */
 int status;
 double a[24]={1.,0.20000000000000001,2.,0.40000000000000002,4.,0.40000000000000002,8.,0.80000000000000004,2.,-0.29999999999999999,4.,-0.59999999999999998,2.,0.20000000000000001,4.,0.40000000000000002,3.,0.10000000000000001,6.,0.20000000000000001,1.,-0.10000000000000001,2.,-0.20000000000000001};
 double r[24];
 scifort_rq_complex_batch_rq_r(2,2,3,a,r,&status,1);
 CHECK(status==0);
 const double expected[24]={1.,0.20000000000000001,2.,0.40000000000000002,4.,0.40000000000000002,8.,0.80000000000000004,2.,-0.29999999999999999,4.,-0.59999999999999998,2.,0.20000000000000001,4.,0.40000000000000002,3.,0.10000000000000001,6.,0.20000000000000001,1.,-0.10000000000000001,2.,-0.20000000000000001};
 for(int t=0;t<2;t++)for(int i=0;i<2;i++)for(int j=0;j<2;j++){
  double ar=0,ai=0,rr=0,ri=0;
  for(int s=0;s<3;s++){
   int ii=2*(t+2*(i+2*s)),jj=2*(t+2*(j+2*s));
   double ax=a[ii],ay=a[jj],rx=r[ii],ry=r[jj];
   double av=a[ii+1],bv=a[jj+1],rv=r[ii+1],sv=r[jj+1];
   ar+=ax*ay+av*bv;ai+=av*ay-ax*bv;rr+=rx*ry+rv*sv;ri+=rv*ry-rx*sv;
  }
  CHECK(fabs(ar-rr)<3e-10*(1.+fabs(ar)) && fabs(ai-ri)<3e-10*(1.+fabs(ai)));
 }
 CHECK(close_values(a,expected,24));
}
{ /* qr_edit_complex_vector.qr_update */
 int status;
 double q[12]={1.,0.,0.,0.,0.,0.,0.,0.,1.,0.,0.,0.};
 double r[8]={2.,0.,0.,0.,1.,0.,3.,0.};
 double u[6]={0.10000000000000001,0.025000000000000001,0.20000000000000001,0.050000000000000003,0.29999999999999999,0.074999999999999997};
 double v[4]={0.20000000000000001,-0.025000000000000001,-0.10000000000000001,0.012500000000000001};
 double qnew[12];
 double rnew[8];
 scifort_qr_edit_complex_vector_qr_update(3,2,2,q,r,u,v,qnew,rnew,&status);
 CHECK(status==0);
 const double expected[12]={2.0193750000000001,0.0075000000000000015,0.038750000000000007,0.015000000000000003,0.058125000000000003,0.022499999999999999,0.99031250000000004,-0.0037500000000000007,2.9806249999999999,-0.0075000000000000015,-0.029062500000000002,-0.01125};
 double reconstructed[12];
 multiply(qnew,rnew,reconstructed,3,2,2,2);
 CHECK(close_values(reconstructed,expected,12));
}
{ /* qr_edit_complex_vector.qr_insert */
 int status;
 double q[12]={1.,0.,0.,0.,0.,0.,0.,0.,1.,0.,0.,0.};
 double r[8]={2.,0.,0.,0.,1.,0.,3.,0.};
 double u[6]={0.10000000000000001,0.025000000000000001,0.20000000000000001,0.050000000000000003,0.29999999999999999,0.074999999999999997};
 double qnew[18];
 double rnew[18];
 scifort_qr_edit_complex_vector_qr_insert(3,2,2,3,3,3,3,q,r,u,2,qnew,rnew,&status,1);
 CHECK(status==0);
 const double expected[18]={2.,0.,0.,0.,0.,0.,0.10000000000000001,0.025000000000000001,0.20000000000000001,0.050000000000000003,0.29999999999999999,0.074999999999999997,1.,0.,3.,0.,0.,0.};
 double reconstructed[18];
 multiply(qnew,rnew,reconstructed,3,3,3,2);
 CHECK(close_values(reconstructed,expected,18));
}
{ /* qr_edit_complex_vector.qr_delete */
 int status;
 double q[12]={1.,0.,0.,0.,0.,0.,0.,0.,1.,0.,0.,0.};
 double r[8]={2.,0.,0.,0.,1.,0.,3.,0.};
 double qnew[8];
 double rnew[8];
 scifort_qr_edit_complex_vector_qr_delete(3,2,2,2,2,2,q,r,2,qnew,rnew,&status,0,0,0);
 CHECK(status==0);
 const double expected[8]={2.,0.,0.,0.,1.,0.,0.,0.};
 double reconstructed[8];
 multiply(qnew,rnew,reconstructed,2,2,2,2);
 CHECK(close_values(reconstructed,expected,8));
}
{ /* qr_edit_complex_matrix.qr_update */
 int status;
 double q[12]={1.,0.,0.,0.,0.,0.,0.,0.,1.,0.,0.,0.};
 double r[8]={2.,0.,0.,0.,1.,0.,3.,0.};
 double u[12]={0.10000000000000001,0.025000000000000001,0.20000000000000001,0.050000000000000003,0.29999999999999999,0.074999999999999997,0.29999999999999999,0.074999999999999997,-0.20000000000000001,-0.050000000000000003,0.10000000000000001,0.025000000000000001};
 double v[8]={0.20000000000000001,-0.025000000000000001,-0.10000000000000001,0.012500000000000001,0.10000000000000001,-0.012500000000000001,0.20000000000000001,-0.025000000000000001};
 double qnew[12];
 double rnew[8];
 scifort_qr_edit_complex_matrix_qr_update(3,2,2,2,q,r,u,v,qnew,rnew,&status);
 CHECK(status==0);
 const double expected[12]={2.0484374999999999,0.018750000000000003,0.019375000000000003,0.0075000000000000015,0.067812499999999998,0.026249999999999999,1.0484374999999999,0.018749999999999999,2.941875,-0.022500000000000003,-0.0096874999999999999,-0.0037499999999999981};
 double reconstructed[12];
 multiply(qnew,rnew,reconstructed,3,2,2,2);
 CHECK(close_values(reconstructed,expected,12));
}
{ /* qr_edit_complex_matrix.qr_insert */
 int status;
 double q[12]={1.,0.,0.,0.,0.,0.,0.,0.,1.,0.,0.,0.};
 double r[8]={2.,0.,0.,0.,1.,0.,3.,0.};
 double u[12]={0.10000000000000001,0.025000000000000001,0.20000000000000001,0.050000000000000003,0.29999999999999999,0.074999999999999997,0.29999999999999999,0.074999999999999997,-0.20000000000000001,-0.050000000000000003,0.10000000000000001,0.025000000000000001};
 double qnew[18];
 double rnew[24];
 scifort_qr_edit_complex_matrix_qr_insert(3,2,2,3,2,3,3,4,q,r,u,2,qnew,rnew,&status,1);
 CHECK(status==0);
 const double expected[24]={2.,0.,0.,0.,0.,0.,0.10000000000000001,0.025000000000000001,0.20000000000000001,0.050000000000000003,0.29999999999999999,0.074999999999999997,0.29999999999999999,0.074999999999999997,-0.20000000000000001,-0.050000000000000003,0.10000000000000001,0.025000000000000001,1.,0.,3.,0.,0.,0.};
 double reconstructed[24];
 multiply(qnew,rnew,reconstructed,3,3,4,2);
 CHECK(close_values(reconstructed,expected,24));
}
puts("C/C++ clients: 20 factor/edit methods");
return 0;
}
