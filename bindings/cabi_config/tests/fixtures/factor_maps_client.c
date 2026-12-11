/* SPDX-License-Identifier: MIT */
#include "scifort_generated_qr_map_rr_matrix.h"
#include "scifort_generated_qr_map_rr_vector.h"
#include "scifort_generated_qr_map_cc_matrix.h"
#include "scifort_generated_qr_map_cc_vector.h"
#include "scifort_generated_qr_map_rc_matrix.h"
#include "scifort_generated_qr_map_rc_vector.h"
#include "scifort_generated_qr_map_cr_matrix.h"
#include "scifort_generated_qr_map_cr_vector.h"
#include "scifort_generated_cs_decomp_real.h"
#include "scifort_generated_cs_decomp_complex.h"
#include "scifort_generated_eig_real_basis_complex.h"
#include "scifort_generated_eig_real_basis_complex_batch.h"
#include "scifort_generated_eig_real_basis_real.h"
#include "scifort_generated_eig_real_basis_real_batch.h"
#include "scifort_generated_eig_real_basis_real_values.h"
#include "scifort_generated_eig_real_basis_real_values_batch.h"
#include "scifort_generated_svd_diagonal_i32.h"
#include "scifort_generated_svd_diagonal_i32_batch.h"
#include "scifort_generated_svd_diagonal_i64.h"
#include "scifort_generated_svd_diagonal_i64_batch.h"
#include "scifort_generated_svd_diagonal_r.h"
#include "scifort_generated_svd_diagonal_r_batch.h"
#include "scifort_generated_svd_diagonal_c.h"
#include "scifort_generated_svd_diagonal_c_batch.h"
#include <stdint.h>
#include <math.h>
#include <stdio.h>
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
static void multiply(const double *a,const double *b,double *out,int m,int k,int n,int z){
 for(int j=0;j<n;j++)for(int i=0;i<m;i++){double re=0,im=0;
  for(int s=0;s<k;s++){int ai=z*(i+m*s),bi=z*(s+k*j);double ar=a[ai],br=b[bi];
   double av=z==2?a[ai+1]:0,bv=z==2?b[bi+1]:0;re+=ar*br-av*bv;im+=ar*bv+av*br;}
  out[z*(i+m*j)]=re;if(z==2)out[z*(i+m*j)+1]=im;
 }}
static int near(const double*a,const double*b,int n){
 for(int i=0;i<n;i++){if(fabs(a[i]-b[i])>3e-10*(1.+fabs(b[i])))return 0;}return 1;
}
int main(void){
{ /* qr_map_rr_matrix.qr_apply */
 int status;
 double af[6]={1.,0.,0.,0.,1.,0.};
 double tau[2]={2.,2.};
 double c[4]={1.,0.,0.,1.};
 double product[6];
 scifort_qr_map_rr_matrix_qr_apply(3,2,2,2,2,3,2,af,tau,c,product,&status,1,1);
 CHECK(status==0);
 const double expected[6]={-1.,0.,0.,0.,-1.,0.};
 CHECK(near(product,expected,6));
}
{ /* qr_map_rr_matrix.qr_multiply */
 int status;
 double a[6]={1.,2.,3.,0.,1.,2.};
 double c[4]={1.,0.,0.,1.};
 double product[6];
 double r[4];
 int32_t pivots[2];
 scifort_qr_map_rr_matrix_qr_multiply(3,2,2,2,3,2,2,a,c,product,r,&status,1,1,pivots,0);
 CHECK(status==0);
 CHECK(pivots[0]>=1 && pivots[0]<=2 && pivots[1]>=1 && pivots[1]<=2 && pivots[0]!=pivots[1]);
 double result[6],expected[6];
 multiply(product,r,result,3,2,2,1);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++){
  int at=1*(i+3*(pivots[j]-1)),out=1*(i+3*j);
  double ar=a[at],ai=0,cr=c[0],ci=0;
  expected[out]=ar*cr-ai*ci;
 }
 CHECK(near(result,expected,6));
}
{ /* qr_map_rr_vector.qr_apply */
 int status;
 double af[6]={1.,0.,0.,0.,1.,0.};
 double tau[2]={2.,2.};
 double c[2]={1.,0.};
 double product[3];
 scifort_qr_map_rr_vector_qr_apply(3,2,2,2,3,af,tau,c,product,&status,1,1);
 CHECK(status==0);
 const double expected[3]={-1.,0.,0.};
 CHECK(near(product,expected,3));
}
{ /* qr_map_rr_vector.qr_multiply */
 int status;
 double a[6]={1.,2.,3.,0.,1.,2.};
 double c[2]={1.,0.};
 double product[3];
 double r[4];
 int32_t pivots[2];
 scifort_qr_map_rr_vector_qr_multiply(3,2,2,3,2,a,c,product,r,&status,1,1,pivots,0);
 CHECK(status==0);
 CHECK(pivots[0]>=1 && pivots[0]<=2 && pivots[1]>=1 && pivots[1]<=2 && pivots[0]!=pivots[1]);
 double norm=0; for(int i=0;i<3;i++)norm+=product[i]*product[i];
 CHECK(fabs(norm-1.)<3e-10);
}
{ /* qr_map_cc_matrix.qr_apply */
 int status;
 double af[12]={1.,0.,0.,0.,0.,0.,0.,0.,1.,0.,0.,0.};
 double tau[4]={1.,1.,1.,-1.};
 double c[8]={1.,0.25,0.,0.,0.,0.,1.,0.25};
 double product[12];
 scifort_qr_map_cc_matrix_qr_apply(3,2,2,2,2,3,2,af,tau,c,product,&status,1,1);
 CHECK(status==0);
 const double expected[12]={-0.25,1.,0.,0.,0.,0.,0.,0.,0.25,-1.,0.,0.};
 CHECK(near(product,expected,12));
}
{ /* qr_map_cc_matrix.qr_multiply */
 int status;
 double a[12]={1.,0.20000000000000001,2.,0.10000000000000001,3.,0.29999999999999999,0.,-0.10000000000000001,1.,0.20000000000000001,2.,-0.20000000000000001};
 double c[8]={1.,0.25,0.,0.,0.,0.,1.,0.25};
 double product[12];
 double r[8];
 int32_t pivots[2];
 scifort_qr_map_cc_matrix_qr_multiply(3,2,2,2,3,2,2,a,c,product,r,&status,1,1,pivots,0);
 CHECK(status==0);
 CHECK(pivots[0]>=1 && pivots[0]<=2 && pivots[1]>=1 && pivots[1]<=2 && pivots[0]!=pivots[1]);
 double result[12],expected[12];
 multiply(product,r,result,3,2,2,2);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++){
  int at=2*(i+3*(pivots[j]-1)),out=2*(i+3*j);
  double ar=a[at],ai=a[at+1],cr=c[0],ci=c[1];
  expected[out]=ar*cr-ai*ci;
  expected[out+1]=ar*ci+ai*cr;
 }
 CHECK(near(result,expected,12));
}
{ /* qr_map_cc_vector.qr_apply */
 int status;
 double af[12]={1.,0.,0.,0.,0.,0.,0.,0.,1.,0.,0.,0.};
 double tau[4]={1.,1.,1.,-1.};
 double c[4]={1.,0.25,0.,0.};
 double product[6];
 scifort_qr_map_cc_vector_qr_apply(3,2,2,2,3,af,tau,c,product,&status,1,1);
 CHECK(status==0);
 const double expected[6]={-0.25,1.,0.,0.,0.,0.};
 CHECK(near(product,expected,6));
}
{ /* qr_map_cc_vector.qr_multiply */
 int status;
 double a[12]={1.,0.20000000000000001,2.,0.10000000000000001,3.,0.29999999999999999,0.,-0.10000000000000001,1.,0.20000000000000001,2.,-0.20000000000000001};
 double c[4]={1.,0.25,0.,0.};
 double product[6];
 double r[8];
 int32_t pivots[2];
 scifort_qr_map_cc_vector_qr_multiply(3,2,2,3,2,a,c,product,r,&status,1,1,pivots,0);
 CHECK(status==0);
 CHECK(pivots[0]>=1 && pivots[0]<=2 && pivots[1]>=1 && pivots[1]<=2 && pivots[0]!=pivots[1]);
 double norm=0; for(int i=0;i<6;i++)norm+=product[i]*product[i];
 CHECK(fabs(norm-1.0625)<3e-10);
}
{ /* qr_map_rc_matrix.qr_multiply */
 int status;
 double a[6]={1.,2.,3.,0.,1.,2.};
 double c[8]={1.,0.25,0.,0.,0.,0.,1.,0.25};
 double product[12];
 double r[8];
 int32_t pivots[2];
 scifort_qr_map_rc_matrix_qr_multiply(3,2,2,2,3,2,2,a,c,product,r,&status,1,1,pivots,0);
 CHECK(status==0);
 CHECK(pivots[0]>=1 && pivots[0]<=2 && pivots[1]>=1 && pivots[1]<=2 && pivots[0]!=pivots[1]);
 double result[12],expected[12];
 multiply(product,r,result,3,2,2,2);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++){
  int at=1*(i+3*(pivots[j]-1)),out=2*(i+3*j);
  double ar=a[at],ai=0,cr=c[0],ci=c[1];
  expected[out]=ar*cr-ai*ci;
  expected[out+1]=ar*ci+ai*cr;
 }
 CHECK(near(result,expected,12));
}
{ /* qr_map_rc_vector.qr_multiply */
 int status;
 double a[6]={1.,2.,3.,0.,1.,2.};
 double c[4]={1.,0.25,0.,0.};
 double product[6];
 double r[8];
 int32_t pivots[2];
 scifort_qr_map_rc_vector_qr_multiply(3,2,2,3,2,a,c,product,r,&status,1,1,pivots,0);
 CHECK(status==0);
 CHECK(pivots[0]>=1 && pivots[0]<=2 && pivots[1]>=1 && pivots[1]<=2 && pivots[0]!=pivots[1]);
 double norm=0; for(int i=0;i<6;i++)norm+=product[i]*product[i];
 CHECK(fabs(norm-1.0625)<3e-10);
}
{ /* qr_map_cr_matrix.qr_multiply */
 int status;
 double a[12]={1.,0.20000000000000001,2.,0.10000000000000001,3.,0.29999999999999999,0.,-0.10000000000000001,1.,0.20000000000000001,2.,-0.20000000000000001};
 double c[4]={1.,0.,0.,1.};
 double product[12];
 double r[8];
 int32_t pivots[2];
 scifort_qr_map_cr_matrix_qr_multiply(3,2,2,2,3,2,2,a,c,product,r,&status,1,1,pivots,0);
 CHECK(status==0);
 CHECK(pivots[0]>=1 && pivots[0]<=2 && pivots[1]>=1 && pivots[1]<=2 && pivots[0]!=pivots[1]);
 double result[12],expected[12];
 multiply(product,r,result,3,2,2,2);
 for(int j=0;j<2;j++)for(int i=0;i<3;i++){
  int at=2*(i+3*(pivots[j]-1)),out=2*(i+3*j);
  double ar=a[at],ai=a[at+1],cr=c[0],ci=0;
  expected[out]=ar*cr-ai*ci;
  expected[out+1]=ar*ci+ai*cr;
 }
 CHECK(near(result,expected,12));
}
{ /* qr_map_cr_vector.qr_multiply */
 int status;
 double a[12]={1.,0.20000000000000001,2.,0.10000000000000001,3.,0.29999999999999999,0.,-0.10000000000000001,1.,0.20000000000000001,2.,-0.20000000000000001};
 double c[2]={1.,0.};
 double product[6];
 double r[8];
 int32_t pivots[2];
 scifort_qr_map_cr_vector_qr_multiply(3,2,2,3,2,a,c,product,r,&status,1,1,pivots,0);
 CHECK(status==0);
 CHECK(pivots[0]>=1 && pivots[0]<=2 && pivots[1]>=1 && pivots[1]<=2 && pivots[0]!=pivots[1]);
 double norm=0; for(int i=0;i<6;i++)norm+=product[i]*product[i];
 CHECK(fabs(norm-1.)<3e-10);
}
{ /* cs_decomp_real.cossin */
 int status;
 double x[16]={0.98006657784124163,0.,0.19866933079506122,0.,0.,0.7648421872844885,0.,0.64421768723769102,-0.19866933079506122,-0.,0.98006657784124163,0.,-0.,-0.64421768723769102,0.,0.7648421872844885};
 double u[16];
 double cs[16];
 double vt[16];
 scifort_cs_decomp_real_cossin(4,4,4,4,4,x,2,2,u,cs,vt,&status,0,1,1);
 CHECK(status==0);
 double uu[16]={0},vv[16]={0},mid[16]={0},temp[16],result[16];
 for(int i=0;i<16;i++){uu[i]=u[i];vv[i]=vt[i];}
 for(int i=0;i<16;i++)mid[1*i]=cs[i];
 multiply(uu,mid,temp,4,4,4,1);multiply(temp,vv,result,4,4,4,1);CHECK(near(result,x,16));
}
{ /* cs_decomp_real.cossin_separate */
 int status;
 double x[16]={0.98006657784124163,0.,0.19866933079506122,0.,0.,0.7648421872844885,0.,0.64421768723769102,-0.19866933079506122,-0.,0.98006657784124163,0.,-0.,-0.64421768723769102,0.,0.7648421872844885};
 double u1[4];
 double u2[4];
 double theta[2];
 double v1t[4];
 double v2t[4];
 scifort_cs_decomp_real_cossin_separate(4,2,2,2,2,2,x,2,2,u1,u2,theta,v1t,v2t,&status,0);
 CHECK(status==0);
 double uu[16]={0},vv[16]={0},mid[16]={0},temp[16],result[16];
 for(int j=0;j<2;j++)for(int i=0;i<2;i++)for(int part=0;part<1;part++){
  uu[1*(i+4*j)+part]=u1[1*(i+2*j)+part];uu[1*(i+2+4*(j+2))+part]=u2[1*(i+2*j)+part];
  vv[1*(i+4*j)+part]=v1t[1*(i+2*j)+part];vv[1*(i+2+4*(j+2))+part]=v2t[1*(i+2*j)+part];
 }
 for(int i=0;i<2;i++){
  mid[1*(i+4*i)]=cos(theta[i]);mid[1*(i+2+4*(i+2))]=cos(theta[i]);
  mid[1*(i+4*(i+2))]=-sin(theta[i]);mid[1*(i+2+4*i)]=sin(theta[i]);
 }
 multiply(uu,mid,temp,4,4,4,1);multiply(temp,vv,result,4,4,4,1);CHECK(near(result,x,16));
}
{ /* cs_decomp_complex.cossin */
 int status;
 double x[32]={0.98006657784124163,0.,0.,0.,-0.19866933079506122,0.,0.,0.,0.,0.,0.,0.7648421872844885,0.,0.,0.,-0.64421768723769102,-0.19866933079506122,0.,0.,0.,-0.98006657784124163,0.,0.,0.,0.,0.,0.,-0.64421768723769102,0.,0.,0.,-0.7648421872844885};
 double u[32];
 double cs[16];
 double vh[32];
 scifort_cs_decomp_complex_cossin(4,4,4,4,4,x,2,2,u,cs,vh,&status,0,1,1);
 CHECK(status==0);
 double uu[32]={0},vv[32]={0},mid[32]={0},temp[32],result[32];
 for(int i=0;i<32;i++){uu[i]=u[i];vv[i]=vh[i];}
 for(int i=0;i<16;i++)mid[2*i]=cs[i];
 multiply(uu,mid,temp,4,4,4,2);multiply(temp,vv,result,4,4,4,2);CHECK(near(result,x,32));
}
{ /* cs_decomp_complex.cossin_separate */
 int status;
 double x[32]={0.98006657784124163,0.,0.,0.,-0.19866933079506122,0.,0.,0.,0.,0.,0.,0.7648421872844885,0.,0.,0.,-0.64421768723769102,-0.19866933079506122,0.,0.,0.,-0.98006657784124163,0.,0.,0.,0.,0.,0.,-0.64421768723769102,0.,0.,0.,-0.7648421872844885};
 double u1[8];
 double u2[8];
 double theta[2];
 double v1h[8];
 double v2h[8];
 scifort_cs_decomp_complex_cossin_separate(4,2,2,2,2,2,x,2,2,u1,u2,theta,v1h,v2h,&status,0);
 CHECK(status==0);
 double uu[32]={0},vv[32]={0},mid[32]={0},temp[32],result[32];
 for(int j=0;j<2;j++)for(int i=0;i<2;i++)for(int part=0;part<2;part++){
  uu[2*(i+4*j)+part]=u1[2*(i+2*j)+part];uu[2*(i+2+4*(j+2))+part]=u2[2*(i+2*j)+part];
  vv[2*(i+4*j)+part]=v1h[2*(i+2*j)+part];vv[2*(i+2+4*(j+2))+part]=v2h[2*(i+2*j)+part];
 }
 for(int i=0;i<2;i++){
  mid[2*(i+4*i)]=cos(theta[i]);mid[2*(i+2+4*(i+2))]=cos(theta[i]);
  mid[2*(i+4*(i+2))]=-sin(theta[i]);mid[2*(i+2+4*i)]=sin(theta[i]);
 }
 multiply(uu,mid,temp,4,4,4,2);multiply(temp,vv,result,4,4,4,2);CHECK(near(result,x,32));
}
{ /* eig_real_basis_complex.cdf2rdf */
 int status;
 double w[4]={1.,2.,1.,-2.};
 double v[8]={1.,0.,-0.,-1.,1.,0.,0.,1.};
 double wr[4];
 double vr[4];
 scifort_eig_real_basis_complex_cdf2rdf(2,w,v,wr,vr,&status);
 CHECK(status==0);
 const double a[4]={1.,2.,-2.,1.};
 for(int t=0;t<1;t++){
 double aa[4],ww[4],vv[4],left[4],right[4];
 for(int i=0;i<4;i++){aa[i]=a[t+1*i];ww[i]=wr[t+1*i];vv[i]=vr[t+1*i];}
 multiply(aa,vv,left,2,2,2,1);multiply(vv,ww,right,2,2,2,1);CHECK(near(left,right,4));
 }
}
{ /* eig_real_basis_complex_batch.cdf2rdf */
 int status;
 double w[8]={1.,2.,2.,4.,1.,-2.,2.,-4.};
 double v[16]={1.,0.,1.,0.,-0.,-1.,-0.,-1.,1.,0.,1.,0.,0.,1.,0.,1.};
 double wr[8];
 double vr[8];
 scifort_eig_real_basis_complex_batch_cdf2rdf(2,2,w,v,wr,vr,&status);
 CHECK(status==0);
 const double a[8]={1.,2.,2.,4.,-2.,-4.,1.,2.};
 for(int t=0;t<2;t++){
 double aa[4],ww[4],vv[4],left[4],right[4];
 for(int i=0;i<4;i++){aa[i]=a[t+2*i];ww[i]=wr[t+2*i];vv[i]=vr[t+2*i];}
 multiply(aa,vv,left,2,2,2,1);multiply(vv,ww,right,2,2,2,1);CHECK(near(left,right,4));
 }
}
{ /* eig_real_basis_real.cdf2rdf */
 int status;
 double w[2]={1.,2.};
 double v[4]={1.,0.,0.,1.};
 double wr[4];
 double vr[4];
 scifort_eig_real_basis_real_cdf2rdf(2,w,v,wr,vr,&status);
 CHECK(status==0);
 const double a[4]={1.,0.,0.,2.};
 for(int t=0;t<1;t++){
 double aa[4],ww[4],vv[4],left[4],right[4];
 for(int i=0;i<4;i++){aa[i]=a[t+1*i];ww[i]=wr[t+1*i];vv[i]=vr[t+1*i];}
 multiply(aa,vv,left,2,2,2,1);multiply(vv,ww,right,2,2,2,1);CHECK(near(left,right,4));
 }
}
{ /* eig_real_basis_real_batch.cdf2rdf */
 int status;
 double w[4]={1.,2.,2.,4.};
 double v[8]={1.,1.,0.,0.,0.,0.,1.,1.};
 double wr[8];
 double vr[8];
 scifort_eig_real_basis_real_batch_cdf2rdf(2,2,w,v,wr,vr,&status);
 CHECK(status==0);
 const double a[8]={1.,2.,0.,0.,0.,0.,2.,4.};
 for(int t=0;t<2;t++){
 double aa[4],ww[4],vv[4],left[4],right[4];
 for(int i=0;i<4;i++){aa[i]=a[t+2*i];ww[i]=wr[t+2*i];vv[i]=vr[t+2*i];}
 multiply(aa,vv,left,2,2,2,1);multiply(vv,ww,right,2,2,2,1);CHECK(near(left,right,4));
 }
}
{ /* eig_real_basis_real_values.cdf2rdf */
 int status;
 double w[2]={1.,2.};
 double v[8]={1.,0.25,0.,0.,0.,0.,1.,0.25};
 double wr[4];
 double vr[4];
 scifort_eig_real_basis_real_values_cdf2rdf(2,w,v,wr,vr,&status);
 CHECK(status==0);
 const double a[4]={1.,0.,0.,2.};
 for(int t=0;t<1;t++){
 double aa[4],ww[4],vv[4],left[4],right[4];
 for(int i=0;i<4;i++){aa[i]=a[t+1*i];ww[i]=wr[t+1*i];vv[i]=vr[t+1*i];}
 multiply(aa,vv,left,2,2,2,1);multiply(vv,ww,right,2,2,2,1);CHECK(near(left,right,4));
 }
}
{ /* eig_real_basis_real_values_batch.cdf2rdf */
 int status;
 double w[4]={1.,2.,2.,4.};
 double v[16]={1.,0.25,1.,0.25,0.,0.,0.,0.,0.,0.,0.,0.,1.,0.25,1.,0.25};
 double wr[8];
 double vr[8];
 scifort_eig_real_basis_real_values_batch_cdf2rdf(2,2,w,v,wr,vr,&status);
 CHECK(status==0);
 const double a[8]={1.,2.,0.,0.,0.,0.,2.,4.};
 for(int t=0;t<2;t++){
 double aa[4],ww[4],vv[4],left[4],right[4];
 for(int i=0;i<4;i++){aa[i]=a[t+2*i];ww[i]=wr[t+2*i];vv[i]=vr[t+2*i];}
 multiply(aa,vv,left,2,2,2,1);multiply(vv,ww,right,2,2,2,1);CHECK(near(left,right,4));
 }
}
{ /* svd_diagonal_i32.diagsvd */
 int status;
 int32_t singular_values[2]={1,2};
 int32_t result_matrix[6];
 scifort_svd_diagonal_i32_diagsvd(2,3,2,singular_values,3,2,result_matrix,&status);
 CHECK(status==0);
 const int32_t expected[6]={1,0,0,0,2,0};
 for(int i=0;i<6;i++)CHECK(result_matrix[i]==expected[i]);
}
{ /* svd_diagonal_i32_batch.diagsvd */
 int status;
 int32_t singular_values[4]={1,1,2,2};
 int32_t result_matrix[12];
 scifort_svd_diagonal_i32_batch_diagsvd(2,2,3,2,singular_values,3,2,result_matrix,&status);
 CHECK(status==0);
 const int32_t expected[12]={1,1,0,0,0,0,0,0,2,2,0,0};
 for(int i=0;i<12;i++)CHECK(result_matrix[i]==expected[i]);
}
{ /* svd_diagonal_i64.diagsvd */
 int status;
 int64_t singular_values[2]={9007199254740993,9007199254740994};
 int64_t result_matrix[6];
 scifort_svd_diagonal_i64_diagsvd(2,3,2,singular_values,3,2,result_matrix,&status);
 CHECK(status==0);
 const int64_t expected[6]={9007199254740993,0,0,0,9007199254740994,0};
 for(int i=0;i<6;i++)CHECK(result_matrix[i]==expected[i]);
}
{ /* svd_diagonal_i64_batch.diagsvd */
 int status;
 int64_t singular_values[4]={9007199254740993,9007199254740993,9007199254740994,9007199254740994};
 int64_t result_matrix[12];
 scifort_svd_diagonal_i64_batch_diagsvd(2,2,3,2,singular_values,3,2,result_matrix,&status);
 CHECK(status==0);
 const int64_t expected[12]={9007199254740993,9007199254740993,0,0,0,0,0,0,9007199254740994,9007199254740994,0,0};
 for(int i=0;i<12;i++)CHECK(result_matrix[i]==expected[i]);
}
{ /* svd_diagonal_r.diagsvd */
 int status;
 double singular_values[2]={1.,2.};
 double result_matrix[6];
 scifort_svd_diagonal_r_diagsvd(2,3,2,singular_values,3,2,result_matrix,&status);
 CHECK(status==0);
 const double expected[6]={1.,0.,0.,0.,2.,0.};
 for(int i=0;i<6;i++)CHECK(result_matrix[i]==expected[i]);
}
{ /* svd_diagonal_r_batch.diagsvd */
 int status;
 double singular_values[4]={1.,1.,2.,2.};
 double result_matrix[12];
 scifort_svd_diagonal_r_batch_diagsvd(2,2,3,2,singular_values,3,2,result_matrix,&status);
 CHECK(status==0);
 const double expected[12]={1.,1.,0.,0.,0.,0.,0.,0.,2.,2.,0.,0.};
 for(int i=0;i<12;i++)CHECK(result_matrix[i]==expected[i]);
}
{ /* svd_diagonal_c.diagsvd */
 int status;
 double singular_values[4]={1.,0.25,2.,-0.5};
 double result_matrix[12];
 scifort_svd_diagonal_c_diagsvd(2,3,2,singular_values,3,2,result_matrix,&status);
 CHECK(status==0);
 const double expected[12]={1.,0.25,0.,0.,0.,0.,0.,0.,2.,-0.5,0.,0.};
 for(int i=0;i<12;i++)CHECK(result_matrix[i]==expected[i]);
}
{ /* svd_diagonal_c_batch.diagsvd */
 int status;
 double singular_values[8]={1.,0.25,1.,0.25,2.,-0.5,2.,-0.5};
 double result_matrix[24];
 scifort_svd_diagonal_c_batch_diagsvd(2,2,3,2,singular_values,3,2,result_matrix,&status);
 CHECK(status==0);
 const double expected[24]={1.,0.25,1.,0.25,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,2.,-0.5,2.,-0.5,0.,0.,0.,0.};
 for(int i=0;i<24;i++)CHECK(result_matrix[i]==expected[i]);
}
puts("C/C++ clients: 30 factor-map methods");
return 0;
}
