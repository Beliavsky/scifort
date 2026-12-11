/* SPDX-License-Identifier: MIT */
#include "scifort_generated_id_adaptive_real.h"
#include "scifort_generated_id_adaptive_complex.h"
#include "scifort_generated_id_fixed_real.h"
#include "scifort_generated_id_svd_real.h"
#include "scifort_generated_id_random_real.h"
#include "scifort_generated_id_svd_random_real.h"
#include "scifort_generated_id_fixed_complex.h"
#include "scifort_generated_id_svd_complex.h"
#include "scifort_generated_id_random_complex.h"
#include "scifort_generated_id_svd_random_complex.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
static void product(const double*a,const double*b,double*out,int m,int k,int n,int z){
 for(int j=0;j<n;j++)for(int i=0;i<m;i++){double re=0,im=0;
  for(int t=0;t<k;t++){int ai=z*(i+m*t),bi=z*(t+k*j);double ar=a[ai],br=b[bi];
   double av=z==2?a[ai+1]:0,bv=z==2?b[bi+1]:0;re+=ar*br-av*bv;im+=ar*bv+av*br;}
  out[z*(i+m*j)]=re;if(z==2)out[z*(i+m*j)+1]=im;
 }}
static int near(const double*a,const double*b,int n){
 for(int i=0;i<n;i++){if(fabs(a[i]-b[i])>3e-9*(1+fabs(b[i])))return 0;}return 1;
}
int main(void){
{ /* id_adaptive_real.interp_decomp_tol */
 int status;
 double a[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 int k;
 int idx[5];
 double proj[10];
 scifort_id_adaptive_real_interp_decomp_tol(4,5,2,a,1e-10,&k,idx,proj,&status);
 CHECK(status==0);
 CHECK(k==2);
 int seen[5]={0};for(int j=0;j<5;j++){CHECK(idx[j]>=1 && idx[j]<=5);seen[idx[j]-1]++;}
 for(int j=0;j<5;j++)CHECK(seen[j]==1);
 double skeleton[8],weights[10]={0},answer[20];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<1;part++)skeleton[1*(i+4*j)+part]=a[1*(i+4*(idx[j]-1))+part];
 for(int j=0;j<2;j++)weights[1*(j+2*(idx[j]-1))]=1;
 for(int j=2;j<5;j++)for(int i=0;i<2;i++)for(int part=0;part<1;part++)weights[1*(i+2*(idx[j]-1))+part]=proj[1*(i+2*(j-2))+part];
 product(skeleton,weights,answer,4,2,5,1);CHECK(near(answer,a,20));
}
{ /* id_adaptive_real.randomized_interp_decomp_tol */
 int status;
 double a[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 int k;
 int idx[5];
 double proj[10];
 scifort_id_adaptive_real_randomized_interp_decomp_tol(4,5,2,a,1e-10,&k,idx,proj,&status,1,17,1,2);
 CHECK(status==0);
 CHECK(k==2);
 int seen[5]={0};for(int j=0;j<5;j++){CHECK(idx[j]>=1 && idx[j]<=5);seen[idx[j]-1]++;}
 for(int j=0;j<5;j++)CHECK(seen[j]==1);
 double skeleton[8],weights[10]={0},answer[20];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<1;part++)skeleton[1*(i+4*j)+part]=a[1*(i+4*(idx[j]-1))+part];
 for(int j=0;j<2;j++)weights[1*(j+2*(idx[j]-1))]=1;
 for(int j=2;j<5;j++)for(int i=0;i<2;i++)for(int part=0;part<1;part++)weights[1*(i+2*(idx[j]-1))+part]=proj[1*(i+2*(j-2))+part];
 product(skeleton,weights,answer,4,2,5,1);CHECK(near(answer,a,20));
}
{ /* id_adaptive_real.interpolative_svd_tol */
 int status;
 double a[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 int k;
 double u[8];
 double s[2];
 double v[10];
 scifort_id_adaptive_real_interpolative_svd_tol(4,5,2,a,1e-10,&k,u,s,v,&status);
 CHECK(status==0);
 CHECK(k==2);
 const double original[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 double scaled[8],vh[10],answer[20];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<1;part++)scaled[1*(i+4*j)+part]=u[1*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[1*(i+2*j)]=v[1*(j+5*i)];
 }
 product(scaled,vh,answer,4,2,5,1);
 CHECK(near(answer,original,20));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
{ /* id_adaptive_real.randomized_interpolative_svd_tol */
 int status;
 double a[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 int k;
 double u[8];
 double s[2];
 double v[10];
 scifort_id_adaptive_real_randomized_interpolative_svd_tol(4,5,2,a,1e-10,&k,u,s,v,&status,1,17,1,2);
 CHECK(status==0);
 CHECK(k==2);
 const double original[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 double scaled[8],vh[10],answer[20];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<1;part++)scaled[1*(i+4*j)+part]=u[1*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[1*(i+2*j)]=v[1*(j+5*i)];
 }
 product(scaled,vh,answer,4,2,5,1);
 CHECK(near(answer,original,20));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
{ /* id_adaptive_complex.interp_decomp_tol */
 int status;
 double a[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 int k;
 int idx[5];
 double proj[20];
 scifort_id_adaptive_complex_interp_decomp_tol(4,5,2,a,1e-10,&k,idx,proj,&status);
 CHECK(status==0);
 CHECK(k==2);
 int seen[5]={0};for(int j=0;j<5;j++){CHECK(idx[j]>=1 && idx[j]<=5);seen[idx[j]-1]++;}
 for(int j=0;j<5;j++)CHECK(seen[j]==1);
 double skeleton[16],weights[20]={0},answer[40];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<2;part++)skeleton[2*(i+4*j)+part]=a[2*(i+4*(idx[j]-1))+part];
 for(int j=0;j<2;j++)weights[2*(j+2*(idx[j]-1))]=1;
 for(int j=2;j<5;j++)for(int i=0;i<2;i++)for(int part=0;part<2;part++)weights[2*(i+2*(idx[j]-1))+part]=proj[2*(i+2*(j-2))+part];
 product(skeleton,weights,answer,4,2,5,2);CHECK(near(answer,a,40));
}
{ /* id_adaptive_complex.randomized_interp_decomp_tol */
 int status;
 double a[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 int k;
 int idx[5];
 double proj[20];
 scifort_id_adaptive_complex_randomized_interp_decomp_tol(4,5,2,a,1e-10,&k,idx,proj,&status,1,17,1,2);
 CHECK(status==0);
 CHECK(k==2);
 int seen[5]={0};for(int j=0;j<5;j++){CHECK(idx[j]>=1 && idx[j]<=5);seen[idx[j]-1]++;}
 for(int j=0;j<5;j++)CHECK(seen[j]==1);
 double skeleton[16],weights[20]={0},answer[40];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<2;part++)skeleton[2*(i+4*j)+part]=a[2*(i+4*(idx[j]-1))+part];
 for(int j=0;j<2;j++)weights[2*(j+2*(idx[j]-1))]=1;
 for(int j=2;j<5;j++)for(int i=0;i<2;i++)for(int part=0;part<2;part++)weights[2*(i+2*(idx[j]-1))+part]=proj[2*(i+2*(j-2))+part];
 product(skeleton,weights,answer,4,2,5,2);CHECK(near(answer,a,40));
}
{ /* id_adaptive_complex.interpolative_svd_tol */
 int status;
 double a[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 int k;
 double u[16];
 double s[2];
 double v[20];
 scifort_id_adaptive_complex_interpolative_svd_tol(4,5,2,a,1e-10,&k,u,s,v,&status);
 CHECK(status==0);
 CHECK(k==2);
 const double original[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 double scaled[16],vh[20],answer[40];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<2;part++)scaled[2*(i+4*j)+part]=u[2*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[2*(i+2*j)]=v[2*(j+5*i)];
 vh[2*(i+2*j)+1]=-v[2*(j+5*i)+1];
 }
 product(scaled,vh,answer,4,2,5,2);
 CHECK(near(answer,original,40));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
{ /* id_adaptive_complex.randomized_interpolative_svd_tol */
 int status;
 double a[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 int k;
 double u[16];
 double s[2];
 double v[20];
 scifort_id_adaptive_complex_randomized_interpolative_svd_tol(4,5,2,a,1e-10,&k,u,s,v,&status,1,17,1,2);
 CHECK(status==0);
 CHECK(k==2);
 const double original[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 double scaled[16],vh[20],answer[40];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<2;part++)scaled[2*(i+4*j)+part]=u[2*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[2*(i+2*j)]=v[2*(j+5*i)];
 vh[2*(i+2*j)+1]=-v[2*(j+5*i)+1];
 }
 product(scaled,vh,answer,4,2,5,2);
 CHECK(near(answer,original,40));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
{ /* id_fixed_real.interp_decomp */
 int status;
 double a[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 int idx[5];
 double proj[6];
 scifort_id_fixed_real_interp_decomp(4,5,2,3,a,2,idx,proj,&status);
 CHECK(status==0);
 int seen[5]={0};for(int j=0;j<5;j++){CHECK(idx[j]>=1 && idx[j]<=5);seen[idx[j]-1]++;}
 for(int j=0;j<5;j++)CHECK(seen[j]==1);
 double skeleton[8],weights[10]={0},answer[20];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<1;part++)skeleton[1*(i+4*j)+part]=a[1*(i+4*(idx[j]-1))+part];
 for(int j=0;j<2;j++)weights[1*(j+2*(idx[j]-1))]=1;
 for(int j=2;j<5;j++)for(int i=0;i<2;i++)for(int part=0;part<1;part++)weights[1*(i+2*(idx[j]-1))+part]=proj[1*(i+2*(j-2))+part];
 product(skeleton,weights,answer,4,2,5,1);CHECK(near(answer,a,20));
}
{ /* id_fixed_real.reconstruct_skel_matrix */
 int status;
 double a[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 int idx[5]={1,2,3,4,5};
 double b[8];
 scifort_id_fixed_real_reconstruct_skel_matrix(4,5,2,a,2,idx,b,&status);
 CHECK(status==0);
 const double expected[8]={1.,0.,1.,2.,0.,1.,1.,-1.};
 CHECK(near(b,expected,8));
}
{ /* id_fixed_real.reconstruct_interp_matrix */
 int status;
 int idx[5]={1,2,3,4,5};
 double proj[6]={1.,1.,2.,-1.,-1.,2.};
 double p[10];
 scifort_id_fixed_real_reconstruct_interp_matrix(5,2,3,idx,proj,p,&status);
 CHECK(status==0);
 const double expected[10]={1.,0.,0.,1.,1.,1.,2.,-1.,-1.,2.};
 CHECK(near(p,expected,10));
}
{ /* id_fixed_real.reconstruct_matrix_from_id */
 int status;
 double b[8]={1.,0.,1.,2.,0.,1.,1.,-1.};
 int idx[5]={1,2,3,4,5};
 double proj[6]={1.,1.,2.,-1.,-1.,2.};
 double a[20];
 scifort_id_fixed_real_reconstruct_matrix_from_id(4,2,5,3,b,idx,proj,a,&status);
 CHECK(status==0);
 const double expected[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 CHECK(near(a,expected,20));
}
{ /* id_fixed_real.id_to_svd */
 int status;
 double b[8]={1.,0.,1.,2.,0.,1.,1.,-1.};
 int idx[5]={1,2,3,4,5};
 double proj[6]={1.,1.,2.,-1.,-1.,2.};
 double u[8];
 double s[2];
 double v[10];
 scifort_id_fixed_real_id_to_svd(4,2,5,3,b,idx,proj,u,s,v,&status);
 CHECK(status==0);
 const double original[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 double scaled[8],vh[10],answer[20];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<1;part++)scaled[1*(i+4*j)+part]=u[1*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[1*(i+2*j)]=v[1*(j+5*i)];
 }
 product(scaled,vh,answer,4,2,5,1);
 CHECK(near(answer,original,20));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
{ /* id_svd_real.interpolative_svd */
 int status;
 double a[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 double u[8];
 double s[2];
 double v[10];
 scifort_id_svd_real_interpolative_svd(4,5,2,a,2,u,s,v,&status);
 CHECK(status==0);
 const double original[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 double scaled[8],vh[10],answer[20];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<1;part++)scaled[1*(i+4*j)+part]=u[1*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[1*(i+2*j)]=v[1*(j+5*i)];
 }
 product(scaled,vh,answer,4,2,5,1);
 CHECK(near(answer,original,20));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
{ /* id_random_real.randomized_interp_decomp */
 int status;
 double a[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 int idx[5];
 double proj[6];
 scifort_id_random_real_randomized_interp_decomp(4,5,2,3,a,2,idx,proj,&status,1,17,1,2);
 CHECK(status==0);
 int seen[5]={0};for(int j=0;j<5;j++){CHECK(idx[j]>=1 && idx[j]<=5);seen[idx[j]-1]++;}
 for(int j=0;j<5;j++)CHECK(seen[j]==1);
 double skeleton[8],weights[10]={0},answer[20];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<1;part++)skeleton[1*(i+4*j)+part]=a[1*(i+4*(idx[j]-1))+part];
 for(int j=0;j<2;j++)weights[1*(j+2*(idx[j]-1))]=1;
 for(int j=2;j<5;j++)for(int i=0;i<2;i++)for(int part=0;part<1;part++)weights[1*(i+2*(idx[j]-1))+part]=proj[1*(i+2*(j-2))+part];
 product(skeleton,weights,answer,4,2,5,1);CHECK(near(answer,a,20));
}
{ /* id_svd_random_real.randomized_interpolative_svd */
 int status;
 double a[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 double u[8];
 double s[2];
 double v[10];
 scifort_id_svd_random_real_randomized_interpolative_svd(4,5,2,a,2,u,s,v,&status,1,17,1,2);
 CHECK(status==0);
 const double original[20]={1.,0.,1.,2.,0.,1.,1.,-1.,1.,1.,2.,1.,2.,-1.,1.,5.,-1.,2.,1.,-4.};
 double scaled[8],vh[10],answer[20];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<1;part++)scaled[1*(i+4*j)+part]=u[1*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[1*(i+2*j)]=v[1*(j+5*i)];
 }
 product(scaled,vh,answer,4,2,5,1);
 CHECK(near(answer,original,20));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
{ /* id_fixed_complex.interp_decomp */
 int status;
 double a[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 int idx[5];
 double proj[12];
 scifort_id_fixed_complex_interp_decomp(4,5,2,3,a,2,idx,proj,&status);
 CHECK(status==0);
 int seen[5]={0};for(int j=0;j<5;j++){CHECK(idx[j]>=1 && idx[j]<=5);seen[idx[j]-1]++;}
 for(int j=0;j<5;j++)CHECK(seen[j]==1);
 double skeleton[16],weights[20]={0},answer[40];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<2;part++)skeleton[2*(i+4*j)+part]=a[2*(i+4*(idx[j]-1))+part];
 for(int j=0;j<2;j++)weights[2*(j+2*(idx[j]-1))]=1;
 for(int j=2;j<5;j++)for(int i=0;i<2;i++)for(int part=0;part<2;part++)weights[2*(i+2*(idx[j]-1))+part]=proj[2*(i+2*(j-2))+part];
 product(skeleton,weights,answer,4,2,5,2);CHECK(near(answer,a,40));
}
{ /* id_fixed_complex.reconstruct_skel_matrix */
 int status;
 double a[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 int idx[5]={1,2,3,4,5};
 double b[16];
 scifort_id_fixed_complex_reconstruct_skel_matrix(4,5,2,a,2,idx,b,&status);
 CHECK(status==0);
 const double expected[16]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5};
 CHECK(near(b,expected,16));
}
{ /* id_fixed_complex.reconstruct_interp_matrix */
 int status;
 int idx[5]={1,2,3,4,5};
 double proj[12]={1.,0.10000000000000001,1.,0.20000000000000001,2.,0.20000000000000001,-1.,-0.10000000000000001,-1.,-0.10000000000000001,2.,0.10000000000000001};
 double p[20];
 scifort_id_fixed_complex_reconstruct_interp_matrix(5,2,3,idx,proj,p,&status);
 CHECK(status==0);
 const double expected[20]={1.,0.,0.,0.,0.,0.,1.,0.,1.,0.10000000000000001,1.,0.20000000000000001,2.,0.20000000000000001,-1.,-0.10000000000000001,-1.,-0.10000000000000001,2.,0.10000000000000001};
 CHECK(near(p,expected,20));
}
{ /* id_fixed_complex.reconstruct_matrix_from_id */
 int status;
 double b[16]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5};
 int idx[5]={1,2,3,4,5};
 double proj[12]={1.,0.10000000000000001,1.,0.20000000000000001,2.,0.20000000000000001,-1.,-0.10000000000000001,-1.,-0.10000000000000001,2.,0.10000000000000001};
 double a[40];
 scifort_id_fixed_complex_reconstruct_matrix_from_id(4,2,5,3,b,idx,proj,a,&status);
 CHECK(status==0);
 const double expected[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 CHECK(near(a,expected,40));
}
{ /* id_fixed_complex.id_to_svd */
 int status;
 double b[16]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5};
 int idx[5]={1,2,3,4,5};
 double proj[12]={1.,0.10000000000000001,1.,0.20000000000000001,2.,0.20000000000000001,-1.,-0.10000000000000001,-1.,-0.10000000000000001,2.,0.10000000000000001};
 double u[16];
 double s[2];
 double v[20];
 scifort_id_fixed_complex_id_to_svd(4,2,5,3,b,idx,proj,u,s,v,&status);
 CHECK(status==0);
 const double original[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 double scaled[16],vh[20],answer[40];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<2;part++)scaled[2*(i+4*j)+part]=u[2*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[2*(i+2*j)]=v[2*(j+5*i)];
 vh[2*(i+2*j)+1]=-v[2*(j+5*i)+1];
 }
 product(scaled,vh,answer,4,2,5,2);
 CHECK(near(answer,original,40));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
{ /* id_svd_complex.interpolative_svd */
 int status;
 double a[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 double u[16];
 double s[2];
 double v[20];
 scifort_id_svd_complex_interpolative_svd(4,5,2,a,2,u,s,v,&status);
 CHECK(status==0);
 const double original[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 double scaled[16],vh[20],answer[40];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<2;part++)scaled[2*(i+4*j)+part]=u[2*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[2*(i+2*j)]=v[2*(j+5*i)];
 vh[2*(i+2*j)+1]=-v[2*(j+5*i)+1];
 }
 product(scaled,vh,answer,4,2,5,2);
 CHECK(near(answer,original,40));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
{ /* id_random_complex.randomized_interp_decomp */
 int status;
 double a[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 int idx[5];
 double proj[12];
 scifort_id_random_complex_randomized_interp_decomp(4,5,2,3,a,2,idx,proj,&status,1,17,1,2);
 CHECK(status==0);
 int seen[5]={0};for(int j=0;j<5;j++){CHECK(idx[j]>=1 && idx[j]<=5);seen[idx[j]-1]++;}
 for(int j=0;j<5;j++)CHECK(seen[j]==1);
 double skeleton[16],weights[20]={0},answer[40];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<2;part++)skeleton[2*(i+4*j)+part]=a[2*(i+4*(idx[j]-1))+part];
 for(int j=0;j<2;j++)weights[2*(j+2*(idx[j]-1))]=1;
 for(int j=2;j<5;j++)for(int i=0;i<2;i++)for(int part=0;part<2;part++)weights[2*(i+2*(idx[j]-1))+part]=proj[2*(i+2*(j-2))+part];
 product(skeleton,weights,answer,4,2,5,2);CHECK(near(answer,a,40));
}
{ /* id_svd_random_complex.randomized_interpolative_svd */
 int status;
 double a[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 double u[16];
 double s[2];
 double v[20];
 scifort_id_svd_random_complex_randomized_interpolative_svd(4,5,2,a,2,u,s,v,&status,1,17,1,2);
 CHECK(status==0);
 const double original[40]={1.,0.25,0.,0.,1.,0.25,2.,0.5,0.,0.,1.,0.5,1.,0.5,-1.,-0.5,0.97499999999999998,0.34999999999999998,0.90000000000000002,0.69999999999999996,1.875,1.05,1.05,0.,1.95,0.69999999999999996,-0.94999999999999996,-0.59999999999999998,1.,0.10000000000000001,4.8499999999999996,2.,-0.97499999999999998,-0.34999999999999998,1.95,1.1000000000000001,0.97500000000000009,0.75,-3.8999999999999999,-1.8};
 double scaled[16],vh[20],answer[40];
 for(int j=0;j<2;j++)for(int i=0;i<4;i++)for(int part=0;part<2;part++)scaled[2*(i+4*j)+part]=u[2*(i+4*j)+part]*s[j];
 for(int j=0;j<5;j++)for(int i=0;i<2;i++){vh[2*(i+2*j)]=v[2*(j+5*i)];
 vh[2*(i+2*j)+1]=-v[2*(j+5*i)+1];
 }
 product(scaled,vh,answer,4,2,5,2);
 CHECK(near(answer,original,40));
 CHECK(s[0]>=s[1] && s[1]>=0);
}
 puts("C/C++ clients: 24 interpolative methods");return 0;}
