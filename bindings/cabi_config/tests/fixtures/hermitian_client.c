/* SPDX-License-Identifier: MIT */
#include "scifort_generated_hermitian_real.h"
#include "scifort_generated_hermitian_complex.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* hermitian_real.eigh */
 double a[9]={0},b[9]={0},w[3],interval[2];
 int idx[2]={1,2},status,count;
 double z[9];
 for(int i=0;i<3;i++){a[1*(i+3*i)]=i+1;b[1*(i+3*i)]=2;}
 for(int mass=0;mass<=1;mass++)for(int mode=0;mode<3;mode++)
 for(int vectors=0;vectors<=1;vectors++){
  int k=mode==0?3:2;
  interval[0]=.5;interval[1]=2;
  for(int i=0;i<9;i++)z[i]=-71;
  scifort_eigh_f64(
   3,
   k,
   k,
   2,
   2,
   a,
   w,
   &status,
   vectors,
   z,
   1,
   mode==1,
   idx,
   0,
   0,
   mass,
   b,
   0,
   9,
   mode==2,
   interval,
   &count);
  CHECK(status==0 && count==k);
  int column=0;
  for(int row=0;row<3;row++){double expected=(row+1.)/(mass?2.:1.);
   if((mode==1 && row>1) || (mode==2 && !(expected>.5 && expected<=2.)))continue;
   CHECK(fabs(w[column]-expected)<1e-12);
   if(vectors){double norm=0;for(int i=0;i<3;i++){
    double real=z[1*(i+3*column)];
    double imag=0;
    CHECK(fabs(real*((i+1.)-(mass?2.:1.)*w[column]))<1e-12);
    CHECK(fabs(imag*((i+1.)-(mass?2.:1.)*w[column]))<1e-12);
    norm+=(real*real+imag*imag)*(mass?2.:1.);}
    CHECK(fabs(norm-1)<1e-12); }
   column++;
  }
  CHECK(column==k);
  if(!vectors)for(int i=0;i<9;i++)CHECK(z[i]==-71);
 }
 { int k=1;interval[0]=0;interval[1]=10;count=-72;
 for(int i=0;i<9;i++)z[i]=-71;
 scifort_eigh_f64(
  3,
  k,
  k,
  2,
  2,
  a,
  w,
  &status,
  1,
  z,
  1,
  0,
  idx,
  0,
  0,
  0,
  b,
  0,
  9,
  1,
  interval,
  &count);
 CHECK(status==1 && count==3 && w[0]==0);
 for(int i=0;i<9;i++)CHECK(z[i]==-71);
 count=-72;w[0]=-73;
 scifort_eigh_f64(
  3,
  k,
  k,
  1,
  2,
  a,
  w,
  &status,
  1,
  z,
  1,
  0,
  idx,
  0,
  0,
  0,
  b,
  0,
  9,
  1,
  interval,
  &count);
 CHECK(status==9 && count==-72 && w[0]==-73);
 }
}
{ /* hermitian_real.eigvalsh */
 double a[9]={0},b[9]={0},w[3],interval[2];
 int idx[2]={1,2},status,count;
 for(int i=0;i<3;i++){a[1*(i+3*i)]=i+1;b[1*(i+3*i)]=2;}
 for(int mass=0;mass<=1;mass++)for(int mode=0;mode<3;mode++)
 for(int vectors=0;vectors<=0;vectors++){
  int k=mode==0?3:2;
  interval[0]=.5;interval[1]=2;
  scifort_eigvalsh_f64(
   3,
   k,
   2,
   2,
   a,
   w,
   &status,
   1,
   mode==1,
   idx,
   0,
   0,
   mass,
   b,
   0,
   9,
   mode==2,
   interval,
   &count);
  CHECK(status==0 && count==k);
  int column=0;
  for(int row=0;row<3;row++){double expected=(row+1.)/(mass?2.:1.);
   if((mode==1 && row>1) || (mode==2 && !(expected>.5 && expected<=2.)))continue;
   CHECK(fabs(w[column]-expected)<1e-12);
   column++;
  }
  CHECK(column==k);
 }
 { int k=1;interval[0]=0;interval[1]=10;count=-72;
 scifort_eigvalsh_f64(
  3,
  k,
  2,
  2,
  a,
  w,
  &status,
  1,
  0,
  idx,
  0,
  0,
  0,
  b,
  0,
  9,
  1,
  interval,
  &count);
 CHECK(status==1 && count==3 && w[0]==0);
 count=-72;w[0]=-73;
 scifort_eigvalsh_f64(
  3,
  k,
  1,
  2,
  a,
  w,
  &status,
  1,
  0,
  idx,
  0,
  0,
  0,
  b,
  0,
  9,
  1,
  interval,
  &count);
 CHECK(status==9 && count==-72 && w[0]==-73);
 }
}
{ /* hermitian_complex.eigh */
 double a[18]={0},b[18]={0},w[3],interval[2];
 int idx[2]={1,2},status,count;
 double z[18];
 for(int i=0;i<3;i++){a[2*(i+3*i)]=i+1;b[2*(i+3*i)]=2;}
 for(int mass=0;mass<=1;mass++)for(int mode=0;mode<3;mode++)
 for(int vectors=0;vectors<=1;vectors++){
  int k=mode==0?3:2;
  interval[0]=.5;interval[1]=2;
  for(int i=0;i<18;i++)z[i]=-71;
  scifort_complex_eigh_f64(
   3,
   k,
   k,
   2,
   2,
   a,
   w,
   &status,
   vectors,
   z,
   1,
   mode==1,
   idx,
   0,
   0,
   mass,
   b,
   0,
   9,
   mode==2,
   interval,
   &count);
  CHECK(status==0 && count==k);
  int column=0;
  for(int row=0;row<3;row++){double expected=(row+1.)/(mass?2.:1.);
   if((mode==1 && row>1) || (mode==2 && !(expected>.5 && expected<=2.)))continue;
   CHECK(fabs(w[column]-expected)<1e-12);
   if(vectors){double norm=0;for(int i=0;i<3;i++){
    double real=z[2*(i+3*column)];
    double imag=z[2*(i+3*column)+1];
    CHECK(fabs(real*((i+1.)-(mass?2.:1.)*w[column]))<1e-12);
    CHECK(fabs(imag*((i+1.)-(mass?2.:1.)*w[column]))<1e-12);
    norm+=(real*real+imag*imag)*(mass?2.:1.);}
    CHECK(fabs(norm-1)<1e-12); }
   column++;
  }
  CHECK(column==k);
  if(!vectors)for(int i=0;i<18;i++)CHECK(z[i]==-71);
 }
 { int k=1;interval[0]=0;interval[1]=10;count=-72;
 for(int i=0;i<18;i++)z[i]=-71;
 scifort_complex_eigh_f64(
  3,
  k,
  k,
  2,
  2,
  a,
  w,
  &status,
  1,
  z,
  1,
  0,
  idx,
  0,
  0,
  0,
  b,
  0,
  9,
  1,
  interval,
  &count);
 CHECK(status==1 && count==3 && w[0]==0);
 for(int i=0;i<18;i++)CHECK(z[i]==-71);
 count=-72;w[0]=-73;
 scifort_complex_eigh_f64(
  3,
  k,
  k,
  1,
  2,
  a,
  w,
  &status,
  1,
  z,
  1,
  0,
  idx,
  0,
  0,
  0,
  b,
  0,
  9,
  1,
  interval,
  &count);
 CHECK(status==9 && count==-72 && w[0]==-73);
 }
}
{ /* hermitian_complex.eigvalsh */
 double a[18]={0},b[18]={0},w[3],interval[2];
 int idx[2]={1,2},status,count;
 for(int i=0;i<3;i++){a[2*(i+3*i)]=i+1;b[2*(i+3*i)]=2;}
 for(int mass=0;mass<=1;mass++)for(int mode=0;mode<3;mode++)
 for(int vectors=0;vectors<=0;vectors++){
  int k=mode==0?3:2;
  interval[0]=.5;interval[1]=2;
  scifort_complex_eigvalsh_f64(
   3,
   k,
   2,
   2,
   a,
   w,
   &status,
   1,
   mode==1,
   idx,
   0,
   0,
   mass,
   b,
   0,
   9,
   mode==2,
   interval,
   &count);
  CHECK(status==0 && count==k);
  int column=0;
  for(int row=0;row<3;row++){double expected=(row+1.)/(mass?2.:1.);
   if((mode==1 && row>1) || (mode==2 && !(expected>.5 && expected<=2.)))continue;
   CHECK(fabs(w[column]-expected)<1e-12);
   column++;
  }
  CHECK(column==k);
 }
 { int k=1;interval[0]=0;interval[1]=10;count=-72;
 scifort_complex_eigvalsh_f64(
  3,
  k,
  2,
  2,
  a,
  w,
  &status,
  1,
  0,
  idx,
  0,
  0,
  0,
  b,
  0,
  9,
  1,
  interval,
  &count);
 CHECK(status==1 && count==3 && w[0]==0);
 count=-72;w[0]=-73;
 scifort_complex_eigvalsh_f64(
  3,
  k,
  1,
  2,
  a,
  w,
  &status,
  1,
  0,
  idx,
  0,
  0,
  0,
  b,
  0,
  9,
  1,
  interval,
  &count);
 CHECK(status==9 && count==-72 && w[0]==-73);
 }
}
return 0;}
