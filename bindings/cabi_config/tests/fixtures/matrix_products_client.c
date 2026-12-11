/* SPDX-License-Identifier: MIT */
#include "scifort_generated_khatri_rao_i32_i32_22.h"
#include "scifort_generated_khatri_rao_i32_i32_33.h"
#include "scifort_generated_khatri_rao_i32_i32_23.h"
#include "scifort_generated_khatri_rao_i32_i32_32.h"
#include "scifort_generated_khatri_rao_i32_i64_22.h"
#include "scifort_generated_khatri_rao_i32_i64_33.h"
#include "scifort_generated_khatri_rao_i32_i64_23.h"
#include "scifort_generated_khatri_rao_i32_i64_32.h"
#include "scifort_generated_khatri_rao_i32_r_22.h"
#include "scifort_generated_khatri_rao_i32_r_33.h"
#include "scifort_generated_khatri_rao_i32_r_23.h"
#include "scifort_generated_khatri_rao_i32_r_32.h"
#include "scifort_generated_khatri_rao_i32_c_22.h"
#include "scifort_generated_khatri_rao_i32_c_33.h"
#include "scifort_generated_khatri_rao_i32_c_23.h"
#include "scifort_generated_khatri_rao_i32_c_32.h"
#include "scifort_generated_khatri_rao_i64_i32_22.h"
#include "scifort_generated_khatri_rao_i64_i32_33.h"
#include "scifort_generated_khatri_rao_i64_i32_23.h"
#include "scifort_generated_khatri_rao_i64_i32_32.h"
#include "scifort_generated_khatri_rao_i64_i64_22.h"
#include "scifort_generated_khatri_rao_i64_i64_33.h"
#include "scifort_generated_khatri_rao_i64_i64_23.h"
#include "scifort_generated_khatri_rao_i64_i64_32.h"
#include "scifort_generated_khatri_rao_i64_r_22.h"
#include "scifort_generated_khatri_rao_i64_r_33.h"
#include "scifort_generated_khatri_rao_i64_r_23.h"
#include "scifort_generated_khatri_rao_i64_r_32.h"
#include "scifort_generated_khatri_rao_i64_c_22.h"
#include "scifort_generated_khatri_rao_i64_c_33.h"
#include "scifort_generated_khatri_rao_i64_c_23.h"
#include "scifort_generated_khatri_rao_i64_c_32.h"
#include "scifort_generated_khatri_rao_r_i32_22.h"
#include "scifort_generated_khatri_rao_r_i32_33.h"
#include "scifort_generated_khatri_rao_r_i32_23.h"
#include "scifort_generated_khatri_rao_r_i32_32.h"
#include "scifort_generated_khatri_rao_r_i64_22.h"
#include "scifort_generated_khatri_rao_r_i64_33.h"
#include "scifort_generated_khatri_rao_r_i64_23.h"
#include "scifort_generated_khatri_rao_r_i64_32.h"
#include "scifort_generated_khatri_rao_r_r_22.h"
#include "scifort_generated_khatri_rao_r_r_33.h"
#include "scifort_generated_khatri_rao_r_r_23.h"
#include "scifort_generated_khatri_rao_r_r_32.h"
#include "scifort_generated_khatri_rao_r_c_22.h"
#include "scifort_generated_khatri_rao_r_c_33.h"
#include "scifort_generated_khatri_rao_r_c_23.h"
#include "scifort_generated_khatri_rao_r_c_32.h"
#include "scifort_generated_khatri_rao_c_i32_22.h"
#include "scifort_generated_khatri_rao_c_i32_33.h"
#include "scifort_generated_khatri_rao_c_i32_23.h"
#include "scifort_generated_khatri_rao_c_i32_32.h"
#include "scifort_generated_khatri_rao_c_i64_22.h"
#include "scifort_generated_khatri_rao_c_i64_33.h"
#include "scifort_generated_khatri_rao_c_i64_23.h"
#include "scifort_generated_khatri_rao_c_i64_32.h"
#include "scifort_generated_khatri_rao_c_r_22.h"
#include "scifort_generated_khatri_rao_c_r_33.h"
#include "scifort_generated_khatri_rao_c_r_23.h"
#include "scifort_generated_khatri_rao_c_r_32.h"
#include "scifort_generated_khatri_rao_c_c_22.h"
#include "scifort_generated_khatri_rao_c_c_33.h"
#include "scifort_generated_khatri_rao_c_c_23.h"
#include "scifort_generated_khatri_rao_c_c_32.h"
#include "scifort_generated_block_diagonal.h"
#include <stdint.h>
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;}}while(0)
int main(void){
{ /* khatri_rao_i32_i32_22 */
 int status;
 int32_t a[6]={1,2,3,4,5,6};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 int32_t out[18];
 scifort_khatri_rao_i32_i32_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const int32_t expected[18]={1,2,3,2,4,6,12,15,18,16,20,24,35,40,45,42,48,54};
 for(int i=0;i<18;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i32_i32_33 */
 int status;
 int32_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 int32_t out[36];
 scifort_khatri_rao_i32_i32_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int32_t expected[36]={1,2,2,4,3,6,3,4,6,8,9,12,20,24,25,30,30,36,28,32,35,40,42,48,63,70,72,80,81,90,77,84,88,96,99,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i32_i32_23 */
 int status;
 int32_t a[6]={1,2,3,4,5,6};
 int32_t b[18]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18};
 int32_t out[36];
 scifort_khatri_rao_i32_i32_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int32_t expected[36]={1,2,3,4,5,6,2,4,6,8,10,12,21,24,27,30,33,36,28,32,36,40,44,48,65,70,75,80,85,90,78,84,90,96,102,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i32_i32_32 */
 int status;
 int32_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 int32_t out[36];
 scifort_khatri_rao_i32_i32_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int32_t expected[36]={1,2,2,4,3,6,3,4,6,8,9,12,20,24,25,30,30,36,28,32,35,40,42,48,63,70,72,80,81,90,77,84,88,96,99,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i32_i64_22 */
 int status;
 int32_t a[6]={1,2,3,4,5,6};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 int64_t out[18];
 scifort_khatri_rao_i32_i64_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[18]={1,2,3,2,4,6,12,15,18,16,20,24,35,40,45,42,48,54};
 for(int i=0;i<18;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i32_i64_33 */
 int status;
 int32_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 int64_t out[36];
 scifort_khatri_rao_i32_i64_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[36]={1,2,2,4,3,6,3,4,6,8,9,12,20,24,25,30,30,36,28,32,35,40,42,48,63,70,72,80,81,90,77,84,88,96,99,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i32_i64_23 */
 int status;
 int32_t a[6]={1,2,3,4,5,6};
 int64_t b[18]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18};
 int64_t out[36];
 scifort_khatri_rao_i32_i64_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[36]={1,2,3,4,5,6,2,4,6,8,10,12,21,24,27,30,33,36,28,32,36,40,44,48,65,70,75,80,85,90,78,84,90,96,102,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i32_i64_32 */
 int status;
 int32_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 int64_t out[36];
 scifort_khatri_rao_i32_i64_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[36]={1,2,2,4,3,6,3,4,6,8,9,12,20,24,25,30,30,36,28,32,35,40,42,48,63,70,72,80,81,90,77,84,88,96,99,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i32_r_22 */
 int status;
 int32_t a[6]={1,2,3,4,5,6};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[18];
 scifort_khatri_rao_i32_r_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[18]={1.,2.,3.,2.,4.,6.,12.,15.,18.,16.,20.,24.,35.,40.,45.,42.,48.,54.};
 for(int i=0;i<18;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i32_r_33 */
 int status;
 int32_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[36];
 scifort_khatri_rao_i32_r_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i32_r_23 */
 int status;
 int32_t a[6]={1,2,3,4,5,6};
 double b[18]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.,13.,14.,15.,16.,17.,18.};
 double out[36];
 scifort_khatri_rao_i32_r_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,3.,4.,5.,6.,2.,4.,6.,8.,10.,12.,21.,24.,27.,30.,33.,36.,28.,32.,36.,40.,44.,48.,65.,70.,75.,80.,85.,90.,78.,84.,90.,96.,102.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i32_r_32 */
 int status;
 int32_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[36];
 scifort_khatri_rao_i32_r_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i32_c_22 */
 int status;
 int32_t a[6]={1,2,3,4,5,6};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[36];
 scifort_khatri_rao_i32_c_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,-0.125,2.,-0.25,3.,-0.375,2.,-0.25,4.,-0.5,6.,-0.75,12.,-1.5,15.,-1.875,18.,-2.25,16.,-2.,20.,-2.5,24.,-3.,35.,-4.375,40.,-5.,45.,-5.625,42.,-5.25,48.,-6.,54.,-6.75};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i32_c_33 */
 int status;
 int32_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[72];
 scifort_khatri_rao_i32_c_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,-0.125,2.,-0.25,2.,-0.25,4.,-0.5,3.,-0.375,6.,-0.75,3.,-0.375,4.,-0.5,6.,-0.75,8.,-1.,9.,-1.125,12.,-1.5,20.,-2.5,24.,-3.,25.,-3.125,30.,-3.75,30.,-3.75,36.,-4.5,28.,-3.5,32.,-4.,35.,-4.375,40.,-5.,42.,-5.25,48.,-6.,63.,-7.875,70.,-8.75,72.,-9.,80.,-10.,81.,-10.125,90.,-11.25,77.,-9.625,84.,-10.5,88.,-11.,96.,-12.,99.,-12.375,108.,-13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i32_c_23 */
 int status;
 int32_t a[6]={1,2,3,4,5,6};
 double b[36]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125,10.,-1.25,11.,-1.375,12.,-1.5,13.,-1.625,14.,-1.75,15.,-1.875,16.,-2.,17.,-2.125,18.,-2.25};
 double out[72];
 scifort_khatri_rao_i32_c_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,2.,-0.25,4.,-0.5,6.,-0.75,8.,-1.,10.,-1.25,12.,-1.5,21.,-2.625,24.,-3.,27.,-3.375,30.,-3.75,33.,-4.125,36.,-4.5,28.,-3.5,32.,-4.,36.,-4.5,40.,-5.,44.,-5.5,48.,-6.,65.,-8.125,70.,-8.75,75.,-9.375,80.,-10.,85.,-10.625,90.,-11.25,78.,-9.75,84.,-10.5,90.,-11.25,96.,-12.,102.,-12.75,108.,-13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i32_c_32 */
 int status;
 int32_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[72];
 scifort_khatri_rao_i32_c_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,-0.125,2.,-0.25,2.,-0.25,4.,-0.5,3.,-0.375,6.,-0.75,3.,-0.375,4.,-0.5,6.,-0.75,8.,-1.,9.,-1.125,12.,-1.5,20.,-2.5,24.,-3.,25.,-3.125,30.,-3.75,30.,-3.75,36.,-4.5,28.,-3.5,32.,-4.,35.,-4.375,40.,-5.,42.,-5.25,48.,-6.,63.,-7.875,70.,-8.75,72.,-9.,80.,-10.,81.,-10.125,90.,-11.25,77.,-9.625,84.,-10.5,88.,-11.,96.,-12.,99.,-12.375,108.,-13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i64_i32_22 */
 int status;
 int64_t a[6]={1,2,3,4,5,6};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 int64_t out[18];
 scifort_khatri_rao_i64_i32_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[18]={1,2,3,2,4,6,12,15,18,16,20,24,35,40,45,42,48,54};
 for(int i=0;i<18;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i64_i32_33 */
 int status;
 int64_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 int64_t out[36];
 scifort_khatri_rao_i64_i32_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[36]={1,2,2,4,3,6,3,4,6,8,9,12,20,24,25,30,30,36,28,32,35,40,42,48,63,70,72,80,81,90,77,84,88,96,99,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i64_i32_23 */
 int status;
 int64_t a[6]={1,2,3,4,5,6};
 int32_t b[18]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18};
 int64_t out[36];
 scifort_khatri_rao_i64_i32_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[36]={1,2,3,4,5,6,2,4,6,8,10,12,21,24,27,30,33,36,28,32,36,40,44,48,65,70,75,80,85,90,78,84,90,96,102,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i64_i32_32 */
 int status;
 int64_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 int64_t out[36];
 scifort_khatri_rao_i64_i32_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[36]={1,2,2,4,3,6,3,4,6,8,9,12,20,24,25,30,30,36,28,32,35,40,42,48,63,70,72,80,81,90,77,84,88,96,99,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i64_i64_22 */
 int status;
 int64_t a[6]={1,2,3,4,5,6};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 int64_t out[18];
 scifort_khatri_rao_i64_i64_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[18]={1,2,3,2,4,6,12,15,18,16,20,24,35,40,45,42,48,54};
 for(int i=0;i<18;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i64_i64_33 */
 int status;
 int64_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 int64_t out[36];
 scifort_khatri_rao_i64_i64_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[36]={1,2,2,4,3,6,3,4,6,8,9,12,20,24,25,30,30,36,28,32,35,40,42,48,63,70,72,80,81,90,77,84,88,96,99,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i64_i64_23 */
 int status;
 int64_t a[6]={1,2,3,4,5,6};
 int64_t b[18]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18};
 int64_t out[36];
 scifort_khatri_rao_i64_i64_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[36]={1,2,3,4,5,6,2,4,6,8,10,12,21,24,27,30,33,36,28,32,36,40,44,48,65,70,75,80,85,90,78,84,90,96,102,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i64_i64_32 */
 int status;
 int64_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 int64_t out[36];
 scifort_khatri_rao_i64_i64_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const int64_t expected[36]={1,2,2,4,3,6,3,4,6,8,9,12,20,24,25,30,30,36,28,32,35,40,42,48,63,70,72,80,81,90,77,84,88,96,99,108};
 for(int i=0;i<36;i++)CHECK(out[i]==expected[i]);
}
{ /* khatri_rao_i64_r_22 */
 int status;
 int64_t a[6]={1,2,3,4,5,6};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[18];
 scifort_khatri_rao_i64_r_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[18]={1.,2.,3.,2.,4.,6.,12.,15.,18.,16.,20.,24.,35.,40.,45.,42.,48.,54.};
 for(int i=0;i<18;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i64_r_33 */
 int status;
 int64_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[36];
 scifort_khatri_rao_i64_r_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i64_r_23 */
 int status;
 int64_t a[6]={1,2,3,4,5,6};
 double b[18]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.,13.,14.,15.,16.,17.,18.};
 double out[36];
 scifort_khatri_rao_i64_r_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,3.,4.,5.,6.,2.,4.,6.,8.,10.,12.,21.,24.,27.,30.,33.,36.,28.,32.,36.,40.,44.,48.,65.,70.,75.,80.,85.,90.,78.,84.,90.,96.,102.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i64_r_32 */
 int status;
 int64_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[36];
 scifort_khatri_rao_i64_r_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i64_c_22 */
 int status;
 int64_t a[6]={1,2,3,4,5,6};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[36];
 scifort_khatri_rao_i64_c_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,-0.125,2.,-0.25,3.,-0.375,2.,-0.25,4.,-0.5,6.,-0.75,12.,-1.5,15.,-1.875,18.,-2.25,16.,-2.,20.,-2.5,24.,-3.,35.,-4.375,40.,-5.,45.,-5.625,42.,-5.25,48.,-6.,54.,-6.75};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i64_c_33 */
 int status;
 int64_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[72];
 scifort_khatri_rao_i64_c_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,-0.125,2.,-0.25,2.,-0.25,4.,-0.5,3.,-0.375,6.,-0.75,3.,-0.375,4.,-0.5,6.,-0.75,8.,-1.,9.,-1.125,12.,-1.5,20.,-2.5,24.,-3.,25.,-3.125,30.,-3.75,30.,-3.75,36.,-4.5,28.,-3.5,32.,-4.,35.,-4.375,40.,-5.,42.,-5.25,48.,-6.,63.,-7.875,70.,-8.75,72.,-9.,80.,-10.,81.,-10.125,90.,-11.25,77.,-9.625,84.,-10.5,88.,-11.,96.,-12.,99.,-12.375,108.,-13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i64_c_23 */
 int status;
 int64_t a[6]={1,2,3,4,5,6};
 double b[36]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125,10.,-1.25,11.,-1.375,12.,-1.5,13.,-1.625,14.,-1.75,15.,-1.875,16.,-2.,17.,-2.125,18.,-2.25};
 double out[72];
 scifort_khatri_rao_i64_c_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,2.,-0.25,4.,-0.5,6.,-0.75,8.,-1.,10.,-1.25,12.,-1.5,21.,-2.625,24.,-3.,27.,-3.375,30.,-3.75,33.,-4.125,36.,-4.5,28.,-3.5,32.,-4.,36.,-4.5,40.,-5.,44.,-5.5,48.,-6.,65.,-8.125,70.,-8.75,75.,-9.375,80.,-10.,85.,-10.625,90.,-11.25,78.,-9.75,84.,-10.5,90.,-11.25,96.,-12.,102.,-12.75,108.,-13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_i64_c_32 */
 int status;
 int64_t a[12]={1,2,3,4,5,6,7,8,9,10,11,12};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[72];
 scifort_khatri_rao_i64_c_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,-0.125,2.,-0.25,2.,-0.25,4.,-0.5,3.,-0.375,6.,-0.75,3.,-0.375,4.,-0.5,6.,-0.75,8.,-1.,9.,-1.125,12.,-1.5,20.,-2.5,24.,-3.,25.,-3.125,30.,-3.75,30.,-3.75,36.,-4.5,28.,-3.5,32.,-4.,35.,-4.375,40.,-5.,42.,-5.25,48.,-6.,63.,-7.875,70.,-8.75,72.,-9.,80.,-10.,81.,-10.125,90.,-11.25,77.,-9.625,84.,-10.5,88.,-11.,96.,-12.,99.,-12.375,108.,-13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_i32_22 */
 int status;
 double a[6]={1.,2.,3.,4.,5.,6.};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[18];
 scifort_khatri_rao_r_i32_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[18]={1.,2.,3.,2.,4.,6.,12.,15.,18.,16.,20.,24.,35.,40.,45.,42.,48.,54.};
 for(int i=0;i<18;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_i32_33 */
 int status;
 double a[12]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[36];
 scifort_khatri_rao_r_i32_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_i32_23 */
 int status;
 double a[6]={1.,2.,3.,4.,5.,6.};
 int32_t b[18]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18};
 double out[36];
 scifort_khatri_rao_r_i32_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,3.,4.,5.,6.,2.,4.,6.,8.,10.,12.,21.,24.,27.,30.,33.,36.,28.,32.,36.,40.,44.,48.,65.,70.,75.,80.,85.,90.,78.,84.,90.,96.,102.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_i32_32 */
 int status;
 double a[12]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[36];
 scifort_khatri_rao_r_i32_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_i64_22 */
 int status;
 double a[6]={1.,2.,3.,4.,5.,6.};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[18];
 scifort_khatri_rao_r_i64_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[18]={1.,2.,3.,2.,4.,6.,12.,15.,18.,16.,20.,24.,35.,40.,45.,42.,48.,54.};
 for(int i=0;i<18;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_i64_33 */
 int status;
 double a[12]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[36];
 scifort_khatri_rao_r_i64_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_i64_23 */
 int status;
 double a[6]={1.,2.,3.,4.,5.,6.};
 int64_t b[18]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18};
 double out[36];
 scifort_khatri_rao_r_i64_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,3.,4.,5.,6.,2.,4.,6.,8.,10.,12.,21.,24.,27.,30.,33.,36.,28.,32.,36.,40.,44.,48.,65.,70.,75.,80.,85.,90.,78.,84.,90.,96.,102.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_i64_32 */
 int status;
 double a[12]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[36];
 scifort_khatri_rao_r_i64_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_r_22 */
 int status;
 double a[6]={1.,2.,3.,4.,5.,6.};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[18];
 scifort_khatri_rao_r_r_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[18]={1.,2.,3.,2.,4.,6.,12.,15.,18.,16.,20.,24.,35.,40.,45.,42.,48.,54.};
 for(int i=0;i<18;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_r_33 */
 int status;
 double a[12]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[36];
 scifort_khatri_rao_r_r_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_r_23 */
 int status;
 double a[6]={1.,2.,3.,4.,5.,6.};
 double b[18]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.,13.,14.,15.,16.,17.,18.};
 double out[36];
 scifort_khatri_rao_r_r_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,3.,4.,5.,6.,2.,4.,6.,8.,10.,12.,21.,24.,27.,30.,33.,36.,28.,32.,36.,40.,44.,48.,65.,70.,75.,80.,85.,90.,78.,84.,90.,96.,102.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_r_32 */
 int status;
 double a[12]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[36];
 scifort_khatri_rao_r_r_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,2.,2.,4.,3.,6.,3.,4.,6.,8.,9.,12.,20.,24.,25.,30.,30.,36.,28.,32.,35.,40.,42.,48.,63.,70.,72.,80.,81.,90.,77.,84.,88.,96.,99.,108.};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_c_22 */
 int status;
 double a[6]={1.,2.,3.,4.,5.,6.};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[36];
 scifort_khatri_rao_r_c_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,-0.125,2.,-0.25,3.,-0.375,2.,-0.25,4.,-0.5,6.,-0.75,12.,-1.5,15.,-1.875,18.,-2.25,16.,-2.,20.,-2.5,24.,-3.,35.,-4.375,40.,-5.,45.,-5.625,42.,-5.25,48.,-6.,54.,-6.75};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_c_33 */
 int status;
 double a[12]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[72];
 scifort_khatri_rao_r_c_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,-0.125,2.,-0.25,2.,-0.25,4.,-0.5,3.,-0.375,6.,-0.75,3.,-0.375,4.,-0.5,6.,-0.75,8.,-1.,9.,-1.125,12.,-1.5,20.,-2.5,24.,-3.,25.,-3.125,30.,-3.75,30.,-3.75,36.,-4.5,28.,-3.5,32.,-4.,35.,-4.375,40.,-5.,42.,-5.25,48.,-6.,63.,-7.875,70.,-8.75,72.,-9.,80.,-10.,81.,-10.125,90.,-11.25,77.,-9.625,84.,-10.5,88.,-11.,96.,-12.,99.,-12.375,108.,-13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_c_23 */
 int status;
 double a[6]={1.,2.,3.,4.,5.,6.};
 double b[36]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125,10.,-1.25,11.,-1.375,12.,-1.5,13.,-1.625,14.,-1.75,15.,-1.875,16.,-2.,17.,-2.125,18.,-2.25};
 double out[72];
 scifort_khatri_rao_r_c_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,2.,-0.25,4.,-0.5,6.,-0.75,8.,-1.,10.,-1.25,12.,-1.5,21.,-2.625,24.,-3.,27.,-3.375,30.,-3.75,33.,-4.125,36.,-4.5,28.,-3.5,32.,-4.,36.,-4.5,40.,-5.,44.,-5.5,48.,-6.,65.,-8.125,70.,-8.75,75.,-9.375,80.,-10.,85.,-10.625,90.,-11.25,78.,-9.75,84.,-10.5,90.,-11.25,96.,-12.,102.,-12.75,108.,-13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_r_c_32 */
 int status;
 double a[12]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[72];
 scifort_khatri_rao_r_c_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,-0.125,2.,-0.25,2.,-0.25,4.,-0.5,3.,-0.375,6.,-0.75,3.,-0.375,4.,-0.5,6.,-0.75,8.,-1.,9.,-1.125,12.,-1.5,20.,-2.5,24.,-3.,25.,-3.125,30.,-3.75,30.,-3.75,36.,-4.5,28.,-3.5,32.,-4.,35.,-4.375,40.,-5.,42.,-5.25,48.,-6.,63.,-7.875,70.,-8.75,72.,-9.,80.,-10.,81.,-10.125,90.,-11.25,77.,-9.625,84.,-10.5,88.,-11.,96.,-12.,99.,-12.375,108.,-13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_i32_22 */
 int status;
 double a[12]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[36];
 scifort_khatri_rao_c_i32_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,0.25,2.,0.5,3.,0.75,2.,0.5,4.,1.,6.,1.5,12.,3.,15.,3.75,18.,4.5,16.,4.,20.,5.,24.,6.,35.,8.75,40.,10.,45.,11.25,42.,10.5,48.,12.,54.,13.5};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_i32_33 */
 int status;
 double a[24]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,7.,1.75,8.,2.,9.,2.25,10.,2.5,11.,2.75,12.,3.};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[72];
 scifort_khatri_rao_c_i32_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,0.25,2.,0.5,2.,0.5,4.,1.,3.,0.75,6.,1.5,3.,0.75,4.,1.,6.,1.5,8.,2.,9.,2.25,12.,3.,20.,5.,24.,6.,25.,6.25,30.,7.5,30.,7.5,36.,9.,28.,7.,32.,8.,35.,8.75,40.,10.,42.,10.5,48.,12.,63.,15.75,70.,17.5,72.,18.,80.,20.,81.,20.25,90.,22.5,77.,19.25,84.,21.,88.,22.,96.,24.,99.,24.75,108.,27.};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_i32_23 */
 int status;
 double a[12]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5};
 int32_t b[18]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18};
 double out[72];
 scifort_khatri_rao_c_i32_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,2.,0.5,4.,1.,6.,1.5,8.,2.,10.,2.5,12.,3.,21.,5.25,24.,6.,27.,6.75,30.,7.5,33.,8.25,36.,9.,28.,7.,32.,8.,36.,9.,40.,10.,44.,11.,48.,12.,65.,16.25,70.,17.5,75.,18.75,80.,20.,85.,21.25,90.,22.5,78.,19.5,84.,21.,90.,22.5,96.,24.,102.,25.5,108.,27.};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_i32_32 */
 int status;
 double a[24]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,7.,1.75,8.,2.,9.,2.25,10.,2.5,11.,2.75,12.,3.};
 int32_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[72];
 scifort_khatri_rao_c_i32_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,0.25,2.,0.5,2.,0.5,4.,1.,3.,0.75,6.,1.5,3.,0.75,4.,1.,6.,1.5,8.,2.,9.,2.25,12.,3.,20.,5.,24.,6.,25.,6.25,30.,7.5,30.,7.5,36.,9.,28.,7.,32.,8.,35.,8.75,40.,10.,42.,10.5,48.,12.,63.,15.75,70.,17.5,72.,18.,80.,20.,81.,20.25,90.,22.5,77.,19.25,84.,21.,88.,22.,96.,24.,99.,24.75,108.,27.};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_i64_22 */
 int status;
 double a[12]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[36];
 scifort_khatri_rao_c_i64_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,0.25,2.,0.5,3.,0.75,2.,0.5,4.,1.,6.,1.5,12.,3.,15.,3.75,18.,4.5,16.,4.,20.,5.,24.,6.,35.,8.75,40.,10.,45.,11.25,42.,10.5,48.,12.,54.,13.5};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_i64_33 */
 int status;
 double a[24]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,7.,1.75,8.,2.,9.,2.25,10.,2.5,11.,2.75,12.,3.};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[72];
 scifort_khatri_rao_c_i64_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,0.25,2.,0.5,2.,0.5,4.,1.,3.,0.75,6.,1.5,3.,0.75,4.,1.,6.,1.5,8.,2.,9.,2.25,12.,3.,20.,5.,24.,6.,25.,6.25,30.,7.5,30.,7.5,36.,9.,28.,7.,32.,8.,35.,8.75,40.,10.,42.,10.5,48.,12.,63.,15.75,70.,17.5,72.,18.,80.,20.,81.,20.25,90.,22.5,77.,19.25,84.,21.,88.,22.,96.,24.,99.,24.75,108.,27.};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_i64_23 */
 int status;
 double a[12]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5};
 int64_t b[18]={1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18};
 double out[72];
 scifort_khatri_rao_c_i64_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,2.,0.5,4.,1.,6.,1.5,8.,2.,10.,2.5,12.,3.,21.,5.25,24.,6.,27.,6.75,30.,7.5,33.,8.25,36.,9.,28.,7.,32.,8.,36.,9.,40.,10.,44.,11.,48.,12.,65.,16.25,70.,17.5,75.,18.75,80.,20.,85.,21.25,90.,22.5,78.,19.5,84.,21.,90.,22.5,96.,24.,102.,25.5,108.,27.};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_i64_32 */
 int status;
 double a[24]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,7.,1.75,8.,2.,9.,2.25,10.,2.5,11.,2.75,12.,3.};
 int64_t b[9]={1,2,3,4,5,6,7,8,9};
 double out[72];
 scifort_khatri_rao_c_i64_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,0.25,2.,0.5,2.,0.5,4.,1.,3.,0.75,6.,1.5,3.,0.75,4.,1.,6.,1.5,8.,2.,9.,2.25,12.,3.,20.,5.,24.,6.,25.,6.25,30.,7.5,30.,7.5,36.,9.,28.,7.,32.,8.,35.,8.75,40.,10.,42.,10.5,48.,12.,63.,15.75,70.,17.5,72.,18.,80.,20.,81.,20.25,90.,22.5,77.,19.25,84.,21.,88.,22.,96.,24.,99.,24.75,108.,27.};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_r_22 */
 int status;
 double a[12]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[36];
 scifort_khatri_rao_c_r_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.,0.25,2.,0.5,3.,0.75,2.,0.5,4.,1.,6.,1.5,12.,3.,15.,3.75,18.,4.5,16.,4.,20.,5.,24.,6.,35.,8.75,40.,10.,45.,11.25,42.,10.5,48.,12.,54.,13.5};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_r_33 */
 int status;
 double a[24]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,7.,1.75,8.,2.,9.,2.25,10.,2.5,11.,2.75,12.,3.};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[72];
 scifort_khatri_rao_c_r_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,0.25,2.,0.5,2.,0.5,4.,1.,3.,0.75,6.,1.5,3.,0.75,4.,1.,6.,1.5,8.,2.,9.,2.25,12.,3.,20.,5.,24.,6.,25.,6.25,30.,7.5,30.,7.5,36.,9.,28.,7.,32.,8.,35.,8.75,40.,10.,42.,10.5,48.,12.,63.,15.75,70.,17.5,72.,18.,80.,20.,81.,20.25,90.,22.5,77.,19.25,84.,21.,88.,22.,96.,24.,99.,24.75,108.,27.};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_r_23 */
 int status;
 double a[12]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5};
 double b[18]={1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.,13.,14.,15.,16.,17.,18.};
 double out[72];
 scifort_khatri_rao_c_r_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,2.,0.5,4.,1.,6.,1.5,8.,2.,10.,2.5,12.,3.,21.,5.25,24.,6.,27.,6.75,30.,7.5,33.,8.25,36.,9.,28.,7.,32.,8.,36.,9.,40.,10.,44.,11.,48.,12.,65.,16.25,70.,17.5,75.,18.75,80.,20.,85.,21.25,90.,22.5,78.,19.5,84.,21.,90.,22.5,96.,24.,102.,25.5,108.,27.};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_r_32 */
 int status;
 double a[24]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,7.,1.75,8.,2.,9.,2.25,10.,2.5,11.,2.75,12.,3.};
 double b[9]={1.,2.,3.,4.,5.,6.,7.,8.,9.};
 double out[72];
 scifort_khatri_rao_c_r_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.,0.25,2.,0.5,2.,0.5,4.,1.,3.,0.75,6.,1.5,3.,0.75,4.,1.,6.,1.5,8.,2.,9.,2.25,12.,3.,20.,5.,24.,6.,25.,6.25,30.,7.5,30.,7.5,36.,9.,28.,7.,32.,8.,35.,8.75,40.,10.,42.,10.5,48.,12.,63.,15.75,70.,17.5,72.,18.,80.,20.,81.,20.25,90.,22.5,77.,19.25,84.,21.,88.,22.,96.,24.,99.,24.75,108.,27.};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_c_22 */
 int status;
 double a[12]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[36];
 scifort_khatri_rao_c_c_22(2,3,3,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[36]={1.03125,0.125,2.0625,0.25,3.09375,0.375,2.0625,0.25,4.125,0.5,6.1875,0.75,12.375,1.5,15.46875,1.875,18.5625,2.25,16.5,2.,20.625,2.5,24.75,3.,36.09375,4.375,41.25,5.,46.40625,5.625,43.3125,5.25,49.5,6.,55.6875,6.75};
 for(int i=0;i<36;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_c_33 */
 int status;
 double a[24]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,7.,1.75,8.,2.,9.,2.25,10.,2.5,11.,2.75,12.,3.};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[72];
 scifort_khatri_rao_c_c_33(2,2,3,1,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.03125,0.125,2.0625,0.25,2.0625,0.25,4.125,0.5,3.09375,0.375,6.1875,0.75,3.09375,0.375,4.125,0.5,6.1875,0.75,8.25,1.,9.28125,1.125,12.375,1.5,20.625,2.5,24.75,3.,25.78125,3.125,30.9375,3.75,30.9375,3.75,37.125,4.5,28.875,3.5,33.,4.,36.09375,4.375,41.25,5.,43.3125,5.25,49.5,6.,64.96875,7.875,72.1875,8.75,74.25,9.,82.5,10.,83.53125,10.125,92.8125,11.25,79.40625,9.625,86.625,10.5,90.75,11.,99.,12.,102.09375,12.375,111.375,13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_c_23 */
 int status;
 double a[12]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5};
 double b[36]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125,10.,-1.25,11.,-1.375,12.,-1.5,13.,-1.625,14.,-1.75,15.,-1.875,16.,-2.,17.,-2.125,18.,-2.25};
 double out[72];
 scifort_khatri_rao_c_c_23(2,3,2,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.03125,0.125,2.0625,0.25,3.09375,0.375,4.125,0.5,5.15625,0.625,6.1875,0.75,2.0625,0.25,4.125,0.5,6.1875,0.75,8.25,1.,10.3125,1.25,12.375,1.5,21.65625,2.625,24.75,3.,27.84375,3.375,30.9375,3.75,34.03125,4.125,37.125,4.5,28.875,3.5,33.,4.,37.125,4.5,41.25,5.,45.375,5.5,49.5,6.,67.03125,8.125,72.1875,8.75,77.34375,9.375,82.5,10.,87.65625,10.625,92.8125,11.25,80.4375,9.75,86.625,10.5,92.8125,11.25,99.,12.,105.1875,12.75,111.375,13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{ /* khatri_rao_c_c_32 */
 int status;
 double a[24]={1.,0.25,2.,0.5,3.,0.75,4.,1.,5.,1.25,6.,1.5,7.,1.75,8.,2.,9.,2.25,10.,2.5,11.,2.75,12.,3.};
 double b[18]={1.,-0.125,2.,-0.25,3.,-0.375,4.,-0.5,5.,-0.625,6.,-0.75,7.,-0.875,8.,-1.,9.,-1.125};
 double out[72];
 scifort_khatri_rao_c_c_32(2,2,3,3,2,6,a,b,out,&status);
 CHECK(status==0);
 const double expected[72]={1.03125,0.125,2.0625,0.25,2.0625,0.25,4.125,0.5,3.09375,0.375,6.1875,0.75,3.09375,0.375,4.125,0.5,6.1875,0.75,8.25,1.,9.28125,1.125,12.375,1.5,20.625,2.5,24.75,3.,25.78125,3.125,30.9375,3.75,30.9375,3.75,37.125,4.5,28.875,3.5,33.,4.,36.09375,4.375,41.25,5.,43.3125,5.25,49.5,6.,64.96875,7.875,72.1875,8.75,74.25,9.,82.5,10.,83.53125,10.125,92.8125,11.25,79.40625,9.625,86.625,10.5,90.75,11.,99.,12.,102.09375,12.375,111.375,13.5};
 for(int i=0;i<72;i++)CHECK(fabs(out[i]-expected[i])<=3e-11*(1.+fabs(expected[i])));
}
{
 int32_t values[1]={1};
 int32_t actual[1];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_i32(1,values,0,1,1,1,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,1,2,&r,&c,&b,&status);
 CHECK(status==0 && r==1 && c==1 && b==1);
 scifort_block_diag_i32_r2(1,1,1,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<1;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 int32_t values[2]={1,2};
 int32_t actual[2];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_i32(2,values,1,1,1,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,1,2,&r,&c,&b,&status);
 CHECK(status==0 && r==1 && c==2 && b==1);
 scifort_block_diag_i32_r2(1,1,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<2;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 int32_t values[4]={1,2,3,4};
 int32_t actual[4];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_i32(4,values,2,1,2,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,1,2,&r,&c,&b,&status);
 CHECK(status==0 && r==2 && c==2 && b==1);
 scifort_block_diag_i32_r2(1,2,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<4;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 int32_t values[8]={1,2,3,4,5,6,7,8};
 int32_t actual[8];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_i32(8,values,3,2,2,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,1,3,&r,&c,&b,&status);
 CHECK(status==0 && r==2 && c==2 && b==2);
 scifort_block_diag_i32_r3(1,2,2,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<8;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 int64_t values[1]={9007199254740993};
 int64_t actual[1];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_i64(1,values,0,1,1,1,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,2,2,&r,&c,&b,&status);
 CHECK(status==0 && r==1 && c==1 && b==1);
 scifort_block_diag_i64_r2(1,1,1,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<1;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 int64_t values[2]={9007199254740993,9007199254740994};
 int64_t actual[2];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_i64(2,values,1,1,1,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,2,2,&r,&c,&b,&status);
 CHECK(status==0 && r==1 && c==2 && b==1);
 scifort_block_diag_i64_r2(1,1,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<2;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 int64_t values[4]={9007199254740993,9007199254740994,9007199254740995,9007199254740996};
 int64_t actual[4];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_i64(4,values,2,1,2,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,2,2,&r,&c,&b,&status);
 CHECK(status==0 && r==2 && c==2 && b==1);
 scifort_block_diag_i64_r2(1,2,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<4;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 int64_t values[8]={9007199254740993,9007199254740994,9007199254740995,9007199254740996,9007199254740997,9007199254740998,9007199254740999,9007199254741000};
 int64_t actual[8];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_i64(8,values,3,2,2,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,2,3,&r,&c,&b,&status);
 CHECK(status==0 && r==2 && c==2 && b==2);
 scifort_block_diag_i64_r3(1,2,2,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<8;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 double values[1]={1};
 double actual[1];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_f64(1,values,0,1,1,1,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,3,2,&r,&c,&b,&status);
 CHECK(status==0 && r==1 && c==1 && b==1);
 scifort_block_diag_real_r2(1,1,1,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<1;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 double values[2]={1,2};
 double actual[2];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_f64(2,values,1,1,1,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,3,2,&r,&c,&b,&status);
 CHECK(status==0 && r==1 && c==2 && b==1);
 scifort_block_diag_real_r2(1,1,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<2;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 double values[4]={1,2,3,4};
 double actual[4];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_f64(4,values,2,1,2,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,3,2,&r,&c,&b,&status);
 CHECK(status==0 && r==2 && c==2 && b==1);
 scifort_block_diag_real_r2(1,2,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<4;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 double values[8]={1,2,3,4,5,6,7,8};
 double actual[8];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_f64(8,values,3,2,2,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,3,3,&r,&c,&b,&status);
 CHECK(status==0 && r==2 && c==2 && b==2);
 scifort_block_diag_real_r3(1,2,2,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<8;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 double values[2]={1,0.25};
 double actual[2];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_c128(1,values,0,1,1,1,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,4,2,&r,&c,&b,&status);
 CHECK(status==0 && r==1 && c==1 && b==1);
 scifort_block_diag_complex_r2(1,1,1,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<2;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 double values[4]={1,0.25,2,0.5};
 double actual[4];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_c128(2,values,1,1,1,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,4,2,&r,&c,&b,&status);
 CHECK(status==0 && r==1 && c==2 && b==1);
 scifort_block_diag_complex_r2(1,1,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<4;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 double values[8]={1,0.25,2,0.5,3,0.75,4,1.0};
 double actual[8];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_c128(4,values,2,1,2,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,4,2,&r,&c,&b,&status);
 CHECK(status==0 && r==2 && c==2 && b==1);
 scifort_block_diag_complex_r2(1,2,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<8;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 double values[16]={1,0.25,2,0.5,3,0.75,4,1.0,5,1.25,6,1.5,7,1.75,8,2.0};
 double actual[16];
 void *handle=NULL;int status,r,c,b;
 scifort_block_create_c128(8,values,3,2,2,2,&handle,&status);
 CHECK(status==0 && handle!=NULL);
 void *const handles[1]={handle};
 scifort_block_shape(1,handles,4,3,&r,&c,&b,&status);
 CHECK(status==0 && r==2 && c==2 && b==2);
 scifort_block_diag_complex_r3(1,2,2,2,handles,actual,&status);
 CHECK(status==0);
 for(int i=0;i<16;i++)CHECK(actual[i]==values[i]);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
}
{
 void *handle=NULL;void *const invalid[1]={NULL};int status,r,c,b;
 double values[2]={99,88};
 scifort_block_shape(1,invalid,3,2,&r,&c,&b,&status);
 CHECK(status==5 && r==0 && c==0 && b==0);
 scifort_block_diag_real_r2(1,1,1,invalid,values,&status);
 CHECK(status==5 && values[0]==0);
 values[0]=99;
 scifort_block_diag_complex_r2(1,1,1,invalid,values,&status);
 CHECK(status==5 && values[0]==99 && values[1]==88);
 scifort_block_release(&handle,&status);CHECK(status==0 && handle==NULL);
 scifort_block_create_f64(0,values,0,1,1,1,&handle,&status);
 CHECK(status==1 && handle==NULL);
 scifort_block_create_f64(1,values,2,1,2147483647,2,&handle,&status);
 CHECK(status==1 && handle==NULL);
 scifort_block_create_f64(1,values,4,1,1,1,&handle,&status);
 CHECK(status==1 && handle==NULL);
}
puts("C/C++ clients: 78 product/block methods");
return 0;
}
