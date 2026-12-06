/* SPDX-License-Identifier: MIT */
#include "scifort_generated_legendre_elliptic_values.h"
#include "scifort_generated_carlson_elliptic_values.h"
#include "scifort_generated_complex_carlson_values.h"
#include "scifort_generated_jacobi_elliptic_values.h"
#include <math.h>
#include <stdio.h>
int main(void) {
 int status; double value=99, sn=99,cn=99,dn=99,ph=99;
 double u[1]={2},m[1]={0},one[1]={1},q[2]={1,1},rf[2],rg[2],rd[2];
 const double half_pi=acos(-1.0)/2;
 scifort_ellipk_f64(0,&value,&status);
 if(status || fabs(value-half_pi)>1e-14) return 1;
 scifort_ellipe_f64(0,&value,&status);
 if(status || fabs(value-half_pi)>1e-14) return 2;
 scifort_ellipkm1_f64(1,&value,&status);
 if(status || fabs(value-half_pi)>1e-14) return 3;
 scifort_ellipkinc_f64(2,0,&value,&status);
 if(status || value!=2) return 4;
 scifort_ellipeinc_f64(2,0,&value,&status);
 if(status || value!=2) return 5;
 scifort_elliprf_f64(1,1,1,&value,&status);
 if(status || fabs(value-1)>1e-14) return 6;
 scifort_elliprd_f64(1,1,1,&value,&status);
 if(status || fabs(value-1)>1e-14) return 7;
 scifort_elliprc_f64(1,1,&value,&status);
 if(status || fabs(value-1)>1e-14) return 8;
 scifort_elliprj_f64(1,1,1,1,&value,&status);
 if(status || fabs(value-1)>1e-14) return 9;
 scifort_elliprg_f64(1,1,1,&value,&status);
 if(status || fabs(value-1)>1e-14) return 10;
 scifort_complex_elliprf_array_f64(1,q,q,q,rf,&status);
 if(status) return 11;
 scifort_complex_elliprg_array_f64(1,q,q,q,rg,&status);
 if(status || fabs(rf[0]*rg[0]-rf[1]*rg[1]-1)>1e-13 ||
    fabs(rf[0]*rg[1]+rf[1]*rg[0])>1e-13) return 12;
 scifort_complex_elliprd_array_f64(1,q,q,q,rd,&status);
 if(status || fabs(rd[0]-(rf[0]+rf[1])/2)>1e-13 ||
    fabs(rd[1]-(rf[1]-rf[0])/2)>1e-13) return 13;
 scifort_ellipj_array_f64(1,u,m,&sn,&cn,&dn,&ph,&status);
 if(status || fabs(sn-sin(2))>1e-14 || fabs(cn-cos(2))>1e-14 || dn!=1 || ph!=2) return 14;
 sn=99;cn=99;dn=99;ph=99;
 scifort_ellipj_array_f64(-1,u,m,&sn,&cn,&dn,&ph,&status);
 if(status!=1 || sn!=99 || cn!=99 || dn!=99 || ph!=99) return 15;
 scifort_ellipj_array_f64(0,u,m,&sn,&cn,&dn,&ph,&status);
 if(status || sn!=99 || cn!=99 || dn!=99 || ph!=99) return 16;
 value=99;
 scifort_elliprf_array_f64(-1,one,one,one,&value,&status);
 if(status!=1 || value!=99) return 17;
 scifort_ellipk_f64(2,&value,&status);
 if(status || !isnan(value)) return 18;
 puts("elliptic C/C++ client: PASS"); return 0;
}
