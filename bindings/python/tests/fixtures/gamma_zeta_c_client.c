/* SPDX-License-Identifier: MIT */
#include <math.h>
#include <stdio.h>
#include "scifort_generated_complex_gamma_values.h"
#include "scifort_generated_complex_digamma_values.h"
#include "scifort_generated_complex_zeta_values.h"
int main(void) {
    double z[4]={0.5,0.25,0.5,0.25}, a[4]; int status;
    scifort_complex_gamma_f64(1,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_gamma_array_f64(2,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_loggamma_f64(1,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_loggamma_array_f64(2,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_rgamma_f64(1,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_rgamma_array_f64(2,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_digamma_f64(1,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_digamma_array_f64(2,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_psi_f64(1,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_psi_array_f64(2,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_zeta_f64(1,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_zeta_array_f64(2,z,a,&status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    a[0]=91; a[1]=92;
    scifort_complex_gamma_array_f64(-1,z,a,&status);
    if (status!=1 || a[0]!=91 || a[1]!=92) return 2;
    scifort_complex_zeta_f64(0,z,a,&status);
    if (status!=1 || a[0]!=91 || a[1]!=92) return 3;
    z[0]=1e100; z[1]=1;
    scifort_complex_loggamma_f64(1,z,a,&status);
    if (status!=1 || a[0]!=91 || a[1]!=92) return 4;
    puts("gamma/zeta C/C++ client: PASS"); return 0;
}
