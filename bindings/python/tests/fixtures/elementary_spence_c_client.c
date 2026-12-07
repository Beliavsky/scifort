/* SPDX-License-Identifier: MIT */
#include <math.h>
#include <stdio.h>
#include "scifort_generated_complex_elementary_values.h"
#include "scifort_generated_complex_spence_values.h"
#include "scifort_generated_spence_values.h"
int main(void) {
    double z[4]={0.5,0.25,0.5,0.25}, a[4], x[2]={0.5,0.5}, r; int status;
    scifort_complex_ndtr_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_ndtr_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_log_ndtr_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_log_ndtr_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_expm1_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_expm1_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_log1p_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_log1p_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_spence_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_spence_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_xlogy_f64(1, z, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_xlogy_array_f64(2, z, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_xlog1py_f64(1, z, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_complex_xlog1py_array_f64(2, z, z, a, &status);
    if (status != 0 || !isfinite(a[0]) || !isfinite(a[1])) return 1;
    scifort_spence_f64(0.5,&r,&status);
    if (status!=0 || !isfinite(r)) return 2;
    scifort_spence_array_f64(2,x,a,&status);
    if (status!=0 || a[0]!=r || a[1]!=r) return 3;
    a[0]=91; a[1]=92;
    scifort_complex_xlogy_array_f64(-1,z,z,a,&status);
    if (status!=1 || a[0]!=91 || a[1]!=92) return 4;
    scifort_complex_spence_f64(0,z,a,&status);
    if (status!=1 || a[0]!=91 || a[1]!=92) return 5;
    puts("elementary/Spence C/C++ client: PASS"); return 0;
}
