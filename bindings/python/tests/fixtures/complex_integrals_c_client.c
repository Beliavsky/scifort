/* SPDX-License-Identifier: MIT */
#include <math.h>
#include <stdio.h>
#include "scifort_generated_complex_error_values.h"
#include "scifort_generated_complex_exponential_values.h"
#include "scifort_generated_complex_sine_values.h"
int main(void) {
    double z[4]={0.5,0.25,0.5,0.25}, x[2]={0.5,0.5};
    double a[4], b[4], scalar; int status;
    scifort_complex_wofz_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_wofz_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_erf_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_erf_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_erfc_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_erfc_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_erfcx_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_erfcx_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_erfi_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_erfi_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_dawsn_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_dawsn_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_fresnel_f64(1, z, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_fresnel_array_f64(2, z, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_modfresnelp_f64(1, 0.5, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_modfresnelp_array_f64(2, x, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_modfresnelm_f64(1, 0.5, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_modfresnelm_array_f64(2, x, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_voigt_profile_f64(0.5, 0.5, 0.5, &scalar, &status);
    if (status != 0 || !isfinite(scalar)) return 1;
    scifort_complex_voigt_profile_array_f64(2, x, x, x, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_exp1_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_exp1_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_expi_f64(1, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_expi_array_f64(2, z, a, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_sici_f64(1, z, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_sici_array_f64(2, z, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_shichi_f64(1, z, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    scifort_complex_shichi_array_f64(2, z, a, b, &status);
    if (status != 0 || !isfinite(a[0])) return 1;
    a[0]=91; a[1]=92;
    scifort_complex_exp1_array_f64(-1,z,a,&status);
    if (status!=1 || a[0]!=91 || a[1]!=92) return 2;
    scifort_complex_sici_f64(0,z,a,b,&status);
    if (status!=1 || a[0]!=91 || a[1]!=92) return 3;
    puts("complex integral C/C++ client: PASS"); return 0;
}
