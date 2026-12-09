/* SPDX-License-Identifier: MIT */
#include <math.h>
#include <stdio.h>
#include "scifort_generated_lambert_values.h"
#include "scifort_generated_real_reductions.h"
#include "scifort_generated_complex_reductions.h"
int main(void) {
    double x[6]={.5,.5,.5,.5,.5,.5};
    double z[12]={.5,.25,.5,.25,.5,.25,.5,.25,.5,.25,.5,.25};
    double b[6]={1,1,1,1,1,1}, cb[12]={1,0,1,0,1,0,1,0,1,0,1,0};
    double out[12], logs[12], signs[12]; int status;
    scifort_complex_lambertw_f64(1, z, 0, 1.7763568394002505e-15, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_lambertw_array_f64(2, z, 0, 1.7763568394002505e-15, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_wrightomega_f64(1, z, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_wrightomega_array_f64(2, z, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_wrightomega_f64(0.5, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_wrightomega_array_f64(2, x, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_logsumexp_1d_f64(2, 1, x, b, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_logsumexp_2d_all_f64(2, 3, 1, x, b, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_logsumexp_2d_columns_f64(2, 3, x, b, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_logsumexp_2d_rows_f64(2, 3, x, b, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_logsumexp_signed_1d_f64(2, 1, x, b, 1, logs, signs, &status);
    if (status != 0 || !isfinite(logs[0])) return 1;
    scifort_logsumexp_signed_2d_all_f64(2, 3, 1, x, b, 1, logs, signs, &status);
    if (status != 0 || !isfinite(logs[0])) return 1;
    scifort_logsumexp_signed_2d_columns_f64(2, 3, x, b, 1, logs, signs, &status);
    if (status != 0 || !isfinite(logs[0])) return 1;
    scifort_logsumexp_signed_2d_rows_f64(2, 3, x, b, 1, logs, signs, &status);
    if (status != 0 || !isfinite(logs[0])) return 1;
    scifort_softmax_1d_f64(2, x, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_softmax_2d_f64(2, 3, x, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_log_softmax_1d_f64(2, x, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_log_softmax_2d_f64(2, 3, x, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_logsumexp_1d_f64(2, 1, z, cb, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_logsumexp_2d_all_f64(2, 3, 1, z, cb, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_logsumexp_2d_columns_f64(2, 3, z, cb, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_logsumexp_2d_rows_f64(2, 3, z, cb, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_logsumexp_signed_1d_f64(2, 1, z, cb, 1, logs, signs, &status);
    if (status != 0 || !isfinite(logs[0])) return 1;
    scifort_complex_logsumexp_signed_2d_all_f64(2, 3, 1, z, cb, 1, logs, signs, &status);
    if (status != 0 || !isfinite(logs[0])) return 1;
    scifort_complex_logsumexp_signed_2d_columns_f64(2, 3, z, cb, 1, logs, signs, &status);
    if (status != 0 || !isfinite(logs[0])) return 1;
    scifort_complex_logsumexp_signed_2d_rows_f64(2, 3, z, cb, 1, logs, signs, &status);
    if (status != 0 || !isfinite(logs[0])) return 1;
    scifort_complex_softmax_1d_f64(2, z, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_softmax_2d_f64(2, 3, z, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_log_softmax_1d_f64(2, z, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    scifort_complex_log_softmax_2d_f64(2, 3, z, 1, out, &status);
    if (status != 0 || !isfinite(out[0])) return 1;
    out[0]=91; out[1]=92;
    scifort_complex_lambertw_f64(0,z,0,1e-14,out,&status);
    if (status!=1 || out[0]!=91 || out[1]!=92) return 2;
    scifort_softmax_2d_f64(2,3,x,3,out,&status);
    if (status!=1 || out[0]!=91 || out[1]!=92) return 3;
    {
        int dims[2]={1,2};
        scifort_logsumexp_keepdims_2d_f64(2, 3, 2, 1, 1, x, b, 1, dims, out, &status);
        if (status != 0) return 4;
        scifort_logsumexp_signed_keepdims_2d_f64(2, 3, 2, 1, 1, x, b, 1, dims, logs, signs, &status);
        if (status != 0) return 4;
        scifort_softmax_axes_2d_f64(2, 3, 2, x, dims, out, &status);
        if (status != 0) return 4;
        scifort_log_softmax_axes_2d_f64(2, 3, 2, x, dims, out, &status);
        if (status != 0) return 4;
        logs[0]=91; signs[0]=92;
        scifort_logsumexp_signed_keepdims_2d_f64(2,3,2,2,3,x,b,1,dims,logs,signs,&status);
        if (status!=3 || logs[0]!=91 || signs[0]!=92) return 5;
        scifort_complex_logsumexp_keepdims_2d_f64(2, 3, 2, 1, 1, z, cb, 1, dims, out, &status);
        if (status != 0) return 4;
        scifort_complex_logsumexp_signed_keepdims_2d_f64(2, 3, 2, 1, 1, z, cb, 1, dims, logs, signs, &status);
        if (status != 0) return 4;
        scifort_complex_softmax_axes_2d_f64(2, 3, 2, z, dims, out, &status);
        if (status != 0) return 4;
        scifort_complex_log_softmax_axes_2d_f64(2, 3, 2, z, dims, out, &status);
        if (status != 0) return 4;
        logs[0]=91; signs[0]=92;
        scifort_complex_logsumexp_signed_keepdims_2d_f64(2,3,2,2,3,z,cb,1,dims,logs,signs,&status);
        if (status!=3 || logs[0]!=91 || signs[0]!=92) return 5;
        dims[0]=0; out[0]=91;
        scifort_softmax_axes_2d_f64(2,3,1,x,dims,out,&status);
        if (status!=1 || out[0]!=91) return 6;
        scifort_softmax_axes_2d_f64(-1,3,0,x,dims,out,&status);
        if (status!=1 || out[0]!=91) return 7;
    }
    puts("Lambert/reductions C/C++ client: PASS"); return 0;
}
