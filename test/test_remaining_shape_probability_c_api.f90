! SPDX-License-Identifier: MIT
program test_remaining_shape_probability_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_negative_inf, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_gompertz, only : &
        gompertz_pdf, &
        gompertz_logpdf, &
        gompertz_cdf, &
        gompertz_sf, &
        gompertz_logcdf, &
        gompertz_logsf, &
        gompertz_ppf, &
        gompertz_isf
    use scifort_c_api_generated_gompertz, only : &
        scifort_gompertz_pdf_vec_f64, &
        scifort_gompertz_pdf_elementwise_f64, &
        scifort_gompertz_logpdf_f64, &
        scifort_gompertz_logpdf_vec_f64, &
        scifort_gompertz_logpdf_elementwise_f64, &
        scifort_gompertz_cdf_vec_f64, &
        scifort_gompertz_cdf_elementwise_f64, &
        scifort_gompertz_sf_f64, &
        scifort_gompertz_sf_vec_f64, &
        scifort_gompertz_sf_elementwise_f64, &
        scifort_gompertz_logcdf_f64, &
        scifort_gompertz_logcdf_vec_f64, &
        scifort_gompertz_logcdf_elementwise_f64, &
        scifort_gompertz_logsf_f64, &
        scifort_gompertz_logsf_vec_f64, &
        scifort_gompertz_logsf_elementwise_f64, &
        scifort_gompertz_ppf_vec_f64, &
        scifort_gompertz_ppf_elementwise_f64, &
        scifort_gompertz_isf_f64, &
        scifort_gompertz_isf_vec_f64, &
        scifort_gompertz_isf_elementwise_f64
    use scifort_invweibull, only : &
        invweibull_pdf, &
        invweibull_logpdf, &
        invweibull_cdf, &
        invweibull_sf, &
        invweibull_logcdf, &
        invweibull_logsf, &
        invweibull_ppf, &
        invweibull_isf
    use scifort_c_api_generated_invweibull, only : &
        scifort_invweibull_pdf_vec_f64, &
        scifort_invweibull_pdf_elementwise_f64, &
        scifort_invweibull_logpdf_f64, &
        scifort_invweibull_logpdf_vec_f64, &
        scifort_invweibull_logpdf_elementwise_f64, &
        scifort_invweibull_cdf_vec_f64, &
        scifort_invweibull_cdf_elementwise_f64, &
        scifort_invweibull_sf_f64, &
        scifort_invweibull_sf_vec_f64, &
        scifort_invweibull_sf_elementwise_f64, &
        scifort_invweibull_logcdf_f64, &
        scifort_invweibull_logcdf_vec_f64, &
        scifort_invweibull_logcdf_elementwise_f64, &
        scifort_invweibull_logsf_f64, &
        scifort_invweibull_logsf_vec_f64, &
        scifort_invweibull_logsf_elementwise_f64, &
        scifort_invweibull_ppf_vec_f64, &
        scifort_invweibull_ppf_elementwise_f64, &
        scifort_invweibull_isf_f64, &
        scifort_invweibull_isf_vec_f64, &
        scifort_invweibull_isf_elementwise_f64
    use scifort_genhalflogistic, only : &
        genhalflogistic_pdf, &
        genhalflogistic_logpdf, &
        genhalflogistic_cdf, &
        genhalflogistic_sf, &
        genhalflogistic_logcdf, &
        genhalflogistic_logsf, &
        genhalflogistic_ppf, &
        genhalflogistic_isf
    use scifort_c_api_generated_genhalflogistic, only : &
        scifort_genhalflogistic_pdf_vec_f64, &
        scifort_genhalflogistic_pdf_elementwise_f64, &
        scifort_genhalflogistic_logpdf_f64, &
        scifort_genhalflogistic_logpdf_vec_f64, &
        scifort_genhalflogistic_logpdf_elementwise_f64, &
        scifort_genhalflogistic_cdf_vec_f64, &
        scifort_genhalflogistic_cdf_elementwise_f64, &
        scifort_genhalflogistic_sf_f64, &
        scifort_genhalflogistic_sf_vec_f64, &
        scifort_genhalflogistic_sf_elementwise_f64, &
        scifort_genhalflogistic_logcdf_f64, &
        scifort_genhalflogistic_logcdf_vec_f64, &
        scifort_genhalflogistic_logcdf_elementwise_f64, &
        scifort_genhalflogistic_logsf_f64, &
        scifort_genhalflogistic_logsf_vec_f64, &
        scifort_genhalflogistic_logsf_elementwise_f64, &
        scifort_genhalflogistic_ppf_vec_f64, &
        scifort_genhalflogistic_ppf_elementwise_f64, &
        scifort_genhalflogistic_isf_f64, &
        scifort_genhalflogistic_isf_vec_f64, &
        scifort_genhalflogistic_isf_elementwise_f64
    use scifort_exponpow, only : &
        exponpow_pdf, &
        exponpow_logpdf, &
        exponpow_cdf, &
        exponpow_sf, &
        exponpow_logcdf, &
        exponpow_logsf, &
        exponpow_ppf, &
        exponpow_isf
    use scifort_c_api_generated_exponpow, only : &
        scifort_exponpow_pdf_vec_f64, &
        scifort_exponpow_pdf_elementwise_f64, &
        scifort_exponpow_logpdf_f64, &
        scifort_exponpow_logpdf_vec_f64, &
        scifort_exponpow_logpdf_elementwise_f64, &
        scifort_exponpow_cdf_vec_f64, &
        scifort_exponpow_cdf_elementwise_f64, &
        scifort_exponpow_sf_f64, &
        scifort_exponpow_sf_vec_f64, &
        scifort_exponpow_sf_elementwise_f64, &
        scifort_exponpow_logcdf_f64, &
        scifort_exponpow_logcdf_vec_f64, &
        scifort_exponpow_logcdf_elementwise_f64, &
        scifort_exponpow_logsf_f64, &
        scifort_exponpow_logsf_vec_f64, &
        scifort_exponpow_logsf_elementwise_f64, &
        scifort_exponpow_ppf_vec_f64, &
        scifort_exponpow_ppf_elementwise_f64, &
        scifort_exponpow_isf_f64, &
        scifort_exponpow_isf_vec_f64, &
        scifort_exponpow_isf_elementwise_f64
    use scifort_weibull_max, only : &
        weibull_max_pdf, &
        weibull_max_logpdf, &
        weibull_max_cdf, &
        weibull_max_sf, &
        weibull_max_logcdf, &
        weibull_max_logsf, &
        weibull_max_ppf, &
        weibull_max_isf
    use scifort_c_api_generated_weibull_max, only : &
        scifort_weibull_max_pdf_vec_f64, &
        scifort_weibull_max_pdf_elementwise_f64, &
        scifort_weibull_max_logpdf_f64, &
        scifort_weibull_max_logpdf_vec_f64, &
        scifort_weibull_max_logpdf_elementwise_f64, &
        scifort_weibull_max_cdf_vec_f64, &
        scifort_weibull_max_cdf_elementwise_f64, &
        scifort_weibull_max_sf_f64, &
        scifort_weibull_max_sf_vec_f64, &
        scifort_weibull_max_sf_elementwise_f64, &
        scifort_weibull_max_logcdf_f64, &
        scifort_weibull_max_logcdf_vec_f64, &
        scifort_weibull_max_logcdf_elementwise_f64, &
        scifort_weibull_max_logsf_f64, &
        scifort_weibull_max_logsf_vec_f64, &
        scifort_weibull_max_logsf_elementwise_f64, &
        scifort_weibull_max_ppf_vec_f64, &
        scifort_weibull_max_ppf_elementwise_f64, &
        scifort_weibull_max_isf_f64, &
        scifort_weibull_max_isf_vec_f64, &
        scifort_weibull_max_isf_elementwise_f64
    use scifort_rdist, only : &
        rdist_pdf, &
        rdist_logpdf, &
        rdist_cdf, &
        rdist_sf, &
        rdist_logcdf, &
        rdist_logsf, &
        rdist_ppf, &
        rdist_isf
    use scifort_c_api_generated_rdist, only : &
        scifort_rdist_pdf_vec_f64, &
        scifort_rdist_pdf_elementwise_f64, &
        scifort_rdist_logpdf_f64, &
        scifort_rdist_logpdf_vec_f64, &
        scifort_rdist_logpdf_elementwise_f64, &
        scifort_rdist_cdf_vec_f64, &
        scifort_rdist_cdf_elementwise_f64, &
        scifort_rdist_sf_f64, &
        scifort_rdist_sf_vec_f64, &
        scifort_rdist_sf_elementwise_f64, &
        scifort_rdist_logcdf_f64, &
        scifort_rdist_logcdf_vec_f64, &
        scifort_rdist_logcdf_elementwise_f64, &
        scifort_rdist_logsf_f64, &
        scifort_rdist_logsf_vec_f64, &
        scifort_rdist_logsf_elementwise_f64, &
        scifort_rdist_ppf_vec_f64, &
        scifort_rdist_ppf_elementwise_f64, &
        scifort_rdist_isf_f64, &
        scifort_rdist_isf_vec_f64, &
        scifort_rdist_isf_elementwise_f64
    use scifort_skewcauchy, only : &
        skewcauchy_pdf, &
        skewcauchy_logpdf, &
        skewcauchy_cdf, &
        skewcauchy_sf, &
        skewcauchy_logcdf, &
        skewcauchy_logsf, &
        skewcauchy_ppf, &
        skewcauchy_isf
    use scifort_c_api_generated_skewcauchy, only : &
        scifort_skewcauchy_pdf_vec_f64, &
        scifort_skewcauchy_pdf_elementwise_f64, &
        scifort_skewcauchy_logpdf_f64, &
        scifort_skewcauchy_logpdf_vec_f64, &
        scifort_skewcauchy_logpdf_elementwise_f64, &
        scifort_skewcauchy_cdf_vec_f64, &
        scifort_skewcauchy_cdf_elementwise_f64, &
        scifort_skewcauchy_sf_f64, &
        scifort_skewcauchy_sf_vec_f64, &
        scifort_skewcauchy_sf_elementwise_f64, &
        scifort_skewcauchy_logcdf_f64, &
        scifort_skewcauchy_logcdf_vec_f64, &
        scifort_skewcauchy_logcdf_elementwise_f64, &
        scifort_skewcauchy_logsf_f64, &
        scifort_skewcauchy_logsf_vec_f64, &
        scifort_skewcauchy_logsf_elementwise_f64, &
        scifort_skewcauchy_ppf_vec_f64, &
        scifort_skewcauchy_ppf_elementwise_f64, &
        scifort_skewcauchy_isf_f64, &
        scifort_skewcauchy_isf_vec_f64, &
        scifort_skewcauchy_isf_elementwise_f64
    use scifort_dgamma, only : &
        dgamma_pdf, &
        dgamma_logpdf, &
        dgamma_cdf, &
        dgamma_sf, &
        dgamma_logcdf, &
        dgamma_logsf, &
        dgamma_ppf, &
        dgamma_isf
    use scifort_c_api_generated_dgamma, only : &
        scifort_dgamma_pdf_vec_f64, &
        scifort_dgamma_pdf_elementwise_f64, &
        scifort_dgamma_logpdf_f64, &
        scifort_dgamma_logpdf_vec_f64, &
        scifort_dgamma_logpdf_elementwise_f64, &
        scifort_dgamma_cdf_vec_f64, &
        scifort_dgamma_cdf_elementwise_f64, &
        scifort_dgamma_sf_f64, &
        scifort_dgamma_sf_vec_f64, &
        scifort_dgamma_sf_elementwise_f64, &
        scifort_dgamma_logcdf_f64, &
        scifort_dgamma_logcdf_vec_f64, &
        scifort_dgamma_logcdf_elementwise_f64, &
        scifort_dgamma_logsf_f64, &
        scifort_dgamma_logsf_vec_f64, &
        scifort_dgamma_logsf_elementwise_f64, &
        scifort_dgamma_ppf_vec_f64, &
        scifort_dgamma_ppf_elementwise_f64, &
        scifort_dgamma_isf_f64, &
        scifort_dgamma_isf_vec_f64, &
        scifort_dgamma_isf_elementwise_f64
    use scifort_laplace_asymmetric, only : &
        laplace_asymmetric_pdf, &
        laplace_asymmetric_logpdf, &
        laplace_asymmetric_cdf, &
        laplace_asymmetric_sf, &
        laplace_asymmetric_logcdf, &
        laplace_asymmetric_logsf, &
        laplace_asymmetric_ppf, &
        laplace_asymmetric_isf
    use scifort_c_api_generated_laplace_asymmetric, only : &
        scifort_laplace_asymmetric_pdf_vec_f64, &
        scifort_laplace_asymmetric_pdf_elementwise_f64, &
        scifort_laplace_asymmetric_logpdf_f64, &
        scifort_laplace_asymmetric_logpdf_vec_f64, &
        scifort_laplace_asymmetric_logpdf_elementwise_f64, &
        scifort_laplace_asymmetric_cdf_vec_f64, &
        scifort_laplace_asymmetric_cdf_elementwise_f64, &
        scifort_laplace_asymmetric_sf_f64, &
        scifort_laplace_asymmetric_sf_vec_f64, &
        scifort_laplace_asymmetric_sf_elementwise_f64, &
        scifort_laplace_asymmetric_logcdf_f64, &
        scifort_laplace_asymmetric_logcdf_vec_f64, &
        scifort_laplace_asymmetric_logcdf_elementwise_f64, &
        scifort_laplace_asymmetric_logsf_f64, &
        scifort_laplace_asymmetric_logsf_vec_f64, &
        scifort_laplace_asymmetric_logsf_elementwise_f64, &
        scifort_laplace_asymmetric_ppf_vec_f64, &
        scifort_laplace_asymmetric_ppf_elementwise_f64, &
        scifort_laplace_asymmetric_isf_f64, &
        scifort_laplace_asymmetric_isf_vec_f64, &
        scifort_laplace_asymmetric_isf_elementwise_f64
    use scifort_foldnorm, only : &
        foldnorm_pdf, &
        foldnorm_logpdf, &
        foldnorm_cdf, &
        foldnorm_sf, &
        foldnorm_logcdf, &
        foldnorm_logsf, &
        foldnorm_ppf, &
        foldnorm_isf
    use scifort_c_api_generated_foldnorm, only : &
        scifort_foldnorm_pdf_vec_f64, &
        scifort_foldnorm_pdf_elementwise_f64, &
        scifort_foldnorm_logpdf_f64, &
        scifort_foldnorm_logpdf_vec_f64, &
        scifort_foldnorm_logpdf_elementwise_f64, &
        scifort_foldnorm_cdf_vec_f64, &
        scifort_foldnorm_cdf_elementwise_f64, &
        scifort_foldnorm_sf_f64, &
        scifort_foldnorm_sf_vec_f64, &
        scifort_foldnorm_sf_elementwise_f64, &
        scifort_foldnorm_logcdf_f64, &
        scifort_foldnorm_logcdf_vec_f64, &
        scifort_foldnorm_logcdf_elementwise_f64, &
        scifort_foldnorm_logsf_f64, &
        scifort_foldnorm_logsf_vec_f64, &
        scifort_foldnorm_logsf_elementwise_f64, &
        scifort_foldnorm_ppf_vec_f64, &
        scifort_foldnorm_ppf_elementwise_f64, &
        scifort_foldnorm_isf_f64, &
        scifort_foldnorm_isf_vec_f64, &
        scifort_foldnorm_isf_elementwise_f64
    use scifort_foldcauchy, only : &
        foldcauchy_pdf, &
        foldcauchy_logpdf, &
        foldcauchy_cdf, &
        foldcauchy_sf, &
        foldcauchy_logcdf, &
        foldcauchy_logsf, &
        foldcauchy_ppf, &
        foldcauchy_isf
    use scifort_c_api_generated_foldcauchy, only : &
        scifort_foldcauchy_pdf_vec_f64, &
        scifort_foldcauchy_pdf_elementwise_f64, &
        scifort_foldcauchy_logpdf_f64, &
        scifort_foldcauchy_logpdf_vec_f64, &
        scifort_foldcauchy_logpdf_elementwise_f64, &
        scifort_foldcauchy_cdf_vec_f64, &
        scifort_foldcauchy_cdf_elementwise_f64, &
        scifort_foldcauchy_sf_f64, &
        scifort_foldcauchy_sf_vec_f64, &
        scifort_foldcauchy_sf_elementwise_f64, &
        scifort_foldcauchy_logcdf_f64, &
        scifort_foldcauchy_logcdf_vec_f64, &
        scifort_foldcauchy_logcdf_elementwise_f64, &
        scifort_foldcauchy_logsf_f64, &
        scifort_foldcauchy_logsf_vec_f64, &
        scifort_foldcauchy_logsf_elementwise_f64, &
        scifort_foldcauchy_ppf_vec_f64, &
        scifort_foldcauchy_ppf_elementwise_f64, &
        scifort_foldcauchy_isf_f64, &
        scifort_foldcauchy_isf_vec_f64, &
        scifort_foldcauchy_isf_elementwise_f64
    use scifort_recipinvgauss, only : &
        recipinvgauss_pdf, &
        recipinvgauss_logpdf, &
        recipinvgauss_cdf, &
        recipinvgauss_sf, &
        recipinvgauss_logcdf, &
        recipinvgauss_logsf, &
        recipinvgauss_ppf, &
        recipinvgauss_isf
    use scifort_c_api_generated_recipinvgauss, only : &
        scifort_recipinvgauss_pdf_vec_f64, &
        scifort_recipinvgauss_pdf_elementwise_f64, &
        scifort_recipinvgauss_logpdf_f64, &
        scifort_recipinvgauss_logpdf_vec_f64, &
        scifort_recipinvgauss_logpdf_elementwise_f64, &
        scifort_recipinvgauss_cdf_vec_f64, &
        scifort_recipinvgauss_cdf_elementwise_f64, &
        scifort_recipinvgauss_sf_f64, &
        scifort_recipinvgauss_sf_vec_f64, &
        scifort_recipinvgauss_sf_elementwise_f64, &
        scifort_recipinvgauss_logcdf_f64, &
        scifort_recipinvgauss_logcdf_vec_f64, &
        scifort_recipinvgauss_logcdf_elementwise_f64, &
        scifort_recipinvgauss_logsf_f64, &
        scifort_recipinvgauss_logsf_vec_f64, &
        scifort_recipinvgauss_logsf_elementwise_f64, &
        scifort_recipinvgauss_ppf_vec_f64, &
        scifort_recipinvgauss_ppf_elementwise_f64, &
        scifort_recipinvgauss_isf_f64, &
        scifort_recipinvgauss_isf_vec_f64, &
        scifort_recipinvgauss_isf_elementwise_f64
    use scifort_exponnorm, only : &
        exponnorm_pdf, &
        exponnorm_logpdf, &
        exponnorm_cdf, &
        exponnorm_sf, &
        exponnorm_logcdf, &
        exponnorm_logsf, &
        exponnorm_ppf, &
        exponnorm_isf
    use scifort_c_api_generated_exponnorm, only : &
        scifort_exponnorm_pdf_vec_f64, &
        scifort_exponnorm_pdf_elementwise_f64, &
        scifort_exponnorm_logpdf_f64, &
        scifort_exponnorm_logpdf_vec_f64, &
        scifort_exponnorm_logpdf_elementwise_f64, &
        scifort_exponnorm_cdf_vec_f64, &
        scifort_exponnorm_cdf_elementwise_f64, &
        scifort_exponnorm_sf_f64, &
        scifort_exponnorm_sf_vec_f64, &
        scifort_exponnorm_sf_elementwise_f64, &
        scifort_exponnorm_logcdf_f64, &
        scifort_exponnorm_logcdf_vec_f64, &
        scifort_exponnorm_logcdf_elementwise_f64, &
        scifort_exponnorm_logsf_f64, &
        scifort_exponnorm_logsf_vec_f64, &
        scifort_exponnorm_logsf_elementwise_f64, &
        scifort_exponnorm_ppf_vec_f64, &
        scifort_exponnorm_ppf_elementwise_f64, &
        scifort_exponnorm_isf_f64, &
        scifort_exponnorm_isf_vec_f64, &
        scifort_exponnorm_isf_elementwise_f64
    use scifort_wrapcauchy, only : &
        wrapcauchy_pdf, &
        wrapcauchy_logpdf, &
        wrapcauchy_cdf, &
        wrapcauchy_sf, &
        wrapcauchy_logcdf, &
        wrapcauchy_logsf, &
        wrapcauchy_ppf, &
        wrapcauchy_isf
    use scifort_c_api_generated_wrapcauchy, only : &
        scifort_wrapcauchy_pdf_vec_f64, &
        scifort_wrapcauchy_pdf_elementwise_f64, &
        scifort_wrapcauchy_logpdf_f64, &
        scifort_wrapcauchy_logpdf_vec_f64, &
        scifort_wrapcauchy_logpdf_elementwise_f64, &
        scifort_wrapcauchy_cdf_vec_f64, &
        scifort_wrapcauchy_cdf_elementwise_f64, &
        scifort_wrapcauchy_sf_f64, &
        scifort_wrapcauchy_sf_vec_f64, &
        scifort_wrapcauchy_sf_elementwise_f64, &
        scifort_wrapcauchy_logcdf_f64, &
        scifort_wrapcauchy_logcdf_vec_f64, &
        scifort_wrapcauchy_logcdf_elementwise_f64, &
        scifort_wrapcauchy_logsf_f64, &
        scifort_wrapcauchy_logsf_vec_f64, &
        scifort_wrapcauchy_logsf_elementwise_f64, &
        scifort_wrapcauchy_ppf_vec_f64, &
        scifort_wrapcauchy_ppf_elementwise_f64, &
        scifort_wrapcauchy_isf_f64, &
        scifort_wrapcauchy_isf_vec_f64, &
        scifort_wrapcauchy_isf_elementwise_f64
    use scifort_genextreme, only : &
        genextreme_pdf, &
        genextreme_logpdf, &
        genextreme_cdf, &
        genextreme_sf, &
        genextreme_logcdf, &
        genextreme_logsf, &
        genextreme_ppf, &
        genextreme_isf
    use scifort_c_api_generated_genextreme, only : &
        scifort_genextreme_pdf_vec_f64, &
        scifort_genextreme_pdf_elementwise_f64, &
        scifort_genextreme_logpdf_f64, &
        scifort_genextreme_logpdf_vec_f64, &
        scifort_genextreme_logpdf_elementwise_f64, &
        scifort_genextreme_cdf_vec_f64, &
        scifort_genextreme_cdf_elementwise_f64, &
        scifort_genextreme_sf_f64, &
        scifort_genextreme_sf_vec_f64, &
        scifort_genextreme_sf_elementwise_f64, &
        scifort_genextreme_logcdf_f64, &
        scifort_genextreme_logcdf_vec_f64, &
        scifort_genextreme_logcdf_elementwise_f64, &
        scifort_genextreme_logsf_f64, &
        scifort_genextreme_logsf_vec_f64, &
        scifort_genextreme_logsf_elementwise_f64, &
        scifort_genextreme_ppf_vec_f64, &
        scifort_genextreme_ppf_elementwise_f64, &
        scifort_genextreme_isf_f64, &
        scifort_genextreme_isf_vec_f64, &
        scifort_genextreme_isf_elementwise_f64
    use scifort_kappa3, only : &
        kappa3_pdf, &
        kappa3_logpdf, &
        kappa3_cdf, &
        kappa3_sf, &
        kappa3_logcdf, &
        kappa3_logsf, &
        kappa3_ppf, &
        kappa3_isf
    use scifort_c_api_generated_kappa3, only : &
        scifort_kappa3_pdf_vec_f64, &
        scifort_kappa3_pdf_elementwise_f64, &
        scifort_kappa3_logpdf_f64, &
        scifort_kappa3_logpdf_vec_f64, &
        scifort_kappa3_logpdf_elementwise_f64, &
        scifort_kappa3_cdf_vec_f64, &
        scifort_kappa3_cdf_elementwise_f64, &
        scifort_kappa3_sf_f64, &
        scifort_kappa3_sf_vec_f64, &
        scifort_kappa3_sf_elementwise_f64, &
        scifort_kappa3_logcdf_f64, &
        scifort_kappa3_logcdf_vec_f64, &
        scifort_kappa3_logcdf_elementwise_f64, &
        scifort_kappa3_logsf_f64, &
        scifort_kappa3_logsf_vec_f64, &
        scifort_kappa3_logsf_elementwise_f64, &
        scifort_kappa3_ppf_vec_f64, &
        scifort_kappa3_ppf_elementwise_f64, &
        scifort_kappa3_isf_f64, &
        scifort_kappa3_isf_vec_f64, &
        scifort_kappa3_isf_elementwise_f64
    use scifort_halfgennorm, only : &
        halfgennorm_pdf, &
        halfgennorm_logpdf, &
        halfgennorm_cdf, &
        halfgennorm_sf, &
        halfgennorm_logcdf, &
        halfgennorm_logsf, &
        halfgennorm_ppf, &
        halfgennorm_isf
    use scifort_c_api_generated_halfgennorm, only : &
        scifort_halfgennorm_pdf_vec_f64, &
        scifort_halfgennorm_pdf_elementwise_f64, &
        scifort_halfgennorm_logpdf_f64, &
        scifort_halfgennorm_logpdf_vec_f64, &
        scifort_halfgennorm_logpdf_elementwise_f64, &
        scifort_halfgennorm_cdf_vec_f64, &
        scifort_halfgennorm_cdf_elementwise_f64, &
        scifort_halfgennorm_sf_f64, &
        scifort_halfgennorm_sf_vec_f64, &
        scifort_halfgennorm_sf_elementwise_f64, &
        scifort_halfgennorm_logcdf_f64, &
        scifort_halfgennorm_logcdf_vec_f64, &
        scifort_halfgennorm_logcdf_elementwise_f64, &
        scifort_halfgennorm_logsf_f64, &
        scifort_halfgennorm_logsf_vec_f64, &
        scifort_halfgennorm_logsf_elementwise_f64, &
        scifort_halfgennorm_ppf_vec_f64, &
        scifort_halfgennorm_ppf_elementwise_f64, &
        scifort_halfgennorm_isf_f64, &
        scifort_halfgennorm_isf_vec_f64, &
        scifort_halfgennorm_isf_elementwise_f64
    use scifort_argus, only : &
        argus_pdf, &
        argus_logpdf, &
        argus_cdf, &
        argus_sf, &
        argus_logcdf, &
        argus_logsf, &
        argus_ppf, &
        argus_isf
    use scifort_c_api_generated_argus, only : &
        scifort_argus_pdf_vec_f64, &
        scifort_argus_pdf_elementwise_f64, &
        scifort_argus_logpdf_f64, &
        scifort_argus_logpdf_vec_f64, &
        scifort_argus_logpdf_elementwise_f64, &
        scifort_argus_cdf_vec_f64, &
        scifort_argus_cdf_elementwise_f64, &
        scifort_argus_sf_f64, &
        scifort_argus_sf_vec_f64, &
        scifort_argus_sf_elementwise_f64, &
        scifort_argus_logcdf_f64, &
        scifort_argus_logcdf_vec_f64, &
        scifort_argus_logcdf_elementwise_f64, &
        scifort_argus_logsf_f64, &
        scifort_argus_logsf_vec_f64, &
        scifort_argus_logsf_elementwise_f64, &
        scifort_argus_ppf_vec_f64, &
        scifort_argus_ppf_elementwise_f64, &
        scifort_argus_isf_f64, &
        scifort_argus_isf_vec_f64, &
        scifort_argus_isf_elementwise_f64
    use scifort_erlang, only : &
        erlang_pdf, &
        erlang_logpdf, &
        erlang_cdf, &
        erlang_sf, &
        erlang_logcdf, &
        erlang_logsf, &
        erlang_ppf, &
        erlang_isf
    use scifort_c_api_generated_erlang, only : &
        scifort_erlang_pdf_vec_f64, &
        scifort_erlang_pdf_elementwise_f64, &
        scifort_erlang_logpdf_f64, &
        scifort_erlang_logpdf_vec_f64, &
        scifort_erlang_logpdf_elementwise_f64, &
        scifort_erlang_cdf_vec_f64, &
        scifort_erlang_cdf_elementwise_f64, &
        scifort_erlang_sf_f64, &
        scifort_erlang_sf_vec_f64, &
        scifort_erlang_sf_elementwise_f64, &
        scifort_erlang_logcdf_f64, &
        scifort_erlang_logcdf_vec_f64, &
        scifort_erlang_logcdf_elementwise_f64, &
        scifort_erlang_logsf_f64, &
        scifort_erlang_logsf_vec_f64, &
        scifort_erlang_logsf_elementwise_f64, &
        scifort_erlang_ppf_vec_f64, &
        scifort_erlang_ppf_elementwise_f64, &
        scifort_erlang_isf_f64, &
        scifort_erlang_isf_vec_f64, &
        scifort_erlang_isf_elementwise_f64
    use scifort_pearson3, only : &
        pearson3_pdf, &
        pearson3_logpdf, &
        pearson3_cdf, &
        pearson3_sf, &
        pearson3_logcdf, &
        pearson3_logsf, &
        pearson3_ppf, &
        pearson3_isf
    use scifort_c_api_generated_pearson3, only : &
        scifort_pearson3_pdf_vec_f64, &
        scifort_pearson3_pdf_elementwise_f64, &
        scifort_pearson3_logpdf_f64, &
        scifort_pearson3_logpdf_vec_f64, &
        scifort_pearson3_logpdf_elementwise_f64, &
        scifort_pearson3_cdf_vec_f64, &
        scifort_pearson3_cdf_elementwise_f64, &
        scifort_pearson3_sf_f64, &
        scifort_pearson3_sf_vec_f64, &
        scifort_pearson3_sf_elementwise_f64, &
        scifort_pearson3_logcdf_f64, &
        scifort_pearson3_logcdf_vec_f64, &
        scifort_pearson3_logcdf_elementwise_f64, &
        scifort_pearson3_logsf_f64, &
        scifort_pearson3_logsf_vec_f64, &
        scifort_pearson3_logsf_elementwise_f64, &
        scifort_pearson3_ppf_vec_f64, &
        scifort_pearson3_ppf_elementwise_f64, &
        scifort_pearson3_isf_f64, &
        scifort_pearson3_isf_vec_f64, &
        scifort_pearson3_isf_elementwise_f64
    use scifort_rel_breitwigner, only : &
        rel_breitwigner_pdf, &
        rel_breitwigner_logpdf, &
        rel_breitwigner_cdf, &
        rel_breitwigner_sf, &
        rel_breitwigner_logcdf, &
        rel_breitwigner_logsf, &
        rel_breitwigner_ppf, &
        rel_breitwigner_isf
    use scifort_c_api_generated_rel_breitwigner, only : &
        scifort_rel_breitwigner_pdf_vec_f64, &
        scifort_rel_breitwigner_pdf_elementwise_f64, &
        scifort_rel_breitwigner_logpdf_f64, &
        scifort_rel_breitwigner_logpdf_vec_f64, &
        scifort_rel_breitwigner_logpdf_elementwise_f64, &
        scifort_rel_breitwigner_cdf_vec_f64, &
        scifort_rel_breitwigner_cdf_elementwise_f64, &
        scifort_rel_breitwigner_sf_f64, &
        scifort_rel_breitwigner_sf_vec_f64, &
        scifort_rel_breitwigner_sf_elementwise_f64, &
        scifort_rel_breitwigner_logcdf_f64, &
        scifort_rel_breitwigner_logcdf_vec_f64, &
        scifort_rel_breitwigner_logcdf_elementwise_f64, &
        scifort_rel_breitwigner_logsf_f64, &
        scifort_rel_breitwigner_logsf_vec_f64, &
        scifort_rel_breitwigner_logsf_elementwise_f64, &
        scifort_rel_breitwigner_ppf_vec_f64, &
        scifort_rel_breitwigner_ppf_elementwise_f64, &
        scifort_rel_breitwigner_isf_f64, &
        scifort_rel_breitwigner_isf_vec_f64, &
        scifort_rel_breitwigner_isf_elementwise_f64
    use scifort_skewnorm, only : &
        skewnorm_pdf, &
        skewnorm_logpdf, &
        skewnorm_cdf, &
        skewnorm_sf, &
        skewnorm_logcdf, &
        skewnorm_logsf, &
        skewnorm_ppf, &
        skewnorm_isf
    use scifort_c_api_generated_skewnorm, only : &
        scifort_skewnorm_pdf_vec_f64, &
        scifort_skewnorm_pdf_elementwise_f64, &
        scifort_skewnorm_logpdf_f64, &
        scifort_skewnorm_logpdf_vec_f64, &
        scifort_skewnorm_logpdf_elementwise_f64, &
        scifort_skewnorm_cdf_vec_f64, &
        scifort_skewnorm_cdf_elementwise_f64, &
        scifort_skewnorm_sf_f64, &
        scifort_skewnorm_sf_vec_f64, &
        scifort_skewnorm_sf_elementwise_f64, &
        scifort_skewnorm_logcdf_f64, &
        scifort_skewnorm_logcdf_vec_f64, &
        scifort_skewnorm_logcdf_elementwise_f64, &
        scifort_skewnorm_logsf_f64, &
        scifort_skewnorm_logsf_vec_f64, &
        scifort_skewnorm_logsf_elementwise_f64, &
        scifort_skewnorm_ppf_vec_f64, &
        scifort_skewnorm_ppf_elementwise_f64, &
        scifort_skewnorm_isf_f64, &
        scifort_skewnorm_isf_vec_f64, &
        scifort_skewnorm_isf_elementwise_f64
    use scifort_tukeylambda, only : &
        tukeylambda_pdf, &
        tukeylambda_logpdf, &
        tukeylambda_cdf, &
        tukeylambda_sf, &
        tukeylambda_logcdf, &
        tukeylambda_logsf, &
        tukeylambda_ppf, &
        tukeylambda_isf
    use scifort_c_api_generated_tukeylambda, only : &
        scifort_tukeylambda_pdf_vec_f64, &
        scifort_tukeylambda_pdf_elementwise_f64, &
        scifort_tukeylambda_logpdf_f64, &
        scifort_tukeylambda_logpdf_vec_f64, &
        scifort_tukeylambda_logpdf_elementwise_f64, &
        scifort_tukeylambda_cdf_vec_f64, &
        scifort_tukeylambda_cdf_elementwise_f64, &
        scifort_tukeylambda_sf_f64, &
        scifort_tukeylambda_sf_vec_f64, &
        scifort_tukeylambda_sf_elementwise_f64, &
        scifort_tukeylambda_logcdf_f64, &
        scifort_tukeylambda_logcdf_vec_f64, &
        scifort_tukeylambda_logcdf_elementwise_f64, &
        scifort_tukeylambda_logsf_f64, &
        scifort_tukeylambda_logsf_vec_f64, &
        scifort_tukeylambda_logsf_elementwise_f64, &
        scifort_tukeylambda_ppf_vec_f64, &
        scifort_tukeylambda_ppf_elementwise_f64, &
        scifort_tukeylambda_isf_f64, &
        scifort_tukeylambda_isf_vec_f64, &
        scifort_tukeylambda_isf_elementwise_f64
    use scifort_rice, only : &
        rice_pdf, &
        rice_logpdf, &
        rice_cdf, &
        rice_sf, &
        rice_logcdf, &
        rice_logsf, &
        rice_ppf, &
        rice_isf
    use scifort_c_api_generated_rice, only : &
        scifort_rice_pdf_vec_f64, &
        scifort_rice_pdf_elementwise_f64, &
        scifort_rice_logpdf_f64, &
        scifort_rice_logpdf_vec_f64, &
        scifort_rice_logpdf_elementwise_f64, &
        scifort_rice_cdf_vec_f64, &
        scifort_rice_cdf_elementwise_f64, &
        scifort_rice_sf_f64, &
        scifort_rice_sf_vec_f64, &
        scifort_rice_sf_elementwise_f64, &
        scifort_rice_logcdf_f64, &
        scifort_rice_logcdf_vec_f64, &
        scifort_rice_logcdf_elementwise_f64, &
        scifort_rice_logsf_f64, &
        scifort_rice_logsf_vec_f64, &
        scifort_rice_logsf_elementwise_f64, &
        scifort_rice_ppf_vec_f64, &
        scifort_rice_ppf_elementwise_f64, &
        scifort_rice_isf_f64, &
        scifort_rice_isf_vec_f64, &
        scifort_rice_isf_elementwise_f64
    use scifort_vonmises, only : &
        vonmises_pdf, &
        vonmises_logpdf, &
        vonmises_cdf, &
        vonmises_sf, &
        vonmises_logcdf, &
        vonmises_logsf, &
        vonmises_ppf, &
        vonmises_isf
    use scifort_c_api_generated_vonmises, only : &
        scifort_vonmises_pdf_vec_f64, &
        scifort_vonmises_pdf_elementwise_f64, &
        scifort_vonmises_logpdf_f64, &
        scifort_vonmises_logpdf_vec_f64, &
        scifort_vonmises_logpdf_elementwise_f64, &
        scifort_vonmises_cdf_vec_f64, &
        scifort_vonmises_cdf_elementwise_f64, &
        scifort_vonmises_sf_f64, &
        scifort_vonmises_sf_vec_f64, &
        scifort_vonmises_sf_elementwise_f64, &
        scifort_vonmises_logcdf_f64, &
        scifort_vonmises_logcdf_vec_f64, &
        scifort_vonmises_logcdf_elementwise_f64, &
        scifort_vonmises_logsf_f64, &
        scifort_vonmises_logsf_vec_f64, &
        scifort_vonmises_logsf_elementwise_f64, &
        scifort_vonmises_ppf_vec_f64, &
        scifort_vonmises_ppf_elementwise_f64, &
        scifort_vonmises_isf_f64, &
        scifort_vonmises_isf_vec_f64, &
        scifort_vonmises_isf_elementwise_f64
    use scifort_vonmises_line, only : &
        vonmises_line_pdf, &
        vonmises_line_logpdf, &
        vonmises_line_cdf, &
        vonmises_line_sf, &
        vonmises_line_logcdf, &
        vonmises_line_logsf, &
        vonmises_line_ppf, &
        vonmises_line_isf
    use scifort_c_api_generated_vonmises_line, only : &
        scifort_vonmises_line_pdf_vec_f64, &
        scifort_vonmises_line_pdf_elementwise_f64, &
        scifort_vonmises_line_logpdf_f64, &
        scifort_vonmises_line_logpdf_vec_f64, &
        scifort_vonmises_line_logpdf_elementwise_f64, &
        scifort_vonmises_line_cdf_vec_f64, &
        scifort_vonmises_line_cdf_elementwise_f64, &
        scifort_vonmises_line_sf_f64, &
        scifort_vonmises_line_sf_vec_f64, &
        scifort_vonmises_line_sf_elementwise_f64, &
        scifort_vonmises_line_logcdf_f64, &
        scifort_vonmises_line_logcdf_vec_f64, &
        scifort_vonmises_line_logcdf_elementwise_f64, &
        scifort_vonmises_line_logsf_f64, &
        scifort_vonmises_line_logsf_vec_f64, &
        scifort_vonmises_line_logsf_elementwise_f64, &
        scifort_vonmises_line_ppf_vec_f64, &
        scifort_vonmises_line_ppf_elementwise_f64, &
        scifort_vonmises_line_isf_f64, &
        scifort_vonmises_line_isf_vec_f64, &
        scifort_vonmises_line_isf_elementwise_f64
    use scifort_irwinhall, only : &
        irwinhall_pdf, &
        irwinhall_logpdf, &
        irwinhall_cdf, &
        irwinhall_sf, &
        irwinhall_logcdf, &
        irwinhall_logsf, &
        irwinhall_ppf, &
        irwinhall_isf
    use scifort_c_api_generated_irwinhall, only : &
        scifort_irwinhall_pdf_vec_f64, &
        scifort_irwinhall_pdf_elementwise_f64, &
        scifort_irwinhall_logpdf_f64, &
        scifort_irwinhall_logpdf_vec_f64, &
        scifort_irwinhall_logpdf_elementwise_f64, &
        scifort_irwinhall_cdf_vec_f64, &
        scifort_irwinhall_cdf_elementwise_f64, &
        scifort_irwinhall_sf_f64, &
        scifort_irwinhall_sf_vec_f64, &
        scifort_irwinhall_sf_elementwise_f64, &
        scifort_irwinhall_logcdf_f64, &
        scifort_irwinhall_logcdf_vec_f64, &
        scifort_irwinhall_logcdf_elementwise_f64, &
        scifort_irwinhall_logsf_f64, &
        scifort_irwinhall_logsf_vec_f64, &
        scifort_irwinhall_logsf_elementwise_f64, &
        scifort_irwinhall_ppf_vec_f64, &
        scifort_irwinhall_ppf_elementwise_f64, &
        scifort_irwinhall_isf_f64, &
        scifort_irwinhall_isf_vec_f64, &
        scifort_irwinhall_isf_elementwise_f64
    use scifort_ksone, only : &
        ksone_pdf, &
        ksone_logpdf, &
        ksone_cdf, &
        ksone_sf, &
        ksone_logcdf, &
        ksone_logsf, &
        ksone_ppf, &
        ksone_isf
    use scifort_c_api_generated_ksone, only : &
        scifort_ksone_pdf_vec_f64, &
        scifort_ksone_pdf_elementwise_f64, &
        scifort_ksone_logpdf_f64, &
        scifort_ksone_logpdf_vec_f64, &
        scifort_ksone_logpdf_elementwise_f64, &
        scifort_ksone_cdf_vec_f64, &
        scifort_ksone_cdf_elementwise_f64, &
        scifort_ksone_sf_f64, &
        scifort_ksone_sf_vec_f64, &
        scifort_ksone_sf_elementwise_f64, &
        scifort_ksone_logcdf_f64, &
        scifort_ksone_logcdf_vec_f64, &
        scifort_ksone_logcdf_elementwise_f64, &
        scifort_ksone_logsf_f64, &
        scifort_ksone_logsf_vec_f64, &
        scifort_ksone_logsf_elementwise_f64, &
        scifort_ksone_ppf_vec_f64, &
        scifort_ksone_ppf_elementwise_f64, &
        scifort_ksone_isf_f64, &
        scifort_ksone_isf_vec_f64, &
        scifort_ksone_isf_elementwise_f64
    use scifort_kstwo, only : &
        kstwo_pdf, &
        kstwo_logpdf, &
        kstwo_cdf, &
        kstwo_sf, &
        kstwo_logcdf, &
        kstwo_logsf, &
        kstwo_ppf, &
        kstwo_isf
    use scifort_c_api_generated_kstwo, only : &
        scifort_kstwo_pdf_vec_f64, &
        scifort_kstwo_pdf_elementwise_f64, &
        scifort_kstwo_logpdf_f64, &
        scifort_kstwo_logpdf_vec_f64, &
        scifort_kstwo_logpdf_elementwise_f64, &
        scifort_kstwo_cdf_vec_f64, &
        scifort_kstwo_cdf_elementwise_f64, &
        scifort_kstwo_sf_f64, &
        scifort_kstwo_sf_vec_f64, &
        scifort_kstwo_sf_elementwise_f64, &
        scifort_kstwo_logcdf_f64, &
        scifort_kstwo_logcdf_vec_f64, &
        scifort_kstwo_logcdf_elementwise_f64, &
        scifort_kstwo_logsf_f64, &
        scifort_kstwo_logsf_vec_f64, &
        scifort_kstwo_logsf_elementwise_f64, &
        scifort_kstwo_ppf_vec_f64, &
        scifort_kstwo_ppf_elementwise_f64, &
        scifort_kstwo_isf_f64, &
        scifort_kstwo_isf_vec_f64, &
        scifort_kstwo_isf_elementwise_f64
    implicit none
    interface
        function scifort_gompertz_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_gompertz_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite Gompertz shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gompertz_pdf_f64
        function scifort_gompertz_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_gompertz_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite Gompertz shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gompertz_cdf_f64
        function scifort_gompertz_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_gompertz_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite Gompertz shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gompertz_ppf_f64
        function scifort_invweibull_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_invweibull_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite inverse-Weibull shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_invweibull_pdf_f64
        function scifort_invweibull_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_invweibull_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite inverse-Weibull shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_invweibull_cdf_f64
        function scifort_invweibull_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_invweibull_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite inverse-Weibull shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_invweibull_ppf_f64
        function scifort_genhalflogistic_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_genhalflogistic_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genhalflogistic_pdf_f64
        function scifort_genhalflogistic_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_genhalflogistic_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genhalflogistic_cdf_f64
        function scifort_genhalflogistic_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_genhalflogistic_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genhalflogistic_ppf_f64
        function scifort_exponpow_pdf_f64(x, b, loc, scale) result(y) &
            bind(c,name="scifort_exponpow_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_exponpow_pdf_f64
        function scifort_exponpow_cdf_f64(x, b, loc, scale) result(y) &
            bind(c,name="scifort_exponpow_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_exponpow_cdf_f64
        function scifort_exponpow_ppf_f64(q, b, loc, scale) result(y) &
            bind(c,name="scifort_exponpow_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: b !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_exponpow_ppf_f64
        function scifort_weibull_max_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_weibull_max_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! upper support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_weibull_max_pdf_f64
        function scifort_weibull_max_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_weibull_max_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! upper support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_weibull_max_cdf_f64
        function scifort_weibull_max_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_weibull_max_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! upper support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_weibull_max_ppf_f64
        function scifort_rdist_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_rdist_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! center of support
            real(c_double), value, intent(in) :: scale !! positive half-width
            real(c_double) :: y
        end function scifort_rdist_pdf_f64
        function scifort_rdist_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_rdist_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! center of support
            real(c_double), value, intent(in) :: scale !! positive half-width
            real(c_double) :: y
        end function scifort_rdist_cdf_f64
        function scifort_rdist_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_rdist_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! center of support
            real(c_double), value, intent(in) :: scale !! positive half-width
            real(c_double) :: y
        end function scifort_rdist_ppf_f64
        function scifort_skewcauchy_pdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_skewcauchy_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! skewness parameter strictly between -1 and 1
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_skewcauchy_pdf_f64
        function scifort_skewcauchy_cdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_skewcauchy_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! skewness parameter strictly between -1 and 1
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_skewcauchy_cdf_f64
        function scifort_skewcauchy_ppf_f64(q, a, loc, scale) result(y) &
            bind(c,name="scifort_skewcauchy_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! skewness parameter strictly between -1 and 1
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_skewcauchy_ppf_f64
        function scifort_dgamma_pdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_dgamma_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_dgamma_pdf_f64
        function scifort_dgamma_cdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_dgamma_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_dgamma_cdf_f64
        function scifort_dgamma_ppf_f64(q, a, loc, scale) result(y) &
            bind(c,name="scifort_dgamma_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_dgamma_ppf_f64
        function scifort_laplace_asymmetric_pdf_f64(x, kappa, loc, scale) result(y) &
            bind(c,name="scifort_laplace_asymmetric_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: kappa !! positive finite asymmetry parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_laplace_asymmetric_pdf_f64
        function scifort_laplace_asymmetric_cdf_f64(x, kappa, loc, scale) result(y) &
            bind(c,name="scifort_laplace_asymmetric_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: kappa !! positive finite asymmetry parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_laplace_asymmetric_cdf_f64
        function scifort_laplace_asymmetric_ppf_f64(q, kappa, loc, scale) result(y) &
            bind(c,name="scifort_laplace_asymmetric_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: kappa !! positive finite asymmetry parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_laplace_asymmetric_ppf_f64
        function scifort_foldnorm_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_foldnorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! nonnegative finite folding offset
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_foldnorm_pdf_f64
        function scifort_foldnorm_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_foldnorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! nonnegative finite folding offset
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_foldnorm_cdf_f64
        function scifort_foldnorm_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_foldnorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! nonnegative finite folding offset
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_foldnorm_ppf_f64
        function scifort_foldcauchy_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_foldcauchy_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! nonnegative finite folding offset
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_foldcauchy_pdf_f64
        function scifort_foldcauchy_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_foldcauchy_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! nonnegative finite folding offset
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_foldcauchy_cdf_f64
        function scifort_foldcauchy_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_foldcauchy_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! nonnegative finite folding offset
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_foldcauchy_ppf_f64
        function scifort_recipinvgauss_pdf_f64(x, mu, loc, scale) result(y) &
            bind(c,name="scifort_recipinvgauss_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: mu !! positive inverse-Gaussian shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_recipinvgauss_pdf_f64
        function scifort_recipinvgauss_cdf_f64(x, mu, loc, scale) result(y) &
            bind(c,name="scifort_recipinvgauss_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: mu !! positive inverse-Gaussian shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_recipinvgauss_cdf_f64
        function scifort_recipinvgauss_ppf_f64(q, mu, loc, scale) result(y) &
            bind(c,name="scifort_recipinvgauss_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: mu !! positive inverse-Gaussian shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_recipinvgauss_ppf_f64
        function scifort_exponnorm_pdf_f64(x, k, loc, scale) result(y) &
            bind(c,name="scifort_exponnorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: k !! positive finite exponential-to-normal scale ratio
            real(c_double), value, intent(in) :: loc !! normal-component location
            real(c_double), value, intent(in) :: scale !! normal-component scale
            real(c_double) :: y
        end function scifort_exponnorm_pdf_f64
        function scifort_exponnorm_cdf_f64(x, k, loc, scale) result(y) &
            bind(c,name="scifort_exponnorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: k !! positive finite exponential-to-normal scale ratio
            real(c_double), value, intent(in) :: loc !! normal-component location
            real(c_double), value, intent(in) :: scale !! normal-component scale
            real(c_double) :: y
        end function scifort_exponnorm_cdf_f64
        function scifort_exponnorm_ppf_f64(q, k, loc, scale) result(y) &
            bind(c,name="scifort_exponnorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: k !! positive finite exponential-to-normal scale ratio
            real(c_double), value, intent(in) :: loc !! normal-component location
            real(c_double), value, intent(in) :: scale !! normal-component scale
            real(c_double) :: y
        end function scifort_exponnorm_ppf_f64
        function scifort_wrapcauchy_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_wrapcauchy_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive angular scale
            real(c_double) :: y
        end function scifort_wrapcauchy_pdf_f64
        function scifort_wrapcauchy_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_wrapcauchy_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive angular scale
            real(c_double) :: y
        end function scifort_wrapcauchy_cdf_f64
        function scifort_wrapcauchy_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_wrapcauchy_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! wrapped-Cauchy concentration parameter in (0,1)
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive angular scale
            real(c_double) :: y
        end function scifort_wrapcauchy_ppf_f64
        function scifort_genextreme_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_genextreme_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! finite generalized-extreme-value shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genextreme_pdf_f64
        function scifort_genextreme_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_genextreme_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! finite generalized-extreme-value shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genextreme_cdf_f64
        function scifort_genextreme_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_genextreme_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! finite generalized-extreme-value shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genextreme_ppf_f64
        function scifort_kappa3_pdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_kappa3_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite kappa shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_kappa3_pdf_f64
        function scifort_kappa3_cdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_kappa3_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite kappa shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_kappa3_cdf_f64
        function scifort_kappa3_ppf_f64(q, a, loc, scale) result(y) &
            bind(c,name="scifort_kappa3_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive finite kappa shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_kappa3_ppf_f64
        function scifort_halfgennorm_pdf_f64(x, beta, loc, scale) result(y) &
            bind(c,name="scifort_halfgennorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: beta !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_halfgennorm_pdf_f64
        function scifort_halfgennorm_cdf_f64(x, beta, loc, scale) result(y) &
            bind(c,name="scifort_halfgennorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: beta !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_halfgennorm_cdf_f64
        function scifort_halfgennorm_ppf_f64(q, beta, loc, scale) result(y) &
            bind(c,name="scifort_halfgennorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: beta !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_halfgennorm_ppf_f64
        function scifort_argus_pdf_f64(x, chi, loc, scale) result(y) &
            bind(c,name="scifort_argus_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: chi !! positive finite ARGUS shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! support width, > 0
            real(c_double) :: y
        end function scifort_argus_pdf_f64
        function scifort_argus_cdf_f64(x, chi, loc, scale) result(y) &
            bind(c,name="scifort_argus_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: chi !! positive finite ARGUS shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! support width, > 0
            real(c_double) :: y
        end function scifort_argus_cdf_f64
        function scifort_argus_ppf_f64(q, chi, loc, scale) result(y) &
            bind(c,name="scifort_argus_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: chi !! positive finite ARGUS shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! support width, > 0
            real(c_double) :: y
        end function scifort_argus_ppf_f64
        function scifort_erlang_pdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_erlang_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive shape; conventionally integer-valued
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_erlang_pdf_f64
        function scifort_erlang_cdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_erlang_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive shape; conventionally integer-valued
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_erlang_cdf_f64
        function scifort_erlang_ppf_f64(q, a, loc, scale) result(y) &
            bind(c,name="scifort_erlang_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive shape; conventionally integer-valued
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_erlang_ppf_f64
        function scifort_pearson3_pdf_f64(x, skew, loc, scale) result(y) &
            bind(c,name="scifort_pearson3_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: skew !! finite Pearson III skewness parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_pearson3_pdf_f64
        function scifort_pearson3_cdf_f64(x, skew, loc, scale) result(y) &
            bind(c,name="scifort_pearson3_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: skew !! finite Pearson III skewness parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_pearson3_cdf_f64
        function scifort_pearson3_ppf_f64(q, skew, loc, scale) result(y) &
            bind(c,name="scifort_pearson3_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: skew !! finite Pearson III skewness parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_pearson3_ppf_f64
        function scifort_rel_breitwigner_pdf_f64(x, rho, loc, scale) result(y) &
            bind(c,name="scifort_rel_breitwigner_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: rho !! positive resonance-to-width ratio
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_rel_breitwigner_pdf_f64
        function scifort_rel_breitwigner_cdf_f64(x, rho, loc, scale) result(y) &
            bind(c,name="scifort_rel_breitwigner_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: rho !! positive resonance-to-width ratio
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_rel_breitwigner_cdf_f64
        function scifort_rel_breitwigner_ppf_f64(q, rho, loc, scale) result(y) &
            bind(c,name="scifort_rel_breitwigner_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: rho !! positive resonance-to-width ratio
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_rel_breitwigner_ppf_f64
        function scifort_skewnorm_pdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_skewnorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite skewness shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_skewnorm_pdf_f64
        function scifort_skewnorm_cdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_skewnorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite skewness shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_skewnorm_cdf_f64
        function scifort_skewnorm_ppf_f64(q, a, loc, scale) result(y) &
            bind(c,name="scifort_skewnorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! finite skewness shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_skewnorm_ppf_f64
        function scifort_tukeylambda_pdf_f64(x, lam, loc, scale) result(y) &
            bind(c,name="scifort_tukeylambda_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: lam !! finite Tukey lambda shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_tukeylambda_pdf_f64
        function scifort_tukeylambda_cdf_f64(x, lam, loc, scale) result(y) &
            bind(c,name="scifort_tukeylambda_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: lam !! finite Tukey lambda shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_tukeylambda_cdf_f64
        function scifort_tukeylambda_ppf_f64(q, lam, loc, scale) result(y) &
            bind(c,name="scifort_tukeylambda_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: lam !! finite Tukey lambda shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_tukeylambda_ppf_f64
        function scifort_rice_pdf_f64(x, b, loc, scale) result(y) &
            bind(c,name="scifort_rice_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! nonnegative finite Rice shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_rice_pdf_f64
        function scifort_rice_cdf_f64(x, b, loc, scale) result(y) &
            bind(c,name="scifort_rice_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! nonnegative finite Rice shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_rice_cdf_f64
        function scifort_rice_ppf_f64(q, b, loc, scale) result(y) &
            bind(c,name="scifort_rice_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: b !! nonnegative finite Rice shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_rice_ppf_f64
        function scifort_vonmises_pdf_f64(x, kappa, loc, scale) result(y) &
            bind(c,name="scifort_vonmises_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: kappa !! nonnegative concentration parameter
            real(c_double), value, intent(in) :: loc !! circular location parameter
            real(c_double), value, intent(in) :: scale !! positive angular scale
            real(c_double) :: y
        end function scifort_vonmises_pdf_f64
        function scifort_vonmises_cdf_f64(x, kappa, loc, scale) result(y) &
            bind(c,name="scifort_vonmises_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: kappa !! nonnegative concentration parameter
            real(c_double), value, intent(in) :: loc !! circular location parameter
            real(c_double), value, intent(in) :: scale !! positive angular scale
            real(c_double) :: y
        end function scifort_vonmises_cdf_f64
        function scifort_vonmises_ppf_f64(q, kappa, loc, scale) result(y) &
            bind(c,name="scifort_vonmises_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: kappa !! nonnegative concentration parameter
            real(c_double), value, intent(in) :: loc !! circular location parameter
            real(c_double), value, intent(in) :: scale !! positive angular scale
            real(c_double) :: y
        end function scifort_vonmises_ppf_f64
        function scifort_vonmises_line_pdf_f64(x, kappa, loc, scale) result(y) &
            bind(c,name="scifort_vonmises_line_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: kappa !! nonnegative concentration parameter
            real(c_double), value, intent(in) :: loc !! center of the finite support
            real(c_double), value, intent(in) :: scale !! positive angular scale
            real(c_double) :: y
        end function scifort_vonmises_line_pdf_f64
        function scifort_vonmises_line_cdf_f64(x, kappa, loc, scale) result(y) &
            bind(c,name="scifort_vonmises_line_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: kappa !! nonnegative concentration parameter
            real(c_double), value, intent(in) :: loc !! center of the finite support
            real(c_double), value, intent(in) :: scale !! positive angular scale
            real(c_double) :: y
        end function scifort_vonmises_line_cdf_f64
        function scifort_vonmises_line_ppf_f64(q, kappa, loc, scale) result(y) &
            bind(c,name="scifort_vonmises_line_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: kappa !! nonnegative concentration parameter
            real(c_double), value, intent(in) :: loc !! center of the finite support
            real(c_double), value, intent(in) :: scale !! positive angular scale
            real(c_double) :: y
        end function scifort_vonmises_line_ppf_f64
        function scifort_irwinhall_pdf_f64(x, n, loc, scale) result(y) &
            bind(c,name="scifort_irwinhall_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: n !! positive integer number of summed uniforms
            real(c_double), value, intent(in) :: loc !! support location
            real(c_double), value, intent(in) :: scale !! positive scale
            real(c_double) :: y
        end function scifort_irwinhall_pdf_f64
        function scifort_irwinhall_cdf_f64(x, n, loc, scale) result(y) &
            bind(c,name="scifort_irwinhall_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: n !! positive integer number of summed uniforms
            real(c_double), value, intent(in) :: loc !! support location
            real(c_double), value, intent(in) :: scale !! positive scale
            real(c_double) :: y
        end function scifort_irwinhall_cdf_f64
        function scifort_irwinhall_ppf_f64(q, n, loc, scale) result(y) &
            bind(c,name="scifort_irwinhall_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: n !! positive integer number of summed uniforms
            real(c_double), value, intent(in) :: loc !! support location
            real(c_double), value, intent(in) :: scale !! positive scale
            real(c_double) :: y
        end function scifort_irwinhall_ppf_f64
        function scifort_ksone_pdf_f64(x, n, loc, scale) result(y) &
            bind(c,name="scifort_ksone_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: n !! positive integer sample size
            real(c_double), value, intent(in) :: loc !! lower support location
            real(c_double), value, intent(in) :: scale !! positive support scale
            real(c_double) :: y
        end function scifort_ksone_pdf_f64
        function scifort_ksone_cdf_f64(x, n, loc, scale) result(y) &
            bind(c,name="scifort_ksone_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: n !! positive integer sample size
            real(c_double), value, intent(in) :: loc !! lower support location
            real(c_double), value, intent(in) :: scale !! positive support scale
            real(c_double) :: y
        end function scifort_ksone_cdf_f64
        function scifort_ksone_ppf_f64(q, n, loc, scale) result(y) &
            bind(c,name="scifort_ksone_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: n !! positive integer sample size
            real(c_double), value, intent(in) :: loc !! lower support location
            real(c_double), value, intent(in) :: scale !! positive support scale
            real(c_double) :: y
        end function scifort_ksone_ppf_f64
        function scifort_kstwo_pdf_f64(x, n, loc, scale) result(y) &
            bind(c,name="scifort_kstwo_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: n !! positive integer sample size
            real(c_double), value, intent(in) :: loc !! lower support location
            real(c_double), value, intent(in) :: scale !! positive support scale
            real(c_double) :: y
        end function scifort_kstwo_pdf_f64
        function scifort_kstwo_cdf_f64(x, n, loc, scale) result(y) &
            bind(c,name="scifort_kstwo_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: n !! positive integer sample size
            real(c_double), value, intent(in) :: loc !! lower support location
            real(c_double), value, intent(in) :: scale !! positive support scale
            real(c_double) :: y
        end function scifort_kstwo_cdf_f64
        function scifort_kstwo_ppf_f64(q, n, loc, scale) result(y) &
            bind(c,name="scifort_kstwo_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: n !! positive integer sample size
            real(c_double), value, intent(in) :: loc !! lower support location
            real(c_double), value, intent(in) :: scale !! positive support scale
            real(c_double) :: y
        end function scifort_kstwo_ppf_f64
    end interface
    real(dp), target :: x(8), actual(8), locations(8), scales(8), shapes(8)
    real(dp) :: expected(8), scalar, nan, posinf, neginf
    integer(c_int) :: status
    integer :: i, cases = 0
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    posinf = ieee_value(0.0_dp, ieee_positive_inf)
    neginf = ieee_value(0.0_dp, ieee_negative_inf)

    ! gompertz_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gompertz_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gompertz_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gompertz_pdf scalar', expected(i), scalar)
    end do
    call scifort_gompertz_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gompertz_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gompertz_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gompertz_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gompertz_pdf elementwise')
    ! gompertz_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gompertz_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gompertz_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gompertz_logpdf scalar', expected(i), scalar)
    end do
    call scifort_gompertz_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gompertz_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gompertz_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gompertz_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gompertz_logpdf elementwise')
    ! gompertz_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gompertz_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gompertz_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gompertz_cdf scalar', expected(i), scalar)
    end do
    call scifort_gompertz_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gompertz_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gompertz_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gompertz_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gompertz_cdf elementwise')
    ! gompertz_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gompertz_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gompertz_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gompertz_sf scalar', expected(i), scalar)
    end do
    call scifort_gompertz_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gompertz_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gompertz_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gompertz_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gompertz_sf elementwise')
    ! gompertz_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gompertz_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gompertz_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gompertz_logcdf scalar', expected(i), scalar)
    end do
    call scifort_gompertz_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gompertz_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gompertz_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gompertz_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gompertz_logcdf elementwise')
    ! gompertz_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gompertz_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gompertz_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gompertz_logsf scalar', expected(i), scalar)
    end do
    call scifort_gompertz_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gompertz_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gompertz_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gompertz_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gompertz_logsf elementwise')
    ! gompertz_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gompertz_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gompertz_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gompertz_ppf scalar', expected(i), scalar)
    end do
    call scifort_gompertz_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gompertz_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gompertz_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gompertz_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gompertz_ppf elementwise')
    ! gompertz_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gompertz_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gompertz_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gompertz_isf scalar', expected(i), scalar)
    end do
    call scifort_gompertz_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gompertz_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gompertz_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gompertz_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gompertz_isf elementwise')
    ! invweibull_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invweibull_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invweibull_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invweibull_pdf scalar', expected(i), scalar)
    end do
    call scifort_invweibull_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invweibull_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invweibull_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invweibull_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invweibull_pdf elementwise')
    ! invweibull_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invweibull_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invweibull_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invweibull_logpdf scalar', expected(i), scalar)
    end do
    call scifort_invweibull_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invweibull_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invweibull_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invweibull_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invweibull_logpdf elementwise')
    ! invweibull_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invweibull_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invweibull_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invweibull_cdf scalar', expected(i), scalar)
    end do
    call scifort_invweibull_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invweibull_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invweibull_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invweibull_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invweibull_cdf elementwise')
    ! invweibull_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invweibull_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invweibull_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invweibull_sf scalar', expected(i), scalar)
    end do
    call scifort_invweibull_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invweibull_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invweibull_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invweibull_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invweibull_sf elementwise')
    ! invweibull_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invweibull_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invweibull_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invweibull_logcdf scalar', expected(i), scalar)
    end do
    call scifort_invweibull_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invweibull_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invweibull_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invweibull_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invweibull_logcdf elementwise')
    ! invweibull_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invweibull_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invweibull_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invweibull_logsf scalar', expected(i), scalar)
    end do
    call scifort_invweibull_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invweibull_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invweibull_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invweibull_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invweibull_logsf elementwise')
    ! invweibull_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invweibull_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invweibull_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invweibull_ppf scalar', expected(i), scalar)
    end do
    call scifort_invweibull_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invweibull_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invweibull_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invweibull_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invweibull_ppf elementwise')
    ! invweibull_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invweibull_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invweibull_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invweibull_isf scalar', expected(i), scalar)
    end do
    call scifort_invweibull_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invweibull_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invweibull_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invweibull_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invweibull_isf elementwise')
    ! genhalflogistic_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.5_dp
    do i=1,8
        expected(i) = genhalflogistic_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genhalflogistic_pdf_f64(x(i), 0.5_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhalflogistic_pdf scalar', expected(i), scalar)
    end do
    call scifort_genhalflogistic_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genhalflogistic_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genhalflogistic_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genhalflogistic_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genhalflogistic_pdf elementwise')
    ! genhalflogistic_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.5_dp
    do i=1,8
        expected(i) = genhalflogistic_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genhalflogistic_logpdf_f64(x(i), 0.5_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhalflogistic_logpdf scalar', expected(i), scalar)
    end do
    call scifort_genhalflogistic_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genhalflogistic_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genhalflogistic_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genhalflogistic_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genhalflogistic_logpdf elementwise')
    ! genhalflogistic_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.5_dp
    do i=1,8
        expected(i) = genhalflogistic_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genhalflogistic_cdf_f64(x(i), 0.5_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhalflogistic_cdf scalar', expected(i), scalar)
    end do
    call scifort_genhalflogistic_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genhalflogistic_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genhalflogistic_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genhalflogistic_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genhalflogistic_cdf elementwise')
    ! genhalflogistic_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.5_dp
    do i=1,8
        expected(i) = genhalflogistic_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genhalflogistic_sf_f64(x(i), 0.5_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhalflogistic_sf scalar', expected(i), scalar)
    end do
    call scifort_genhalflogistic_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genhalflogistic_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genhalflogistic_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genhalflogistic_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genhalflogistic_sf elementwise')
    ! genhalflogistic_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.5_dp
    do i=1,8
        expected(i) = genhalflogistic_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genhalflogistic_logcdf_f64(x(i), 0.5_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhalflogistic_logcdf scalar', expected(i), scalar)
    end do
    call scifort_genhalflogistic_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genhalflogistic_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genhalflogistic_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genhalflogistic_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genhalflogistic_logcdf elementwise')
    ! genhalflogistic_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.5_dp
    do i=1,8
        expected(i) = genhalflogistic_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genhalflogistic_logsf_f64(x(i), 0.5_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhalflogistic_logsf scalar', expected(i), scalar)
    end do
    call scifort_genhalflogistic_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genhalflogistic_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genhalflogistic_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genhalflogistic_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genhalflogistic_logsf elementwise')
    ! genhalflogistic_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.5_dp
    do i=1,8
        expected(i) = genhalflogistic_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genhalflogistic_ppf_f64(x(i), 0.5_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhalflogistic_ppf scalar', expected(i), scalar)
    end do
    call scifort_genhalflogistic_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genhalflogistic_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genhalflogistic_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genhalflogistic_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genhalflogistic_ppf elementwise')
    ! genhalflogistic_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.5_dp
    do i=1,8
        expected(i) = genhalflogistic_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genhalflogistic_isf_f64(x(i), 0.5_dp, 0.25_dp, 1.5_dp)
        call compare_one('genhalflogistic_isf scalar', expected(i), scalar)
    end do
    call scifort_genhalflogistic_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genhalflogistic_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genhalflogistic_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genhalflogistic_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genhalflogistic_isf elementwise')
    ! exponpow_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponpow_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponpow_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponpow_pdf scalar', expected(i), scalar)
    end do
    call scifort_exponpow_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponpow_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponpow_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponpow_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponpow_pdf elementwise')
    ! exponpow_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponpow_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponpow_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponpow_logpdf scalar', expected(i), scalar)
    end do
    call scifort_exponpow_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponpow_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponpow_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponpow_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponpow_logpdf elementwise')
    ! exponpow_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponpow_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponpow_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponpow_cdf scalar', expected(i), scalar)
    end do
    call scifort_exponpow_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponpow_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponpow_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponpow_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponpow_cdf elementwise')
    ! exponpow_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponpow_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponpow_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponpow_sf scalar', expected(i), scalar)
    end do
    call scifort_exponpow_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponpow_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponpow_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponpow_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponpow_sf elementwise')
    ! exponpow_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponpow_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponpow_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponpow_logcdf scalar', expected(i), scalar)
    end do
    call scifort_exponpow_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponpow_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponpow_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponpow_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponpow_logcdf elementwise')
    ! exponpow_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponpow_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponpow_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponpow_logsf scalar', expected(i), scalar)
    end do
    call scifort_exponpow_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponpow_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponpow_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponpow_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponpow_logsf elementwise')
    ! exponpow_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponpow_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponpow_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponpow_ppf scalar', expected(i), scalar)
    end do
    call scifort_exponpow_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponpow_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponpow_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponpow_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponpow_ppf elementwise')
    ! exponpow_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponpow_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponpow_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponpow_isf scalar', expected(i), scalar)
    end do
    call scifort_exponpow_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponpow_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponpow_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponpow_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponpow_isf elementwise')
    ! weibull_max_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = weibull_max_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_weibull_max_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('weibull_max_pdf scalar', expected(i), scalar)
    end do
    call scifort_weibull_max_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('weibull_max_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = weibull_max_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_weibull_max_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('weibull_max_pdf elementwise')
    ! weibull_max_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = weibull_max_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_weibull_max_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('weibull_max_logpdf scalar', expected(i), scalar)
    end do
    call scifort_weibull_max_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('weibull_max_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = weibull_max_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_weibull_max_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('weibull_max_logpdf elementwise')
    ! weibull_max_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = weibull_max_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_weibull_max_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('weibull_max_cdf scalar', expected(i), scalar)
    end do
    call scifort_weibull_max_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('weibull_max_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = weibull_max_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_weibull_max_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('weibull_max_cdf elementwise')
    ! weibull_max_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = weibull_max_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_weibull_max_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('weibull_max_sf scalar', expected(i), scalar)
    end do
    call scifort_weibull_max_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('weibull_max_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = weibull_max_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_weibull_max_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('weibull_max_sf elementwise')
    ! weibull_max_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = weibull_max_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_weibull_max_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('weibull_max_logcdf scalar', expected(i), scalar)
    end do
    call scifort_weibull_max_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('weibull_max_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = weibull_max_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_weibull_max_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('weibull_max_logcdf elementwise')
    ! weibull_max_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = weibull_max_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_weibull_max_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('weibull_max_logsf scalar', expected(i), scalar)
    end do
    call scifort_weibull_max_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('weibull_max_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = weibull_max_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_weibull_max_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('weibull_max_logsf elementwise')
    ! weibull_max_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = weibull_max_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_weibull_max_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('weibull_max_ppf scalar', expected(i), scalar)
    end do
    call scifort_weibull_max_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('weibull_max_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = weibull_max_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_weibull_max_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('weibull_max_ppf elementwise')
    ! weibull_max_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = weibull_max_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_weibull_max_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('weibull_max_isf scalar', expected(i), scalar)
    end do
    call scifort_weibull_max_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('weibull_max_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = weibull_max_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_weibull_max_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('weibull_max_isf elementwise')
    ! rdist_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rdist_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rdist_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rdist_pdf scalar', expected(i), scalar)
    end do
    call scifort_rdist_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rdist_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rdist_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rdist_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rdist_pdf elementwise')
    ! rdist_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rdist_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rdist_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rdist_logpdf scalar', expected(i), scalar)
    end do
    call scifort_rdist_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rdist_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rdist_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rdist_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rdist_logpdf elementwise')
    ! rdist_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rdist_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rdist_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rdist_cdf scalar', expected(i), scalar)
    end do
    call scifort_rdist_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rdist_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rdist_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rdist_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rdist_cdf elementwise')
    ! rdist_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rdist_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rdist_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rdist_sf scalar', expected(i), scalar)
    end do
    call scifort_rdist_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rdist_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rdist_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rdist_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rdist_sf elementwise')
    ! rdist_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rdist_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rdist_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rdist_logcdf scalar', expected(i), scalar)
    end do
    call scifort_rdist_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rdist_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rdist_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rdist_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rdist_logcdf elementwise')
    ! rdist_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rdist_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rdist_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rdist_logsf scalar', expected(i), scalar)
    end do
    call scifort_rdist_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rdist_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rdist_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rdist_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rdist_logsf elementwise')
    ! rdist_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rdist_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rdist_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rdist_ppf scalar', expected(i), scalar)
    end do
    call scifort_rdist_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rdist_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rdist_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rdist_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rdist_ppf elementwise')
    ! rdist_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rdist_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rdist_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rdist_isf scalar', expected(i), scalar)
    end do
    call scifort_rdist_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rdist_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rdist_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rdist_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rdist_isf elementwise')
    ! skewcauchy_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = skewcauchy_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewcauchy_pdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewcauchy_pdf scalar', expected(i), scalar)
    end do
    call scifort_skewcauchy_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewcauchy_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewcauchy_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewcauchy_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewcauchy_pdf elementwise')
    ! skewcauchy_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = skewcauchy_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewcauchy_logpdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewcauchy_logpdf scalar', expected(i), scalar)
    end do
    call scifort_skewcauchy_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewcauchy_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewcauchy_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewcauchy_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewcauchy_logpdf elementwise')
    ! skewcauchy_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = skewcauchy_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewcauchy_cdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewcauchy_cdf scalar', expected(i), scalar)
    end do
    call scifort_skewcauchy_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewcauchy_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewcauchy_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewcauchy_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewcauchy_cdf elementwise')
    ! skewcauchy_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = skewcauchy_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewcauchy_sf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewcauchy_sf scalar', expected(i), scalar)
    end do
    call scifort_skewcauchy_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewcauchy_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewcauchy_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewcauchy_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewcauchy_sf elementwise')
    ! skewcauchy_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = skewcauchy_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewcauchy_logcdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewcauchy_logcdf scalar', expected(i), scalar)
    end do
    call scifort_skewcauchy_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewcauchy_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewcauchy_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewcauchy_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewcauchy_logcdf elementwise')
    ! skewcauchy_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = skewcauchy_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewcauchy_logsf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewcauchy_logsf scalar', expected(i), scalar)
    end do
    call scifort_skewcauchy_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewcauchy_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewcauchy_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewcauchy_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewcauchy_logsf elementwise')
    ! skewcauchy_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = skewcauchy_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewcauchy_ppf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewcauchy_ppf scalar', expected(i), scalar)
    end do
    call scifort_skewcauchy_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewcauchy_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewcauchy_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewcauchy_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewcauchy_ppf elementwise')
    ! skewcauchy_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = skewcauchy_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewcauchy_isf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewcauchy_isf scalar', expected(i), scalar)
    end do
    call scifort_skewcauchy_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewcauchy_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewcauchy_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewcauchy_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewcauchy_isf elementwise')
    ! dgamma_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dgamma_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dgamma_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dgamma_pdf scalar', expected(i), scalar)
    end do
    call scifort_dgamma_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dgamma_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dgamma_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dgamma_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dgamma_pdf elementwise')
    ! dgamma_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dgamma_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dgamma_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dgamma_logpdf scalar', expected(i), scalar)
    end do
    call scifort_dgamma_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dgamma_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dgamma_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dgamma_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dgamma_logpdf elementwise')
    ! dgamma_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dgamma_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dgamma_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dgamma_cdf scalar', expected(i), scalar)
    end do
    call scifort_dgamma_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dgamma_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dgamma_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dgamma_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dgamma_cdf elementwise')
    ! dgamma_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dgamma_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dgamma_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dgamma_sf scalar', expected(i), scalar)
    end do
    call scifort_dgamma_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dgamma_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dgamma_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dgamma_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dgamma_sf elementwise')
    ! dgamma_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dgamma_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dgamma_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dgamma_logcdf scalar', expected(i), scalar)
    end do
    call scifort_dgamma_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dgamma_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dgamma_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dgamma_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dgamma_logcdf elementwise')
    ! dgamma_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dgamma_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dgamma_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dgamma_logsf scalar', expected(i), scalar)
    end do
    call scifort_dgamma_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dgamma_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dgamma_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dgamma_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dgamma_logsf elementwise')
    ! dgamma_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dgamma_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dgamma_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dgamma_ppf scalar', expected(i), scalar)
    end do
    call scifort_dgamma_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dgamma_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dgamma_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dgamma_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dgamma_ppf elementwise')
    ! dgamma_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dgamma_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dgamma_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dgamma_isf scalar', expected(i), scalar)
    end do
    call scifort_dgamma_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dgamma_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dgamma_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dgamma_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dgamma_isf elementwise')
    ! laplace_asymmetric_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = laplace_asymmetric_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_laplace_asymmetric_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('laplace_asymmetric_pdf scalar', expected(i), scalar)
    end do
    call scifort_laplace_asymmetric_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('laplace_asymmetric_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = laplace_asymmetric_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_laplace_asymmetric_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('laplace_asymmetric_pdf elementwise')
    ! laplace_asymmetric_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = laplace_asymmetric_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_laplace_asymmetric_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('laplace_asymmetric_logpdf scalar', expected(i), scalar)
    end do
    call scifort_laplace_asymmetric_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('laplace_asymmetric_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = laplace_asymmetric_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_laplace_asymmetric_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('laplace_asymmetric_logpdf elementwise')
    ! laplace_asymmetric_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = laplace_asymmetric_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_laplace_asymmetric_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('laplace_asymmetric_cdf scalar', expected(i), scalar)
    end do
    call scifort_laplace_asymmetric_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('laplace_asymmetric_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = laplace_asymmetric_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_laplace_asymmetric_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('laplace_asymmetric_cdf elementwise')
    ! laplace_asymmetric_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = laplace_asymmetric_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_laplace_asymmetric_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('laplace_asymmetric_sf scalar', expected(i), scalar)
    end do
    call scifort_laplace_asymmetric_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('laplace_asymmetric_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = laplace_asymmetric_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_laplace_asymmetric_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('laplace_asymmetric_sf elementwise')
    ! laplace_asymmetric_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = laplace_asymmetric_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_laplace_asymmetric_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('laplace_asymmetric_logcdf scalar', expected(i), scalar)
    end do
    call scifort_laplace_asymmetric_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('laplace_asymmetric_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = laplace_asymmetric_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_laplace_asymmetric_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('laplace_asymmetric_logcdf elementwise')
    ! laplace_asymmetric_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = laplace_asymmetric_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_laplace_asymmetric_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('laplace_asymmetric_logsf scalar', expected(i), scalar)
    end do
    call scifort_laplace_asymmetric_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('laplace_asymmetric_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = laplace_asymmetric_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_laplace_asymmetric_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('laplace_asymmetric_logsf elementwise')
    ! laplace_asymmetric_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = laplace_asymmetric_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_laplace_asymmetric_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('laplace_asymmetric_ppf scalar', expected(i), scalar)
    end do
    call scifort_laplace_asymmetric_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('laplace_asymmetric_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = laplace_asymmetric_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_laplace_asymmetric_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('laplace_asymmetric_ppf elementwise')
    ! laplace_asymmetric_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = laplace_asymmetric_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_laplace_asymmetric_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('laplace_asymmetric_isf scalar', expected(i), scalar)
    end do
    call scifort_laplace_asymmetric_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('laplace_asymmetric_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = laplace_asymmetric_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_laplace_asymmetric_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('laplace_asymmetric_isf elementwise')
    ! foldnorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldnorm_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldnorm_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldnorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_foldnorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldnorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldnorm_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldnorm_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldnorm_pdf elementwise')
    ! foldnorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldnorm_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldnorm_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldnorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_foldnorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldnorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldnorm_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldnorm_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldnorm_logpdf elementwise')
    ! foldnorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldnorm_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldnorm_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldnorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_foldnorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldnorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldnorm_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldnorm_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldnorm_cdf elementwise')
    ! foldnorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldnorm_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldnorm_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldnorm_sf scalar', expected(i), scalar)
    end do
    call scifort_foldnorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldnorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldnorm_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldnorm_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldnorm_sf elementwise')
    ! foldnorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldnorm_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldnorm_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldnorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_foldnorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldnorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldnorm_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldnorm_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldnorm_logcdf elementwise')
    ! foldnorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldnorm_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldnorm_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldnorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_foldnorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldnorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldnorm_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldnorm_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldnorm_logsf elementwise')
    ! foldnorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldnorm_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldnorm_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldnorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_foldnorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldnorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldnorm_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldnorm_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldnorm_ppf elementwise')
    ! foldnorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldnorm_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldnorm_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldnorm_isf scalar', expected(i), scalar)
    end do
    call scifort_foldnorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldnorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldnorm_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldnorm_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldnorm_isf elementwise')
    ! foldcauchy_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldcauchy_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldcauchy_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldcauchy_pdf scalar', expected(i), scalar)
    end do
    call scifort_foldcauchy_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldcauchy_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldcauchy_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldcauchy_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldcauchy_pdf elementwise')
    ! foldcauchy_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldcauchy_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldcauchy_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldcauchy_logpdf scalar', expected(i), scalar)
    end do
    call scifort_foldcauchy_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldcauchy_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldcauchy_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldcauchy_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldcauchy_logpdf elementwise')
    ! foldcauchy_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldcauchy_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldcauchy_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldcauchy_cdf scalar', expected(i), scalar)
    end do
    call scifort_foldcauchy_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldcauchy_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldcauchy_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldcauchy_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldcauchy_cdf elementwise')
    ! foldcauchy_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldcauchy_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldcauchy_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldcauchy_sf scalar', expected(i), scalar)
    end do
    call scifort_foldcauchy_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldcauchy_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldcauchy_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldcauchy_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldcauchy_sf elementwise')
    ! foldcauchy_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldcauchy_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldcauchy_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldcauchy_logcdf scalar', expected(i), scalar)
    end do
    call scifort_foldcauchy_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldcauchy_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldcauchy_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldcauchy_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldcauchy_logcdf elementwise')
    ! foldcauchy_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldcauchy_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldcauchy_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldcauchy_logsf scalar', expected(i), scalar)
    end do
    call scifort_foldcauchy_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldcauchy_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldcauchy_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldcauchy_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldcauchy_logsf elementwise')
    ! foldcauchy_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldcauchy_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldcauchy_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldcauchy_ppf scalar', expected(i), scalar)
    end do
    call scifort_foldcauchy_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldcauchy_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldcauchy_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldcauchy_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldcauchy_ppf elementwise')
    ! foldcauchy_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = foldcauchy_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_foldcauchy_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('foldcauchy_isf scalar', expected(i), scalar)
    end do
    call scifort_foldcauchy_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('foldcauchy_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = foldcauchy_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_foldcauchy_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('foldcauchy_isf elementwise')
    ! recipinvgauss_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = recipinvgauss_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_recipinvgauss_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('recipinvgauss_pdf scalar', expected(i), scalar)
    end do
    call scifort_recipinvgauss_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('recipinvgauss_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = recipinvgauss_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_recipinvgauss_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('recipinvgauss_pdf elementwise')
    ! recipinvgauss_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = recipinvgauss_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_recipinvgauss_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('recipinvgauss_logpdf scalar', expected(i), scalar)
    end do
    call scifort_recipinvgauss_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('recipinvgauss_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = recipinvgauss_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_recipinvgauss_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('recipinvgauss_logpdf elementwise')
    ! recipinvgauss_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = recipinvgauss_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_recipinvgauss_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('recipinvgauss_cdf scalar', expected(i), scalar)
    end do
    call scifort_recipinvgauss_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('recipinvgauss_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = recipinvgauss_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_recipinvgauss_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('recipinvgauss_cdf elementwise')
    ! recipinvgauss_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = recipinvgauss_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_recipinvgauss_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('recipinvgauss_sf scalar', expected(i), scalar)
    end do
    call scifort_recipinvgauss_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('recipinvgauss_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = recipinvgauss_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_recipinvgauss_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('recipinvgauss_sf elementwise')
    ! recipinvgauss_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = recipinvgauss_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_recipinvgauss_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('recipinvgauss_logcdf scalar', expected(i), scalar)
    end do
    call scifort_recipinvgauss_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('recipinvgauss_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = recipinvgauss_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_recipinvgauss_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('recipinvgauss_logcdf elementwise')
    ! recipinvgauss_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = recipinvgauss_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_recipinvgauss_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('recipinvgauss_logsf scalar', expected(i), scalar)
    end do
    call scifort_recipinvgauss_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('recipinvgauss_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = recipinvgauss_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_recipinvgauss_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('recipinvgauss_logsf elementwise')
    ! recipinvgauss_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = recipinvgauss_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_recipinvgauss_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('recipinvgauss_ppf scalar', expected(i), scalar)
    end do
    call scifort_recipinvgauss_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('recipinvgauss_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = recipinvgauss_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_recipinvgauss_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('recipinvgauss_ppf elementwise')
    ! recipinvgauss_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = recipinvgauss_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_recipinvgauss_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('recipinvgauss_isf scalar', expected(i), scalar)
    end do
    call scifort_recipinvgauss_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('recipinvgauss_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = recipinvgauss_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_recipinvgauss_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('recipinvgauss_isf elementwise')
    ! exponnorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponnorm_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponnorm_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponnorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_exponnorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponnorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponnorm_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponnorm_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponnorm_pdf elementwise')
    ! exponnorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponnorm_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponnorm_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponnorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_exponnorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponnorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponnorm_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponnorm_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponnorm_logpdf elementwise')
    ! exponnorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponnorm_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponnorm_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponnorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_exponnorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponnorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponnorm_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponnorm_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponnorm_cdf elementwise')
    ! exponnorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponnorm_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponnorm_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponnorm_sf scalar', expected(i), scalar)
    end do
    call scifort_exponnorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponnorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponnorm_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponnorm_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponnorm_sf elementwise')
    ! exponnorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponnorm_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponnorm_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponnorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_exponnorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponnorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponnorm_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponnorm_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponnorm_logcdf elementwise')
    ! exponnorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponnorm_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponnorm_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponnorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_exponnorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponnorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponnorm_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponnorm_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponnorm_logsf elementwise')
    ! exponnorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponnorm_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponnorm_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponnorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_exponnorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponnorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponnorm_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponnorm_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponnorm_ppf elementwise')
    ! exponnorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = exponnorm_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_exponnorm_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('exponnorm_isf scalar', expected(i), scalar)
    end do
    call scifort_exponnorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('exponnorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = exponnorm_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_exponnorm_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('exponnorm_isf elementwise')
    ! wrapcauchy_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = wrapcauchy_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_wrapcauchy_pdf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('wrapcauchy_pdf scalar', expected(i), scalar)
    end do
    call scifort_wrapcauchy_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wrapcauchy_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = wrapcauchy_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_wrapcauchy_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('wrapcauchy_pdf elementwise')
    ! wrapcauchy_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = wrapcauchy_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_wrapcauchy_logpdf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('wrapcauchy_logpdf scalar', expected(i), scalar)
    end do
    call scifort_wrapcauchy_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wrapcauchy_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = wrapcauchy_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_wrapcauchy_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('wrapcauchy_logpdf elementwise')
    ! wrapcauchy_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = wrapcauchy_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_wrapcauchy_cdf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('wrapcauchy_cdf scalar', expected(i), scalar)
    end do
    call scifort_wrapcauchy_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wrapcauchy_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = wrapcauchy_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_wrapcauchy_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('wrapcauchy_cdf elementwise')
    ! wrapcauchy_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = wrapcauchy_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_wrapcauchy_sf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('wrapcauchy_sf scalar', expected(i), scalar)
    end do
    call scifort_wrapcauchy_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wrapcauchy_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = wrapcauchy_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_wrapcauchy_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('wrapcauchy_sf elementwise')
    ! wrapcauchy_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = wrapcauchy_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_wrapcauchy_logcdf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('wrapcauchy_logcdf scalar', expected(i), scalar)
    end do
    call scifort_wrapcauchy_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wrapcauchy_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = wrapcauchy_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_wrapcauchy_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('wrapcauchy_logcdf elementwise')
    ! wrapcauchy_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = wrapcauchy_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_wrapcauchy_logsf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('wrapcauchy_logsf scalar', expected(i), scalar)
    end do
    call scifort_wrapcauchy_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wrapcauchy_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = wrapcauchy_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_wrapcauchy_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('wrapcauchy_logsf elementwise')
    ! wrapcauchy_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = wrapcauchy_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_wrapcauchy_ppf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('wrapcauchy_ppf scalar', expected(i), scalar)
    end do
    call scifort_wrapcauchy_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wrapcauchy_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = wrapcauchy_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_wrapcauchy_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('wrapcauchy_ppf elementwise')
    ! wrapcauchy_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = wrapcauchy_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_wrapcauchy_isf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('wrapcauchy_isf scalar', expected(i), scalar)
    end do
    call scifort_wrapcauchy_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wrapcauchy_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = wrapcauchy_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_wrapcauchy_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('wrapcauchy_isf elementwise')
    ! genextreme_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = genextreme_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genextreme_pdf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('genextreme_pdf scalar', expected(i), scalar)
    end do
    call scifort_genextreme_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genextreme_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genextreme_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genextreme_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genextreme_pdf elementwise')
    ! genextreme_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = genextreme_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genextreme_logpdf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('genextreme_logpdf scalar', expected(i), scalar)
    end do
    call scifort_genextreme_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genextreme_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genextreme_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genextreme_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genextreme_logpdf elementwise')
    ! genextreme_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = genextreme_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genextreme_cdf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('genextreme_cdf scalar', expected(i), scalar)
    end do
    call scifort_genextreme_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genextreme_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genextreme_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genextreme_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genextreme_cdf elementwise')
    ! genextreme_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = genextreme_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genextreme_sf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('genextreme_sf scalar', expected(i), scalar)
    end do
    call scifort_genextreme_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genextreme_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genextreme_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genextreme_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genextreme_sf elementwise')
    ! genextreme_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = genextreme_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genextreme_logcdf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('genextreme_logcdf scalar', expected(i), scalar)
    end do
    call scifort_genextreme_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genextreme_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genextreme_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genextreme_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genextreme_logcdf elementwise')
    ! genextreme_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = genextreme_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genextreme_logsf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('genextreme_logsf scalar', expected(i), scalar)
    end do
    call scifort_genextreme_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genextreme_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genextreme_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genextreme_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genextreme_logsf elementwise')
    ! genextreme_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = genextreme_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genextreme_ppf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('genextreme_ppf scalar', expected(i), scalar)
    end do
    call scifort_genextreme_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genextreme_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genextreme_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genextreme_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genextreme_ppf elementwise')
    ! genextreme_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = genextreme_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genextreme_isf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('genextreme_isf scalar', expected(i), scalar)
    end do
    call scifort_genextreme_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genextreme_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genextreme_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genextreme_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genextreme_isf elementwise')
    ! kappa3_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kappa3_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kappa3_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kappa3_pdf scalar', expected(i), scalar)
    end do
    call scifort_kappa3_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kappa3_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kappa3_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kappa3_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kappa3_pdf elementwise')
    ! kappa3_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kappa3_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kappa3_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kappa3_logpdf scalar', expected(i), scalar)
    end do
    call scifort_kappa3_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kappa3_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kappa3_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kappa3_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kappa3_logpdf elementwise')
    ! kappa3_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kappa3_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kappa3_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kappa3_cdf scalar', expected(i), scalar)
    end do
    call scifort_kappa3_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kappa3_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kappa3_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kappa3_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kappa3_cdf elementwise')
    ! kappa3_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kappa3_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kappa3_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kappa3_sf scalar', expected(i), scalar)
    end do
    call scifort_kappa3_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kappa3_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kappa3_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kappa3_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kappa3_sf elementwise')
    ! kappa3_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kappa3_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kappa3_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kappa3_logcdf scalar', expected(i), scalar)
    end do
    call scifort_kappa3_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kappa3_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kappa3_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kappa3_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kappa3_logcdf elementwise')
    ! kappa3_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kappa3_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kappa3_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kappa3_logsf scalar', expected(i), scalar)
    end do
    call scifort_kappa3_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kappa3_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kappa3_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kappa3_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kappa3_logsf elementwise')
    ! kappa3_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kappa3_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kappa3_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kappa3_ppf scalar', expected(i), scalar)
    end do
    call scifort_kappa3_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kappa3_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kappa3_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kappa3_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kappa3_ppf elementwise')
    ! kappa3_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kappa3_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kappa3_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kappa3_isf scalar', expected(i), scalar)
    end do
    call scifort_kappa3_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kappa3_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kappa3_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kappa3_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kappa3_isf elementwise')
    ! halfgennorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = halfgennorm_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_halfgennorm_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('halfgennorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_halfgennorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfgennorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = halfgennorm_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_halfgennorm_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('halfgennorm_pdf elementwise')
    ! halfgennorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = halfgennorm_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_halfgennorm_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('halfgennorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_halfgennorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfgennorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = halfgennorm_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_halfgennorm_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('halfgennorm_logpdf elementwise')
    ! halfgennorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = halfgennorm_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_halfgennorm_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('halfgennorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_halfgennorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfgennorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = halfgennorm_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_halfgennorm_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('halfgennorm_cdf elementwise')
    ! halfgennorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = halfgennorm_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_halfgennorm_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('halfgennorm_sf scalar', expected(i), scalar)
    end do
    call scifort_halfgennorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfgennorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = halfgennorm_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_halfgennorm_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('halfgennorm_sf elementwise')
    ! halfgennorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = halfgennorm_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_halfgennorm_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('halfgennorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_halfgennorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfgennorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = halfgennorm_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_halfgennorm_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('halfgennorm_logcdf elementwise')
    ! halfgennorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = halfgennorm_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_halfgennorm_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('halfgennorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_halfgennorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfgennorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = halfgennorm_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_halfgennorm_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('halfgennorm_logsf elementwise')
    ! halfgennorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = halfgennorm_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_halfgennorm_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('halfgennorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_halfgennorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfgennorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = halfgennorm_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_halfgennorm_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('halfgennorm_ppf elementwise')
    ! halfgennorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = halfgennorm_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_halfgennorm_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('halfgennorm_isf scalar', expected(i), scalar)
    end do
    call scifort_halfgennorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfgennorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = halfgennorm_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_halfgennorm_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('halfgennorm_isf elementwise')
    ! argus_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = argus_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_argus_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('argus_pdf scalar', expected(i), scalar)
    end do
    call scifort_argus_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('argus_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = argus_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_argus_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('argus_pdf elementwise')
    ! argus_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = argus_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_argus_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('argus_logpdf scalar', expected(i), scalar)
    end do
    call scifort_argus_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('argus_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = argus_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_argus_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('argus_logpdf elementwise')
    ! argus_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = argus_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_argus_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('argus_cdf scalar', expected(i), scalar)
    end do
    call scifort_argus_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('argus_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = argus_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_argus_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('argus_cdf elementwise')
    ! argus_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = argus_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_argus_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('argus_sf scalar', expected(i), scalar)
    end do
    call scifort_argus_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('argus_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = argus_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_argus_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('argus_sf elementwise')
    ! argus_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = argus_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_argus_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('argus_logcdf scalar', expected(i), scalar)
    end do
    call scifort_argus_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('argus_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = argus_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_argus_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('argus_logcdf elementwise')
    ! argus_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = argus_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_argus_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('argus_logsf scalar', expected(i), scalar)
    end do
    call scifort_argus_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('argus_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = argus_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_argus_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('argus_logsf elementwise')
    ! argus_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = argus_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_argus_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('argus_ppf scalar', expected(i), scalar)
    end do
    call scifort_argus_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('argus_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = argus_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_argus_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('argus_ppf elementwise')
    ! argus_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = argus_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_argus_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('argus_isf scalar', expected(i), scalar)
    end do
    call scifort_argus_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('argus_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = argus_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_argus_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('argus_isf elementwise')
    ! erlang_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = erlang_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_erlang_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('erlang_pdf scalar', expected(i), scalar)
    end do
    call scifort_erlang_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('erlang_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = erlang_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_erlang_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('erlang_pdf elementwise')
    ! erlang_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = erlang_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_erlang_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('erlang_logpdf scalar', expected(i), scalar)
    end do
    call scifort_erlang_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('erlang_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = erlang_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_erlang_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('erlang_logpdf elementwise')
    ! erlang_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = erlang_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_erlang_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('erlang_cdf scalar', expected(i), scalar)
    end do
    call scifort_erlang_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('erlang_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = erlang_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_erlang_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('erlang_cdf elementwise')
    ! erlang_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = erlang_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_erlang_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('erlang_sf scalar', expected(i), scalar)
    end do
    call scifort_erlang_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('erlang_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = erlang_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_erlang_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('erlang_sf elementwise')
    ! erlang_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = erlang_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_erlang_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('erlang_logcdf scalar', expected(i), scalar)
    end do
    call scifort_erlang_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('erlang_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = erlang_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_erlang_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('erlang_logcdf elementwise')
    ! erlang_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = erlang_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_erlang_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('erlang_logsf scalar', expected(i), scalar)
    end do
    call scifort_erlang_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('erlang_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = erlang_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_erlang_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('erlang_logsf elementwise')
    ! erlang_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = erlang_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_erlang_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('erlang_ppf scalar', expected(i), scalar)
    end do
    call scifort_erlang_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('erlang_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = erlang_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_erlang_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('erlang_ppf elementwise')
    ! erlang_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = erlang_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_erlang_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('erlang_isf scalar', expected(i), scalar)
    end do
    call scifort_erlang_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('erlang_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = erlang_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_erlang_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('erlang_isf elementwise')
    ! pearson3_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = pearson3_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pearson3_pdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('pearson3_pdf scalar', expected(i), scalar)
    end do
    call scifort_pearson3_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pearson3_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pearson3_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pearson3_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pearson3_pdf elementwise')
    ! pearson3_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = pearson3_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pearson3_logpdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('pearson3_logpdf scalar', expected(i), scalar)
    end do
    call scifort_pearson3_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pearson3_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pearson3_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pearson3_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pearson3_logpdf elementwise')
    ! pearson3_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = pearson3_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pearson3_cdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('pearson3_cdf scalar', expected(i), scalar)
    end do
    call scifort_pearson3_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pearson3_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pearson3_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pearson3_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pearson3_cdf elementwise')
    ! pearson3_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = pearson3_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pearson3_sf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('pearson3_sf scalar', expected(i), scalar)
    end do
    call scifort_pearson3_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pearson3_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pearson3_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pearson3_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pearson3_sf elementwise')
    ! pearson3_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = pearson3_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pearson3_logcdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('pearson3_logcdf scalar', expected(i), scalar)
    end do
    call scifort_pearson3_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pearson3_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pearson3_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pearson3_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pearson3_logcdf elementwise')
    ! pearson3_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = pearson3_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pearson3_logsf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('pearson3_logsf scalar', expected(i), scalar)
    end do
    call scifort_pearson3_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pearson3_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pearson3_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pearson3_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pearson3_logsf elementwise')
    ! pearson3_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = pearson3_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pearson3_ppf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('pearson3_ppf scalar', expected(i), scalar)
    end do
    call scifort_pearson3_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pearson3_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pearson3_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pearson3_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pearson3_ppf elementwise')
    ! pearson3_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = pearson3_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pearson3_isf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('pearson3_isf scalar', expected(i), scalar)
    end do
    call scifort_pearson3_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pearson3_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pearson3_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pearson3_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pearson3_isf elementwise')
    ! rel_breitwigner_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rel_breitwigner_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rel_breitwigner_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rel_breitwigner_pdf scalar', expected(i), scalar)
    end do
    call scifort_rel_breitwigner_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rel_breitwigner_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rel_breitwigner_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rel_breitwigner_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rel_breitwigner_pdf elementwise')
    ! rel_breitwigner_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rel_breitwigner_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rel_breitwigner_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rel_breitwigner_logpdf scalar', expected(i), scalar)
    end do
    call scifort_rel_breitwigner_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rel_breitwigner_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rel_breitwigner_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rel_breitwigner_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rel_breitwigner_logpdf elementwise')
    ! rel_breitwigner_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rel_breitwigner_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rel_breitwigner_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rel_breitwigner_cdf scalar', expected(i), scalar)
    end do
    call scifort_rel_breitwigner_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rel_breitwigner_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rel_breitwigner_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rel_breitwigner_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rel_breitwigner_cdf elementwise')
    ! rel_breitwigner_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rel_breitwigner_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rel_breitwigner_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rel_breitwigner_sf scalar', expected(i), scalar)
    end do
    call scifort_rel_breitwigner_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rel_breitwigner_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rel_breitwigner_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rel_breitwigner_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rel_breitwigner_sf elementwise')
    ! rel_breitwigner_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rel_breitwigner_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rel_breitwigner_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rel_breitwigner_logcdf scalar', expected(i), scalar)
    end do
    call scifort_rel_breitwigner_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rel_breitwigner_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rel_breitwigner_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rel_breitwigner_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rel_breitwigner_logcdf elementwise')
    ! rel_breitwigner_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rel_breitwigner_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rel_breitwigner_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rel_breitwigner_logsf scalar', expected(i), scalar)
    end do
    call scifort_rel_breitwigner_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rel_breitwigner_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rel_breitwigner_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rel_breitwigner_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rel_breitwigner_logsf elementwise')
    ! rel_breitwigner_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rel_breitwigner_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rel_breitwigner_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rel_breitwigner_ppf scalar', expected(i), scalar)
    end do
    call scifort_rel_breitwigner_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rel_breitwigner_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rel_breitwigner_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rel_breitwigner_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rel_breitwigner_ppf elementwise')
    ! rel_breitwigner_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rel_breitwigner_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rel_breitwigner_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rel_breitwigner_isf scalar', expected(i), scalar)
    end do
    call scifort_rel_breitwigner_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rel_breitwigner_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rel_breitwigner_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rel_breitwigner_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rel_breitwigner_isf elementwise')
    ! skewnorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = skewnorm_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewnorm_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewnorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_skewnorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewnorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewnorm_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewnorm_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewnorm_pdf elementwise')
    ! skewnorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = skewnorm_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewnorm_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewnorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_skewnorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewnorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewnorm_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewnorm_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewnorm_logpdf elementwise')
    ! skewnorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = skewnorm_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewnorm_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewnorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_skewnorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewnorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewnorm_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewnorm_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewnorm_cdf elementwise')
    ! skewnorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = skewnorm_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewnorm_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewnorm_sf scalar', expected(i), scalar)
    end do
    call scifort_skewnorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewnorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewnorm_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewnorm_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewnorm_sf elementwise')
    ! skewnorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = skewnorm_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewnorm_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewnorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_skewnorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewnorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewnorm_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewnorm_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewnorm_logcdf elementwise')
    ! skewnorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = skewnorm_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewnorm_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewnorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_skewnorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewnorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewnorm_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewnorm_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewnorm_logsf elementwise')
    ! skewnorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = skewnorm_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewnorm_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewnorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_skewnorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewnorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewnorm_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewnorm_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewnorm_ppf elementwise')
    ! skewnorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = skewnorm_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_skewnorm_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('skewnorm_isf scalar', expected(i), scalar)
    end do
    call scifort_skewnorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('skewnorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = skewnorm_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_skewnorm_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('skewnorm_isf elementwise')
    ! tukeylambda_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = tukeylambda_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_tukeylambda_pdf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('tukeylambda_pdf scalar', expected(i), scalar)
    end do
    call scifort_tukeylambda_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('tukeylambda_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = tukeylambda_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_tukeylambda_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('tukeylambda_pdf elementwise')
    ! tukeylambda_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = tukeylambda_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_tukeylambda_logpdf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('tukeylambda_logpdf scalar', expected(i), scalar)
    end do
    call scifort_tukeylambda_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('tukeylambda_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = tukeylambda_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_tukeylambda_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('tukeylambda_logpdf elementwise')
    ! tukeylambda_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = tukeylambda_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_tukeylambda_cdf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('tukeylambda_cdf scalar', expected(i), scalar)
    end do
    call scifort_tukeylambda_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('tukeylambda_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = tukeylambda_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_tukeylambda_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('tukeylambda_cdf elementwise')
    ! tukeylambda_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = tukeylambda_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_tukeylambda_sf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('tukeylambda_sf scalar', expected(i), scalar)
    end do
    call scifort_tukeylambda_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('tukeylambda_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = tukeylambda_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_tukeylambda_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('tukeylambda_sf elementwise')
    ! tukeylambda_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = tukeylambda_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_tukeylambda_logcdf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('tukeylambda_logcdf scalar', expected(i), scalar)
    end do
    call scifort_tukeylambda_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('tukeylambda_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = tukeylambda_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_tukeylambda_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('tukeylambda_logcdf elementwise')
    ! tukeylambda_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = tukeylambda_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_tukeylambda_logsf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('tukeylambda_logsf scalar', expected(i), scalar)
    end do
    call scifort_tukeylambda_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('tukeylambda_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = tukeylambda_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_tukeylambda_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('tukeylambda_logsf elementwise')
    ! tukeylambda_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = tukeylambda_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_tukeylambda_ppf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('tukeylambda_ppf scalar', expected(i), scalar)
    end do
    call scifort_tukeylambda_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('tukeylambda_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = tukeylambda_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_tukeylambda_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('tukeylambda_ppf elementwise')
    ! tukeylambda_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.2_dp
    do i=1,8
        expected(i) = tukeylambda_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_tukeylambda_isf_f64(x(i), 0.2_dp, 0.25_dp, 1.5_dp)
        call compare_one('tukeylambda_isf scalar', expected(i), scalar)
    end do
    call scifort_tukeylambda_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('tukeylambda_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = tukeylambda_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_tukeylambda_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('tukeylambda_isf elementwise')
    ! rice_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rice_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rice_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rice_pdf scalar', expected(i), scalar)
    end do
    call scifort_rice_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rice_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rice_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rice_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rice_pdf elementwise')
    ! rice_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rice_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rice_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rice_logpdf scalar', expected(i), scalar)
    end do
    call scifort_rice_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rice_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rice_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rice_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rice_logpdf elementwise')
    ! rice_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rice_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rice_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rice_cdf scalar', expected(i), scalar)
    end do
    call scifort_rice_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rice_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rice_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rice_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rice_cdf elementwise')
    ! rice_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rice_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rice_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rice_sf scalar', expected(i), scalar)
    end do
    call scifort_rice_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rice_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rice_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rice_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rice_sf elementwise')
    ! rice_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rice_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rice_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rice_logcdf scalar', expected(i), scalar)
    end do
    call scifort_rice_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rice_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rice_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rice_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rice_logcdf elementwise')
    ! rice_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rice_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rice_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rice_logsf scalar', expected(i), scalar)
    end do
    call scifort_rice_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rice_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rice_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rice_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rice_logsf elementwise')
    ! rice_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rice_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rice_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rice_ppf scalar', expected(i), scalar)
    end do
    call scifort_rice_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rice_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rice_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rice_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rice_ppf elementwise')
    ! rice_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = rice_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_rice_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('rice_isf scalar', expected(i), scalar)
    end do
    call scifort_rice_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rice_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = rice_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_rice_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('rice_isf elementwise')
    ! vonmises_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_pdf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_pdf elementwise')
    ! vonmises_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_logpdf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_logpdf elementwise')
    ! vonmises_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_cdf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_cdf elementwise')
    ! vonmises_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_sf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_sf elementwise')
    ! vonmises_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_logcdf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_logcdf elementwise')
    ! vonmises_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_logsf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_logsf elementwise')
    ! vonmises_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_ppf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_ppf elementwise')
    ! vonmises_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_isf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_isf elementwise')
    ! vonmises_line_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_line_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_line_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_line_pdf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_line_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_line_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_line_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_line_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_line_pdf elementwise')
    ! vonmises_line_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_line_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_line_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_line_logpdf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_line_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_line_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_line_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_line_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_line_logpdf elementwise')
    ! vonmises_line_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_line_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_line_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_line_cdf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_line_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_line_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_line_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_line_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_line_cdf elementwise')
    ! vonmises_line_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_line_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_line_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_line_sf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_line_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_line_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_line_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_line_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_line_sf elementwise')
    ! vonmises_line_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_line_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_line_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_line_logcdf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_line_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_line_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_line_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_line_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_line_logcdf elementwise')
    ! vonmises_line_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_line_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_line_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_line_logsf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_line_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_line_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_line_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_line_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_line_logsf elementwise')
    ! vonmises_line_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_line_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_line_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_line_ppf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_line_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_line_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_line_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_line_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_line_ppf elementwise')
    ! vonmises_line_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = vonmises_line_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_vonmises_line_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('vonmises_line_isf scalar', expected(i), scalar)
    end do
    call scifort_vonmises_line_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('vonmises_line_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = vonmises_line_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_vonmises_line_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('vonmises_line_isf elementwise')
    ! irwinhall_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = irwinhall_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_irwinhall_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('irwinhall_pdf scalar', expected(i), scalar)
    end do
    call scifort_irwinhall_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('irwinhall_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = irwinhall_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_irwinhall_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('irwinhall_pdf elementwise')
    ! irwinhall_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = irwinhall_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_irwinhall_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('irwinhall_logpdf scalar', expected(i), scalar)
    end do
    call scifort_irwinhall_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('irwinhall_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = irwinhall_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_irwinhall_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('irwinhall_logpdf elementwise')
    ! irwinhall_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = irwinhall_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_irwinhall_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('irwinhall_cdf scalar', expected(i), scalar)
    end do
    call scifort_irwinhall_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('irwinhall_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = irwinhall_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_irwinhall_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('irwinhall_cdf elementwise')
    ! irwinhall_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = irwinhall_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_irwinhall_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('irwinhall_sf scalar', expected(i), scalar)
    end do
    call scifort_irwinhall_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('irwinhall_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = irwinhall_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_irwinhall_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('irwinhall_sf elementwise')
    ! irwinhall_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = irwinhall_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_irwinhall_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('irwinhall_logcdf scalar', expected(i), scalar)
    end do
    call scifort_irwinhall_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('irwinhall_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = irwinhall_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_irwinhall_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('irwinhall_logcdf elementwise')
    ! irwinhall_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = irwinhall_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_irwinhall_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('irwinhall_logsf scalar', expected(i), scalar)
    end do
    call scifort_irwinhall_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('irwinhall_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = irwinhall_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_irwinhall_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('irwinhall_logsf elementwise')
    ! irwinhall_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = irwinhall_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_irwinhall_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('irwinhall_ppf scalar', expected(i), scalar)
    end do
    call scifort_irwinhall_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('irwinhall_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = irwinhall_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_irwinhall_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('irwinhall_ppf elementwise')
    ! irwinhall_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = irwinhall_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_irwinhall_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('irwinhall_isf scalar', expected(i), scalar)
    end do
    call scifort_irwinhall_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('irwinhall_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = irwinhall_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_irwinhall_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('irwinhall_isf elementwise')
    ! ksone_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = ksone_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_ksone_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ksone_pdf scalar', expected(i), scalar)
    end do
    call scifort_ksone_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('ksone_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = ksone_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_ksone_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('ksone_pdf elementwise')
    ! ksone_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = ksone_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_ksone_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ksone_logpdf scalar', expected(i), scalar)
    end do
    call scifort_ksone_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('ksone_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = ksone_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_ksone_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('ksone_logpdf elementwise')
    ! ksone_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = ksone_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_ksone_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ksone_cdf scalar', expected(i), scalar)
    end do
    call scifort_ksone_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('ksone_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = ksone_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_ksone_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('ksone_cdf elementwise')
    ! ksone_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = ksone_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_ksone_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ksone_sf scalar', expected(i), scalar)
    end do
    call scifort_ksone_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('ksone_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = ksone_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_ksone_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('ksone_sf elementwise')
    ! ksone_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = ksone_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_ksone_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ksone_logcdf scalar', expected(i), scalar)
    end do
    call scifort_ksone_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('ksone_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = ksone_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_ksone_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('ksone_logcdf elementwise')
    ! ksone_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = ksone_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_ksone_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ksone_logsf scalar', expected(i), scalar)
    end do
    call scifort_ksone_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('ksone_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = ksone_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_ksone_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('ksone_logsf elementwise')
    ! ksone_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = ksone_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_ksone_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ksone_ppf scalar', expected(i), scalar)
    end do
    call scifort_ksone_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('ksone_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = ksone_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_ksone_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('ksone_ppf elementwise')
    ! ksone_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = ksone_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_ksone_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('ksone_isf scalar', expected(i), scalar)
    end do
    call scifort_ksone_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('ksone_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = ksone_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_ksone_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('ksone_isf elementwise')
    ! kstwo_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kstwo_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kstwo_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kstwo_pdf scalar', expected(i), scalar)
    end do
    call scifort_kstwo_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwo_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kstwo_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kstwo_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kstwo_pdf elementwise')
    ! kstwo_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kstwo_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kstwo_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kstwo_logpdf scalar', expected(i), scalar)
    end do
    call scifort_kstwo_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwo_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kstwo_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kstwo_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kstwo_logpdf elementwise')
    ! kstwo_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kstwo_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kstwo_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kstwo_cdf scalar', expected(i), scalar)
    end do
    call scifort_kstwo_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwo_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kstwo_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kstwo_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kstwo_cdf elementwise')
    ! kstwo_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kstwo_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kstwo_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kstwo_sf scalar', expected(i), scalar)
    end do
    call scifort_kstwo_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwo_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kstwo_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kstwo_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kstwo_sf elementwise')
    ! kstwo_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kstwo_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kstwo_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kstwo_logcdf scalar', expected(i), scalar)
    end do
    call scifort_kstwo_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwo_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kstwo_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kstwo_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kstwo_logcdf elementwise')
    ! kstwo_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kstwo_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kstwo_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kstwo_logsf scalar', expected(i), scalar)
    end do
    call scifort_kstwo_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwo_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kstwo_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kstwo_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kstwo_logsf elementwise')
    ! kstwo_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kstwo_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kstwo_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kstwo_ppf scalar', expected(i), scalar)
    end do
    call scifort_kstwo_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwo_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kstwo_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kstwo_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kstwo_ppf elementwise')
    ! kstwo_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = kstwo_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_kstwo_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('kstwo_isf scalar', expected(i), scalar)
    end do
    call scifort_kstwo_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwo_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = kstwo_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_kstwo_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('kstwo_isf elementwise')
    ! The exact lower endpoint must not enter rounded logarithmic subtraction.
    if (genhalflogistic_cdf(3.0_dp, 0.5_dp, 3.0_dp, 2.0_dp) /= 0.0_dp) &
        error stop 'generalized half-logistic lower CDF'
    if (genhalflogistic_logcdf(3.0_dp, 0.5_dp, 3.0_dp, 2.0_dp) /= &
        ieee_value(0.0_dp, ieee_negative_inf)) error stop 'lower log-CDF'
    if (genhalflogistic_sf(3.0_dp, 0.5_dp, 3.0_dp, 2.0_dp) /= 1.0_dp) &
        error stop 'generalized half-logistic lower SF'
    if (genhalflogistic_logsf(3.0_dp, 0.5_dp, 3.0_dp, 2.0_dp) /= 0.0_dp) &
        error stop 'generalized half-logistic lower log-SF'
    print '(a,i0)', 'remaining-shape probability native/C values: ', cases
contains
    subroutine compare(label)
        character(*), intent(in) :: label !! family, method and calling form
        integer :: j
        if (status /= 0) then
            print *, label, ': unexpected status', status
            stop 1
        end if
        do j=1,size(expected)
            call compare_one(label, expected(j), actual(j))
        end do
    end subroutine compare

    subroutine compare_one(label, wanted, got)
        character(*), intent(in) :: label !! family, method and calling form
        real(dp), intent(in) :: wanted !! native reference, including NaN and infinity
        real(dp), intent(in) :: got !! C result to compare to the native call
        if (ieee_is_nan(wanted) .and. ieee_is_nan(got)) then
            cases=cases+1
            return
        end if
        if (wanted /= got) then
            print *, label, ': result mismatch', wanted, got
            stop 2
        end if
        cases=cases+1
    end subroutine compare_one
end program test_remaining_shape_probability_c_api
