! SPDX-License-Identifier: MIT
program test_single_shape_probability_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_negative_inf, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_pareto, only : &
        pareto_pdf, &
        pareto_logpdf, &
        pareto_cdf, &
        pareto_sf, &
        pareto_logcdf, &
        pareto_logsf, &
        pareto_ppf, &
        pareto_isf
    use scifort_c_api_generated_pareto, only : &
        scifort_pareto_pdf_vec_f64, &
        scifort_pareto_pdf_elementwise_f64, &
        scifort_pareto_logpdf_f64, &
        scifort_pareto_logpdf_vec_f64, &
        scifort_pareto_logpdf_elementwise_f64, &
        scifort_pareto_cdf_vec_f64, &
        scifort_pareto_cdf_elementwise_f64, &
        scifort_pareto_sf_f64, &
        scifort_pareto_sf_vec_f64, &
        scifort_pareto_sf_elementwise_f64, &
        scifort_pareto_logcdf_f64, &
        scifort_pareto_logcdf_vec_f64, &
        scifort_pareto_logcdf_elementwise_f64, &
        scifort_pareto_logsf_f64, &
        scifort_pareto_logsf_vec_f64, &
        scifort_pareto_logsf_elementwise_f64, &
        scifort_pareto_ppf_vec_f64, &
        scifort_pareto_ppf_elementwise_f64, &
        scifort_pareto_isf_f64, &
        scifort_pareto_isf_vec_f64, &
        scifort_pareto_isf_elementwise_f64
    use scifort_powerlaw, only : &
        powerlaw_pdf, &
        powerlaw_logpdf, &
        powerlaw_cdf, &
        powerlaw_sf, &
        powerlaw_logcdf, &
        powerlaw_logsf, &
        powerlaw_ppf, &
        powerlaw_isf
    use scifort_c_api_generated_powerlaw, only : &
        scifort_powerlaw_pdf_vec_f64, &
        scifort_powerlaw_pdf_elementwise_f64, &
        scifort_powerlaw_logpdf_f64, &
        scifort_powerlaw_logpdf_vec_f64, &
        scifort_powerlaw_logpdf_elementwise_f64, &
        scifort_powerlaw_cdf_vec_f64, &
        scifort_powerlaw_cdf_elementwise_f64, &
        scifort_powerlaw_sf_f64, &
        scifort_powerlaw_sf_vec_f64, &
        scifort_powerlaw_sf_elementwise_f64, &
        scifort_powerlaw_logcdf_f64, &
        scifort_powerlaw_logcdf_vec_f64, &
        scifort_powerlaw_logcdf_elementwise_f64, &
        scifort_powerlaw_logsf_f64, &
        scifort_powerlaw_logsf_vec_f64, &
        scifort_powerlaw_logsf_elementwise_f64, &
        scifort_powerlaw_ppf_vec_f64, &
        scifort_powerlaw_ppf_elementwise_f64, &
        scifort_powerlaw_isf_f64, &
        scifort_powerlaw_isf_vec_f64, &
        scifort_powerlaw_isf_elementwise_f64
    use scifort_triang, only : &
        triang_pdf, &
        triang_logpdf, &
        triang_cdf, &
        triang_sf, &
        triang_logcdf, &
        triang_logsf, &
        triang_ppf, &
        triang_isf
    use scifort_c_api_generated_triang, only : &
        scifort_triang_pdf_vec_f64, &
        scifort_triang_pdf_elementwise_f64, &
        scifort_triang_logpdf_f64, &
        scifort_triang_logpdf_vec_f64, &
        scifort_triang_logpdf_elementwise_f64, &
        scifort_triang_cdf_vec_f64, &
        scifort_triang_cdf_elementwise_f64, &
        scifort_triang_sf_f64, &
        scifort_triang_sf_vec_f64, &
        scifort_triang_sf_elementwise_f64, &
        scifort_triang_logcdf_f64, &
        scifort_triang_logcdf_vec_f64, &
        scifort_triang_logcdf_elementwise_f64, &
        scifort_triang_logsf_f64, &
        scifort_triang_logsf_vec_f64, &
        scifort_triang_logsf_elementwise_f64, &
        scifort_triang_ppf_vec_f64, &
        scifort_triang_ppf_elementwise_f64, &
        scifort_triang_isf_f64, &
        scifort_triang_isf_vec_f64, &
        scifort_triang_isf_elementwise_f64
    use scifort_genpareto, only : &
        genpareto_pdf, &
        genpareto_logpdf, &
        genpareto_cdf, &
        genpareto_sf, &
        genpareto_logcdf, &
        genpareto_logsf, &
        genpareto_ppf, &
        genpareto_isf
    use scifort_c_api_generated_genpareto, only : &
        scifort_genpareto_pdf_vec_f64, &
        scifort_genpareto_pdf_elementwise_f64, &
        scifort_genpareto_logpdf_f64, &
        scifort_genpareto_logpdf_vec_f64, &
        scifort_genpareto_logpdf_elementwise_f64, &
        scifort_genpareto_cdf_vec_f64, &
        scifort_genpareto_cdf_elementwise_f64, &
        scifort_genpareto_sf_f64, &
        scifort_genpareto_sf_vec_f64, &
        scifort_genpareto_sf_elementwise_f64, &
        scifort_genpareto_logcdf_f64, &
        scifort_genpareto_logcdf_vec_f64, &
        scifort_genpareto_logcdf_elementwise_f64, &
        scifort_genpareto_logsf_f64, &
        scifort_genpareto_logsf_vec_f64, &
        scifort_genpareto_logsf_elementwise_f64, &
        scifort_genpareto_ppf_vec_f64, &
        scifort_genpareto_ppf_elementwise_f64, &
        scifort_genpareto_isf_f64, &
        scifort_genpareto_isf_vec_f64, &
        scifort_genpareto_isf_elementwise_f64
    use scifort_lomax, only : &
        lomax_pdf, &
        lomax_logpdf, &
        lomax_cdf, &
        lomax_sf, &
        lomax_logcdf, &
        lomax_logsf, &
        lomax_ppf, &
        lomax_isf
    use scifort_c_api_generated_lomax, only : &
        scifort_lomax_pdf_vec_f64, &
        scifort_lomax_pdf_elementwise_f64, &
        scifort_lomax_logpdf_f64, &
        scifort_lomax_logpdf_vec_f64, &
        scifort_lomax_logpdf_elementwise_f64, &
        scifort_lomax_cdf_vec_f64, &
        scifort_lomax_cdf_elementwise_f64, &
        scifort_lomax_sf_f64, &
        scifort_lomax_sf_vec_f64, &
        scifort_lomax_sf_elementwise_f64, &
        scifort_lomax_logcdf_f64, &
        scifort_lomax_logcdf_vec_f64, &
        scifort_lomax_logcdf_elementwise_f64, &
        scifort_lomax_logsf_f64, &
        scifort_lomax_logsf_vec_f64, &
        scifort_lomax_logsf_elementwise_f64, &
        scifort_lomax_ppf_vec_f64, &
        scifort_lomax_ppf_elementwise_f64, &
        scifort_lomax_isf_f64, &
        scifort_lomax_isf_vec_f64, &
        scifort_lomax_isf_elementwise_f64
    use scifort_chi, only : &
        chi_pdf, &
        chi_logpdf, &
        chi_cdf, &
        chi_sf, &
        chi_logcdf, &
        chi_logsf, &
        chi_ppf, &
        chi_isf
    use scifort_c_api_generated_chi, only : &
        scifort_chi_pdf_vec_f64, &
        scifort_chi_pdf_elementwise_f64, &
        scifort_chi_logpdf_f64, &
        scifort_chi_logpdf_vec_f64, &
        scifort_chi_logpdf_elementwise_f64, &
        scifort_chi_cdf_vec_f64, &
        scifort_chi_cdf_elementwise_f64, &
        scifort_chi_sf_f64, &
        scifort_chi_sf_vec_f64, &
        scifort_chi_sf_elementwise_f64, &
        scifort_chi_logcdf_f64, &
        scifort_chi_logcdf_vec_f64, &
        scifort_chi_logcdf_elementwise_f64, &
        scifort_chi_logsf_f64, &
        scifort_chi_logsf_vec_f64, &
        scifort_chi_logsf_elementwise_f64, &
        scifort_chi_ppf_vec_f64, &
        scifort_chi_ppf_elementwise_f64, &
        scifort_chi_isf_f64, &
        scifort_chi_isf_vec_f64, &
        scifort_chi_isf_elementwise_f64
    use scifort_invgamma, only : &
        invgamma_pdf, &
        invgamma_logpdf, &
        invgamma_cdf, &
        invgamma_sf, &
        invgamma_logcdf, &
        invgamma_logsf, &
        invgamma_ppf, &
        invgamma_isf
    use scifort_c_api_generated_invgamma, only : &
        scifort_invgamma_pdf_vec_f64, &
        scifort_invgamma_pdf_elementwise_f64, &
        scifort_invgamma_logpdf_f64, &
        scifort_invgamma_logpdf_vec_f64, &
        scifort_invgamma_logpdf_elementwise_f64, &
        scifort_invgamma_cdf_vec_f64, &
        scifort_invgamma_cdf_elementwise_f64, &
        scifort_invgamma_sf_f64, &
        scifort_invgamma_sf_vec_f64, &
        scifort_invgamma_sf_elementwise_f64, &
        scifort_invgamma_logcdf_f64, &
        scifort_invgamma_logcdf_vec_f64, &
        scifort_invgamma_logcdf_elementwise_f64, &
        scifort_invgamma_logsf_f64, &
        scifort_invgamma_logsf_vec_f64, &
        scifort_invgamma_logsf_elementwise_f64, &
        scifort_invgamma_ppf_vec_f64, &
        scifort_invgamma_ppf_elementwise_f64, &
        scifort_invgamma_isf_f64, &
        scifort_invgamma_isf_vec_f64, &
        scifort_invgamma_isf_elementwise_f64
    use scifort_invgauss, only : &
        invgauss_pdf, &
        invgauss_logpdf, &
        invgauss_cdf, &
        invgauss_sf, &
        invgauss_logcdf, &
        invgauss_logsf, &
        invgauss_ppf, &
        invgauss_isf
    use scifort_c_api_generated_invgauss, only : &
        scifort_invgauss_pdf_vec_f64, &
        scifort_invgauss_pdf_elementwise_f64, &
        scifort_invgauss_logpdf_f64, &
        scifort_invgauss_logpdf_vec_f64, &
        scifort_invgauss_logpdf_elementwise_f64, &
        scifort_invgauss_cdf_vec_f64, &
        scifort_invgauss_cdf_elementwise_f64, &
        scifort_invgauss_sf_f64, &
        scifort_invgauss_sf_vec_f64, &
        scifort_invgauss_sf_elementwise_f64, &
        scifort_invgauss_logcdf_f64, &
        scifort_invgauss_logcdf_vec_f64, &
        scifort_invgauss_logcdf_elementwise_f64, &
        scifort_invgauss_logsf_f64, &
        scifort_invgauss_logsf_vec_f64, &
        scifort_invgauss_logsf_elementwise_f64, &
        scifort_invgauss_ppf_vec_f64, &
        scifort_invgauss_ppf_elementwise_f64, &
        scifort_invgauss_isf_f64, &
        scifort_invgauss_isf_vec_f64, &
        scifort_invgauss_isf_elementwise_f64
    use scifort_loglaplace, only : &
        loglaplace_pdf, &
        loglaplace_logpdf, &
        loglaplace_cdf, &
        loglaplace_sf, &
        loglaplace_logcdf, &
        loglaplace_logsf, &
        loglaplace_ppf, &
        loglaplace_isf
    use scifort_c_api_generated_loglaplace, only : &
        scifort_loglaplace_pdf_vec_f64, &
        scifort_loglaplace_pdf_elementwise_f64, &
        scifort_loglaplace_logpdf_f64, &
        scifort_loglaplace_logpdf_vec_f64, &
        scifort_loglaplace_logpdf_elementwise_f64, &
        scifort_loglaplace_cdf_vec_f64, &
        scifort_loglaplace_cdf_elementwise_f64, &
        scifort_loglaplace_sf_f64, &
        scifort_loglaplace_sf_vec_f64, &
        scifort_loglaplace_sf_elementwise_f64, &
        scifort_loglaplace_logcdf_f64, &
        scifort_loglaplace_logcdf_vec_f64, &
        scifort_loglaplace_logcdf_elementwise_f64, &
        scifort_loglaplace_logsf_f64, &
        scifort_loglaplace_logsf_vec_f64, &
        scifort_loglaplace_logsf_elementwise_f64, &
        scifort_loglaplace_ppf_vec_f64, &
        scifort_loglaplace_ppf_elementwise_f64, &
        scifort_loglaplace_isf_f64, &
        scifort_loglaplace_isf_vec_f64, &
        scifort_loglaplace_isf_elementwise_f64
    use scifort_bradford, only : &
        bradford_pdf, &
        bradford_logpdf, &
        bradford_cdf, &
        bradford_sf, &
        bradford_logcdf, &
        bradford_logsf, &
        bradford_ppf, &
        bradford_isf
    use scifort_c_api_generated_bradford, only : &
        scifort_bradford_pdf_vec_f64, &
        scifort_bradford_pdf_elementwise_f64, &
        scifort_bradford_logpdf_f64, &
        scifort_bradford_logpdf_vec_f64, &
        scifort_bradford_logpdf_elementwise_f64, &
        scifort_bradford_cdf_vec_f64, &
        scifort_bradford_cdf_elementwise_f64, &
        scifort_bradford_sf_f64, &
        scifort_bradford_sf_vec_f64, &
        scifort_bradford_sf_elementwise_f64, &
        scifort_bradford_logcdf_f64, &
        scifort_bradford_logcdf_vec_f64, &
        scifort_bradford_logcdf_elementwise_f64, &
        scifort_bradford_logsf_f64, &
        scifort_bradford_logsf_vec_f64, &
        scifort_bradford_logsf_elementwise_f64, &
        scifort_bradford_ppf_vec_f64, &
        scifort_bradford_ppf_elementwise_f64, &
        scifort_bradford_isf_f64, &
        scifort_bradford_isf_vec_f64, &
        scifort_bradford_isf_elementwise_f64
    use scifort_truncexpon, only : &
        truncexpon_pdf, &
        truncexpon_logpdf, &
        truncexpon_cdf, &
        truncexpon_sf, &
        truncexpon_logcdf, &
        truncexpon_logsf, &
        truncexpon_ppf, &
        truncexpon_isf
    use scifort_c_api_generated_truncexpon, only : &
        scifort_truncexpon_pdf_vec_f64, &
        scifort_truncexpon_pdf_elementwise_f64, &
        scifort_truncexpon_logpdf_f64, &
        scifort_truncexpon_logpdf_vec_f64, &
        scifort_truncexpon_logpdf_elementwise_f64, &
        scifort_truncexpon_cdf_vec_f64, &
        scifort_truncexpon_cdf_elementwise_f64, &
        scifort_truncexpon_sf_f64, &
        scifort_truncexpon_sf_vec_f64, &
        scifort_truncexpon_sf_elementwise_f64, &
        scifort_truncexpon_logcdf_f64, &
        scifort_truncexpon_logcdf_vec_f64, &
        scifort_truncexpon_logcdf_elementwise_f64, &
        scifort_truncexpon_logsf_f64, &
        scifort_truncexpon_logsf_vec_f64, &
        scifort_truncexpon_logsf_elementwise_f64, &
        scifort_truncexpon_ppf_vec_f64, &
        scifort_truncexpon_ppf_elementwise_f64, &
        scifort_truncexpon_isf_f64, &
        scifort_truncexpon_isf_vec_f64, &
        scifort_truncexpon_isf_elementwise_f64
    use scifort_fisk, only : &
        fisk_pdf, &
        fisk_logpdf, &
        fisk_cdf, &
        fisk_sf, &
        fisk_logcdf, &
        fisk_logsf, &
        fisk_ppf, &
        fisk_isf
    use scifort_c_api_generated_fisk, only : &
        scifort_fisk_pdf_vec_f64, &
        scifort_fisk_pdf_elementwise_f64, &
        scifort_fisk_logpdf_f64, &
        scifort_fisk_logpdf_vec_f64, &
        scifort_fisk_logpdf_elementwise_f64, &
        scifort_fisk_cdf_vec_f64, &
        scifort_fisk_cdf_elementwise_f64, &
        scifort_fisk_sf_f64, &
        scifort_fisk_sf_vec_f64, &
        scifort_fisk_sf_elementwise_f64, &
        scifort_fisk_logcdf_f64, &
        scifort_fisk_logcdf_vec_f64, &
        scifort_fisk_logcdf_elementwise_f64, &
        scifort_fisk_logsf_f64, &
        scifort_fisk_logsf_vec_f64, &
        scifort_fisk_logsf_elementwise_f64, &
        scifort_fisk_ppf_vec_f64, &
        scifort_fisk_ppf_elementwise_f64, &
        scifort_fisk_isf_f64, &
        scifort_fisk_isf_vec_f64, &
        scifort_fisk_isf_elementwise_f64
    use scifort_dweibull, only : &
        dweibull_pdf, &
        dweibull_logpdf, &
        dweibull_cdf, &
        dweibull_sf, &
        dweibull_logcdf, &
        dweibull_logsf, &
        dweibull_ppf, &
        dweibull_isf
    use scifort_c_api_generated_dweibull, only : &
        scifort_dweibull_pdf_vec_f64, &
        scifort_dweibull_pdf_elementwise_f64, &
        scifort_dweibull_logpdf_f64, &
        scifort_dweibull_logpdf_vec_f64, &
        scifort_dweibull_logpdf_elementwise_f64, &
        scifort_dweibull_cdf_vec_f64, &
        scifort_dweibull_cdf_elementwise_f64, &
        scifort_dweibull_sf_f64, &
        scifort_dweibull_sf_vec_f64, &
        scifort_dweibull_sf_elementwise_f64, &
        scifort_dweibull_logcdf_f64, &
        scifort_dweibull_logcdf_vec_f64, &
        scifort_dweibull_logcdf_elementwise_f64, &
        scifort_dweibull_logsf_f64, &
        scifort_dweibull_logsf_vec_f64, &
        scifort_dweibull_logsf_elementwise_f64, &
        scifort_dweibull_ppf_vec_f64, &
        scifort_dweibull_ppf_elementwise_f64, &
        scifort_dweibull_isf_f64, &
        scifort_dweibull_isf_vec_f64, &
        scifort_dweibull_isf_elementwise_f64
    use scifort_alpha, only : &
        alpha_pdf, &
        alpha_logpdf, &
        alpha_cdf, &
        alpha_sf, &
        alpha_logcdf, &
        alpha_logsf, &
        alpha_ppf, &
        alpha_isf
    use scifort_c_api_generated_alpha, only : &
        scifort_alpha_pdf_vec_f64, &
        scifort_alpha_pdf_elementwise_f64, &
        scifort_alpha_logpdf_f64, &
        scifort_alpha_logpdf_vec_f64, &
        scifort_alpha_logpdf_elementwise_f64, &
        scifort_alpha_cdf_vec_f64, &
        scifort_alpha_cdf_elementwise_f64, &
        scifort_alpha_sf_f64, &
        scifort_alpha_sf_vec_f64, &
        scifort_alpha_sf_elementwise_f64, &
        scifort_alpha_logcdf_f64, &
        scifort_alpha_logcdf_vec_f64, &
        scifort_alpha_logcdf_elementwise_f64, &
        scifort_alpha_logsf_f64, &
        scifort_alpha_logsf_vec_f64, &
        scifort_alpha_logsf_elementwise_f64, &
        scifort_alpha_ppf_vec_f64, &
        scifort_alpha_ppf_elementwise_f64, &
        scifort_alpha_isf_f64, &
        scifort_alpha_isf_vec_f64, &
        scifort_alpha_isf_elementwise_f64
    use scifort_fatiguelife, only : &
        fatiguelife_pdf, &
        fatiguelife_logpdf, &
        fatiguelife_cdf, &
        fatiguelife_sf, &
        fatiguelife_logcdf, &
        fatiguelife_logsf, &
        fatiguelife_ppf, &
        fatiguelife_isf
    use scifort_c_api_generated_fatiguelife, only : &
        scifort_fatiguelife_pdf_vec_f64, &
        scifort_fatiguelife_pdf_elementwise_f64, &
        scifort_fatiguelife_logpdf_f64, &
        scifort_fatiguelife_logpdf_vec_f64, &
        scifort_fatiguelife_logpdf_elementwise_f64, &
        scifort_fatiguelife_cdf_vec_f64, &
        scifort_fatiguelife_cdf_elementwise_f64, &
        scifort_fatiguelife_sf_f64, &
        scifort_fatiguelife_sf_vec_f64, &
        scifort_fatiguelife_sf_elementwise_f64, &
        scifort_fatiguelife_logcdf_f64, &
        scifort_fatiguelife_logcdf_vec_f64, &
        scifort_fatiguelife_logcdf_elementwise_f64, &
        scifort_fatiguelife_logsf_f64, &
        scifort_fatiguelife_logsf_vec_f64, &
        scifort_fatiguelife_logsf_elementwise_f64, &
        scifort_fatiguelife_ppf_vec_f64, &
        scifort_fatiguelife_ppf_elementwise_f64, &
        scifort_fatiguelife_isf_f64, &
        scifort_fatiguelife_isf_vec_f64, &
        scifort_fatiguelife_isf_elementwise_f64
    use scifort_genlogistic, only : &
        genlogistic_pdf, &
        genlogistic_logpdf, &
        genlogistic_cdf, &
        genlogistic_sf, &
        genlogistic_logcdf, &
        genlogistic_logsf, &
        genlogistic_ppf, &
        genlogistic_isf
    use scifort_c_api_generated_genlogistic, only : &
        scifort_genlogistic_pdf_vec_f64, &
        scifort_genlogistic_pdf_elementwise_f64, &
        scifort_genlogistic_logpdf_f64, &
        scifort_genlogistic_logpdf_vec_f64, &
        scifort_genlogistic_logpdf_elementwise_f64, &
        scifort_genlogistic_cdf_vec_f64, &
        scifort_genlogistic_cdf_elementwise_f64, &
        scifort_genlogistic_sf_f64, &
        scifort_genlogistic_sf_vec_f64, &
        scifort_genlogistic_sf_elementwise_f64, &
        scifort_genlogistic_logcdf_f64, &
        scifort_genlogistic_logcdf_vec_f64, &
        scifort_genlogistic_logcdf_elementwise_f64, &
        scifort_genlogistic_logsf_f64, &
        scifort_genlogistic_logsf_vec_f64, &
        scifort_genlogistic_logsf_elementwise_f64, &
        scifort_genlogistic_ppf_vec_f64, &
        scifort_genlogistic_ppf_elementwise_f64, &
        scifort_genlogistic_isf_f64, &
        scifort_genlogistic_isf_vec_f64, &
        scifort_genlogistic_isf_elementwise_f64
    use scifort_gennorm, only : &
        gennorm_pdf, &
        gennorm_logpdf, &
        gennorm_cdf, &
        gennorm_sf, &
        gennorm_logcdf, &
        gennorm_logsf, &
        gennorm_ppf, &
        gennorm_isf
    use scifort_c_api_generated_gennorm, only : &
        scifort_gennorm_pdf_vec_f64, &
        scifort_gennorm_pdf_elementwise_f64, &
        scifort_gennorm_logpdf_f64, &
        scifort_gennorm_logpdf_vec_f64, &
        scifort_gennorm_logpdf_elementwise_f64, &
        scifort_gennorm_cdf_vec_f64, &
        scifort_gennorm_cdf_elementwise_f64, &
        scifort_gennorm_sf_f64, &
        scifort_gennorm_sf_vec_f64, &
        scifort_gennorm_sf_elementwise_f64, &
        scifort_gennorm_logcdf_f64, &
        scifort_gennorm_logcdf_vec_f64, &
        scifort_gennorm_logcdf_elementwise_f64, &
        scifort_gennorm_logsf_f64, &
        scifort_gennorm_logsf_vec_f64, &
        scifort_gennorm_logsf_elementwise_f64, &
        scifort_gennorm_ppf_vec_f64, &
        scifort_gennorm_ppf_elementwise_f64, &
        scifort_gennorm_isf_f64, &
        scifort_gennorm_isf_vec_f64, &
        scifort_gennorm_isf_elementwise_f64
    use scifort_nakagami, only : &
        nakagami_pdf, &
        nakagami_logpdf, &
        nakagami_cdf, &
        nakagami_sf, &
        nakagami_logcdf, &
        nakagami_logsf, &
        nakagami_ppf, &
        nakagami_isf
    use scifort_c_api_generated_nakagami, only : &
        scifort_nakagami_pdf_vec_f64, &
        scifort_nakagami_pdf_elementwise_f64, &
        scifort_nakagami_logpdf_f64, &
        scifort_nakagami_logpdf_vec_f64, &
        scifort_nakagami_logpdf_elementwise_f64, &
        scifort_nakagami_cdf_vec_f64, &
        scifort_nakagami_cdf_elementwise_f64, &
        scifort_nakagami_sf_f64, &
        scifort_nakagami_sf_vec_f64, &
        scifort_nakagami_sf_elementwise_f64, &
        scifort_nakagami_logcdf_f64, &
        scifort_nakagami_logcdf_vec_f64, &
        scifort_nakagami_logcdf_elementwise_f64, &
        scifort_nakagami_logsf_f64, &
        scifort_nakagami_logsf_vec_f64, &
        scifort_nakagami_logsf_elementwise_f64, &
        scifort_nakagami_ppf_vec_f64, &
        scifort_nakagami_ppf_elementwise_f64, &
        scifort_nakagami_isf_f64, &
        scifort_nakagami_isf_vec_f64, &
        scifort_nakagami_isf_elementwise_f64
    use scifort_powernorm, only : &
        powernorm_pdf, &
        powernorm_logpdf, &
        powernorm_cdf, &
        powernorm_sf, &
        powernorm_logcdf, &
        powernorm_logsf, &
        powernorm_ppf, &
        powernorm_isf
    use scifort_c_api_generated_powernorm, only : &
        scifort_powernorm_pdf_vec_f64, &
        scifort_powernorm_pdf_elementwise_f64, &
        scifort_powernorm_logpdf_f64, &
        scifort_powernorm_logpdf_vec_f64, &
        scifort_powernorm_logpdf_elementwise_f64, &
        scifort_powernorm_cdf_vec_f64, &
        scifort_powernorm_cdf_elementwise_f64, &
        scifort_powernorm_sf_f64, &
        scifort_powernorm_sf_vec_f64, &
        scifort_powernorm_sf_elementwise_f64, &
        scifort_powernorm_logcdf_f64, &
        scifort_powernorm_logcdf_vec_f64, &
        scifort_powernorm_logcdf_elementwise_f64, &
        scifort_powernorm_logsf_f64, &
        scifort_powernorm_logsf_vec_f64, &
        scifort_powernorm_logsf_elementwise_f64, &
        scifort_powernorm_ppf_vec_f64, &
        scifort_powernorm_ppf_elementwise_f64, &
        scifort_powernorm_isf_f64, &
        scifort_powernorm_isf_vec_f64, &
        scifort_powernorm_isf_elementwise_f64
    use scifort_loggamma, only : &
        loggamma_pdf, &
        loggamma_logpdf, &
        loggamma_cdf, &
        loggamma_sf, &
        loggamma_logcdf, &
        loggamma_logsf, &
        loggamma_ppf, &
        loggamma_isf
    use scifort_c_api_generated_loggamma, only : &
        scifort_loggamma_pdf_vec_f64, &
        scifort_loggamma_pdf_elementwise_f64, &
        scifort_loggamma_logpdf_f64, &
        scifort_loggamma_logpdf_vec_f64, &
        scifort_loggamma_logpdf_elementwise_f64, &
        scifort_loggamma_cdf_vec_f64, &
        scifort_loggamma_cdf_elementwise_f64, &
        scifort_loggamma_sf_f64, &
        scifort_loggamma_sf_vec_f64, &
        scifort_loggamma_sf_elementwise_f64, &
        scifort_loggamma_logcdf_f64, &
        scifort_loggamma_logcdf_vec_f64, &
        scifort_loggamma_logcdf_elementwise_f64, &
        scifort_loggamma_logsf_f64, &
        scifort_loggamma_logsf_vec_f64, &
        scifort_loggamma_logsf_elementwise_f64, &
        scifort_loggamma_ppf_vec_f64, &
        scifort_loggamma_ppf_elementwise_f64, &
        scifort_loggamma_isf_f64, &
        scifort_loggamma_isf_vec_f64, &
        scifort_loggamma_isf_elementwise_f64
    implicit none
    interface
        function scifort_pareto_pdf_f64(x, b, loc, scale) result(y) &
            bind(c,name="scifort_pareto_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! shape parameter, finite and > 0
            real(c_double), value, intent(in) :: loc !! location shift
            real(c_double), value, intent(in) :: scale !! scale parameter, finite and > 0
            real(c_double) :: y
        end function scifort_pareto_pdf_f64
        function scifort_pareto_cdf_f64(x, b, loc, scale) result(y) &
            bind(c,name="scifort_pareto_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! shape parameter, finite and > 0
            real(c_double), value, intent(in) :: loc !! location shift
            real(c_double), value, intent(in) :: scale !! scale parameter, finite and > 0
            real(c_double) :: y
        end function scifort_pareto_cdf_f64
        function scifort_pareto_ppf_f64(q, b, loc, scale) result(y) &
            bind(c,name="scifort_pareto_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: b !! shape parameter, finite and > 0
            real(c_double), value, intent(in) :: loc !! location shift
            real(c_double), value, intent(in) :: scale !! scale parameter, finite and > 0
            real(c_double) :: y
        end function scifort_pareto_ppf_f64
        function scifort_powerlaw_pdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_powerlaw_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite positive shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! support width, finite and > 0
            real(c_double) :: y
        end function scifort_powerlaw_pdf_f64
        function scifort_powerlaw_cdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_powerlaw_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite positive shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! support width, finite and > 0
            real(c_double) :: y
        end function scifort_powerlaw_cdf_f64
        function scifort_powerlaw_ppf_f64(q, a, loc, scale) result(y) &
            bind(c,name="scifort_powerlaw_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! finite positive shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! support width, finite and > 0
            real(c_double) :: y
        end function scifort_powerlaw_ppf_f64
        function scifort_triang_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_triang_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! standardized mode in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! support width, finite and > 0
            real(c_double) :: y
        end function scifort_triang_pdf_f64
        function scifort_triang_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_triang_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! standardized mode in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! support width, finite and > 0
            real(c_double) :: y
        end function scifort_triang_cdf_f64
        function scifort_triang_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_triang_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! standardized mode in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! support width, finite and > 0
            real(c_double) :: y
        end function scifort_triang_ppf_f64
        function scifort_genpareto_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_genpareto_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genpareto_pdf_f64
        function scifort_genpareto_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_genpareto_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genpareto_cdf_f64
        function scifort_genpareto_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_genpareto_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genpareto_ppf_f64
        function scifort_lomax_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_lomax_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! shape parameter, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_lomax_pdf_f64
        function scifort_lomax_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_lomax_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! shape parameter, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_lomax_cdf_f64
        function scifort_lomax_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_lomax_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! shape parameter, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_lomax_ppf_f64
        function scifort_chi_pdf_f64(x, df, loc, scale) result(y) &
            bind(c,name="scifort_chi_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: df !! degrees of freedom, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_chi_pdf_f64
        function scifort_chi_cdf_f64(x, df, loc, scale) result(y) &
            bind(c,name="scifort_chi_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: df !! degrees of freedom, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_chi_cdf_f64
        function scifort_chi_ppf_f64(q, df, loc, scale) result(y) &
            bind(c,name="scifort_chi_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: df !! degrees of freedom, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_chi_ppf_f64
        function scifort_invgamma_pdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_invgamma_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! shape parameter, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_invgamma_pdf_f64
        function scifort_invgamma_cdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_invgamma_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! shape parameter, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_invgamma_cdf_f64
        function scifort_invgamma_ppf_f64(q, a, loc, scale) result(y) &
            bind(c,name="scifort_invgamma_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! shape parameter, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_invgamma_ppf_f64
        function scifort_invgauss_pdf_f64(x, mu, loc, scale) result(y) &
            bind(c,name="scifort_invgauss_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: mu !! positive SciPy shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_invgauss_pdf_f64
        function scifort_invgauss_cdf_f64(x, mu, loc, scale) result(y) &
            bind(c,name="scifort_invgauss_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: mu !! positive SciPy shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_invgauss_cdf_f64
        function scifort_invgauss_ppf_f64(q, mu, loc, scale) result(y) &
            bind(c,name="scifort_invgauss_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: mu !! positive SciPy shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_invgauss_ppf_f64
        function scifort_loglaplace_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_loglaplace_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_loglaplace_pdf_f64
        function scifort_loglaplace_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_loglaplace_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_loglaplace_cdf_f64
        function scifort_loglaplace_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_loglaplace_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_loglaplace_ppf_f64
        function scifort_bradford_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_bradford_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive support width
            real(c_double) :: y
        end function scifort_bradford_pdf_f64
        function scifort_bradford_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_bradford_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive support width
            real(c_double) :: y
        end function scifort_bradford_cdf_f64
        function scifort_bradford_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_bradford_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive support width
            real(c_double) :: y
        end function scifort_bradford_ppf_f64
        function scifort_truncexpon_pdf_f64(x, b, loc, scale) result(y) &
            bind(c,name="scifort_truncexpon_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! positive finite standardized upper endpoint
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_truncexpon_pdf_f64
        function scifort_truncexpon_cdf_f64(x, b, loc, scale) result(y) &
            bind(c,name="scifort_truncexpon_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! positive finite standardized upper endpoint
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_truncexpon_cdf_f64
        function scifort_truncexpon_ppf_f64(q, b, loc, scale) result(y) &
            bind(c,name="scifort_truncexpon_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: b !! positive finite standardized upper endpoint
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_truncexpon_ppf_f64
        function scifort_fisk_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_fisk_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_fisk_pdf_f64
        function scifort_fisk_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_fisk_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_fisk_cdf_f64
        function scifort_fisk_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_fisk_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_fisk_ppf_f64
        function scifort_dweibull_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_dweibull_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_dweibull_pdf_f64
        function scifort_dweibull_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_dweibull_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_dweibull_cdf_f64
        function scifort_dweibull_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_dweibull_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_dweibull_ppf_f64
        function scifort_alpha_pdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_alpha_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_alpha_pdf_f64
        function scifort_alpha_cdf_f64(x, a, loc, scale) result(y) &
            bind(c,name="scifort_alpha_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_alpha_cdf_f64
        function scifort_alpha_ppf_f64(q, a, loc, scale) result(y) &
            bind(c,name="scifort_alpha_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_alpha_ppf_f64
        function scifort_fatiguelife_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_fatiguelife_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_fatiguelife_pdf_f64
        function scifort_fatiguelife_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_fatiguelife_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_fatiguelife_cdf_f64
        function scifort_fatiguelife_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_fatiguelife_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_fatiguelife_ppf_f64
        function scifort_genlogistic_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_genlogistic_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genlogistic_pdf_f64
        function scifort_genlogistic_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_genlogistic_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genlogistic_cdf_f64
        function scifort_genlogistic_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_genlogistic_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genlogistic_ppf_f64
        function scifort_gennorm_pdf_f64(x, beta, loc, scale) result(y) &
            bind(c,name="scifort_gennorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: beta !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gennorm_pdf_f64
        function scifort_gennorm_cdf_f64(x, beta, loc, scale) result(y) &
            bind(c,name="scifort_gennorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: beta !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gennorm_cdf_f64
        function scifort_gennorm_ppf_f64(q, beta, loc, scale) result(y) &
            bind(c,name="scifort_gennorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: beta !! positive finite shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gennorm_ppf_f64
        function scifort_nakagami_pdf_f64(x, nu, loc, scale) result(y) &
            bind(c,name="scifort_nakagami_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: nu !! positive Nakagami shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_nakagami_pdf_f64
        function scifort_nakagami_cdf_f64(x, nu, loc, scale) result(y) &
            bind(c,name="scifort_nakagami_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: nu !! positive Nakagami shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_nakagami_cdf_f64
        function scifort_nakagami_ppf_f64(q, nu, loc, scale) result(y) &
            bind(c,name="scifort_nakagami_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: nu !! positive Nakagami shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_nakagami_ppf_f64
        function scifort_powernorm_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_powernorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive power-normal shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_powernorm_pdf_f64
        function scifort_powernorm_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_powernorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive power-normal shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_powernorm_cdf_f64
        function scifort_powernorm_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_powernorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive power-normal shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_powernorm_ppf_f64
        function scifort_loggamma_pdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_loggamma_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive log-gamma shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_loggamma_pdf_f64
        function scifort_loggamma_cdf_f64(x, c, loc, scale) result(y) &
            bind(c,name="scifort_loggamma_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive log-gamma shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_loggamma_cdf_f64
        function scifort_loggamma_ppf_f64(q, c, loc, scale) result(y) &
            bind(c,name="scifort_loggamma_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive log-gamma shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_loggamma_ppf_f64
    end interface
    real(dp), target :: x(8), actual(8), locations(8), scales(8), shapes(8)
    real(dp) :: expected(8), scalar, nan, posinf, neginf
    integer(c_int) :: status
    integer :: i, cases = 0
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    posinf = ieee_value(0.0_dp, ieee_positive_inf)
    neginf = ieee_value(0.0_dp, ieee_negative_inf)

    ! pareto_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = pareto_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pareto_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('pareto_pdf scalar', expected(i), scalar)
    end do
    call scifort_pareto_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pareto_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pareto_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pareto_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pareto_pdf elementwise')
    ! pareto_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = pareto_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pareto_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('pareto_logpdf scalar', expected(i), scalar)
    end do
    call scifort_pareto_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pareto_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pareto_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pareto_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pareto_logpdf elementwise')
    ! pareto_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = pareto_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pareto_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('pareto_cdf scalar', expected(i), scalar)
    end do
    call scifort_pareto_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pareto_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pareto_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pareto_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pareto_cdf elementwise')
    ! pareto_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = pareto_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pareto_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('pareto_sf scalar', expected(i), scalar)
    end do
    call scifort_pareto_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pareto_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pareto_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pareto_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pareto_sf elementwise')
    ! pareto_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = pareto_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pareto_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('pareto_logcdf scalar', expected(i), scalar)
    end do
    call scifort_pareto_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pareto_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pareto_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pareto_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pareto_logcdf elementwise')
    ! pareto_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = pareto_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pareto_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('pareto_logsf scalar', expected(i), scalar)
    end do
    call scifort_pareto_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pareto_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pareto_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pareto_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pareto_logsf elementwise')
    ! pareto_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = pareto_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pareto_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('pareto_ppf scalar', expected(i), scalar)
    end do
    call scifort_pareto_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pareto_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pareto_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pareto_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pareto_ppf elementwise')
    ! pareto_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = pareto_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_pareto_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('pareto_isf scalar', expected(i), scalar)
    end do
    call scifort_pareto_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('pareto_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = pareto_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_pareto_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('pareto_isf elementwise')
    ! powerlaw_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powerlaw_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powerlaw_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powerlaw_pdf scalar', expected(i), scalar)
    end do
    call scifort_powerlaw_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powerlaw_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powerlaw_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powerlaw_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powerlaw_pdf elementwise')
    ! powerlaw_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powerlaw_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powerlaw_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powerlaw_logpdf scalar', expected(i), scalar)
    end do
    call scifort_powerlaw_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powerlaw_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powerlaw_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powerlaw_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powerlaw_logpdf elementwise')
    ! powerlaw_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powerlaw_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powerlaw_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powerlaw_cdf scalar', expected(i), scalar)
    end do
    call scifort_powerlaw_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powerlaw_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powerlaw_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powerlaw_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powerlaw_cdf elementwise')
    ! powerlaw_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powerlaw_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powerlaw_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powerlaw_sf scalar', expected(i), scalar)
    end do
    call scifort_powerlaw_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powerlaw_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powerlaw_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powerlaw_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powerlaw_sf elementwise')
    ! powerlaw_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powerlaw_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powerlaw_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powerlaw_logcdf scalar', expected(i), scalar)
    end do
    call scifort_powerlaw_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powerlaw_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powerlaw_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powerlaw_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powerlaw_logcdf elementwise')
    ! powerlaw_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powerlaw_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powerlaw_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powerlaw_logsf scalar', expected(i), scalar)
    end do
    call scifort_powerlaw_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powerlaw_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powerlaw_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powerlaw_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powerlaw_logsf elementwise')
    ! powerlaw_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powerlaw_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powerlaw_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powerlaw_ppf scalar', expected(i), scalar)
    end do
    call scifort_powerlaw_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powerlaw_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powerlaw_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powerlaw_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powerlaw_ppf elementwise')
    ! powerlaw_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powerlaw_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powerlaw_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powerlaw_isf scalar', expected(i), scalar)
    end do
    call scifort_powerlaw_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powerlaw_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powerlaw_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powerlaw_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powerlaw_isf elementwise')
    ! triang_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = triang_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_triang_pdf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('triang_pdf scalar', expected(i), scalar)
    end do
    call scifort_triang_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('triang_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = triang_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_triang_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('triang_pdf elementwise')
    ! triang_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = triang_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_triang_logpdf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('triang_logpdf scalar', expected(i), scalar)
    end do
    call scifort_triang_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('triang_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = triang_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_triang_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('triang_logpdf elementwise')
    ! triang_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = triang_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_triang_cdf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('triang_cdf scalar', expected(i), scalar)
    end do
    call scifort_triang_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('triang_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = triang_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_triang_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('triang_cdf elementwise')
    ! triang_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = triang_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_triang_sf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('triang_sf scalar', expected(i), scalar)
    end do
    call scifort_triang_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('triang_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = triang_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_triang_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('triang_sf elementwise')
    ! triang_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = triang_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_triang_logcdf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('triang_logcdf scalar', expected(i), scalar)
    end do
    call scifort_triang_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('triang_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = triang_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_triang_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('triang_logcdf elementwise')
    ! triang_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = triang_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_triang_logsf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('triang_logsf scalar', expected(i), scalar)
    end do
    call scifort_triang_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('triang_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = triang_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_triang_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('triang_logsf elementwise')
    ! triang_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = triang_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_triang_ppf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('triang_ppf scalar', expected(i), scalar)
    end do
    call scifort_triang_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('triang_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = triang_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_triang_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('triang_ppf elementwise')
    ! triang_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.4_dp
    do i=1,8
        expected(i) = triang_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_triang_isf_f64(x(i), 0.4_dp, 0.25_dp, 1.5_dp)
        call compare_one('triang_isf scalar', expected(i), scalar)
    end do
    call scifort_triang_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.4_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('triang_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = triang_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_triang_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('triang_isf elementwise')
    ! genpareto_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = genpareto_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genpareto_pdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genpareto_pdf scalar', expected(i), scalar)
    end do
    call scifort_genpareto_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genpareto_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genpareto_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genpareto_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genpareto_pdf elementwise')
    ! genpareto_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = genpareto_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genpareto_logpdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genpareto_logpdf scalar', expected(i), scalar)
    end do
    call scifort_genpareto_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genpareto_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genpareto_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genpareto_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genpareto_logpdf elementwise')
    ! genpareto_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = genpareto_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genpareto_cdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genpareto_cdf scalar', expected(i), scalar)
    end do
    call scifort_genpareto_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genpareto_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genpareto_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genpareto_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genpareto_cdf elementwise')
    ! genpareto_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = genpareto_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genpareto_sf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genpareto_sf scalar', expected(i), scalar)
    end do
    call scifort_genpareto_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genpareto_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genpareto_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genpareto_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genpareto_sf elementwise')
    ! genpareto_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = genpareto_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genpareto_logcdf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genpareto_logcdf scalar', expected(i), scalar)
    end do
    call scifort_genpareto_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genpareto_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genpareto_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genpareto_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genpareto_logcdf elementwise')
    ! genpareto_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = genpareto_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genpareto_logsf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genpareto_logsf scalar', expected(i), scalar)
    end do
    call scifort_genpareto_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genpareto_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genpareto_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genpareto_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genpareto_logsf elementwise')
    ! genpareto_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = genpareto_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genpareto_ppf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genpareto_ppf scalar', expected(i), scalar)
    end do
    call scifort_genpareto_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genpareto_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genpareto_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genpareto_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genpareto_ppf elementwise')
    ! genpareto_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 0.3_dp
    do i=1,8
        expected(i) = genpareto_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genpareto_isf_f64(x(i), 0.3_dp, 0.25_dp, 1.5_dp)
        call compare_one('genpareto_isf scalar', expected(i), scalar)
    end do
    call scifort_genpareto_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genpareto_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genpareto_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genpareto_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genpareto_isf elementwise')
    ! lomax_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = lomax_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_lomax_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('lomax_pdf scalar', expected(i), scalar)
    end do
    call scifort_lomax_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('lomax_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = lomax_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_lomax_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('lomax_pdf elementwise')
    ! lomax_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = lomax_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_lomax_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('lomax_logpdf scalar', expected(i), scalar)
    end do
    call scifort_lomax_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('lomax_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = lomax_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_lomax_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('lomax_logpdf elementwise')
    ! lomax_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = lomax_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_lomax_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('lomax_cdf scalar', expected(i), scalar)
    end do
    call scifort_lomax_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('lomax_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = lomax_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_lomax_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('lomax_cdf elementwise')
    ! lomax_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = lomax_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_lomax_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('lomax_sf scalar', expected(i), scalar)
    end do
    call scifort_lomax_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('lomax_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = lomax_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_lomax_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('lomax_sf elementwise')
    ! lomax_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = lomax_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_lomax_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('lomax_logcdf scalar', expected(i), scalar)
    end do
    call scifort_lomax_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('lomax_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = lomax_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_lomax_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('lomax_logcdf elementwise')
    ! lomax_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = lomax_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_lomax_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('lomax_logsf scalar', expected(i), scalar)
    end do
    call scifort_lomax_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('lomax_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = lomax_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_lomax_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('lomax_logsf elementwise')
    ! lomax_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = lomax_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_lomax_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('lomax_ppf scalar', expected(i), scalar)
    end do
    call scifort_lomax_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('lomax_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = lomax_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_lomax_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('lomax_ppf elementwise')
    ! lomax_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = lomax_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_lomax_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('lomax_isf scalar', expected(i), scalar)
    end do
    call scifort_lomax_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('lomax_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = lomax_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_lomax_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('lomax_isf elementwise')
    ! chi_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = chi_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_chi_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('chi_pdf scalar', expected(i), scalar)
    end do
    call scifort_chi_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('chi_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = chi_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_chi_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('chi_pdf elementwise')
    ! chi_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = chi_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_chi_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('chi_logpdf scalar', expected(i), scalar)
    end do
    call scifort_chi_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('chi_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = chi_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_chi_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('chi_logpdf elementwise')
    ! chi_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = chi_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_chi_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('chi_cdf scalar', expected(i), scalar)
    end do
    call scifort_chi_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('chi_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = chi_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_chi_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('chi_cdf elementwise')
    ! chi_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = chi_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_chi_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('chi_sf scalar', expected(i), scalar)
    end do
    call scifort_chi_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('chi_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = chi_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_chi_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('chi_sf elementwise')
    ! chi_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = chi_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_chi_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('chi_logcdf scalar', expected(i), scalar)
    end do
    call scifort_chi_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('chi_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = chi_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_chi_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('chi_logcdf elementwise')
    ! chi_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = chi_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_chi_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('chi_logsf scalar', expected(i), scalar)
    end do
    call scifort_chi_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('chi_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = chi_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_chi_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('chi_logsf elementwise')
    ! chi_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = chi_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_chi_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('chi_ppf scalar', expected(i), scalar)
    end do
    call scifort_chi_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('chi_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = chi_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_chi_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('chi_ppf elementwise')
    ! chi_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = chi_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_chi_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('chi_isf scalar', expected(i), scalar)
    end do
    call scifort_chi_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('chi_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = chi_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_chi_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('chi_isf elementwise')
    ! invgamma_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgamma_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgamma_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgamma_pdf scalar', expected(i), scalar)
    end do
    call scifort_invgamma_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgamma_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgamma_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgamma_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgamma_pdf elementwise')
    ! invgamma_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgamma_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgamma_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgamma_logpdf scalar', expected(i), scalar)
    end do
    call scifort_invgamma_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgamma_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgamma_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgamma_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgamma_logpdf elementwise')
    ! invgamma_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgamma_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgamma_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgamma_cdf scalar', expected(i), scalar)
    end do
    call scifort_invgamma_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgamma_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgamma_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgamma_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgamma_cdf elementwise')
    ! invgamma_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgamma_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgamma_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgamma_sf scalar', expected(i), scalar)
    end do
    call scifort_invgamma_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgamma_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgamma_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgamma_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgamma_sf elementwise')
    ! invgamma_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgamma_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgamma_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgamma_logcdf scalar', expected(i), scalar)
    end do
    call scifort_invgamma_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgamma_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgamma_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgamma_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgamma_logcdf elementwise')
    ! invgamma_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgamma_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgamma_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgamma_logsf scalar', expected(i), scalar)
    end do
    call scifort_invgamma_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgamma_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgamma_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgamma_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgamma_logsf elementwise')
    ! invgamma_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgamma_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgamma_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgamma_ppf scalar', expected(i), scalar)
    end do
    call scifort_invgamma_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgamma_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgamma_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgamma_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgamma_ppf elementwise')
    ! invgamma_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgamma_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgamma_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgamma_isf scalar', expected(i), scalar)
    end do
    call scifort_invgamma_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgamma_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgamma_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgamma_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgamma_isf elementwise')
    ! invgauss_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgauss_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgauss_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgauss_pdf scalar', expected(i), scalar)
    end do
    call scifort_invgauss_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgauss_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgauss_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgauss_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgauss_pdf elementwise')
    ! invgauss_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgauss_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgauss_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgauss_logpdf scalar', expected(i), scalar)
    end do
    call scifort_invgauss_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgauss_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgauss_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgauss_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgauss_logpdf elementwise')
    ! invgauss_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgauss_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgauss_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgauss_cdf scalar', expected(i), scalar)
    end do
    call scifort_invgauss_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgauss_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgauss_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgauss_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgauss_cdf elementwise')
    ! invgauss_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgauss_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgauss_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgauss_sf scalar', expected(i), scalar)
    end do
    call scifort_invgauss_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgauss_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgauss_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgauss_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgauss_sf elementwise')
    ! invgauss_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgauss_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgauss_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgauss_logcdf scalar', expected(i), scalar)
    end do
    call scifort_invgauss_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgauss_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgauss_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgauss_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgauss_logcdf elementwise')
    ! invgauss_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgauss_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgauss_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgauss_logsf scalar', expected(i), scalar)
    end do
    call scifort_invgauss_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgauss_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgauss_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgauss_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgauss_logsf elementwise')
    ! invgauss_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgauss_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgauss_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgauss_ppf scalar', expected(i), scalar)
    end do
    call scifort_invgauss_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgauss_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgauss_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgauss_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgauss_ppf elementwise')
    ! invgauss_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = invgauss_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_invgauss_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('invgauss_isf scalar', expected(i), scalar)
    end do
    call scifort_invgauss_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('invgauss_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = invgauss_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_invgauss_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('invgauss_isf elementwise')
    ! loglaplace_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loglaplace_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loglaplace_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loglaplace_pdf scalar', expected(i), scalar)
    end do
    call scifort_loglaplace_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loglaplace_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loglaplace_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loglaplace_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loglaplace_pdf elementwise')
    ! loglaplace_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loglaplace_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loglaplace_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loglaplace_logpdf scalar', expected(i), scalar)
    end do
    call scifort_loglaplace_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loglaplace_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loglaplace_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loglaplace_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loglaplace_logpdf elementwise')
    ! loglaplace_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loglaplace_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loglaplace_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loglaplace_cdf scalar', expected(i), scalar)
    end do
    call scifort_loglaplace_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loglaplace_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loglaplace_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loglaplace_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loglaplace_cdf elementwise')
    ! loglaplace_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loglaplace_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loglaplace_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loglaplace_sf scalar', expected(i), scalar)
    end do
    call scifort_loglaplace_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loglaplace_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loglaplace_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loglaplace_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loglaplace_sf elementwise')
    ! loglaplace_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loglaplace_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loglaplace_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loglaplace_logcdf scalar', expected(i), scalar)
    end do
    call scifort_loglaplace_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loglaplace_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loglaplace_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loglaplace_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loglaplace_logcdf elementwise')
    ! loglaplace_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loglaplace_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loglaplace_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loglaplace_logsf scalar', expected(i), scalar)
    end do
    call scifort_loglaplace_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loglaplace_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loglaplace_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loglaplace_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loglaplace_logsf elementwise')
    ! loglaplace_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loglaplace_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loglaplace_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loglaplace_ppf scalar', expected(i), scalar)
    end do
    call scifort_loglaplace_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loglaplace_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loglaplace_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loglaplace_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loglaplace_ppf elementwise')
    ! loglaplace_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loglaplace_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loglaplace_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loglaplace_isf scalar', expected(i), scalar)
    end do
    call scifort_loglaplace_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loglaplace_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loglaplace_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loglaplace_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loglaplace_isf elementwise')
    ! bradford_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = bradford_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_bradford_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('bradford_pdf scalar', expected(i), scalar)
    end do
    call scifort_bradford_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('bradford_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = bradford_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_bradford_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('bradford_pdf elementwise')
    ! bradford_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = bradford_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_bradford_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('bradford_logpdf scalar', expected(i), scalar)
    end do
    call scifort_bradford_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('bradford_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = bradford_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_bradford_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('bradford_logpdf elementwise')
    ! bradford_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = bradford_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_bradford_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('bradford_cdf scalar', expected(i), scalar)
    end do
    call scifort_bradford_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('bradford_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = bradford_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_bradford_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('bradford_cdf elementwise')
    ! bradford_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = bradford_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_bradford_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('bradford_sf scalar', expected(i), scalar)
    end do
    call scifort_bradford_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('bradford_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = bradford_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_bradford_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('bradford_sf elementwise')
    ! bradford_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = bradford_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_bradford_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('bradford_logcdf scalar', expected(i), scalar)
    end do
    call scifort_bradford_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('bradford_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = bradford_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_bradford_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('bradford_logcdf elementwise')
    ! bradford_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = bradford_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_bradford_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('bradford_logsf scalar', expected(i), scalar)
    end do
    call scifort_bradford_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('bradford_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = bradford_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_bradford_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('bradford_logsf elementwise')
    ! bradford_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = bradford_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_bradford_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('bradford_ppf scalar', expected(i), scalar)
    end do
    call scifort_bradford_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('bradford_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = bradford_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_bradford_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('bradford_ppf elementwise')
    ! bradford_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = bradford_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_bradford_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('bradford_isf scalar', expected(i), scalar)
    end do
    call scifort_bradford_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('bradford_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = bradford_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_bradford_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('bradford_isf elementwise')
    ! truncexpon_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = truncexpon_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_truncexpon_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncexpon_pdf scalar', expected(i), scalar)
    end do
    call scifort_truncexpon_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('truncexpon_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = truncexpon_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_truncexpon_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('truncexpon_pdf elementwise')
    ! truncexpon_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = truncexpon_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_truncexpon_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncexpon_logpdf scalar', expected(i), scalar)
    end do
    call scifort_truncexpon_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('truncexpon_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = truncexpon_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_truncexpon_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('truncexpon_logpdf elementwise')
    ! truncexpon_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = truncexpon_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_truncexpon_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncexpon_cdf scalar', expected(i), scalar)
    end do
    call scifort_truncexpon_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('truncexpon_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = truncexpon_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_truncexpon_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('truncexpon_cdf elementwise')
    ! truncexpon_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = truncexpon_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_truncexpon_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncexpon_sf scalar', expected(i), scalar)
    end do
    call scifort_truncexpon_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('truncexpon_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = truncexpon_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_truncexpon_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('truncexpon_sf elementwise')
    ! truncexpon_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = truncexpon_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_truncexpon_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncexpon_logcdf scalar', expected(i), scalar)
    end do
    call scifort_truncexpon_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('truncexpon_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = truncexpon_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_truncexpon_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('truncexpon_logcdf elementwise')
    ! truncexpon_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = truncexpon_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_truncexpon_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncexpon_logsf scalar', expected(i), scalar)
    end do
    call scifort_truncexpon_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('truncexpon_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = truncexpon_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_truncexpon_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('truncexpon_logsf elementwise')
    ! truncexpon_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = truncexpon_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_truncexpon_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncexpon_ppf scalar', expected(i), scalar)
    end do
    call scifort_truncexpon_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('truncexpon_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = truncexpon_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_truncexpon_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('truncexpon_ppf elementwise')
    ! truncexpon_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = truncexpon_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_truncexpon_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncexpon_isf scalar', expected(i), scalar)
    end do
    call scifort_truncexpon_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('truncexpon_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = truncexpon_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_truncexpon_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('truncexpon_isf elementwise')
    ! fisk_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fisk_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fisk_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fisk_pdf scalar', expected(i), scalar)
    end do
    call scifort_fisk_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fisk_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fisk_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fisk_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fisk_pdf elementwise')
    ! fisk_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fisk_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fisk_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fisk_logpdf scalar', expected(i), scalar)
    end do
    call scifort_fisk_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fisk_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fisk_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fisk_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fisk_logpdf elementwise')
    ! fisk_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fisk_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fisk_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fisk_cdf scalar', expected(i), scalar)
    end do
    call scifort_fisk_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fisk_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fisk_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fisk_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fisk_cdf elementwise')
    ! fisk_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fisk_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fisk_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fisk_sf scalar', expected(i), scalar)
    end do
    call scifort_fisk_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fisk_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fisk_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fisk_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fisk_sf elementwise')
    ! fisk_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fisk_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fisk_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fisk_logcdf scalar', expected(i), scalar)
    end do
    call scifort_fisk_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fisk_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fisk_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fisk_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fisk_logcdf elementwise')
    ! fisk_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fisk_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fisk_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fisk_logsf scalar', expected(i), scalar)
    end do
    call scifort_fisk_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fisk_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fisk_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fisk_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fisk_logsf elementwise')
    ! fisk_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fisk_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fisk_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fisk_ppf scalar', expected(i), scalar)
    end do
    call scifort_fisk_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fisk_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fisk_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fisk_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fisk_ppf elementwise')
    ! fisk_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fisk_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fisk_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fisk_isf scalar', expected(i), scalar)
    end do
    call scifort_fisk_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fisk_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fisk_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fisk_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fisk_isf elementwise')
    ! dweibull_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dweibull_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dweibull_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dweibull_pdf scalar', expected(i), scalar)
    end do
    call scifort_dweibull_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dweibull_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dweibull_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dweibull_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dweibull_pdf elementwise')
    ! dweibull_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dweibull_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dweibull_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dweibull_logpdf scalar', expected(i), scalar)
    end do
    call scifort_dweibull_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dweibull_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dweibull_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dweibull_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dweibull_logpdf elementwise')
    ! dweibull_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dweibull_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dweibull_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dweibull_cdf scalar', expected(i), scalar)
    end do
    call scifort_dweibull_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dweibull_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dweibull_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dweibull_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dweibull_cdf elementwise')
    ! dweibull_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dweibull_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dweibull_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dweibull_sf scalar', expected(i), scalar)
    end do
    call scifort_dweibull_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dweibull_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dweibull_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dweibull_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dweibull_sf elementwise')
    ! dweibull_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dweibull_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dweibull_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dweibull_logcdf scalar', expected(i), scalar)
    end do
    call scifort_dweibull_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dweibull_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dweibull_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dweibull_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dweibull_logcdf elementwise')
    ! dweibull_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dweibull_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dweibull_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dweibull_logsf scalar', expected(i), scalar)
    end do
    call scifort_dweibull_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dweibull_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dweibull_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dweibull_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dweibull_logsf elementwise')
    ! dweibull_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dweibull_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dweibull_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dweibull_ppf scalar', expected(i), scalar)
    end do
    call scifort_dweibull_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dweibull_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dweibull_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dweibull_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dweibull_ppf elementwise')
    ! dweibull_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = dweibull_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_dweibull_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('dweibull_isf scalar', expected(i), scalar)
    end do
    call scifort_dweibull_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('dweibull_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = dweibull_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_dweibull_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('dweibull_isf elementwise')
    ! alpha_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = alpha_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_alpha_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('alpha_pdf scalar', expected(i), scalar)
    end do
    call scifort_alpha_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('alpha_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = alpha_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_alpha_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('alpha_pdf elementwise')
    ! alpha_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = alpha_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_alpha_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('alpha_logpdf scalar', expected(i), scalar)
    end do
    call scifort_alpha_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('alpha_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = alpha_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_alpha_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('alpha_logpdf elementwise')
    ! alpha_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = alpha_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_alpha_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('alpha_cdf scalar', expected(i), scalar)
    end do
    call scifort_alpha_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('alpha_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = alpha_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_alpha_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('alpha_cdf elementwise')
    ! alpha_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = alpha_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_alpha_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('alpha_sf scalar', expected(i), scalar)
    end do
    call scifort_alpha_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('alpha_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = alpha_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_alpha_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('alpha_sf elementwise')
    ! alpha_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = alpha_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_alpha_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('alpha_logcdf scalar', expected(i), scalar)
    end do
    call scifort_alpha_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('alpha_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = alpha_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_alpha_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('alpha_logcdf elementwise')
    ! alpha_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = alpha_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_alpha_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('alpha_logsf scalar', expected(i), scalar)
    end do
    call scifort_alpha_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('alpha_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = alpha_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_alpha_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('alpha_logsf elementwise')
    ! alpha_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = alpha_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_alpha_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('alpha_ppf scalar', expected(i), scalar)
    end do
    call scifort_alpha_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('alpha_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = alpha_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_alpha_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('alpha_ppf elementwise')
    ! alpha_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = alpha_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_alpha_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('alpha_isf scalar', expected(i), scalar)
    end do
    call scifort_alpha_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('alpha_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = alpha_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_alpha_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('alpha_isf elementwise')
    ! fatiguelife_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fatiguelife_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fatiguelife_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fatiguelife_pdf scalar', expected(i), scalar)
    end do
    call scifort_fatiguelife_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fatiguelife_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fatiguelife_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fatiguelife_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fatiguelife_pdf elementwise')
    ! fatiguelife_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fatiguelife_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fatiguelife_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fatiguelife_logpdf scalar', expected(i), scalar)
    end do
    call scifort_fatiguelife_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fatiguelife_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fatiguelife_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fatiguelife_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fatiguelife_logpdf elementwise')
    ! fatiguelife_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fatiguelife_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fatiguelife_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fatiguelife_cdf scalar', expected(i), scalar)
    end do
    call scifort_fatiguelife_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fatiguelife_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fatiguelife_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fatiguelife_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fatiguelife_cdf elementwise')
    ! fatiguelife_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fatiguelife_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fatiguelife_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fatiguelife_sf scalar', expected(i), scalar)
    end do
    call scifort_fatiguelife_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fatiguelife_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fatiguelife_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fatiguelife_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fatiguelife_sf elementwise')
    ! fatiguelife_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fatiguelife_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fatiguelife_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fatiguelife_logcdf scalar', expected(i), scalar)
    end do
    call scifort_fatiguelife_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fatiguelife_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fatiguelife_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fatiguelife_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fatiguelife_logcdf elementwise')
    ! fatiguelife_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fatiguelife_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fatiguelife_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fatiguelife_logsf scalar', expected(i), scalar)
    end do
    call scifort_fatiguelife_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fatiguelife_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fatiguelife_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fatiguelife_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fatiguelife_logsf elementwise')
    ! fatiguelife_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fatiguelife_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fatiguelife_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fatiguelife_ppf scalar', expected(i), scalar)
    end do
    call scifort_fatiguelife_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fatiguelife_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fatiguelife_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fatiguelife_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fatiguelife_ppf elementwise')
    ! fatiguelife_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = fatiguelife_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_fatiguelife_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('fatiguelife_isf scalar', expected(i), scalar)
    end do
    call scifort_fatiguelife_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('fatiguelife_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = fatiguelife_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_fatiguelife_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('fatiguelife_isf elementwise')
    ! genlogistic_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = genlogistic_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genlogistic_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genlogistic_pdf scalar', expected(i), scalar)
    end do
    call scifort_genlogistic_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genlogistic_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genlogistic_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genlogistic_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genlogistic_pdf elementwise')
    ! genlogistic_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = genlogistic_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genlogistic_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genlogistic_logpdf scalar', expected(i), scalar)
    end do
    call scifort_genlogistic_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genlogistic_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genlogistic_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genlogistic_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genlogistic_logpdf elementwise')
    ! genlogistic_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = genlogistic_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genlogistic_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genlogistic_cdf scalar', expected(i), scalar)
    end do
    call scifort_genlogistic_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genlogistic_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genlogistic_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genlogistic_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genlogistic_cdf elementwise')
    ! genlogistic_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = genlogistic_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genlogistic_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genlogistic_sf scalar', expected(i), scalar)
    end do
    call scifort_genlogistic_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genlogistic_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genlogistic_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genlogistic_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genlogistic_sf elementwise')
    ! genlogistic_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = genlogistic_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genlogistic_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genlogistic_logcdf scalar', expected(i), scalar)
    end do
    call scifort_genlogistic_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genlogistic_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genlogistic_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genlogistic_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genlogistic_logcdf elementwise')
    ! genlogistic_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = genlogistic_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genlogistic_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genlogistic_logsf scalar', expected(i), scalar)
    end do
    call scifort_genlogistic_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genlogistic_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genlogistic_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genlogistic_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genlogistic_logsf elementwise')
    ! genlogistic_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = genlogistic_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genlogistic_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genlogistic_ppf scalar', expected(i), scalar)
    end do
    call scifort_genlogistic_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genlogistic_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genlogistic_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genlogistic_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genlogistic_ppf elementwise')
    ! genlogistic_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = genlogistic_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_genlogistic_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genlogistic_isf scalar', expected(i), scalar)
    end do
    call scifort_genlogistic_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('genlogistic_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = genlogistic_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_genlogistic_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('genlogistic_isf elementwise')
    ! gennorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gennorm_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gennorm_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gennorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_gennorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gennorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gennorm_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gennorm_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gennorm_pdf elementwise')
    ! gennorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gennorm_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gennorm_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gennorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_gennorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gennorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gennorm_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gennorm_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gennorm_logpdf elementwise')
    ! gennorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gennorm_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gennorm_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gennorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_gennorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gennorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gennorm_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gennorm_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gennorm_cdf elementwise')
    ! gennorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gennorm_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gennorm_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gennorm_sf scalar', expected(i), scalar)
    end do
    call scifort_gennorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gennorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gennorm_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gennorm_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gennorm_sf elementwise')
    ! gennorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gennorm_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gennorm_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gennorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_gennorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gennorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gennorm_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gennorm_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gennorm_logcdf elementwise')
    ! gennorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gennorm_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gennorm_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gennorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_gennorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gennorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gennorm_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gennorm_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gennorm_logsf elementwise')
    ! gennorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gennorm_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gennorm_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gennorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_gennorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gennorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gennorm_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gennorm_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gennorm_ppf elementwise')
    ! gennorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = gennorm_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_gennorm_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('gennorm_isf scalar', expected(i), scalar)
    end do
    call scifort_gennorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gennorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = gennorm_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_gennorm_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('gennorm_isf elementwise')
    ! nakagami_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = nakagami_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_nakagami_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('nakagami_pdf scalar', expected(i), scalar)
    end do
    call scifort_nakagami_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('nakagami_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = nakagami_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_nakagami_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('nakagami_pdf elementwise')
    ! nakagami_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = nakagami_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_nakagami_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('nakagami_logpdf scalar', expected(i), scalar)
    end do
    call scifort_nakagami_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('nakagami_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = nakagami_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_nakagami_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('nakagami_logpdf elementwise')
    ! nakagami_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = nakagami_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_nakagami_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('nakagami_cdf scalar', expected(i), scalar)
    end do
    call scifort_nakagami_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('nakagami_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = nakagami_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_nakagami_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('nakagami_cdf elementwise')
    ! nakagami_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = nakagami_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_nakagami_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('nakagami_sf scalar', expected(i), scalar)
    end do
    call scifort_nakagami_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('nakagami_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = nakagami_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_nakagami_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('nakagami_sf elementwise')
    ! nakagami_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = nakagami_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_nakagami_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('nakagami_logcdf scalar', expected(i), scalar)
    end do
    call scifort_nakagami_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('nakagami_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = nakagami_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_nakagami_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('nakagami_logcdf elementwise')
    ! nakagami_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = nakagami_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_nakagami_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('nakagami_logsf scalar', expected(i), scalar)
    end do
    call scifort_nakagami_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('nakagami_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = nakagami_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_nakagami_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('nakagami_logsf elementwise')
    ! nakagami_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = nakagami_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_nakagami_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('nakagami_ppf scalar', expected(i), scalar)
    end do
    call scifort_nakagami_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('nakagami_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = nakagami_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_nakagami_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('nakagami_ppf elementwise')
    ! nakagami_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = nakagami_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_nakagami_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('nakagami_isf scalar', expected(i), scalar)
    end do
    call scifort_nakagami_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('nakagami_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = nakagami_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_nakagami_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('nakagami_isf elementwise')
    ! powernorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powernorm_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powernorm_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powernorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_powernorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powernorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powernorm_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powernorm_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powernorm_pdf elementwise')
    ! powernorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powernorm_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powernorm_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powernorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_powernorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powernorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powernorm_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powernorm_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powernorm_logpdf elementwise')
    ! powernorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powernorm_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powernorm_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powernorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_powernorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powernorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powernorm_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powernorm_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powernorm_cdf elementwise')
    ! powernorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powernorm_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powernorm_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powernorm_sf scalar', expected(i), scalar)
    end do
    call scifort_powernorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powernorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powernorm_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powernorm_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powernorm_sf elementwise')
    ! powernorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powernorm_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powernorm_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powernorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_powernorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powernorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powernorm_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powernorm_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powernorm_logcdf elementwise')
    ! powernorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powernorm_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powernorm_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powernorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_powernorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powernorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powernorm_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powernorm_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powernorm_logsf elementwise')
    ! powernorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powernorm_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powernorm_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powernorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_powernorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powernorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powernorm_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powernorm_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powernorm_ppf elementwise')
    ! powernorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = powernorm_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_powernorm_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('powernorm_isf scalar', expected(i), scalar)
    end do
    call scifort_powernorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('powernorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = powernorm_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_powernorm_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('powernorm_isf elementwise')
    ! loggamma_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loggamma_pdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loggamma_pdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loggamma_pdf scalar', expected(i), scalar)
    end do
    call scifort_loggamma_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loggamma_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loggamma_pdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loggamma_pdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loggamma_pdf elementwise')
    ! loggamma_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loggamma_logpdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loggamma_logpdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loggamma_logpdf scalar', expected(i), scalar)
    end do
    call scifort_loggamma_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loggamma_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loggamma_logpdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loggamma_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loggamma_logpdf elementwise')
    ! loggamma_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loggamma_cdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loggamma_cdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loggamma_cdf scalar', expected(i), scalar)
    end do
    call scifort_loggamma_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loggamma_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loggamma_cdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loggamma_cdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loggamma_cdf elementwise')
    ! loggamma_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loggamma_sf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loggamma_sf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loggamma_sf scalar', expected(i), scalar)
    end do
    call scifort_loggamma_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loggamma_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loggamma_sf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loggamma_sf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loggamma_sf elementwise')
    ! loggamma_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loggamma_logcdf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loggamma_logcdf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loggamma_logcdf scalar', expected(i), scalar)
    end do
    call scifort_loggamma_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loggamma_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loggamma_logcdf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loggamma_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loggamma_logcdf elementwise')
    ! loggamma_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loggamma_logsf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loggamma_logsf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loggamma_logsf scalar', expected(i), scalar)
    end do
    call scifort_loggamma_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loggamma_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loggamma_logsf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loggamma_logsf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loggamma_logsf elementwise')
    ! loggamma_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loggamma_ppf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loggamma_ppf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loggamma_ppf scalar', expected(i), scalar)
    end do
    call scifort_loggamma_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loggamma_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loggamma_ppf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loggamma_ppf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loggamma_ppf elementwise')
    ! loggamma_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes = 2.0_dp
    do i=1,8
        expected(i) = loggamma_isf(x(i), shapes(i), locations(i), scales(i))
        scalar = scifort_loggamma_isf_f64(x(i), 2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('loggamma_isf scalar', expected(i), scalar)
    end do
    call scifort_loggamma_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('loggamma_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4) = nan
    do i=1,8
        expected(i) = loggamma_isf(x(i), shapes(i), locations(i), scales(i))
    end do
    call scifort_loggamma_isf_elementwise_f64( &
        8_c_size_t, x, shapes, locations, scales, actual, status)
    call compare('loggamma_isf elementwise')
    print '(a,i0)', 'single-shape probability native/C values: ', cases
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
end program test_single_shape_probability_c_api
