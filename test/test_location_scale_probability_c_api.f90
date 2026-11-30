! SPDX-License-Identifier: MIT
program test_location_scale_probability_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_negative_inf, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_uniform, only : &
        uniform_pdf, &
        uniform_logpdf, &
        uniform_cdf, &
        uniform_sf, &
        uniform_logcdf, &
        uniform_logsf, &
        uniform_ppf, &
        uniform_isf
    use scifort_c_api_generated_uniform, only : &
        scifort_uniform_pdf_vec_f64, &
        scifort_uniform_pdf_elementwise_f64, &
        scifort_uniform_logpdf_f64, &
        scifort_uniform_logpdf_vec_f64, &
        scifort_uniform_logpdf_elementwise_f64, &
        scifort_uniform_cdf_vec_f64, &
        scifort_uniform_cdf_elementwise_f64, &
        scifort_uniform_sf_f64, &
        scifort_uniform_sf_vec_f64, &
        scifort_uniform_sf_elementwise_f64, &
        scifort_uniform_logcdf_f64, &
        scifort_uniform_logcdf_vec_f64, &
        scifort_uniform_logcdf_elementwise_f64, &
        scifort_uniform_logsf_f64, &
        scifort_uniform_logsf_vec_f64, &
        scifort_uniform_logsf_elementwise_f64, &
        scifort_uniform_ppf_vec_f64, &
        scifort_uniform_ppf_elementwise_f64, &
        scifort_uniform_isf_f64, &
        scifort_uniform_isf_vec_f64, &
        scifort_uniform_isf_elementwise_f64
    use scifort_rayleigh, only : &
        rayleigh_pdf, &
        rayleigh_logpdf, &
        rayleigh_cdf, &
        rayleigh_sf, &
        rayleigh_logcdf, &
        rayleigh_logsf, &
        rayleigh_ppf, &
        rayleigh_isf
    use scifort_c_api_generated_rayleigh, only : &
        scifort_rayleigh_pdf_vec_f64, &
        scifort_rayleigh_pdf_elementwise_f64, &
        scifort_rayleigh_logpdf_f64, &
        scifort_rayleigh_logpdf_vec_f64, &
        scifort_rayleigh_logpdf_elementwise_f64, &
        scifort_rayleigh_cdf_vec_f64, &
        scifort_rayleigh_cdf_elementwise_f64, &
        scifort_rayleigh_sf_f64, &
        scifort_rayleigh_sf_vec_f64, &
        scifort_rayleigh_sf_elementwise_f64, &
        scifort_rayleigh_logcdf_f64, &
        scifort_rayleigh_logcdf_vec_f64, &
        scifort_rayleigh_logcdf_elementwise_f64, &
        scifort_rayleigh_logsf_f64, &
        scifort_rayleigh_logsf_vec_f64, &
        scifort_rayleigh_logsf_elementwise_f64, &
        scifort_rayleigh_ppf_vec_f64, &
        scifort_rayleigh_ppf_elementwise_f64, &
        scifort_rayleigh_isf_f64, &
        scifort_rayleigh_isf_vec_f64, &
        scifort_rayleigh_isf_elementwise_f64
    use scifort_gumbel_r, only : &
        gumbel_r_pdf, &
        gumbel_r_logpdf, &
        gumbel_r_cdf, &
        gumbel_r_sf, &
        gumbel_r_logcdf, &
        gumbel_r_logsf, &
        gumbel_r_ppf, &
        gumbel_r_isf
    use scifort_c_api_generated_gumbel_r, only : &
        scifort_gumbel_r_pdf_vec_f64, &
        scifort_gumbel_r_pdf_elementwise_f64, &
        scifort_gumbel_r_logpdf_f64, &
        scifort_gumbel_r_logpdf_vec_f64, &
        scifort_gumbel_r_logpdf_elementwise_f64, &
        scifort_gumbel_r_cdf_vec_f64, &
        scifort_gumbel_r_cdf_elementwise_f64, &
        scifort_gumbel_r_sf_f64, &
        scifort_gumbel_r_sf_vec_f64, &
        scifort_gumbel_r_sf_elementwise_f64, &
        scifort_gumbel_r_logcdf_f64, &
        scifort_gumbel_r_logcdf_vec_f64, &
        scifort_gumbel_r_logcdf_elementwise_f64, &
        scifort_gumbel_r_logsf_f64, &
        scifort_gumbel_r_logsf_vec_f64, &
        scifort_gumbel_r_logsf_elementwise_f64, &
        scifort_gumbel_r_ppf_vec_f64, &
        scifort_gumbel_r_ppf_elementwise_f64, &
        scifort_gumbel_r_isf_f64, &
        scifort_gumbel_r_isf_vec_f64, &
        scifort_gumbel_r_isf_elementwise_f64
    use scifort_gumbel_l, only : &
        gumbel_l_pdf, &
        gumbel_l_logpdf, &
        gumbel_l_cdf, &
        gumbel_l_sf, &
        gumbel_l_logcdf, &
        gumbel_l_logsf, &
        gumbel_l_ppf, &
        gumbel_l_isf
    use scifort_c_api_generated_gumbel_l, only : &
        scifort_gumbel_l_pdf_vec_f64, &
        scifort_gumbel_l_pdf_elementwise_f64, &
        scifort_gumbel_l_logpdf_f64, &
        scifort_gumbel_l_logpdf_vec_f64, &
        scifort_gumbel_l_logpdf_elementwise_f64, &
        scifort_gumbel_l_cdf_vec_f64, &
        scifort_gumbel_l_cdf_elementwise_f64, &
        scifort_gumbel_l_sf_f64, &
        scifort_gumbel_l_sf_vec_f64, &
        scifort_gumbel_l_sf_elementwise_f64, &
        scifort_gumbel_l_logcdf_f64, &
        scifort_gumbel_l_logcdf_vec_f64, &
        scifort_gumbel_l_logcdf_elementwise_f64, &
        scifort_gumbel_l_logsf_f64, &
        scifort_gumbel_l_logsf_vec_f64, &
        scifort_gumbel_l_logsf_elementwise_f64, &
        scifort_gumbel_l_ppf_vec_f64, &
        scifort_gumbel_l_ppf_elementwise_f64, &
        scifort_gumbel_l_isf_f64, &
        scifort_gumbel_l_isf_vec_f64, &
        scifort_gumbel_l_isf_elementwise_f64
    use scifort_arcsine, only : &
        arcsine_pdf, &
        arcsine_logpdf, &
        arcsine_cdf, &
        arcsine_sf, &
        arcsine_logcdf, &
        arcsine_logsf, &
        arcsine_ppf, &
        arcsine_isf
    use scifort_c_api_generated_arcsine, only : &
        scifort_arcsine_pdf_vec_f64, &
        scifort_arcsine_pdf_elementwise_f64, &
        scifort_arcsine_logpdf_f64, &
        scifort_arcsine_logpdf_vec_f64, &
        scifort_arcsine_logpdf_elementwise_f64, &
        scifort_arcsine_cdf_vec_f64, &
        scifort_arcsine_cdf_elementwise_f64, &
        scifort_arcsine_sf_f64, &
        scifort_arcsine_sf_vec_f64, &
        scifort_arcsine_sf_elementwise_f64, &
        scifort_arcsine_logcdf_f64, &
        scifort_arcsine_logcdf_vec_f64, &
        scifort_arcsine_logcdf_elementwise_f64, &
        scifort_arcsine_logsf_f64, &
        scifort_arcsine_logsf_vec_f64, &
        scifort_arcsine_logsf_elementwise_f64, &
        scifort_arcsine_ppf_vec_f64, &
        scifort_arcsine_ppf_elementwise_f64, &
        scifort_arcsine_isf_f64, &
        scifort_arcsine_isf_vec_f64, &
        scifort_arcsine_isf_elementwise_f64
    use scifort_halfnorm, only : &
        halfnorm_pdf, &
        halfnorm_logpdf, &
        halfnorm_cdf, &
        halfnorm_sf, &
        halfnorm_logcdf, &
        halfnorm_logsf, &
        halfnorm_ppf, &
        halfnorm_isf
    use scifort_c_api_generated_halfnorm, only : &
        scifort_halfnorm_pdf_vec_f64, &
        scifort_halfnorm_pdf_elementwise_f64, &
        scifort_halfnorm_logpdf_f64, &
        scifort_halfnorm_logpdf_vec_f64, &
        scifort_halfnorm_logpdf_elementwise_f64, &
        scifort_halfnorm_cdf_vec_f64, &
        scifort_halfnorm_cdf_elementwise_f64, &
        scifort_halfnorm_sf_f64, &
        scifort_halfnorm_sf_vec_f64, &
        scifort_halfnorm_sf_elementwise_f64, &
        scifort_halfnorm_logcdf_f64, &
        scifort_halfnorm_logcdf_vec_f64, &
        scifort_halfnorm_logcdf_elementwise_f64, &
        scifort_halfnorm_logsf_f64, &
        scifort_halfnorm_logsf_vec_f64, &
        scifort_halfnorm_logsf_elementwise_f64, &
        scifort_halfnorm_ppf_vec_f64, &
        scifort_halfnorm_ppf_elementwise_f64, &
        scifort_halfnorm_isf_f64, &
        scifort_halfnorm_isf_vec_f64, &
        scifort_halfnorm_isf_elementwise_f64
    use scifort_halfcauchy, only : &
        halfcauchy_pdf, &
        halfcauchy_logpdf, &
        halfcauchy_cdf, &
        halfcauchy_sf, &
        halfcauchy_logcdf, &
        halfcauchy_logsf, &
        halfcauchy_ppf, &
        halfcauchy_isf
    use scifort_c_api_generated_halfcauchy, only : &
        scifort_halfcauchy_pdf_vec_f64, &
        scifort_halfcauchy_pdf_elementwise_f64, &
        scifort_halfcauchy_logpdf_f64, &
        scifort_halfcauchy_logpdf_vec_f64, &
        scifort_halfcauchy_logpdf_elementwise_f64, &
        scifort_halfcauchy_cdf_vec_f64, &
        scifort_halfcauchy_cdf_elementwise_f64, &
        scifort_halfcauchy_sf_f64, &
        scifort_halfcauchy_sf_vec_f64, &
        scifort_halfcauchy_sf_elementwise_f64, &
        scifort_halfcauchy_logcdf_f64, &
        scifort_halfcauchy_logcdf_vec_f64, &
        scifort_halfcauchy_logcdf_elementwise_f64, &
        scifort_halfcauchy_logsf_f64, &
        scifort_halfcauchy_logsf_vec_f64, &
        scifort_halfcauchy_logsf_elementwise_f64, &
        scifort_halfcauchy_ppf_vec_f64, &
        scifort_halfcauchy_ppf_elementwise_f64, &
        scifort_halfcauchy_isf_f64, &
        scifort_halfcauchy_isf_vec_f64, &
        scifort_halfcauchy_isf_elementwise_f64
    use scifort_maxwell, only : &
        maxwell_pdf, &
        maxwell_logpdf, &
        maxwell_cdf, &
        maxwell_sf, &
        maxwell_logcdf, &
        maxwell_logsf, &
        maxwell_ppf, &
        maxwell_isf
    use scifort_c_api_generated_maxwell, only : &
        scifort_maxwell_pdf_vec_f64, &
        scifort_maxwell_pdf_elementwise_f64, &
        scifort_maxwell_logpdf_f64, &
        scifort_maxwell_logpdf_vec_f64, &
        scifort_maxwell_logpdf_elementwise_f64, &
        scifort_maxwell_cdf_vec_f64, &
        scifort_maxwell_cdf_elementwise_f64, &
        scifort_maxwell_sf_f64, &
        scifort_maxwell_sf_vec_f64, &
        scifort_maxwell_sf_elementwise_f64, &
        scifort_maxwell_logcdf_f64, &
        scifort_maxwell_logcdf_vec_f64, &
        scifort_maxwell_logcdf_elementwise_f64, &
        scifort_maxwell_logsf_f64, &
        scifort_maxwell_logsf_vec_f64, &
        scifort_maxwell_logsf_elementwise_f64, &
        scifort_maxwell_ppf_vec_f64, &
        scifort_maxwell_ppf_elementwise_f64, &
        scifort_maxwell_isf_f64, &
        scifort_maxwell_isf_vec_f64, &
        scifort_maxwell_isf_elementwise_f64
    use scifort_cosine, only : &
        cosine_pdf, &
        cosine_logpdf, &
        cosine_cdf, &
        cosine_sf, &
        cosine_logcdf, &
        cosine_logsf, &
        cosine_ppf, &
        cosine_isf
    use scifort_c_api_generated_cosine, only : &
        scifort_cosine_pdf_vec_f64, &
        scifort_cosine_pdf_elementwise_f64, &
        scifort_cosine_logpdf_f64, &
        scifort_cosine_logpdf_vec_f64, &
        scifort_cosine_logpdf_elementwise_f64, &
        scifort_cosine_cdf_vec_f64, &
        scifort_cosine_cdf_elementwise_f64, &
        scifort_cosine_sf_f64, &
        scifort_cosine_sf_vec_f64, &
        scifort_cosine_sf_elementwise_f64, &
        scifort_cosine_logcdf_f64, &
        scifort_cosine_logcdf_vec_f64, &
        scifort_cosine_logcdf_elementwise_f64, &
        scifort_cosine_logsf_f64, &
        scifort_cosine_logsf_vec_f64, &
        scifort_cosine_logsf_elementwise_f64, &
        scifort_cosine_ppf_vec_f64, &
        scifort_cosine_ppf_elementwise_f64, &
        scifort_cosine_isf_f64, &
        scifort_cosine_isf_vec_f64, &
        scifort_cosine_isf_elementwise_f64
    use scifort_semicircular, only : &
        semicircular_pdf, &
        semicircular_logpdf, &
        semicircular_cdf, &
        semicircular_sf, &
        semicircular_logcdf, &
        semicircular_logsf, &
        semicircular_ppf, &
        semicircular_isf
    use scifort_c_api_generated_semicircular, only : &
        scifort_semicircular_pdf_vec_f64, &
        scifort_semicircular_pdf_elementwise_f64, &
        scifort_semicircular_logpdf_f64, &
        scifort_semicircular_logpdf_vec_f64, &
        scifort_semicircular_logpdf_elementwise_f64, &
        scifort_semicircular_cdf_vec_f64, &
        scifort_semicircular_cdf_elementwise_f64, &
        scifort_semicircular_sf_f64, &
        scifort_semicircular_sf_vec_f64, &
        scifort_semicircular_sf_elementwise_f64, &
        scifort_semicircular_logcdf_f64, &
        scifort_semicircular_logcdf_vec_f64, &
        scifort_semicircular_logcdf_elementwise_f64, &
        scifort_semicircular_logsf_f64, &
        scifort_semicircular_logsf_vec_f64, &
        scifort_semicircular_logsf_elementwise_f64, &
        scifort_semicircular_ppf_vec_f64, &
        scifort_semicircular_ppf_elementwise_f64, &
        scifort_semicircular_isf_f64, &
        scifort_semicircular_isf_vec_f64, &
        scifort_semicircular_isf_elementwise_f64
    use scifort_anglit, only : &
        anglit_pdf, &
        anglit_logpdf, &
        anglit_cdf, &
        anglit_sf, &
        anglit_logcdf, &
        anglit_logsf, &
        anglit_ppf, &
        anglit_isf
    use scifort_c_api_generated_anglit, only : &
        scifort_anglit_pdf_vec_f64, &
        scifort_anglit_pdf_elementwise_f64, &
        scifort_anglit_logpdf_f64, &
        scifort_anglit_logpdf_vec_f64, &
        scifort_anglit_logpdf_elementwise_f64, &
        scifort_anglit_cdf_vec_f64, &
        scifort_anglit_cdf_elementwise_f64, &
        scifort_anglit_sf_f64, &
        scifort_anglit_sf_vec_f64, &
        scifort_anglit_sf_elementwise_f64, &
        scifort_anglit_logcdf_f64, &
        scifort_anglit_logcdf_vec_f64, &
        scifort_anglit_logcdf_elementwise_f64, &
        scifort_anglit_logsf_f64, &
        scifort_anglit_logsf_vec_f64, &
        scifort_anglit_logsf_elementwise_f64, &
        scifort_anglit_ppf_vec_f64, &
        scifort_anglit_ppf_elementwise_f64, &
        scifort_anglit_isf_f64, &
        scifort_anglit_isf_vec_f64, &
        scifort_anglit_isf_elementwise_f64
    use scifort_moyal, only : &
        moyal_pdf, &
        moyal_logpdf, &
        moyal_cdf, &
        moyal_sf, &
        moyal_logcdf, &
        moyal_logsf, &
        moyal_ppf, &
        moyal_isf
    use scifort_c_api_generated_moyal, only : &
        scifort_moyal_pdf_vec_f64, &
        scifort_moyal_pdf_elementwise_f64, &
        scifort_moyal_logpdf_f64, &
        scifort_moyal_logpdf_vec_f64, &
        scifort_moyal_logpdf_elementwise_f64, &
        scifort_moyal_cdf_vec_f64, &
        scifort_moyal_cdf_elementwise_f64, &
        scifort_moyal_sf_f64, &
        scifort_moyal_sf_vec_f64, &
        scifort_moyal_sf_elementwise_f64, &
        scifort_moyal_logcdf_f64, &
        scifort_moyal_logcdf_vec_f64, &
        scifort_moyal_logcdf_elementwise_f64, &
        scifort_moyal_logsf_f64, &
        scifort_moyal_logsf_vec_f64, &
        scifort_moyal_logsf_elementwise_f64, &
        scifort_moyal_ppf_vec_f64, &
        scifort_moyal_ppf_elementwise_f64, &
        scifort_moyal_isf_f64, &
        scifort_moyal_isf_vec_f64, &
        scifort_moyal_isf_elementwise_f64
    use scifort_hypsecant, only : &
        hypsecant_pdf, &
        hypsecant_logpdf, &
        hypsecant_cdf, &
        hypsecant_sf, &
        hypsecant_logcdf, &
        hypsecant_logsf, &
        hypsecant_ppf, &
        hypsecant_isf
    use scifort_c_api_generated_hypsecant, only : &
        scifort_hypsecant_pdf_vec_f64, &
        scifort_hypsecant_pdf_elementwise_f64, &
        scifort_hypsecant_logpdf_f64, &
        scifort_hypsecant_logpdf_vec_f64, &
        scifort_hypsecant_logpdf_elementwise_f64, &
        scifort_hypsecant_cdf_vec_f64, &
        scifort_hypsecant_cdf_elementwise_f64, &
        scifort_hypsecant_sf_f64, &
        scifort_hypsecant_sf_vec_f64, &
        scifort_hypsecant_sf_elementwise_f64, &
        scifort_hypsecant_logcdf_f64, &
        scifort_hypsecant_logcdf_vec_f64, &
        scifort_hypsecant_logcdf_elementwise_f64, &
        scifort_hypsecant_logsf_f64, &
        scifort_hypsecant_logsf_vec_f64, &
        scifort_hypsecant_logsf_elementwise_f64, &
        scifort_hypsecant_ppf_vec_f64, &
        scifort_hypsecant_ppf_elementwise_f64, &
        scifort_hypsecant_isf_f64, &
        scifort_hypsecant_isf_vec_f64, &
        scifort_hypsecant_isf_elementwise_f64
    use scifort_halflogistic, only : &
        halflogistic_pdf, &
        halflogistic_logpdf, &
        halflogistic_cdf, &
        halflogistic_sf, &
        halflogistic_logcdf, &
        halflogistic_logsf, &
        halflogistic_ppf, &
        halflogistic_isf
    use scifort_c_api_generated_halflogistic, only : &
        scifort_halflogistic_pdf_vec_f64, &
        scifort_halflogistic_pdf_elementwise_f64, &
        scifort_halflogistic_logpdf_f64, &
        scifort_halflogistic_logpdf_vec_f64, &
        scifort_halflogistic_logpdf_elementwise_f64, &
        scifort_halflogistic_cdf_vec_f64, &
        scifort_halflogistic_cdf_elementwise_f64, &
        scifort_halflogistic_sf_f64, &
        scifort_halflogistic_sf_vec_f64, &
        scifort_halflogistic_sf_elementwise_f64, &
        scifort_halflogistic_logcdf_f64, &
        scifort_halflogistic_logcdf_vec_f64, &
        scifort_halflogistic_logcdf_elementwise_f64, &
        scifort_halflogistic_logsf_f64, &
        scifort_halflogistic_logsf_vec_f64, &
        scifort_halflogistic_logsf_elementwise_f64, &
        scifort_halflogistic_ppf_vec_f64, &
        scifort_halflogistic_ppf_elementwise_f64, &
        scifort_halflogistic_isf_f64, &
        scifort_halflogistic_isf_vec_f64, &
        scifort_halflogistic_isf_elementwise_f64
    use scifort_levy, only : &
        levy_pdf, &
        levy_logpdf, &
        levy_cdf, &
        levy_sf, &
        levy_logcdf, &
        levy_logsf, &
        levy_ppf, &
        levy_isf
    use scifort_c_api_generated_levy, only : &
        scifort_levy_pdf_vec_f64, &
        scifort_levy_pdf_elementwise_f64, &
        scifort_levy_logpdf_f64, &
        scifort_levy_logpdf_vec_f64, &
        scifort_levy_logpdf_elementwise_f64, &
        scifort_levy_cdf_vec_f64, &
        scifort_levy_cdf_elementwise_f64, &
        scifort_levy_sf_f64, &
        scifort_levy_sf_vec_f64, &
        scifort_levy_sf_elementwise_f64, &
        scifort_levy_logcdf_f64, &
        scifort_levy_logcdf_vec_f64, &
        scifort_levy_logcdf_elementwise_f64, &
        scifort_levy_logsf_f64, &
        scifort_levy_logsf_vec_f64, &
        scifort_levy_logsf_elementwise_f64, &
        scifort_levy_ppf_vec_f64, &
        scifort_levy_ppf_elementwise_f64, &
        scifort_levy_isf_f64, &
        scifort_levy_isf_vec_f64, &
        scifort_levy_isf_elementwise_f64
    use scifort_wald, only : &
        wald_pdf, &
        wald_logpdf, &
        wald_cdf, &
        wald_sf, &
        wald_logcdf, &
        wald_logsf, &
        wald_ppf, &
        wald_isf
    use scifort_c_api_generated_wald, only : &
        scifort_wald_pdf_vec_f64, &
        scifort_wald_pdf_elementwise_f64, &
        scifort_wald_logpdf_f64, &
        scifort_wald_logpdf_vec_f64, &
        scifort_wald_logpdf_elementwise_f64, &
        scifort_wald_cdf_vec_f64, &
        scifort_wald_cdf_elementwise_f64, &
        scifort_wald_sf_f64, &
        scifort_wald_sf_vec_f64, &
        scifort_wald_sf_elementwise_f64, &
        scifort_wald_logcdf_f64, &
        scifort_wald_logcdf_vec_f64, &
        scifort_wald_logcdf_elementwise_f64, &
        scifort_wald_logsf_f64, &
        scifort_wald_logsf_vec_f64, &
        scifort_wald_logsf_elementwise_f64, &
        scifort_wald_ppf_vec_f64, &
        scifort_wald_ppf_elementwise_f64, &
        scifort_wald_isf_f64, &
        scifort_wald_isf_vec_f64, &
        scifort_wald_isf_elementwise_f64
    use scifort_levy_l, only : &
        levy_l_pdf, &
        levy_l_logpdf, &
        levy_l_cdf, &
        levy_l_sf, &
        levy_l_logcdf, &
        levy_l_logsf, &
        levy_l_ppf, &
        levy_l_isf
    use scifort_c_api_generated_levy_l, only : &
        scifort_levy_l_pdf_vec_f64, &
        scifort_levy_l_pdf_elementwise_f64, &
        scifort_levy_l_logpdf_f64, &
        scifort_levy_l_logpdf_vec_f64, &
        scifort_levy_l_logpdf_elementwise_f64, &
        scifort_levy_l_cdf_vec_f64, &
        scifort_levy_l_cdf_elementwise_f64, &
        scifort_levy_l_sf_f64, &
        scifort_levy_l_sf_vec_f64, &
        scifort_levy_l_sf_elementwise_f64, &
        scifort_levy_l_logcdf_f64, &
        scifort_levy_l_logcdf_vec_f64, &
        scifort_levy_l_logcdf_elementwise_f64, &
        scifort_levy_l_logsf_f64, &
        scifort_levy_l_logsf_vec_f64, &
        scifort_levy_l_logsf_elementwise_f64, &
        scifort_levy_l_ppf_vec_f64, &
        scifort_levy_l_ppf_elementwise_f64, &
        scifort_levy_l_isf_f64, &
        scifort_levy_l_isf_vec_f64, &
        scifort_levy_l_isf_elementwise_f64
    use scifort_gibrat, only : &
        gibrat_pdf, &
        gibrat_logpdf, &
        gibrat_cdf, &
        gibrat_sf, &
        gibrat_logcdf, &
        gibrat_logsf, &
        gibrat_ppf, &
        gibrat_isf
    use scifort_c_api_generated_gibrat, only : &
        scifort_gibrat_pdf_vec_f64, &
        scifort_gibrat_pdf_elementwise_f64, &
        scifort_gibrat_logpdf_f64, &
        scifort_gibrat_logpdf_vec_f64, &
        scifort_gibrat_logpdf_elementwise_f64, &
        scifort_gibrat_cdf_vec_f64, &
        scifort_gibrat_cdf_elementwise_f64, &
        scifort_gibrat_sf_f64, &
        scifort_gibrat_sf_vec_f64, &
        scifort_gibrat_sf_elementwise_f64, &
        scifort_gibrat_logcdf_f64, &
        scifort_gibrat_logcdf_vec_f64, &
        scifort_gibrat_logcdf_elementwise_f64, &
        scifort_gibrat_logsf_f64, &
        scifort_gibrat_logsf_vec_f64, &
        scifort_gibrat_logsf_elementwise_f64, &
        scifort_gibrat_ppf_vec_f64, &
        scifort_gibrat_ppf_elementwise_f64, &
        scifort_gibrat_isf_f64, &
        scifort_gibrat_isf_vec_f64, &
        scifort_gibrat_isf_elementwise_f64
    use scifort_kstwobign, only : &
        kstwobign_pdf, &
        kstwobign_logpdf, &
        kstwobign_cdf, &
        kstwobign_sf, &
        kstwobign_logcdf, &
        kstwobign_logsf, &
        kstwobign_ppf, &
        kstwobign_isf
    use scifort_c_api_generated_kstwobign, only : &
        scifort_kstwobign_pdf_vec_f64, &
        scifort_kstwobign_pdf_elementwise_f64, &
        scifort_kstwobign_logpdf_f64, &
        scifort_kstwobign_logpdf_vec_f64, &
        scifort_kstwobign_logpdf_elementwise_f64, &
        scifort_kstwobign_cdf_vec_f64, &
        scifort_kstwobign_cdf_elementwise_f64, &
        scifort_kstwobign_sf_f64, &
        scifort_kstwobign_sf_vec_f64, &
        scifort_kstwobign_sf_elementwise_f64, &
        scifort_kstwobign_logcdf_f64, &
        scifort_kstwobign_logcdf_vec_f64, &
        scifort_kstwobign_logcdf_elementwise_f64, &
        scifort_kstwobign_logsf_f64, &
        scifort_kstwobign_logsf_vec_f64, &
        scifort_kstwobign_logsf_elementwise_f64, &
        scifort_kstwobign_ppf_vec_f64, &
        scifort_kstwobign_ppf_elementwise_f64, &
        scifort_kstwobign_isf_f64, &
        scifort_kstwobign_isf_vec_f64, &
        scifort_kstwobign_isf_elementwise_f64
    use scifort_landau, only : &
        landau_pdf, &
        landau_logpdf, &
        landau_cdf, &
        landau_sf, &
        landau_logcdf, &
        landau_logsf, &
        landau_ppf, &
        landau_isf
    use scifort_c_api_generated_landau, only : &
        scifort_landau_pdf_vec_f64, &
        scifort_landau_pdf_elementwise_f64, &
        scifort_landau_logpdf_f64, &
        scifort_landau_logpdf_vec_f64, &
        scifort_landau_logpdf_elementwise_f64, &
        scifort_landau_cdf_vec_f64, &
        scifort_landau_cdf_elementwise_f64, &
        scifort_landau_sf_f64, &
        scifort_landau_sf_vec_f64, &
        scifort_landau_sf_elementwise_f64, &
        scifort_landau_logcdf_f64, &
        scifort_landau_logcdf_vec_f64, &
        scifort_landau_logcdf_elementwise_f64, &
        scifort_landau_logsf_f64, &
        scifort_landau_logsf_vec_f64, &
        scifort_landau_logsf_elementwise_f64, &
        scifort_landau_ppf_vec_f64, &
        scifort_landau_ppf_elementwise_f64, &
        scifort_landau_isf_f64, &
        scifort_landau_isf_vec_f64, &
        scifort_landau_isf_elementwise_f64
    implicit none
    interface
        function scifort_uniform_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_uniform_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower end of the support; required at this boundary
            real(c_double), value, intent(in) :: scale !! width of the support, > 0; required at this boundary
            real(c_double) :: y
        end function scifort_uniform_pdf_f64
        function scifort_uniform_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_uniform_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower end of the support; required at this boundary
            real(c_double), value, intent(in) :: scale !! width of the support, > 0; required at this boundary
            real(c_double) :: y
        end function scifort_uniform_cdf_f64
        function scifort_uniform_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_uniform_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower end of the support; required at this boundary
            real(c_double), value, intent(in) :: scale !! width of the support, > 0; required at this boundary
            real(c_double) :: y
        end function scifort_uniform_ppf_f64
        function scifort_rayleigh_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_rayleigh_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower end of the support; required at this boundary
            real(c_double), value, intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
            real(c_double) :: y
        end function scifort_rayleigh_pdf_f64
        function scifort_rayleigh_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_rayleigh_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower end of the support; required at this boundary
            real(c_double), value, intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
            real(c_double) :: y
        end function scifort_rayleigh_cdf_f64
        function scifort_rayleigh_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_rayleigh_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower end of the support; required at this boundary
            real(c_double), value, intent(in) :: scale !! scale parameter, finite and > 0; required at this boundary
            real(c_double) :: y
        end function scifort_rayleigh_ppf_f64
        function scifort_gumbel_r_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_gumbel_r_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_gumbel_r_pdf_f64
        function scifort_gumbel_r_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_gumbel_r_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_gumbel_r_cdf_f64
        function scifort_gumbel_r_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_gumbel_r_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_gumbel_r_ppf_f64
        function scifort_gumbel_l_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_gumbel_l_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_gumbel_l_pdf_f64
        function scifort_gumbel_l_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_gumbel_l_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_gumbel_l_cdf_f64
        function scifort_gumbel_l_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_gumbel_l_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_gumbel_l_ppf_f64
        function scifort_arcsine_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_arcsine_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! support width, finite and > 0; required at this boundary
            real(c_double) :: y
        end function scifort_arcsine_pdf_f64
        function scifort_arcsine_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_arcsine_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! support width, finite and > 0; required at this boundary
            real(c_double) :: y
        end function scifort_arcsine_cdf_f64
        function scifort_arcsine_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_arcsine_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! support width, finite and > 0; required at this boundary
            real(c_double) :: y
        end function scifort_arcsine_ppf_f64
        function scifort_halfnorm_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_halfnorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_halfnorm_pdf_f64
        function scifort_halfnorm_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_halfnorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_halfnorm_cdf_f64
        function scifort_halfnorm_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_halfnorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_halfnorm_ppf_f64
        function scifort_halfcauchy_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_halfcauchy_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_halfcauchy_pdf_f64
        function scifort_halfcauchy_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_halfcauchy_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_halfcauchy_cdf_f64
        function scifort_halfcauchy_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_halfcauchy_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_halfcauchy_ppf_f64
        function scifort_maxwell_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_maxwell_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_maxwell_pdf_f64
        function scifort_maxwell_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_maxwell_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_maxwell_cdf_f64
        function scifort_maxwell_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_maxwell_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_maxwell_ppf_f64
        function scifort_cosine_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_cosine_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_cosine_pdf_f64
        function scifort_cosine_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_cosine_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_cosine_cdf_f64
        function scifort_cosine_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_cosine_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_cosine_ppf_f64
        function scifort_semicircular_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_semicircular_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_semicircular_pdf_f64
        function scifort_semicircular_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_semicircular_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_semicircular_cdf_f64
        function scifort_semicircular_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_semicircular_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_semicircular_ppf_f64
        function scifort_anglit_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_anglit_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_anglit_pdf_f64
        function scifort_anglit_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_anglit_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_anglit_cdf_f64
        function scifort_anglit_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_anglit_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_anglit_ppf_f64
        function scifort_moyal_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_moyal_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_moyal_pdf_f64
        function scifort_moyal_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_moyal_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_moyal_cdf_f64
        function scifort_moyal_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_moyal_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_moyal_ppf_f64
        function scifort_hypsecant_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_hypsecant_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_hypsecant_pdf_f64
        function scifort_hypsecant_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_hypsecant_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_hypsecant_cdf_f64
        function scifort_hypsecant_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_hypsecant_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_hypsecant_ppf_f64
        function scifort_halflogistic_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_halflogistic_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_halflogistic_pdf_f64
        function scifort_halflogistic_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_halflogistic_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_halflogistic_cdf_f64
        function scifort_halflogistic_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_halflogistic_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_halflogistic_ppf_f64
        function scifort_levy_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_levy_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_levy_pdf_f64
        function scifort_levy_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_levy_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_levy_cdf_f64
        function scifort_levy_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_levy_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_levy_ppf_f64
        function scifort_wald_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_wald_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_wald_pdf_f64
        function scifort_wald_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_wald_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_wald_cdf_f64
        function scifort_wald_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_wald_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0,1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_wald_ppf_f64
        function scifort_levy_l_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_levy_l_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! upper support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_levy_l_pdf_f64
        function scifort_levy_l_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_levy_l_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! upper support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_levy_l_cdf_f64
        function scifort_levy_l_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_levy_l_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! upper support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_levy_l_ppf_f64
        function scifort_gibrat_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_gibrat_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_gibrat_pdf_f64
        function scifort_gibrat_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_gibrat_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_gibrat_cdf_f64
        function scifort_gibrat_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_gibrat_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0, 1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_gibrat_ppf_f64
        function scifort_kstwobign_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_kstwobign_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_kstwobign_pdf_f64
        function scifort_kstwobign_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_kstwobign_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_kstwobign_cdf_f64
        function scifort_kstwobign_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_kstwobign_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail probability in [0,1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_kstwobign_ppf_f64
        function scifort_landau_pdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_landau_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_landau_pdf_f64
        function scifort_landau_cdf_f64(x, loc, scale) result(y) &
            bind(c,name="scifort_landau_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! point at which the density is evaluated
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_landau_cdf_f64
        function scifort_landau_ppf_f64(q, loc, scale) result(y) &
            bind(c,name="scifort_landau_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! lower-tail q in [0,1]
            real(c_double), value, intent(in) :: loc !! location parameter; required at this boundary
            real(c_double), value, intent(in) :: scale !! positive scale parameter; required at this boundary
            real(c_double) :: y
        end function scifort_landau_ppf_f64
    end interface
    real(dp), target :: x(8), actual(8), locations(8), scales(8)
    real(dp) :: expected(8), scalar, nan, posinf, neginf
    integer(c_int) :: status
    integer :: i, cases = 0
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    posinf = ieee_value(0.0_dp, ieee_positive_inf)
    neginf = ieee_value(0.0_dp, ieee_negative_inf)

    ! uniform_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = uniform_pdf(x(i), locations(i), scales(i))
        scalar = scifort_uniform_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('uniform_pdf scalar', expected(i), scalar)
    end do
    call scifort_uniform_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('uniform_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = uniform_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_uniform_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('uniform_pdf elementwise')
    ! uniform_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = uniform_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_uniform_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('uniform_logpdf scalar', expected(i), scalar)
    end do
    call scifort_uniform_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('uniform_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = uniform_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_uniform_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('uniform_logpdf elementwise')
    ! uniform_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = uniform_cdf(x(i), locations(i), scales(i))
        scalar = scifort_uniform_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('uniform_cdf scalar', expected(i), scalar)
    end do
    call scifort_uniform_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('uniform_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = uniform_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_uniform_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('uniform_cdf elementwise')
    ! uniform_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = uniform_sf(x(i), locations(i), scales(i))
        scalar = scifort_uniform_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('uniform_sf scalar', expected(i), scalar)
    end do
    call scifort_uniform_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('uniform_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = uniform_sf(x(i), locations(i), scales(i))
    end do
    call scifort_uniform_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('uniform_sf elementwise')
    ! uniform_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = uniform_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_uniform_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('uniform_logcdf scalar', expected(i), scalar)
    end do
    call scifort_uniform_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('uniform_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = uniform_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_uniform_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('uniform_logcdf elementwise')
    ! uniform_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = uniform_logsf(x(i), locations(i), scales(i))
        scalar = scifort_uniform_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('uniform_logsf scalar', expected(i), scalar)
    end do
    call scifort_uniform_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('uniform_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = uniform_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_uniform_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('uniform_logsf elementwise')
    ! uniform_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = uniform_ppf(x(i), locations(i), scales(i))
        scalar = scifort_uniform_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('uniform_ppf scalar', expected(i), scalar)
    end do
    call scifort_uniform_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('uniform_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = uniform_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_uniform_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('uniform_ppf elementwise')
    ! uniform_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = uniform_isf(x(i), locations(i), scales(i))
        scalar = scifort_uniform_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('uniform_isf scalar', expected(i), scalar)
    end do
    call scifort_uniform_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('uniform_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = uniform_isf(x(i), locations(i), scales(i))
    end do
    call scifort_uniform_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('uniform_isf elementwise')
    ! rayleigh_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = rayleigh_pdf(x(i), locations(i), scales(i))
        scalar = scifort_rayleigh_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('rayleigh_pdf scalar', expected(i), scalar)
    end do
    call scifort_rayleigh_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rayleigh_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = rayleigh_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_rayleigh_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('rayleigh_pdf elementwise')
    ! rayleigh_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = rayleigh_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_rayleigh_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('rayleigh_logpdf scalar', expected(i), scalar)
    end do
    call scifort_rayleigh_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rayleigh_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = rayleigh_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_rayleigh_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('rayleigh_logpdf elementwise')
    ! rayleigh_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = rayleigh_cdf(x(i), locations(i), scales(i))
        scalar = scifort_rayleigh_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('rayleigh_cdf scalar', expected(i), scalar)
    end do
    call scifort_rayleigh_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rayleigh_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = rayleigh_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_rayleigh_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('rayleigh_cdf elementwise')
    ! rayleigh_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = rayleigh_sf(x(i), locations(i), scales(i))
        scalar = scifort_rayleigh_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('rayleigh_sf scalar', expected(i), scalar)
    end do
    call scifort_rayleigh_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rayleigh_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = rayleigh_sf(x(i), locations(i), scales(i))
    end do
    call scifort_rayleigh_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('rayleigh_sf elementwise')
    ! rayleigh_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = rayleigh_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_rayleigh_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('rayleigh_logcdf scalar', expected(i), scalar)
    end do
    call scifort_rayleigh_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rayleigh_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = rayleigh_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_rayleigh_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('rayleigh_logcdf elementwise')
    ! rayleigh_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = rayleigh_logsf(x(i), locations(i), scales(i))
        scalar = scifort_rayleigh_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('rayleigh_logsf scalar', expected(i), scalar)
    end do
    call scifort_rayleigh_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rayleigh_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = rayleigh_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_rayleigh_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('rayleigh_logsf elementwise')
    ! rayleigh_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = rayleigh_ppf(x(i), locations(i), scales(i))
        scalar = scifort_rayleigh_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('rayleigh_ppf scalar', expected(i), scalar)
    end do
    call scifort_rayleigh_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rayleigh_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = rayleigh_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_rayleigh_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('rayleigh_ppf elementwise')
    ! rayleigh_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = rayleigh_isf(x(i), locations(i), scales(i))
        scalar = scifort_rayleigh_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('rayleigh_isf scalar', expected(i), scalar)
    end do
    call scifort_rayleigh_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('rayleigh_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = rayleigh_isf(x(i), locations(i), scales(i))
    end do
    call scifort_rayleigh_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('rayleigh_isf elementwise')
    ! gumbel_r_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_r_pdf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_r_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_r_pdf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_r_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_r_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_r_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_r_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_r_pdf elementwise')
    ! gumbel_r_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_r_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_r_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_r_logpdf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_r_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_r_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_r_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_r_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_r_logpdf elementwise')
    ! gumbel_r_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_r_cdf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_r_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_r_cdf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_r_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_r_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_r_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_r_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_r_cdf elementwise')
    ! gumbel_r_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_r_sf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_r_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_r_sf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_r_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_r_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_r_sf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_r_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_r_sf elementwise')
    ! gumbel_r_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_r_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_r_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_r_logcdf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_r_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_r_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_r_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_r_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_r_logcdf elementwise')
    ! gumbel_r_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_r_logsf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_r_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_r_logsf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_r_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_r_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_r_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_r_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_r_logsf elementwise')
    ! gumbel_r_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_r_ppf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_r_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_r_ppf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_r_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_r_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_r_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_r_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_r_ppf elementwise')
    ! gumbel_r_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_r_isf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_r_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_r_isf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_r_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_r_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_r_isf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_r_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_r_isf elementwise')
    ! gumbel_l_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_l_pdf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_l_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_l_pdf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_l_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_l_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_l_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_l_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_l_pdf elementwise')
    ! gumbel_l_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_l_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_l_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_l_logpdf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_l_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_l_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_l_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_l_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_l_logpdf elementwise')
    ! gumbel_l_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_l_cdf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_l_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_l_cdf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_l_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_l_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_l_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_l_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_l_cdf elementwise')
    ! gumbel_l_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_l_sf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_l_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_l_sf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_l_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_l_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_l_sf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_l_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_l_sf elementwise')
    ! gumbel_l_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_l_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_l_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_l_logcdf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_l_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_l_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_l_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_l_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_l_logcdf elementwise')
    ! gumbel_l_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_l_logsf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_l_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_l_logsf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_l_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_l_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_l_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_l_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_l_logsf elementwise')
    ! gumbel_l_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_l_ppf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_l_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_l_ppf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_l_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_l_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_l_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_l_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_l_ppf elementwise')
    ! gumbel_l_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gumbel_l_isf(x(i), locations(i), scales(i))
        scalar = scifort_gumbel_l_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gumbel_l_isf scalar', expected(i), scalar)
    end do
    call scifort_gumbel_l_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gumbel_l_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gumbel_l_isf(x(i), locations(i), scales(i))
    end do
    call scifort_gumbel_l_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gumbel_l_isf elementwise')
    ! arcsine_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = arcsine_pdf(x(i), locations(i), scales(i))
        scalar = scifort_arcsine_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('arcsine_pdf scalar', expected(i), scalar)
    end do
    call scifort_arcsine_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('arcsine_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = arcsine_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_arcsine_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('arcsine_pdf elementwise')
    ! arcsine_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = arcsine_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_arcsine_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('arcsine_logpdf scalar', expected(i), scalar)
    end do
    call scifort_arcsine_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('arcsine_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = arcsine_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_arcsine_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('arcsine_logpdf elementwise')
    ! arcsine_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = arcsine_cdf(x(i), locations(i), scales(i))
        scalar = scifort_arcsine_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('arcsine_cdf scalar', expected(i), scalar)
    end do
    call scifort_arcsine_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('arcsine_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = arcsine_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_arcsine_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('arcsine_cdf elementwise')
    ! arcsine_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = arcsine_sf(x(i), locations(i), scales(i))
        scalar = scifort_arcsine_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('arcsine_sf scalar', expected(i), scalar)
    end do
    call scifort_arcsine_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('arcsine_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = arcsine_sf(x(i), locations(i), scales(i))
    end do
    call scifort_arcsine_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('arcsine_sf elementwise')
    ! arcsine_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = arcsine_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_arcsine_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('arcsine_logcdf scalar', expected(i), scalar)
    end do
    call scifort_arcsine_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('arcsine_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = arcsine_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_arcsine_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('arcsine_logcdf elementwise')
    ! arcsine_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = arcsine_logsf(x(i), locations(i), scales(i))
        scalar = scifort_arcsine_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('arcsine_logsf scalar', expected(i), scalar)
    end do
    call scifort_arcsine_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('arcsine_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = arcsine_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_arcsine_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('arcsine_logsf elementwise')
    ! arcsine_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = arcsine_ppf(x(i), locations(i), scales(i))
        scalar = scifort_arcsine_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('arcsine_ppf scalar', expected(i), scalar)
    end do
    call scifort_arcsine_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('arcsine_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = arcsine_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_arcsine_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('arcsine_ppf elementwise')
    ! arcsine_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = arcsine_isf(x(i), locations(i), scales(i))
        scalar = scifort_arcsine_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('arcsine_isf scalar', expected(i), scalar)
    end do
    call scifort_arcsine_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('arcsine_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = arcsine_isf(x(i), locations(i), scales(i))
    end do
    call scifort_arcsine_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('arcsine_isf elementwise')
    ! halfnorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfnorm_pdf(x(i), locations(i), scales(i))
        scalar = scifort_halfnorm_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfnorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_halfnorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfnorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfnorm_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_halfnorm_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfnorm_pdf elementwise')
    ! halfnorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfnorm_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_halfnorm_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfnorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_halfnorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfnorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfnorm_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_halfnorm_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfnorm_logpdf elementwise')
    ! halfnorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfnorm_cdf(x(i), locations(i), scales(i))
        scalar = scifort_halfnorm_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfnorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_halfnorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfnorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfnorm_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_halfnorm_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfnorm_cdf elementwise')
    ! halfnorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfnorm_sf(x(i), locations(i), scales(i))
        scalar = scifort_halfnorm_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfnorm_sf scalar', expected(i), scalar)
    end do
    call scifort_halfnorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfnorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfnorm_sf(x(i), locations(i), scales(i))
    end do
    call scifort_halfnorm_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfnorm_sf elementwise')
    ! halfnorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfnorm_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_halfnorm_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfnorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_halfnorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfnorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfnorm_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_halfnorm_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfnorm_logcdf elementwise')
    ! halfnorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfnorm_logsf(x(i), locations(i), scales(i))
        scalar = scifort_halfnorm_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfnorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_halfnorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfnorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfnorm_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_halfnorm_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfnorm_logsf elementwise')
    ! halfnorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfnorm_ppf(x(i), locations(i), scales(i))
        scalar = scifort_halfnorm_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfnorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_halfnorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfnorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfnorm_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_halfnorm_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfnorm_ppf elementwise')
    ! halfnorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfnorm_isf(x(i), locations(i), scales(i))
        scalar = scifort_halfnorm_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfnorm_isf scalar', expected(i), scalar)
    end do
    call scifort_halfnorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfnorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfnorm_isf(x(i), locations(i), scales(i))
    end do
    call scifort_halfnorm_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfnorm_isf elementwise')
    ! halfcauchy_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfcauchy_pdf(x(i), locations(i), scales(i))
        scalar = scifort_halfcauchy_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfcauchy_pdf scalar', expected(i), scalar)
    end do
    call scifort_halfcauchy_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfcauchy_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfcauchy_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_halfcauchy_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfcauchy_pdf elementwise')
    ! halfcauchy_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfcauchy_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_halfcauchy_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfcauchy_logpdf scalar', expected(i), scalar)
    end do
    call scifort_halfcauchy_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfcauchy_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfcauchy_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_halfcauchy_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfcauchy_logpdf elementwise')
    ! halfcauchy_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfcauchy_cdf(x(i), locations(i), scales(i))
        scalar = scifort_halfcauchy_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfcauchy_cdf scalar', expected(i), scalar)
    end do
    call scifort_halfcauchy_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfcauchy_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfcauchy_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_halfcauchy_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfcauchy_cdf elementwise')
    ! halfcauchy_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfcauchy_sf(x(i), locations(i), scales(i))
        scalar = scifort_halfcauchy_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfcauchy_sf scalar', expected(i), scalar)
    end do
    call scifort_halfcauchy_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfcauchy_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfcauchy_sf(x(i), locations(i), scales(i))
    end do
    call scifort_halfcauchy_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfcauchy_sf elementwise')
    ! halfcauchy_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfcauchy_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_halfcauchy_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfcauchy_logcdf scalar', expected(i), scalar)
    end do
    call scifort_halfcauchy_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfcauchy_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfcauchy_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_halfcauchy_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfcauchy_logcdf elementwise')
    ! halfcauchy_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfcauchy_logsf(x(i), locations(i), scales(i))
        scalar = scifort_halfcauchy_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfcauchy_logsf scalar', expected(i), scalar)
    end do
    call scifort_halfcauchy_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfcauchy_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfcauchy_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_halfcauchy_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfcauchy_logsf elementwise')
    ! halfcauchy_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfcauchy_ppf(x(i), locations(i), scales(i))
        scalar = scifort_halfcauchy_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfcauchy_ppf scalar', expected(i), scalar)
    end do
    call scifort_halfcauchy_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfcauchy_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfcauchy_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_halfcauchy_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfcauchy_ppf elementwise')
    ! halfcauchy_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halfcauchy_isf(x(i), locations(i), scales(i))
        scalar = scifort_halfcauchy_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halfcauchy_isf scalar', expected(i), scalar)
    end do
    call scifort_halfcauchy_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halfcauchy_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halfcauchy_isf(x(i), locations(i), scales(i))
    end do
    call scifort_halfcauchy_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halfcauchy_isf elementwise')
    ! maxwell_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = maxwell_pdf(x(i), locations(i), scales(i))
        scalar = scifort_maxwell_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('maxwell_pdf scalar', expected(i), scalar)
    end do
    call scifort_maxwell_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('maxwell_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = maxwell_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_maxwell_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('maxwell_pdf elementwise')
    ! maxwell_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = maxwell_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_maxwell_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('maxwell_logpdf scalar', expected(i), scalar)
    end do
    call scifort_maxwell_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('maxwell_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = maxwell_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_maxwell_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('maxwell_logpdf elementwise')
    ! maxwell_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = maxwell_cdf(x(i), locations(i), scales(i))
        scalar = scifort_maxwell_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('maxwell_cdf scalar', expected(i), scalar)
    end do
    call scifort_maxwell_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('maxwell_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = maxwell_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_maxwell_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('maxwell_cdf elementwise')
    ! maxwell_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = maxwell_sf(x(i), locations(i), scales(i))
        scalar = scifort_maxwell_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('maxwell_sf scalar', expected(i), scalar)
    end do
    call scifort_maxwell_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('maxwell_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = maxwell_sf(x(i), locations(i), scales(i))
    end do
    call scifort_maxwell_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('maxwell_sf elementwise')
    ! maxwell_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = maxwell_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_maxwell_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('maxwell_logcdf scalar', expected(i), scalar)
    end do
    call scifort_maxwell_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('maxwell_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = maxwell_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_maxwell_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('maxwell_logcdf elementwise')
    ! maxwell_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = maxwell_logsf(x(i), locations(i), scales(i))
        scalar = scifort_maxwell_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('maxwell_logsf scalar', expected(i), scalar)
    end do
    call scifort_maxwell_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('maxwell_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = maxwell_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_maxwell_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('maxwell_logsf elementwise')
    ! maxwell_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = maxwell_ppf(x(i), locations(i), scales(i))
        scalar = scifort_maxwell_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('maxwell_ppf scalar', expected(i), scalar)
    end do
    call scifort_maxwell_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('maxwell_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = maxwell_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_maxwell_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('maxwell_ppf elementwise')
    ! maxwell_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = maxwell_isf(x(i), locations(i), scales(i))
        scalar = scifort_maxwell_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('maxwell_isf scalar', expected(i), scalar)
    end do
    call scifort_maxwell_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('maxwell_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = maxwell_isf(x(i), locations(i), scales(i))
    end do
    call scifort_maxwell_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('maxwell_isf elementwise')
    ! cosine_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = cosine_pdf(x(i), locations(i), scales(i))
        scalar = scifort_cosine_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('cosine_pdf scalar', expected(i), scalar)
    end do
    call scifort_cosine_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('cosine_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = cosine_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_cosine_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('cosine_pdf elementwise')
    ! cosine_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = cosine_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_cosine_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('cosine_logpdf scalar', expected(i), scalar)
    end do
    call scifort_cosine_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('cosine_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = cosine_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_cosine_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('cosine_logpdf elementwise')
    ! cosine_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = cosine_cdf(x(i), locations(i), scales(i))
        scalar = scifort_cosine_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('cosine_cdf scalar', expected(i), scalar)
    end do
    call scifort_cosine_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('cosine_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = cosine_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_cosine_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('cosine_cdf elementwise')
    ! cosine_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = cosine_sf(x(i), locations(i), scales(i))
        scalar = scifort_cosine_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('cosine_sf scalar', expected(i), scalar)
    end do
    call scifort_cosine_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('cosine_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = cosine_sf(x(i), locations(i), scales(i))
    end do
    call scifort_cosine_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('cosine_sf elementwise')
    ! cosine_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = cosine_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_cosine_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('cosine_logcdf scalar', expected(i), scalar)
    end do
    call scifort_cosine_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('cosine_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = cosine_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_cosine_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('cosine_logcdf elementwise')
    ! cosine_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = cosine_logsf(x(i), locations(i), scales(i))
        scalar = scifort_cosine_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('cosine_logsf scalar', expected(i), scalar)
    end do
    call scifort_cosine_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('cosine_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = cosine_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_cosine_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('cosine_logsf elementwise')
    ! cosine_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = cosine_ppf(x(i), locations(i), scales(i))
        scalar = scifort_cosine_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('cosine_ppf scalar', expected(i), scalar)
    end do
    call scifort_cosine_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('cosine_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = cosine_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_cosine_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('cosine_ppf elementwise')
    ! cosine_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = cosine_isf(x(i), locations(i), scales(i))
        scalar = scifort_cosine_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('cosine_isf scalar', expected(i), scalar)
    end do
    call scifort_cosine_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('cosine_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = cosine_isf(x(i), locations(i), scales(i))
    end do
    call scifort_cosine_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('cosine_isf elementwise')
    ! semicircular_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = semicircular_pdf(x(i), locations(i), scales(i))
        scalar = scifort_semicircular_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('semicircular_pdf scalar', expected(i), scalar)
    end do
    call scifort_semicircular_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('semicircular_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = semicircular_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_semicircular_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('semicircular_pdf elementwise')
    ! semicircular_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = semicircular_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_semicircular_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('semicircular_logpdf scalar', expected(i), scalar)
    end do
    call scifort_semicircular_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('semicircular_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = semicircular_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_semicircular_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('semicircular_logpdf elementwise')
    ! semicircular_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = semicircular_cdf(x(i), locations(i), scales(i))
        scalar = scifort_semicircular_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('semicircular_cdf scalar', expected(i), scalar)
    end do
    call scifort_semicircular_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('semicircular_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = semicircular_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_semicircular_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('semicircular_cdf elementwise')
    ! semicircular_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = semicircular_sf(x(i), locations(i), scales(i))
        scalar = scifort_semicircular_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('semicircular_sf scalar', expected(i), scalar)
    end do
    call scifort_semicircular_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('semicircular_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = semicircular_sf(x(i), locations(i), scales(i))
    end do
    call scifort_semicircular_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('semicircular_sf elementwise')
    ! semicircular_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = semicircular_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_semicircular_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('semicircular_logcdf scalar', expected(i), scalar)
    end do
    call scifort_semicircular_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('semicircular_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = semicircular_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_semicircular_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('semicircular_logcdf elementwise')
    ! semicircular_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = semicircular_logsf(x(i), locations(i), scales(i))
        scalar = scifort_semicircular_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('semicircular_logsf scalar', expected(i), scalar)
    end do
    call scifort_semicircular_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('semicircular_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = semicircular_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_semicircular_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('semicircular_logsf elementwise')
    ! semicircular_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = semicircular_ppf(x(i), locations(i), scales(i))
        scalar = scifort_semicircular_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('semicircular_ppf scalar', expected(i), scalar)
    end do
    call scifort_semicircular_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('semicircular_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = semicircular_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_semicircular_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('semicircular_ppf elementwise')
    ! semicircular_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = semicircular_isf(x(i), locations(i), scales(i))
        scalar = scifort_semicircular_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('semicircular_isf scalar', expected(i), scalar)
    end do
    call scifort_semicircular_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('semicircular_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = semicircular_isf(x(i), locations(i), scales(i))
    end do
    call scifort_semicircular_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('semicircular_isf elementwise')
    ! anglit_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = anglit_pdf(x(i), locations(i), scales(i))
        scalar = scifort_anglit_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('anglit_pdf scalar', expected(i), scalar)
    end do
    call scifort_anglit_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('anglit_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = anglit_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_anglit_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('anglit_pdf elementwise')
    ! anglit_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = anglit_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_anglit_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('anglit_logpdf scalar', expected(i), scalar)
    end do
    call scifort_anglit_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('anglit_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = anglit_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_anglit_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('anglit_logpdf elementwise')
    ! anglit_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = anglit_cdf(x(i), locations(i), scales(i))
        scalar = scifort_anglit_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('anglit_cdf scalar', expected(i), scalar)
    end do
    call scifort_anglit_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('anglit_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = anglit_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_anglit_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('anglit_cdf elementwise')
    ! anglit_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = anglit_sf(x(i), locations(i), scales(i))
        scalar = scifort_anglit_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('anglit_sf scalar', expected(i), scalar)
    end do
    call scifort_anglit_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('anglit_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = anglit_sf(x(i), locations(i), scales(i))
    end do
    call scifort_anglit_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('anglit_sf elementwise')
    ! anglit_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = anglit_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_anglit_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('anglit_logcdf scalar', expected(i), scalar)
    end do
    call scifort_anglit_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('anglit_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = anglit_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_anglit_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('anglit_logcdf elementwise')
    ! anglit_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = anglit_logsf(x(i), locations(i), scales(i))
        scalar = scifort_anglit_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('anglit_logsf scalar', expected(i), scalar)
    end do
    call scifort_anglit_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('anglit_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = anglit_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_anglit_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('anglit_logsf elementwise')
    ! anglit_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = anglit_ppf(x(i), locations(i), scales(i))
        scalar = scifort_anglit_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('anglit_ppf scalar', expected(i), scalar)
    end do
    call scifort_anglit_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('anglit_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = anglit_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_anglit_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('anglit_ppf elementwise')
    ! anglit_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = anglit_isf(x(i), locations(i), scales(i))
        scalar = scifort_anglit_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('anglit_isf scalar', expected(i), scalar)
    end do
    call scifort_anglit_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('anglit_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = anglit_isf(x(i), locations(i), scales(i))
    end do
    call scifort_anglit_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('anglit_isf elementwise')
    ! moyal_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = moyal_pdf(x(i), locations(i), scales(i))
        scalar = scifort_moyal_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('moyal_pdf scalar', expected(i), scalar)
    end do
    call scifort_moyal_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('moyal_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = moyal_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_moyal_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('moyal_pdf elementwise')
    ! moyal_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = moyal_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_moyal_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('moyal_logpdf scalar', expected(i), scalar)
    end do
    call scifort_moyal_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('moyal_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = moyal_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_moyal_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('moyal_logpdf elementwise')
    ! moyal_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = moyal_cdf(x(i), locations(i), scales(i))
        scalar = scifort_moyal_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('moyal_cdf scalar', expected(i), scalar)
    end do
    call scifort_moyal_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('moyal_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = moyal_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_moyal_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('moyal_cdf elementwise')
    ! moyal_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = moyal_sf(x(i), locations(i), scales(i))
        scalar = scifort_moyal_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('moyal_sf scalar', expected(i), scalar)
    end do
    call scifort_moyal_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('moyal_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = moyal_sf(x(i), locations(i), scales(i))
    end do
    call scifort_moyal_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('moyal_sf elementwise')
    ! moyal_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = moyal_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_moyal_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('moyal_logcdf scalar', expected(i), scalar)
    end do
    call scifort_moyal_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('moyal_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = moyal_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_moyal_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('moyal_logcdf elementwise')
    ! moyal_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = moyal_logsf(x(i), locations(i), scales(i))
        scalar = scifort_moyal_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('moyal_logsf scalar', expected(i), scalar)
    end do
    call scifort_moyal_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('moyal_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = moyal_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_moyal_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('moyal_logsf elementwise')
    ! moyal_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = moyal_ppf(x(i), locations(i), scales(i))
        scalar = scifort_moyal_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('moyal_ppf scalar', expected(i), scalar)
    end do
    call scifort_moyal_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('moyal_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = moyal_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_moyal_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('moyal_ppf elementwise')
    ! moyal_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = moyal_isf(x(i), locations(i), scales(i))
        scalar = scifort_moyal_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('moyal_isf scalar', expected(i), scalar)
    end do
    call scifort_moyal_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('moyal_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = moyal_isf(x(i), locations(i), scales(i))
    end do
    call scifort_moyal_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('moyal_isf elementwise')
    ! hypsecant_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = hypsecant_pdf(x(i), locations(i), scales(i))
        scalar = scifort_hypsecant_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('hypsecant_pdf scalar', expected(i), scalar)
    end do
    call scifort_hypsecant_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('hypsecant_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = hypsecant_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_hypsecant_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('hypsecant_pdf elementwise')
    ! hypsecant_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = hypsecant_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_hypsecant_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('hypsecant_logpdf scalar', expected(i), scalar)
    end do
    call scifort_hypsecant_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('hypsecant_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = hypsecant_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_hypsecant_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('hypsecant_logpdf elementwise')
    ! hypsecant_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = hypsecant_cdf(x(i), locations(i), scales(i))
        scalar = scifort_hypsecant_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('hypsecant_cdf scalar', expected(i), scalar)
    end do
    call scifort_hypsecant_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('hypsecant_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = hypsecant_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_hypsecant_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('hypsecant_cdf elementwise')
    ! hypsecant_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = hypsecant_sf(x(i), locations(i), scales(i))
        scalar = scifort_hypsecant_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('hypsecant_sf scalar', expected(i), scalar)
    end do
    call scifort_hypsecant_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('hypsecant_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = hypsecant_sf(x(i), locations(i), scales(i))
    end do
    call scifort_hypsecant_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('hypsecant_sf elementwise')
    ! hypsecant_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = hypsecant_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_hypsecant_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('hypsecant_logcdf scalar', expected(i), scalar)
    end do
    call scifort_hypsecant_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('hypsecant_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = hypsecant_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_hypsecant_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('hypsecant_logcdf elementwise')
    ! hypsecant_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = hypsecant_logsf(x(i), locations(i), scales(i))
        scalar = scifort_hypsecant_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('hypsecant_logsf scalar', expected(i), scalar)
    end do
    call scifort_hypsecant_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('hypsecant_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = hypsecant_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_hypsecant_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('hypsecant_logsf elementwise')
    ! hypsecant_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = hypsecant_ppf(x(i), locations(i), scales(i))
        scalar = scifort_hypsecant_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('hypsecant_ppf scalar', expected(i), scalar)
    end do
    call scifort_hypsecant_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('hypsecant_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = hypsecant_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_hypsecant_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('hypsecant_ppf elementwise')
    ! hypsecant_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = hypsecant_isf(x(i), locations(i), scales(i))
        scalar = scifort_hypsecant_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('hypsecant_isf scalar', expected(i), scalar)
    end do
    call scifort_hypsecant_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('hypsecant_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = hypsecant_isf(x(i), locations(i), scales(i))
    end do
    call scifort_hypsecant_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('hypsecant_isf elementwise')
    ! halflogistic_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halflogistic_pdf(x(i), locations(i), scales(i))
        scalar = scifort_halflogistic_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halflogistic_pdf scalar', expected(i), scalar)
    end do
    call scifort_halflogistic_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halflogistic_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halflogistic_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_halflogistic_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halflogistic_pdf elementwise')
    ! halflogistic_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halflogistic_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_halflogistic_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halflogistic_logpdf scalar', expected(i), scalar)
    end do
    call scifort_halflogistic_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halflogistic_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halflogistic_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_halflogistic_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halflogistic_logpdf elementwise')
    ! halflogistic_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halflogistic_cdf(x(i), locations(i), scales(i))
        scalar = scifort_halflogistic_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halflogistic_cdf scalar', expected(i), scalar)
    end do
    call scifort_halflogistic_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halflogistic_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halflogistic_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_halflogistic_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halflogistic_cdf elementwise')
    ! halflogistic_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halflogistic_sf(x(i), locations(i), scales(i))
        scalar = scifort_halflogistic_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halflogistic_sf scalar', expected(i), scalar)
    end do
    call scifort_halflogistic_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halflogistic_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halflogistic_sf(x(i), locations(i), scales(i))
    end do
    call scifort_halflogistic_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halflogistic_sf elementwise')
    ! halflogistic_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halflogistic_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_halflogistic_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halflogistic_logcdf scalar', expected(i), scalar)
    end do
    call scifort_halflogistic_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halflogistic_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halflogistic_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_halflogistic_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halflogistic_logcdf elementwise')
    ! halflogistic_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halflogistic_logsf(x(i), locations(i), scales(i))
        scalar = scifort_halflogistic_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halflogistic_logsf scalar', expected(i), scalar)
    end do
    call scifort_halflogistic_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halflogistic_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halflogistic_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_halflogistic_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halflogistic_logsf elementwise')
    ! halflogistic_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halflogistic_ppf(x(i), locations(i), scales(i))
        scalar = scifort_halflogistic_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halflogistic_ppf scalar', expected(i), scalar)
    end do
    call scifort_halflogistic_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halflogistic_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halflogistic_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_halflogistic_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halflogistic_ppf elementwise')
    ! halflogistic_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = halflogistic_isf(x(i), locations(i), scales(i))
        scalar = scifort_halflogistic_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('halflogistic_isf scalar', expected(i), scalar)
    end do
    call scifort_halflogistic_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('halflogistic_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = halflogistic_isf(x(i), locations(i), scales(i))
    end do
    call scifort_halflogistic_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('halflogistic_isf elementwise')
    ! levy_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_pdf(x(i), locations(i), scales(i))
        scalar = scifort_levy_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_pdf scalar', expected(i), scalar)
    end do
    call scifort_levy_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_pdf elementwise')
    ! levy_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_levy_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_logpdf scalar', expected(i), scalar)
    end do
    call scifort_levy_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_logpdf elementwise')
    ! levy_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_cdf(x(i), locations(i), scales(i))
        scalar = scifort_levy_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_cdf scalar', expected(i), scalar)
    end do
    call scifort_levy_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_cdf elementwise')
    ! levy_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_sf(x(i), locations(i), scales(i))
        scalar = scifort_levy_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_sf scalar', expected(i), scalar)
    end do
    call scifort_levy_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_sf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_sf elementwise')
    ! levy_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_levy_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_logcdf scalar', expected(i), scalar)
    end do
    call scifort_levy_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_logcdf elementwise')
    ! levy_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_logsf(x(i), locations(i), scales(i))
        scalar = scifort_levy_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_logsf scalar', expected(i), scalar)
    end do
    call scifort_levy_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_logsf elementwise')
    ! levy_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_ppf(x(i), locations(i), scales(i))
        scalar = scifort_levy_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_ppf scalar', expected(i), scalar)
    end do
    call scifort_levy_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_ppf elementwise')
    ! levy_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_isf(x(i), locations(i), scales(i))
        scalar = scifort_levy_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_isf scalar', expected(i), scalar)
    end do
    call scifort_levy_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_isf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_isf elementwise')
    ! wald_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = wald_pdf(x(i), locations(i), scales(i))
        scalar = scifort_wald_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('wald_pdf scalar', expected(i), scalar)
    end do
    call scifort_wald_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wald_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = wald_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_wald_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('wald_pdf elementwise')
    ! wald_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = wald_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_wald_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('wald_logpdf scalar', expected(i), scalar)
    end do
    call scifort_wald_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wald_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = wald_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_wald_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('wald_logpdf elementwise')
    ! wald_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = wald_cdf(x(i), locations(i), scales(i))
        scalar = scifort_wald_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('wald_cdf scalar', expected(i), scalar)
    end do
    call scifort_wald_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wald_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = wald_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_wald_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('wald_cdf elementwise')
    ! wald_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = wald_sf(x(i), locations(i), scales(i))
        scalar = scifort_wald_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('wald_sf scalar', expected(i), scalar)
    end do
    call scifort_wald_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wald_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = wald_sf(x(i), locations(i), scales(i))
    end do
    call scifort_wald_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('wald_sf elementwise')
    ! wald_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = wald_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_wald_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('wald_logcdf scalar', expected(i), scalar)
    end do
    call scifort_wald_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wald_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = wald_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_wald_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('wald_logcdf elementwise')
    ! wald_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = wald_logsf(x(i), locations(i), scales(i))
        scalar = scifort_wald_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('wald_logsf scalar', expected(i), scalar)
    end do
    call scifort_wald_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wald_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = wald_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_wald_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('wald_logsf elementwise')
    ! wald_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = wald_ppf(x(i), locations(i), scales(i))
        scalar = scifort_wald_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('wald_ppf scalar', expected(i), scalar)
    end do
    call scifort_wald_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wald_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = wald_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_wald_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('wald_ppf elementwise')
    ! wald_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = wald_isf(x(i), locations(i), scales(i))
        scalar = scifort_wald_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('wald_isf scalar', expected(i), scalar)
    end do
    call scifort_wald_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('wald_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = wald_isf(x(i), locations(i), scales(i))
    end do
    call scifort_wald_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('wald_isf elementwise')
    ! levy_l_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_l_pdf(x(i), locations(i), scales(i))
        scalar = scifort_levy_l_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_l_pdf scalar', expected(i), scalar)
    end do
    call scifort_levy_l_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_l_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_l_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_l_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_l_pdf elementwise')
    ! levy_l_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_l_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_levy_l_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_l_logpdf scalar', expected(i), scalar)
    end do
    call scifort_levy_l_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_l_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_l_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_l_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_l_logpdf elementwise')
    ! levy_l_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_l_cdf(x(i), locations(i), scales(i))
        scalar = scifort_levy_l_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_l_cdf scalar', expected(i), scalar)
    end do
    call scifort_levy_l_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_l_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_l_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_l_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_l_cdf elementwise')
    ! levy_l_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_l_sf(x(i), locations(i), scales(i))
        scalar = scifort_levy_l_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_l_sf scalar', expected(i), scalar)
    end do
    call scifort_levy_l_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_l_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_l_sf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_l_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_l_sf elementwise')
    ! levy_l_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_l_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_levy_l_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_l_logcdf scalar', expected(i), scalar)
    end do
    call scifort_levy_l_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_l_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_l_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_l_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_l_logcdf elementwise')
    ! levy_l_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_l_logsf(x(i), locations(i), scales(i))
        scalar = scifort_levy_l_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_l_logsf scalar', expected(i), scalar)
    end do
    call scifort_levy_l_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_l_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_l_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_l_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_l_logsf elementwise')
    ! levy_l_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_l_ppf(x(i), locations(i), scales(i))
        scalar = scifort_levy_l_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_l_ppf scalar', expected(i), scalar)
    end do
    call scifort_levy_l_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_l_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_l_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_l_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_l_ppf elementwise')
    ! levy_l_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = levy_l_isf(x(i), locations(i), scales(i))
        scalar = scifort_levy_l_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('levy_l_isf scalar', expected(i), scalar)
    end do
    call scifort_levy_l_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('levy_l_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = levy_l_isf(x(i), locations(i), scales(i))
    end do
    call scifort_levy_l_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('levy_l_isf elementwise')
    ! gibrat_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gibrat_pdf(x(i), locations(i), scales(i))
        scalar = scifort_gibrat_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gibrat_pdf scalar', expected(i), scalar)
    end do
    call scifort_gibrat_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gibrat_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gibrat_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_gibrat_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gibrat_pdf elementwise')
    ! gibrat_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gibrat_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_gibrat_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gibrat_logpdf scalar', expected(i), scalar)
    end do
    call scifort_gibrat_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gibrat_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gibrat_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_gibrat_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gibrat_logpdf elementwise')
    ! gibrat_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gibrat_cdf(x(i), locations(i), scales(i))
        scalar = scifort_gibrat_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gibrat_cdf scalar', expected(i), scalar)
    end do
    call scifort_gibrat_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gibrat_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gibrat_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_gibrat_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gibrat_cdf elementwise')
    ! gibrat_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gibrat_sf(x(i), locations(i), scales(i))
        scalar = scifort_gibrat_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gibrat_sf scalar', expected(i), scalar)
    end do
    call scifort_gibrat_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gibrat_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gibrat_sf(x(i), locations(i), scales(i))
    end do
    call scifort_gibrat_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gibrat_sf elementwise')
    ! gibrat_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gibrat_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_gibrat_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gibrat_logcdf scalar', expected(i), scalar)
    end do
    call scifort_gibrat_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gibrat_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gibrat_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_gibrat_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gibrat_logcdf elementwise')
    ! gibrat_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gibrat_logsf(x(i), locations(i), scales(i))
        scalar = scifort_gibrat_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gibrat_logsf scalar', expected(i), scalar)
    end do
    call scifort_gibrat_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gibrat_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gibrat_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_gibrat_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gibrat_logsf elementwise')
    ! gibrat_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gibrat_ppf(x(i), locations(i), scales(i))
        scalar = scifort_gibrat_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gibrat_ppf scalar', expected(i), scalar)
    end do
    call scifort_gibrat_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gibrat_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gibrat_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_gibrat_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gibrat_ppf elementwise')
    ! gibrat_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = gibrat_isf(x(i), locations(i), scales(i))
        scalar = scifort_gibrat_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('gibrat_isf scalar', expected(i), scalar)
    end do
    call scifort_gibrat_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('gibrat_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = gibrat_isf(x(i), locations(i), scales(i))
    end do
    call scifort_gibrat_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('gibrat_isf elementwise')
    ! kstwobign_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = kstwobign_pdf(x(i), locations(i), scales(i))
        scalar = scifort_kstwobign_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('kstwobign_pdf scalar', expected(i), scalar)
    end do
    call scifort_kstwobign_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwobign_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = kstwobign_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_kstwobign_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('kstwobign_pdf elementwise')
    ! kstwobign_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = kstwobign_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_kstwobign_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('kstwobign_logpdf scalar', expected(i), scalar)
    end do
    call scifort_kstwobign_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwobign_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = kstwobign_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_kstwobign_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('kstwobign_logpdf elementwise')
    ! kstwobign_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = kstwobign_cdf(x(i), locations(i), scales(i))
        scalar = scifort_kstwobign_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('kstwobign_cdf scalar', expected(i), scalar)
    end do
    call scifort_kstwobign_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwobign_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = kstwobign_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_kstwobign_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('kstwobign_cdf elementwise')
    ! kstwobign_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = kstwobign_sf(x(i), locations(i), scales(i))
        scalar = scifort_kstwobign_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('kstwobign_sf scalar', expected(i), scalar)
    end do
    call scifort_kstwobign_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwobign_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = kstwobign_sf(x(i), locations(i), scales(i))
    end do
    call scifort_kstwobign_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('kstwobign_sf elementwise')
    ! kstwobign_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = kstwobign_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_kstwobign_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('kstwobign_logcdf scalar', expected(i), scalar)
    end do
    call scifort_kstwobign_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwobign_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = kstwobign_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_kstwobign_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('kstwobign_logcdf elementwise')
    ! kstwobign_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = kstwobign_logsf(x(i), locations(i), scales(i))
        scalar = scifort_kstwobign_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('kstwobign_logsf scalar', expected(i), scalar)
    end do
    call scifort_kstwobign_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwobign_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = kstwobign_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_kstwobign_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('kstwobign_logsf elementwise')
    ! kstwobign_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = kstwobign_ppf(x(i), locations(i), scales(i))
        scalar = scifort_kstwobign_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('kstwobign_ppf scalar', expected(i), scalar)
    end do
    call scifort_kstwobign_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwobign_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = kstwobign_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_kstwobign_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('kstwobign_ppf elementwise')
    ! kstwobign_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = kstwobign_isf(x(i), locations(i), scales(i))
        scalar = scifort_kstwobign_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('kstwobign_isf scalar', expected(i), scalar)
    end do
    call scifort_kstwobign_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('kstwobign_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = kstwobign_isf(x(i), locations(i), scales(i))
    end do
    call scifort_kstwobign_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('kstwobign_isf elementwise')
    ! landau_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = landau_pdf(x(i), locations(i), scales(i))
        scalar = scifort_landau_pdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('landau_pdf scalar', expected(i), scalar)
    end do
    call scifort_landau_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('landau_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = landau_pdf(x(i), locations(i), scales(i))
    end do
    call scifort_landau_pdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('landau_pdf elementwise')
    ! landau_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = landau_logpdf(x(i), locations(i), scales(i))
        scalar = scifort_landau_logpdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('landau_logpdf scalar', expected(i), scalar)
    end do
    call scifort_landau_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('landau_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = landau_logpdf(x(i), locations(i), scales(i))
    end do
    call scifort_landau_logpdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('landau_logpdf elementwise')
    ! landau_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = landau_cdf(x(i), locations(i), scales(i))
        scalar = scifort_landau_cdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('landau_cdf scalar', expected(i), scalar)
    end do
    call scifort_landau_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('landau_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = landau_cdf(x(i), locations(i), scales(i))
    end do
    call scifort_landau_cdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('landau_cdf elementwise')
    ! landau_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = landau_sf(x(i), locations(i), scales(i))
        scalar = scifort_landau_sf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('landau_sf scalar', expected(i), scalar)
    end do
    call scifort_landau_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('landau_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = landau_sf(x(i), locations(i), scales(i))
    end do
    call scifort_landau_sf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('landau_sf elementwise')
    ! landau_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = landau_logcdf(x(i), locations(i), scales(i))
        scalar = scifort_landau_logcdf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('landau_logcdf scalar', expected(i), scalar)
    end do
    call scifort_landau_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('landau_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = landau_logcdf(x(i), locations(i), scales(i))
    end do
    call scifort_landau_logcdf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('landau_logcdf elementwise')
    ! landau_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = landau_logsf(x(i), locations(i), scales(i))
        scalar = scifort_landau_logsf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('landau_logsf scalar', expected(i), scalar)
    end do
    call scifort_landau_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('landau_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = landau_logsf(x(i), locations(i), scales(i))
    end do
    call scifort_landau_logsf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('landau_logsf elementwise')
    ! landau_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = landau_ppf(x(i), locations(i), scales(i))
        scalar = scifort_landau_ppf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('landau_ppf scalar', expected(i), scalar)
    end do
    call scifort_landau_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('landau_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = landau_ppf(x(i), locations(i), scales(i))
    end do
    call scifort_landau_ppf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('landau_ppf elementwise')
    ! landau_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    do i=1,8
        expected(i) = landau_isf(x(i), locations(i), scales(i))
        scalar = scifort_landau_isf_f64(x(i), 0.25_dp, 1.5_dp)
        call compare_one('landau_isf scalar', expected(i), scalar)
    end do
    call scifort_landau_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.25_dp, 1.5_dp, c_loc(actual), status)
    call compare('landau_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    do i=1,8
        expected(i) = landau_isf(x(i), locations(i), scales(i))
    end do
    call scifort_landau_isf_elementwise_f64( &
        8_c_size_t, x, locations, scales, actual, status)
    call compare('landau_isf elementwise')
    print '(a,i0)', 'location-scale probability native/C values: ', cases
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
end program test_location_scale_probability_c_api
