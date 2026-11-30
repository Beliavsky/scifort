! SPDX-License-Identifier: MIT
program test_multi_shape_probability_c_api
    use, intrinsic :: iso_c_binding, only : c_size_t, c_int, c_loc, c_double
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, &
        ieee_positive_inf, ieee_negative_inf, ieee_is_nan
    use scifort_kinds, only : dp
    use scifort_f_distribution, only : &
        f_pdf, &
        f_logpdf, &
        f_cdf, &
        f_sf, &
        f_logcdf, &
        f_logsf, &
        f_ppf, &
        f_isf
    use scifort_c_api_generated_f, only : &
        scifort_f_pdf_vec_f64, &
        scifort_f_pdf_elementwise_f64, &
        scifort_f_logpdf_f64, &
        scifort_f_logpdf_vec_f64, &
        scifort_f_logpdf_elementwise_f64, &
        scifort_f_cdf_vec_f64, &
        scifort_f_cdf_elementwise_f64, &
        scifort_f_sf_f64, &
        scifort_f_sf_vec_f64, &
        scifort_f_sf_elementwise_f64, &
        scifort_f_logcdf_f64, &
        scifort_f_logcdf_vec_f64, &
        scifort_f_logcdf_elementwise_f64, &
        scifort_f_logsf_f64, &
        scifort_f_logsf_vec_f64, &
        scifort_f_logsf_elementwise_f64, &
        scifort_f_ppf_vec_f64, &
        scifort_f_ppf_elementwise_f64, &
        scifort_f_isf_f64, &
        scifort_f_isf_vec_f64, &
        scifort_f_isf_elementwise_f64
    use scifort_betaprime, only : &
        betaprime_pdf, &
        betaprime_logpdf, &
        betaprime_cdf, &
        betaprime_sf, &
        betaprime_logcdf, &
        betaprime_logsf, &
        betaprime_ppf, &
        betaprime_isf
    use scifort_c_api_generated_betaprime, only : &
        scifort_betaprime_pdf_vec_f64, &
        scifort_betaprime_pdf_elementwise_f64, &
        scifort_betaprime_logpdf_f64, &
        scifort_betaprime_logpdf_vec_f64, &
        scifort_betaprime_logpdf_elementwise_f64, &
        scifort_betaprime_cdf_vec_f64, &
        scifort_betaprime_cdf_elementwise_f64, &
        scifort_betaprime_sf_f64, &
        scifort_betaprime_sf_vec_f64, &
        scifort_betaprime_sf_elementwise_f64, &
        scifort_betaprime_logcdf_f64, &
        scifort_betaprime_logcdf_vec_f64, &
        scifort_betaprime_logcdf_elementwise_f64, &
        scifort_betaprime_logsf_f64, &
        scifort_betaprime_logsf_vec_f64, &
        scifort_betaprime_logsf_elementwise_f64, &
        scifort_betaprime_ppf_vec_f64, &
        scifort_betaprime_ppf_elementwise_f64, &
        scifort_betaprime_isf_f64, &
        scifort_betaprime_isf_vec_f64, &
        scifort_betaprime_isf_elementwise_f64
    use scifort_burr12, only : &
        burr12_pdf, &
        burr12_logpdf, &
        burr12_cdf, &
        burr12_sf, &
        burr12_logcdf, &
        burr12_logsf, &
        burr12_ppf, &
        burr12_isf
    use scifort_c_api_generated_burr12, only : &
        scifort_burr12_pdf_vec_f64, &
        scifort_burr12_pdf_elementwise_f64, &
        scifort_burr12_logpdf_f64, &
        scifort_burr12_logpdf_vec_f64, &
        scifort_burr12_logpdf_elementwise_f64, &
        scifort_burr12_cdf_vec_f64, &
        scifort_burr12_cdf_elementwise_f64, &
        scifort_burr12_sf_f64, &
        scifort_burr12_sf_vec_f64, &
        scifort_burr12_sf_elementwise_f64, &
        scifort_burr12_logcdf_f64, &
        scifort_burr12_logcdf_vec_f64, &
        scifort_burr12_logcdf_elementwise_f64, &
        scifort_burr12_logsf_f64, &
        scifort_burr12_logsf_vec_f64, &
        scifort_burr12_logsf_elementwise_f64, &
        scifort_burr12_ppf_vec_f64, &
        scifort_burr12_ppf_elementwise_f64, &
        scifort_burr12_isf_f64, &
        scifort_burr12_isf_vec_f64, &
        scifort_burr12_isf_elementwise_f64
    use scifort_exponweib, only : &
        exponweib_pdf, &
        exponweib_logpdf, &
        exponweib_cdf, &
        exponweib_sf, &
        exponweib_logcdf, &
        exponweib_logsf, &
        exponweib_ppf, &
        exponweib_isf
    use scifort_c_api_generated_exponweib, only : &
        scifort_exponweib_pdf_vec_f64, &
        scifort_exponweib_pdf_elementwise_f64, &
        scifort_exponweib_logpdf_f64, &
        scifort_exponweib_logpdf_vec_f64, &
        scifort_exponweib_logpdf_elementwise_f64, &
        scifort_exponweib_cdf_vec_f64, &
        scifort_exponweib_cdf_elementwise_f64, &
        scifort_exponweib_sf_f64, &
        scifort_exponweib_sf_vec_f64, &
        scifort_exponweib_sf_elementwise_f64, &
        scifort_exponweib_logcdf_f64, &
        scifort_exponweib_logcdf_vec_f64, &
        scifort_exponweib_logcdf_elementwise_f64, &
        scifort_exponweib_logsf_f64, &
        scifort_exponweib_logsf_vec_f64, &
        scifort_exponweib_logsf_elementwise_f64, &
        scifort_exponweib_ppf_vec_f64, &
        scifort_exponweib_ppf_elementwise_f64, &
        scifort_exponweib_isf_f64, &
        scifort_exponweib_isf_vec_f64, &
        scifort_exponweib_isf_elementwise_f64
    use scifort_powerlognorm, only : &
        powerlognorm_pdf, &
        powerlognorm_logpdf, &
        powerlognorm_cdf, &
        powerlognorm_sf, &
        powerlognorm_logcdf, &
        powerlognorm_logsf, &
        powerlognorm_ppf, &
        powerlognorm_isf
    use scifort_c_api_generated_powerlognorm, only : &
        scifort_powerlognorm_pdf_vec_f64, &
        scifort_powerlognorm_pdf_elementwise_f64, &
        scifort_powerlognorm_logpdf_f64, &
        scifort_powerlognorm_logpdf_vec_f64, &
        scifort_powerlognorm_logpdf_elementwise_f64, &
        scifort_powerlognorm_cdf_vec_f64, &
        scifort_powerlognorm_cdf_elementwise_f64, &
        scifort_powerlognorm_sf_f64, &
        scifort_powerlognorm_sf_vec_f64, &
        scifort_powerlognorm_sf_elementwise_f64, &
        scifort_powerlognorm_logcdf_f64, &
        scifort_powerlognorm_logcdf_vec_f64, &
        scifort_powerlognorm_logcdf_elementwise_f64, &
        scifort_powerlognorm_logsf_f64, &
        scifort_powerlognorm_logsf_vec_f64, &
        scifort_powerlognorm_logsf_elementwise_f64, &
        scifort_powerlognorm_ppf_vec_f64, &
        scifort_powerlognorm_ppf_elementwise_f64, &
        scifort_powerlognorm_isf_f64, &
        scifort_powerlognorm_isf_vec_f64, &
        scifort_powerlognorm_isf_elementwise_f64
    use scifort_truncnorm, only : &
        truncnorm_pdf, &
        truncnorm_logpdf, &
        truncnorm_cdf, &
        truncnorm_sf, &
        truncnorm_logcdf, &
        truncnorm_logsf, &
        truncnorm_ppf, &
        truncnorm_isf
    use scifort_c_api_generated_truncnorm, only : &
        scifort_truncnorm_pdf_vec_f64, &
        scifort_truncnorm_pdf_elementwise_f64, &
        scifort_truncnorm_logpdf_f64, &
        scifort_truncnorm_logpdf_vec_f64, &
        scifort_truncnorm_logpdf_elementwise_f64, &
        scifort_truncnorm_cdf_vec_f64, &
        scifort_truncnorm_cdf_elementwise_f64, &
        scifort_truncnorm_sf_f64, &
        scifort_truncnorm_sf_vec_f64, &
        scifort_truncnorm_sf_elementwise_f64, &
        scifort_truncnorm_logcdf_f64, &
        scifort_truncnorm_logcdf_vec_f64, &
        scifort_truncnorm_logcdf_elementwise_f64, &
        scifort_truncnorm_logsf_f64, &
        scifort_truncnorm_logsf_vec_f64, &
        scifort_truncnorm_logsf_elementwise_f64, &
        scifort_truncnorm_ppf_vec_f64, &
        scifort_truncnorm_ppf_elementwise_f64, &
        scifort_truncnorm_isf_f64, &
        scifort_truncnorm_isf_vec_f64, &
        scifort_truncnorm_isf_elementwise_f64
    use scifort_loguniform, only : &
        loguniform_pdf, &
        loguniform_logpdf, &
        loguniform_cdf, &
        loguniform_sf, &
        loguniform_logcdf, &
        loguniform_logsf, &
        loguniform_ppf, &
        loguniform_isf
    use scifort_c_api_generated_loguniform, only : &
        scifort_loguniform_pdf_vec_f64, &
        scifort_loguniform_pdf_elementwise_f64, &
        scifort_loguniform_logpdf_f64, &
        scifort_loguniform_logpdf_vec_f64, &
        scifort_loguniform_logpdf_elementwise_f64, &
        scifort_loguniform_cdf_vec_f64, &
        scifort_loguniform_cdf_elementwise_f64, &
        scifort_loguniform_sf_f64, &
        scifort_loguniform_sf_vec_f64, &
        scifort_loguniform_sf_elementwise_f64, &
        scifort_loguniform_logcdf_f64, &
        scifort_loguniform_logcdf_vec_f64, &
        scifort_loguniform_logcdf_elementwise_f64, &
        scifort_loguniform_logsf_f64, &
        scifort_loguniform_logsf_vec_f64, &
        scifort_loguniform_logsf_elementwise_f64, &
        scifort_loguniform_ppf_vec_f64, &
        scifort_loguniform_ppf_elementwise_f64, &
        scifort_loguniform_isf_f64, &
        scifort_loguniform_isf_vec_f64, &
        scifort_loguniform_isf_elementwise_f64
    use scifort_truncpareto, only : &
        truncpareto_pdf, &
        truncpareto_logpdf, &
        truncpareto_cdf, &
        truncpareto_sf, &
        truncpareto_logcdf, &
        truncpareto_logsf, &
        truncpareto_ppf, &
        truncpareto_isf
    use scifort_c_api_generated_truncpareto, only : &
        scifort_truncpareto_pdf_vec_f64, &
        scifort_truncpareto_pdf_elementwise_f64, &
        scifort_truncpareto_logpdf_f64, &
        scifort_truncpareto_logpdf_vec_f64, &
        scifort_truncpareto_logpdf_elementwise_f64, &
        scifort_truncpareto_cdf_vec_f64, &
        scifort_truncpareto_cdf_elementwise_f64, &
        scifort_truncpareto_sf_f64, &
        scifort_truncpareto_sf_vec_f64, &
        scifort_truncpareto_sf_elementwise_f64, &
        scifort_truncpareto_logcdf_f64, &
        scifort_truncpareto_logcdf_vec_f64, &
        scifort_truncpareto_logcdf_elementwise_f64, &
        scifort_truncpareto_logsf_f64, &
        scifort_truncpareto_logsf_vec_f64, &
        scifort_truncpareto_logsf_elementwise_f64, &
        scifort_truncpareto_ppf_vec_f64, &
        scifort_truncpareto_ppf_elementwise_f64, &
        scifort_truncpareto_isf_f64, &
        scifort_truncpareto_isf_vec_f64, &
        scifort_truncpareto_isf_elementwise_f64
    use scifort_johnsonsb, only : &
        johnsonsb_pdf, &
        johnsonsb_logpdf, &
        johnsonsb_cdf, &
        johnsonsb_sf, &
        johnsonsb_logcdf, &
        johnsonsb_logsf, &
        johnsonsb_ppf, &
        johnsonsb_isf
    use scifort_c_api_generated_johnsonsb, only : &
        scifort_johnsonsb_pdf_vec_f64, &
        scifort_johnsonsb_pdf_elementwise_f64, &
        scifort_johnsonsb_logpdf_f64, &
        scifort_johnsonsb_logpdf_vec_f64, &
        scifort_johnsonsb_logpdf_elementwise_f64, &
        scifort_johnsonsb_cdf_vec_f64, &
        scifort_johnsonsb_cdf_elementwise_f64, &
        scifort_johnsonsb_sf_f64, &
        scifort_johnsonsb_sf_vec_f64, &
        scifort_johnsonsb_sf_elementwise_f64, &
        scifort_johnsonsb_logcdf_f64, &
        scifort_johnsonsb_logcdf_vec_f64, &
        scifort_johnsonsb_logcdf_elementwise_f64, &
        scifort_johnsonsb_logsf_f64, &
        scifort_johnsonsb_logsf_vec_f64, &
        scifort_johnsonsb_logsf_elementwise_f64, &
        scifort_johnsonsb_ppf_vec_f64, &
        scifort_johnsonsb_ppf_elementwise_f64, &
        scifort_johnsonsb_isf_f64, &
        scifort_johnsonsb_isf_vec_f64, &
        scifort_johnsonsb_isf_elementwise_f64
    use scifort_johnsonsu, only : &
        johnsonsu_pdf, &
        johnsonsu_logpdf, &
        johnsonsu_cdf, &
        johnsonsu_sf, &
        johnsonsu_logcdf, &
        johnsonsu_logsf, &
        johnsonsu_ppf, &
        johnsonsu_isf
    use scifort_c_api_generated_johnsonsu, only : &
        scifort_johnsonsu_pdf_vec_f64, &
        scifort_johnsonsu_pdf_elementwise_f64, &
        scifort_johnsonsu_logpdf_f64, &
        scifort_johnsonsu_logpdf_vec_f64, &
        scifort_johnsonsu_logpdf_elementwise_f64, &
        scifort_johnsonsu_cdf_vec_f64, &
        scifort_johnsonsu_cdf_elementwise_f64, &
        scifort_johnsonsu_sf_f64, &
        scifort_johnsonsu_sf_vec_f64, &
        scifort_johnsonsu_sf_elementwise_f64, &
        scifort_johnsonsu_logcdf_f64, &
        scifort_johnsonsu_logcdf_vec_f64, &
        scifort_johnsonsu_logcdf_elementwise_f64, &
        scifort_johnsonsu_logsf_f64, &
        scifort_johnsonsu_logsf_vec_f64, &
        scifort_johnsonsu_logsf_elementwise_f64, &
        scifort_johnsonsu_ppf_vec_f64, &
        scifort_johnsonsu_ppf_elementwise_f64, &
        scifort_johnsonsu_isf_f64, &
        scifort_johnsonsu_isf_vec_f64, &
        scifort_johnsonsu_isf_elementwise_f64
    use scifort_trapezoid, only : &
        trapezoid_pdf, &
        trapezoid_logpdf, &
        trapezoid_cdf, &
        trapezoid_sf, &
        trapezoid_logcdf, &
        trapezoid_logsf, &
        trapezoid_ppf, &
        trapezoid_isf
    use scifort_c_api_generated_trapezoid, only : &
        scifort_trapezoid_pdf_vec_f64, &
        scifort_trapezoid_pdf_elementwise_f64, &
        scifort_trapezoid_logpdf_f64, &
        scifort_trapezoid_logpdf_vec_f64, &
        scifort_trapezoid_logpdf_elementwise_f64, &
        scifort_trapezoid_cdf_vec_f64, &
        scifort_trapezoid_cdf_elementwise_f64, &
        scifort_trapezoid_sf_f64, &
        scifort_trapezoid_sf_vec_f64, &
        scifort_trapezoid_sf_elementwise_f64, &
        scifort_trapezoid_logcdf_f64, &
        scifort_trapezoid_logcdf_vec_f64, &
        scifort_trapezoid_logcdf_elementwise_f64, &
        scifort_trapezoid_logsf_f64, &
        scifort_trapezoid_logsf_vec_f64, &
        scifort_trapezoid_logsf_elementwise_f64, &
        scifort_trapezoid_ppf_vec_f64, &
        scifort_trapezoid_ppf_elementwise_f64, &
        scifort_trapezoid_isf_f64, &
        scifort_trapezoid_isf_vec_f64, &
        scifort_trapezoid_isf_elementwise_f64
    use scifort_burr, only : &
        burr_pdf, &
        burr_logpdf, &
        burr_cdf, &
        burr_sf, &
        burr_logcdf, &
        burr_logsf, &
        burr_ppf, &
        burr_isf
    use scifort_c_api_generated_burr, only : &
        scifort_burr_pdf_vec_f64, &
        scifort_burr_pdf_elementwise_f64, &
        scifort_burr_logpdf_f64, &
        scifort_burr_logpdf_vec_f64, &
        scifort_burr_logpdf_elementwise_f64, &
        scifort_burr_cdf_vec_f64, &
        scifort_burr_cdf_elementwise_f64, &
        scifort_burr_sf_f64, &
        scifort_burr_sf_vec_f64, &
        scifort_burr_sf_elementwise_f64, &
        scifort_burr_logcdf_f64, &
        scifort_burr_logcdf_vec_f64, &
        scifort_burr_logcdf_elementwise_f64, &
        scifort_burr_logsf_f64, &
        scifort_burr_logsf_vec_f64, &
        scifort_burr_logsf_elementwise_f64, &
        scifort_burr_ppf_vec_f64, &
        scifort_burr_ppf_elementwise_f64, &
        scifort_burr_isf_f64, &
        scifort_burr_isf_vec_f64, &
        scifort_burr_isf_elementwise_f64
    use scifort_mielke, only : &
        mielke_pdf, &
        mielke_logpdf, &
        mielke_cdf, &
        mielke_sf, &
        mielke_logcdf, &
        mielke_logsf, &
        mielke_ppf, &
        mielke_isf
    use scifort_c_api_generated_mielke, only : &
        scifort_mielke_pdf_vec_f64, &
        scifort_mielke_pdf_elementwise_f64, &
        scifort_mielke_logpdf_f64, &
        scifort_mielke_logpdf_vec_f64, &
        scifort_mielke_logpdf_elementwise_f64, &
        scifort_mielke_cdf_vec_f64, &
        scifort_mielke_cdf_elementwise_f64, &
        scifort_mielke_sf_f64, &
        scifort_mielke_sf_vec_f64, &
        scifort_mielke_sf_elementwise_f64, &
        scifort_mielke_logcdf_f64, &
        scifort_mielke_logcdf_vec_f64, &
        scifort_mielke_logcdf_elementwise_f64, &
        scifort_mielke_logsf_f64, &
        scifort_mielke_logsf_vec_f64, &
        scifort_mielke_logsf_elementwise_f64, &
        scifort_mielke_ppf_vec_f64, &
        scifort_mielke_ppf_elementwise_f64, &
        scifort_mielke_isf_f64, &
        scifort_mielke_isf_vec_f64, &
        scifort_mielke_isf_elementwise_f64
    use scifort_kappa4, only : &
        kappa4_pdf, &
        kappa4_logpdf, &
        kappa4_cdf, &
        kappa4_sf, &
        kappa4_logcdf, &
        kappa4_logsf, &
        kappa4_ppf, &
        kappa4_isf
    use scifort_c_api_generated_kappa4, only : &
        scifort_kappa4_pdf_vec_f64, &
        scifort_kappa4_pdf_elementwise_f64, &
        scifort_kappa4_logpdf_f64, &
        scifort_kappa4_logpdf_vec_f64, &
        scifort_kappa4_logpdf_elementwise_f64, &
        scifort_kappa4_cdf_vec_f64, &
        scifort_kappa4_cdf_elementwise_f64, &
        scifort_kappa4_sf_f64, &
        scifort_kappa4_sf_vec_f64, &
        scifort_kappa4_sf_elementwise_f64, &
        scifort_kappa4_logcdf_f64, &
        scifort_kappa4_logcdf_vec_f64, &
        scifort_kappa4_logcdf_elementwise_f64, &
        scifort_kappa4_logsf_f64, &
        scifort_kappa4_logsf_vec_f64, &
        scifort_kappa4_logsf_elementwise_f64, &
        scifort_kappa4_ppf_vec_f64, &
        scifort_kappa4_ppf_elementwise_f64, &
        scifort_kappa4_isf_f64, &
        scifort_kappa4_isf_vec_f64, &
        scifort_kappa4_isf_elementwise_f64
    use scifort_truncweibull_min, only : &
        truncweibull_min_pdf, &
        truncweibull_min_logpdf, &
        truncweibull_min_cdf, &
        truncweibull_min_sf, &
        truncweibull_min_logcdf, &
        truncweibull_min_logsf, &
        truncweibull_min_ppf, &
        truncweibull_min_isf
    use scifort_c_api_generated_truncweibull_min, only : &
        scifort_truncweibull_min_pdf_vec_f64, &
        scifort_truncweibull_min_pdf_elementwise_f64, &
        scifort_truncweibull_min_logpdf_f64, &
        scifort_truncweibull_min_logpdf_vec_f64, &
        scifort_truncweibull_min_logpdf_elementwise_f64, &
        scifort_truncweibull_min_cdf_vec_f64, &
        scifort_truncweibull_min_cdf_elementwise_f64, &
        scifort_truncweibull_min_sf_f64, &
        scifort_truncweibull_min_sf_vec_f64, &
        scifort_truncweibull_min_sf_elementwise_f64, &
        scifort_truncweibull_min_logcdf_f64, &
        scifort_truncweibull_min_logcdf_vec_f64, &
        scifort_truncweibull_min_logcdf_elementwise_f64, &
        scifort_truncweibull_min_logsf_f64, &
        scifort_truncweibull_min_logsf_vec_f64, &
        scifort_truncweibull_min_logsf_elementwise_f64, &
        scifort_truncweibull_min_ppf_vec_f64, &
        scifort_truncweibull_min_ppf_elementwise_f64, &
        scifort_truncweibull_min_isf_f64, &
        scifort_truncweibull_min_isf_vec_f64, &
        scifort_truncweibull_min_isf_elementwise_f64
    use scifort_gengamma, only : &
        gengamma_pdf, &
        gengamma_logpdf, &
        gengamma_cdf, &
        gengamma_sf, &
        gengamma_logcdf, &
        gengamma_logsf, &
        gengamma_ppf, &
        gengamma_isf
    use scifort_c_api_generated_gengamma, only : &
        scifort_gengamma_pdf_vec_f64, &
        scifort_gengamma_pdf_elementwise_f64, &
        scifort_gengamma_logpdf_f64, &
        scifort_gengamma_logpdf_vec_f64, &
        scifort_gengamma_logpdf_elementwise_f64, &
        scifort_gengamma_cdf_vec_f64, &
        scifort_gengamma_cdf_elementwise_f64, &
        scifort_gengamma_sf_f64, &
        scifort_gengamma_sf_vec_f64, &
        scifort_gengamma_sf_elementwise_f64, &
        scifort_gengamma_logcdf_f64, &
        scifort_gengamma_logcdf_vec_f64, &
        scifort_gengamma_logcdf_elementwise_f64, &
        scifort_gengamma_logsf_f64, &
        scifort_gengamma_logsf_vec_f64, &
        scifort_gengamma_logsf_elementwise_f64, &
        scifort_gengamma_ppf_vec_f64, &
        scifort_gengamma_ppf_elementwise_f64, &
        scifort_gengamma_isf_f64, &
        scifort_gengamma_isf_vec_f64, &
        scifort_gengamma_isf_elementwise_f64
    use scifort_crystalball, only : &
        crystalball_pdf, &
        crystalball_logpdf, &
        crystalball_cdf, &
        crystalball_sf, &
        crystalball_logcdf, &
        crystalball_logsf, &
        crystalball_ppf, &
        crystalball_isf
    use scifort_c_api_generated_crystalball, only : &
        scifort_crystalball_pdf_vec_f64, &
        scifort_crystalball_pdf_elementwise_f64, &
        scifort_crystalball_logpdf_f64, &
        scifort_crystalball_logpdf_vec_f64, &
        scifort_crystalball_logpdf_elementwise_f64, &
        scifort_crystalball_cdf_vec_f64, &
        scifort_crystalball_cdf_elementwise_f64, &
        scifort_crystalball_sf_f64, &
        scifort_crystalball_sf_vec_f64, &
        scifort_crystalball_sf_elementwise_f64, &
        scifort_crystalball_logcdf_f64, &
        scifort_crystalball_logcdf_vec_f64, &
        scifort_crystalball_logcdf_elementwise_f64, &
        scifort_crystalball_logsf_f64, &
        scifort_crystalball_logsf_vec_f64, &
        scifort_crystalball_logsf_elementwise_f64, &
        scifort_crystalball_ppf_vec_f64, &
        scifort_crystalball_ppf_elementwise_f64, &
        scifort_crystalball_isf_f64, &
        scifort_crystalball_isf_vec_f64, &
        scifort_crystalball_isf_elementwise_f64
    use scifort_jf_skew_t, only : &
        jf_skew_t_pdf, &
        jf_skew_t_logpdf, &
        jf_skew_t_cdf, &
        jf_skew_t_sf, &
        jf_skew_t_logcdf, &
        jf_skew_t_logsf, &
        jf_skew_t_ppf, &
        jf_skew_t_isf
    use scifort_c_api_generated_jf_skew_t, only : &
        scifort_jf_skew_t_pdf_vec_f64, &
        scifort_jf_skew_t_pdf_elementwise_f64, &
        scifort_jf_skew_t_logpdf_f64, &
        scifort_jf_skew_t_logpdf_vec_f64, &
        scifort_jf_skew_t_logpdf_elementwise_f64, &
        scifort_jf_skew_t_cdf_vec_f64, &
        scifort_jf_skew_t_cdf_elementwise_f64, &
        scifort_jf_skew_t_sf_f64, &
        scifort_jf_skew_t_sf_vec_f64, &
        scifort_jf_skew_t_sf_elementwise_f64, &
        scifort_jf_skew_t_logcdf_f64, &
        scifort_jf_skew_t_logcdf_vec_f64, &
        scifort_jf_skew_t_logcdf_elementwise_f64, &
        scifort_jf_skew_t_logsf_f64, &
        scifort_jf_skew_t_logsf_vec_f64, &
        scifort_jf_skew_t_logsf_elementwise_f64, &
        scifort_jf_skew_t_ppf_vec_f64, &
        scifort_jf_skew_t_ppf_elementwise_f64, &
        scifort_jf_skew_t_isf_f64, &
        scifort_jf_skew_t_isf_vec_f64, &
        scifort_jf_skew_t_isf_elementwise_f64
    use scifort_genexpon, only : &
        genexpon_pdf, &
        genexpon_logpdf, &
        genexpon_cdf, &
        genexpon_sf, &
        genexpon_logcdf, &
        genexpon_logsf, &
        genexpon_ppf, &
        genexpon_isf
    use scifort_c_api_generated_genexpon, only : &
        scifort_genexpon_pdf_vec_f64, &
        scifort_genexpon_pdf_elementwise_f64, &
        scifort_genexpon_logpdf_f64, &
        scifort_genexpon_logpdf_vec_f64, &
        scifort_genexpon_logpdf_elementwise_f64, &
        scifort_genexpon_cdf_vec_f64, &
        scifort_genexpon_cdf_elementwise_f64, &
        scifort_genexpon_sf_f64, &
        scifort_genexpon_sf_vec_f64, &
        scifort_genexpon_sf_elementwise_f64, &
        scifort_genexpon_logcdf_f64, &
        scifort_genexpon_logcdf_vec_f64, &
        scifort_genexpon_logcdf_elementwise_f64, &
        scifort_genexpon_logsf_f64, &
        scifort_genexpon_logsf_vec_f64, &
        scifort_genexpon_logsf_elementwise_f64, &
        scifort_genexpon_ppf_vec_f64, &
        scifort_genexpon_ppf_elementwise_f64, &
        scifort_genexpon_isf_f64, &
        scifort_genexpon_isf_vec_f64, &
        scifort_genexpon_isf_elementwise_f64
    use scifort_dpareto_lognorm, only : &
        dpareto_lognorm_pdf, &
        dpareto_lognorm_logpdf, &
        dpareto_lognorm_cdf, &
        dpareto_lognorm_sf, &
        dpareto_lognorm_logcdf, &
        dpareto_lognorm_logsf, &
        dpareto_lognorm_ppf, &
        dpareto_lognorm_isf
    use scifort_c_api_generated_dpareto_lognorm, only : &
        scifort_dpareto_lognorm_pdf_vec_f64, &
        scifort_dpareto_lognorm_pdf_elementwise_f64, &
        scifort_dpareto_lognorm_logpdf_f64, &
        scifort_dpareto_lognorm_logpdf_vec_f64, &
        scifort_dpareto_lognorm_logpdf_elementwise_f64, &
        scifort_dpareto_lognorm_cdf_vec_f64, &
        scifort_dpareto_lognorm_cdf_elementwise_f64, &
        scifort_dpareto_lognorm_sf_f64, &
        scifort_dpareto_lognorm_sf_vec_f64, &
        scifort_dpareto_lognorm_sf_elementwise_f64, &
        scifort_dpareto_lognorm_logcdf_f64, &
        scifort_dpareto_lognorm_logcdf_vec_f64, &
        scifort_dpareto_lognorm_logcdf_elementwise_f64, &
        scifort_dpareto_lognorm_logsf_f64, &
        scifort_dpareto_lognorm_logsf_vec_f64, &
        scifort_dpareto_lognorm_logsf_elementwise_f64, &
        scifort_dpareto_lognorm_ppf_vec_f64, &
        scifort_dpareto_lognorm_ppf_elementwise_f64, &
        scifort_dpareto_lognorm_isf_f64, &
        scifort_dpareto_lognorm_isf_vec_f64, &
        scifort_dpareto_lognorm_isf_elementwise_f64
    implicit none
    interface
        function scifort_f_pdf_f64( &
            x, dfn, dfd, loc, scale) result(y) &
            bind(c,name="scifort_f_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
            real(c_double), value, intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower end of the support
            real(c_double), value, intent(in) :: scale !! scale, > 0
            real(c_double) :: y
        end function scifort_f_pdf_f64
        function scifort_f_cdf_f64( &
            x, dfn, dfd, loc, scale) result(y) &
            bind(c,name="scifort_f_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
            real(c_double), value, intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower end of the support
            real(c_double), value, intent(in) :: scale !! scale, > 0
            real(c_double) :: y
        end function scifort_f_cdf_f64
        function scifort_f_ppf_f64( &
            q, dfn, dfd, loc, scale) result(y) &
            bind(c,name="scifort_f_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: dfn !! numerator degrees of freedom, finite and > 0
            real(c_double), value, intent(in) :: dfd !! denominator degrees of freedom, finite and > 0
            real(c_double), value, intent(in) :: loc !! lower end of the support
            real(c_double), value, intent(in) :: scale !! scale, > 0
            real(c_double) :: y
        end function scifort_f_ppf_f64
        function scifort_betaprime_pdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_betaprime_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite first shape parameter
            real(c_double), value, intent(in) :: b !! positive finite second shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_betaprime_pdf_f64
        function scifort_betaprime_cdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_betaprime_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite first shape parameter
            real(c_double), value, intent(in) :: b !! positive finite second shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_betaprime_cdf_f64
        function scifort_betaprime_ppf_f64( &
            q, a, b, loc, scale) result(y) &
            bind(c,name="scifort_betaprime_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive finite first shape parameter
            real(c_double), value, intent(in) :: b !! positive finite second shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_betaprime_ppf_f64
        function scifort_burr12_pdf_f64( &
            x, c, d, loc, scale) result(y) &
            bind(c,name="scifort_burr12_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite first Burr shape parameter
            real(c_double), value, intent(in) :: d !! positive finite second Burr shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_burr12_pdf_f64
        function scifort_burr12_cdf_f64( &
            x, c, d, loc, scale) result(y) &
            bind(c,name="scifort_burr12_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite first Burr shape parameter
            real(c_double), value, intent(in) :: d !! positive finite second Burr shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_burr12_cdf_f64
        function scifort_burr12_ppf_f64( &
            q, c, d, loc, scale) result(y) &
            bind(c,name="scifort_burr12_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite first Burr shape parameter
            real(c_double), value, intent(in) :: d !! positive finite second Burr shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_burr12_ppf_f64
        function scifort_exponweib_pdf_f64( &
            x, a, c, loc, scale) result(y) &
            bind(c,name="scifort_exponweib_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite exponentiation shape parameter
            real(c_double), value, intent(in) :: c !! positive finite Weibull shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_exponweib_pdf_f64
        function scifort_exponweib_cdf_f64( &
            x, a, c, loc, scale) result(y) &
            bind(c,name="scifort_exponweib_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite exponentiation shape parameter
            real(c_double), value, intent(in) :: c !! positive finite Weibull shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_exponweib_cdf_f64
        function scifort_exponweib_ppf_f64( &
            q, a, c, loc, scale) result(y) &
            bind(c,name="scifort_exponweib_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive finite exponentiation shape parameter
            real(c_double), value, intent(in) :: c !! positive finite Weibull shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_exponweib_ppf_f64
        function scifort_powerlognorm_pdf_f64( &
            x, c, s, loc, scale) result(y) &
            bind(c,name="scifort_powerlognorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite power shape parameter
            real(c_double), value, intent(in) :: s !! positive finite lognormal shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_powerlognorm_pdf_f64
        function scifort_powerlognorm_cdf_f64( &
            x, c, s, loc, scale) result(y) &
            bind(c,name="scifort_powerlognorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite power shape parameter
            real(c_double), value, intent(in) :: s !! positive finite lognormal shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_powerlognorm_cdf_f64
        function scifort_powerlognorm_ppf_f64( &
            q, c, s, loc, scale) result(y) &
            bind(c,name="scifort_powerlognorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite power shape parameter
            real(c_double), value, intent(in) :: s !! positive finite lognormal shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_powerlognorm_ppf_f64
        function scifort_truncnorm_pdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_truncnorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite standardized lower truncation point
            real(c_double), value, intent(in) :: b !! finite standardized upper truncation point greater than a
            real(c_double), value, intent(in) :: loc !! parent-normal location
            real(c_double), value, intent(in) :: scale !! parent-normal standard deviation
            real(c_double) :: y
        end function scifort_truncnorm_pdf_f64
        function scifort_truncnorm_cdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_truncnorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite standardized lower truncation point
            real(c_double), value, intent(in) :: b !! finite standardized upper truncation point greater than a
            real(c_double), value, intent(in) :: loc !! parent-normal location
            real(c_double), value, intent(in) :: scale !! parent-normal standard deviation
            real(c_double) :: y
        end function scifort_truncnorm_cdf_f64
        function scifort_truncnorm_ppf_f64( &
            q, a, b, loc, scale) result(y) &
            bind(c,name="scifort_truncnorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! finite standardized lower truncation point
            real(c_double), value, intent(in) :: b !! finite standardized upper truncation point greater than a
            real(c_double), value, intent(in) :: loc !! parent-normal location
            real(c_double), value, intent(in) :: scale !! parent-normal standard deviation
            real(c_double) :: y
        end function scifort_truncnorm_ppf_f64
        function scifort_loguniform_pdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_loguniform_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite standardized lower endpoint
            real(c_double), value, intent(in) :: b !! finite standardized upper endpoint greater than a
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_loguniform_pdf_f64
        function scifort_loguniform_cdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_loguniform_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite standardized lower endpoint
            real(c_double), value, intent(in) :: b !! finite standardized upper endpoint greater than a
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_loguniform_cdf_f64
        function scifort_loguniform_ppf_f64( &
            q, a, b, loc, scale) result(y) &
            bind(c,name="scifort_loguniform_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive finite standardized lower endpoint
            real(c_double), value, intent(in) :: b !! finite standardized upper endpoint greater than a
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_loguniform_ppf_f64
        function scifort_truncpareto_pdf_f64( &
            x, b, c, loc, scale) result(y) &
            bind(c,name="scifort_truncpareto_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! finite nonzero Pareto exponent
            real(c_double), value, intent(in) :: c !! finite standardized upper endpoint greater than one
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_truncpareto_pdf_f64
        function scifort_truncpareto_cdf_f64( &
            x, b, c, loc, scale) result(y) &
            bind(c,name="scifort_truncpareto_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: b !! finite nonzero Pareto exponent
            real(c_double), value, intent(in) :: c !! finite standardized upper endpoint greater than one
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_truncpareto_cdf_f64
        function scifort_truncpareto_ppf_f64( &
            q, b, c, loc, scale) result(y) &
            bind(c,name="scifort_truncpareto_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: b !! finite nonzero Pareto exponent
            real(c_double), value, intent(in) :: c !! finite standardized upper endpoint greater than one
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_truncpareto_ppf_f64
        function scifort_johnsonsb_pdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_johnsonsb_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite first Johnson SB shape parameter
            real(c_double), value, intent(in) :: b !! positive finite second Johnson SB shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive support width
            real(c_double) :: y
        end function scifort_johnsonsb_pdf_f64
        function scifort_johnsonsb_cdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_johnsonsb_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite first Johnson SB shape parameter
            real(c_double), value, intent(in) :: b !! positive finite second Johnson SB shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive support width
            real(c_double) :: y
        end function scifort_johnsonsb_cdf_f64
        function scifort_johnsonsb_ppf_f64( &
            q, a, b, loc, scale) result(y) &
            bind(c,name="scifort_johnsonsb_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! finite first Johnson SB shape parameter
            real(c_double), value, intent(in) :: b !! positive finite second Johnson SB shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive support width
            real(c_double) :: y
        end function scifort_johnsonsb_ppf_f64
        function scifort_johnsonsu_pdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_johnsonsu_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite first Johnson SU shape parameter
            real(c_double), value, intent(in) :: b !! positive finite second Johnson SU shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_johnsonsu_pdf_f64
        function scifort_johnsonsu_cdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_johnsonsu_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! finite first Johnson SU shape parameter
            real(c_double), value, intent(in) :: b !! positive finite second Johnson SU shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_johnsonsu_cdf_f64
        function scifort_johnsonsu_ppf_f64( &
            q, a, b, loc, scale) result(y) &
            bind(c,name="scifort_johnsonsu_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! finite first Johnson SU shape parameter
            real(c_double), value, intent(in) :: b !! positive finite second Johnson SU shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_johnsonsu_ppf_f64
        function scifort_trapezoid_pdf_f64( &
            x, c, d, loc, scale) result(y) &
            bind(c,name="scifort_trapezoid_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! standardized left edge of the plateau in [0,1]
            real(c_double), value, intent(in) :: d !! standardized right edge of the plateau in [c,1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive support width
            real(c_double) :: y
        end function scifort_trapezoid_pdf_f64
        function scifort_trapezoid_cdf_f64( &
            x, c, d, loc, scale) result(y) &
            bind(c,name="scifort_trapezoid_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! standardized left edge of the plateau in [0,1]
            real(c_double), value, intent(in) :: d !! standardized right edge of the plateau in [c,1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive support width
            real(c_double) :: y
        end function scifort_trapezoid_cdf_f64
        function scifort_trapezoid_ppf_f64( &
            q, c, d, loc, scale) result(y) &
            bind(c,name="scifort_trapezoid_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! standardized left edge of the plateau in [0,1]
            real(c_double), value, intent(in) :: d !! standardized right edge of the plateau in [c,1]
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive support width
            real(c_double) :: y
        end function scifort_trapezoid_ppf_f64
        function scifort_burr_pdf_f64( &
            x, c, d, loc, scale) result(y) &
            bind(c,name="scifort_burr_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite first Burr shape parameter
            real(c_double), value, intent(in) :: d !! positive finite second Burr shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_burr_pdf_f64
        function scifort_burr_cdf_f64( &
            x, c, d, loc, scale) result(y) &
            bind(c,name="scifort_burr_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite first Burr shape parameter
            real(c_double), value, intent(in) :: d !! positive finite second Burr shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_burr_cdf_f64
        function scifort_burr_ppf_f64( &
            q, c, d, loc, scale) result(y) &
            bind(c,name="scifort_burr_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite first Burr shape parameter
            real(c_double), value, intent(in) :: d !! positive finite second Burr shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_burr_ppf_f64
        function scifort_mielke_pdf_f64( &
            x, k, s, loc, scale) result(y) &
            bind(c,name="scifort_mielke_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: k !! positive finite beta-kappa first shape parameter
            real(c_double), value, intent(in) :: s !! positive finite beta-kappa second shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_mielke_pdf_f64
        function scifort_mielke_cdf_f64( &
            x, k, s, loc, scale) result(y) &
            bind(c,name="scifort_mielke_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: k !! positive finite beta-kappa first shape parameter
            real(c_double), value, intent(in) :: s !! positive finite beta-kappa second shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_mielke_cdf_f64
        function scifort_mielke_ppf_f64( &
            q, k, s, loc, scale) result(y) &
            bind(c,name="scifort_mielke_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: k !! positive finite beta-kappa first shape parameter
            real(c_double), value, intent(in) :: s !! positive finite beta-kappa second shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_mielke_ppf_f64
        function scifort_kappa4_pdf_f64( &
            x, h, k, loc, scale) result(y) &
            bind(c,name="scifort_kappa4_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: h !! finite first kappa shape parameter
            real(c_double), value, intent(in) :: k !! finite second kappa shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_kappa4_pdf_f64
        function scifort_kappa4_cdf_f64( &
            x, h, k, loc, scale) result(y) &
            bind(c,name="scifort_kappa4_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: h !! finite first kappa shape parameter
            real(c_double), value, intent(in) :: k !! finite second kappa shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_kappa4_cdf_f64
        function scifort_kappa4_ppf_f64( &
            q, h, k, loc, scale) result(y) &
            bind(c,name="scifort_kappa4_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: h !! finite first kappa shape parameter
            real(c_double), value, intent(in) :: k !! finite second kappa shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_kappa4_ppf_f64
        function scifort_truncweibull_min_pdf_f64( &
            x, c, a, b, loc, scale) result(y) &
            bind(c,name="scifort_truncweibull_min_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite Weibull shape parameter
            real(c_double), value, intent(in) :: a !! finite standardized lower truncation point, >= 0
            real(c_double), value, intent(in) :: b !! finite standardized upper truncation point, > a
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_truncweibull_min_pdf_f64
        function scifort_truncweibull_min_cdf_f64( &
            x, c, a, b, loc, scale) result(y) &
            bind(c,name="scifort_truncweibull_min_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: c !! positive finite Weibull shape parameter
            real(c_double), value, intent(in) :: a !! finite standardized lower truncation point, >= 0
            real(c_double), value, intent(in) :: b !! finite standardized upper truncation point, > a
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_truncweibull_min_cdf_f64
        function scifort_truncweibull_min_ppf_f64( &
            q, c, a, b, loc, scale) result(y) &
            bind(c,name="scifort_truncweibull_min_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: c !! positive finite Weibull shape parameter
            real(c_double), value, intent(in) :: a !! finite standardized lower truncation point, >= 0
            real(c_double), value, intent(in) :: b !! finite standardized upper truncation point, > a
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_truncweibull_min_ppf_f64
        function scifort_gengamma_pdf_f64( &
            x, a, c, loc, scale) result(y) &
            bind(c,name="scifort_gengamma_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite gamma-shape parameter
            real(c_double), value, intent(in) :: c !! finite nonzero power parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gengamma_pdf_f64
        function scifort_gengamma_cdf_f64( &
            x, a, c, loc, scale) result(y) &
            bind(c,name="scifort_gengamma_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive finite gamma-shape parameter
            real(c_double), value, intent(in) :: c !! finite nonzero power parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gengamma_cdf_f64
        function scifort_gengamma_ppf_f64( &
            q, a, c, loc, scale) result(y) &
            bind(c,name="scifort_gengamma_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive finite gamma-shape parameter
            real(c_double), value, intent(in) :: c !! finite nonzero power parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_gengamma_ppf_f64
        function scifort_crystalball_pdf_f64( &
            x, beta, m, loc, scale) result(y) &
            bind(c,name="scifort_crystalball_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: beta !! positive tail-transition magnitude
            real(c_double), value, intent(in) :: m !! power-law exponent, > 1
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_crystalball_pdf_f64
        function scifort_crystalball_cdf_f64( &
            x, beta, m, loc, scale) result(y) &
            bind(c,name="scifort_crystalball_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: beta !! positive tail-transition magnitude
            real(c_double), value, intent(in) :: m !! power-law exponent, > 1
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_crystalball_cdf_f64
        function scifort_crystalball_ppf_f64( &
            q, beta, m, loc, scale) result(y) &
            bind(c,name="scifort_crystalball_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: beta !! positive tail-transition magnitude
            real(c_double), value, intent(in) :: m !! power-law exponent, > 1
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_crystalball_ppf_f64
        function scifort_jf_skew_t_pdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_jf_skew_t_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive left-shape parameter
            real(c_double), value, intent(in) :: b !! positive right-shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_jf_skew_t_pdf_f64
        function scifort_jf_skew_t_cdf_f64( &
            x, a, b, loc, scale) result(y) &
            bind(c,name="scifort_jf_skew_t_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive left-shape parameter
            real(c_double), value, intent(in) :: b !! positive right-shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_jf_skew_t_cdf_f64
        function scifort_jf_skew_t_ppf_f64( &
            q, a, b, loc, scale) result(y) &
            bind(c,name="scifort_jf_skew_t_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive left-shape parameter
            real(c_double), value, intent(in) :: b !! positive right-shape parameter
            real(c_double), value, intent(in) :: loc !! location parameter
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_jf_skew_t_ppf_f64
        function scifort_genexpon_pdf_f64( &
            x, a, b, c, loc, scale) result(y) &
            bind(c,name="scifort_genexpon_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive first rate parameter
            real(c_double), value, intent(in) :: b !! positive second rate parameter
            real(c_double), value, intent(in) :: c !! positive exponential-decay parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genexpon_pdf_f64
        function scifort_genexpon_cdf_f64( &
            x, a, b, c, loc, scale) result(y) &
            bind(c,name="scifort_genexpon_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: a !! positive first rate parameter
            real(c_double), value, intent(in) :: b !! positive second rate parameter
            real(c_double), value, intent(in) :: c !! positive exponential-decay parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genexpon_cdf_f64
        function scifort_genexpon_ppf_f64( &
            q, a, b, c, loc, scale) result(y) &
            bind(c,name="scifort_genexpon_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: a !! positive first rate parameter
            real(c_double), value, intent(in) :: b !! positive second rate parameter
            real(c_double), value, intent(in) :: c !! positive exponential-decay parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive scale parameter
            real(c_double) :: y
        end function scifort_genexpon_ppf_f64
        function scifort_dpareto_lognorm_pdf_f64( &
            x, u, s, a, b, loc, scale) result(y) &
            bind(c,name="scifort_dpareto_lognorm_pdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: u !! finite lognormal location shape parameter
            real(c_double), value, intent(in) :: s !! positive lognormal scale shape parameter
            real(c_double), value, intent(in) :: a !! positive upper-Pareto shape parameter
            real(c_double), value, intent(in) :: b !! positive lower-Pareto shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive outer scale
            real(c_double) :: y
        end function scifort_dpareto_lognorm_pdf_f64
        function scifort_dpareto_lognorm_cdf_f64( &
            x, u, s, a, b, loc, scale) result(y) &
            bind(c,name="scifort_dpareto_lognorm_cdf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: x !! observation at which the density or tail is evaluated
            real(c_double), value, intent(in) :: u !! finite lognormal location shape parameter
            real(c_double), value, intent(in) :: s !! positive lognormal scale shape parameter
            real(c_double), value, intent(in) :: a !! positive upper-Pareto shape parameter
            real(c_double), value, intent(in) :: b !! positive lower-Pareto shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive outer scale
            real(c_double) :: y
        end function scifort_dpareto_lognorm_cdf_f64
        function scifort_dpareto_lognorm_ppf_f64( &
            q, u, s, a, b, loc, scale) result(y) &
            bind(c,name="scifort_dpareto_lognorm_ppf_f64")
            import :: c_double
            implicit none
            real(c_double), value, intent(in) :: q !! tail probability in [0,1]
            real(c_double), value, intent(in) :: u !! finite lognormal location shape parameter
            real(c_double), value, intent(in) :: s !! positive lognormal scale shape parameter
            real(c_double), value, intent(in) :: a !! positive upper-Pareto shape parameter
            real(c_double), value, intent(in) :: b !! positive lower-Pareto shape parameter
            real(c_double), value, intent(in) :: loc !! lower support endpoint
            real(c_double), value, intent(in) :: scale !! positive outer scale
            real(c_double) :: y
        end function scifort_dpareto_lognorm_ppf_f64
    end interface
    real(dp), target :: x(8), actual(8), locations(8), scales(8), shapes(8,4)
    real(dp) :: expected(8), scalar, nan, posinf, neginf
    integer(c_int) :: status
    integer :: i, cases = 0
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    posinf = ieee_value(0.0_dp, ieee_positive_inf)
    neginf = ieee_value(0.0_dp, ieee_negative_inf)

    ! f_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = f_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_f_pdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('f_pdf scalar', expected(i), scalar)
    end do
    call scifort_f_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('f_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = f_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_f_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('f_pdf elementwise')
    ! f_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = f_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_f_logpdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('f_logpdf scalar', expected(i), scalar)
    end do
    call scifort_f_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('f_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = f_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_f_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('f_logpdf elementwise')
    ! f_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = f_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_f_cdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('f_cdf scalar', expected(i), scalar)
    end do
    call scifort_f_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('f_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = f_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_f_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('f_cdf elementwise')
    ! f_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = f_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_f_sf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('f_sf scalar', expected(i), scalar)
    end do
    call scifort_f_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('f_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = f_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_f_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('f_sf elementwise')
    ! f_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = f_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_f_logcdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('f_logcdf scalar', expected(i), scalar)
    end do
    call scifort_f_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('f_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = f_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_f_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('f_logcdf elementwise')
    ! f_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = f_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_f_logsf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('f_logsf scalar', expected(i), scalar)
    end do
    call scifort_f_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('f_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = f_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_f_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('f_logsf elementwise')
    ! f_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = f_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_f_ppf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('f_ppf scalar', expected(i), scalar)
    end do
    call scifort_f_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('f_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = f_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_f_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('f_ppf elementwise')
    ! f_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = f_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_f_isf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('f_isf scalar', expected(i), scalar)
    end do
    call scifort_f_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('f_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = f_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_f_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('f_isf elementwise')
    ! betaprime_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = betaprime_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_betaprime_pdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('betaprime_pdf scalar', expected(i), scalar)
    end do
    call scifort_betaprime_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('betaprime_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = betaprime_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_betaprime_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('betaprime_pdf elementwise')
    ! betaprime_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = betaprime_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_betaprime_logpdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('betaprime_logpdf scalar', expected(i), scalar)
    end do
    call scifort_betaprime_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('betaprime_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = betaprime_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_betaprime_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('betaprime_logpdf elementwise')
    ! betaprime_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = betaprime_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_betaprime_cdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('betaprime_cdf scalar', expected(i), scalar)
    end do
    call scifort_betaprime_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('betaprime_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = betaprime_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_betaprime_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('betaprime_cdf elementwise')
    ! betaprime_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = betaprime_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_betaprime_sf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('betaprime_sf scalar', expected(i), scalar)
    end do
    call scifort_betaprime_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('betaprime_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = betaprime_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_betaprime_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('betaprime_sf elementwise')
    ! betaprime_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = betaprime_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_betaprime_logcdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('betaprime_logcdf scalar', expected(i), scalar)
    end do
    call scifort_betaprime_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('betaprime_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = betaprime_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_betaprime_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('betaprime_logcdf elementwise')
    ! betaprime_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = betaprime_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_betaprime_logsf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('betaprime_logsf scalar', expected(i), scalar)
    end do
    call scifort_betaprime_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('betaprime_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = betaprime_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_betaprime_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('betaprime_logsf elementwise')
    ! betaprime_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = betaprime_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_betaprime_ppf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('betaprime_ppf scalar', expected(i), scalar)
    end do
    call scifort_betaprime_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('betaprime_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = betaprime_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_betaprime_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('betaprime_ppf elementwise')
    ! betaprime_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = betaprime_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_betaprime_isf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('betaprime_isf scalar', expected(i), scalar)
    end do
    call scifort_betaprime_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('betaprime_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = betaprime_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_betaprime_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('betaprime_isf elementwise')
    ! burr12_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr12_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr12_pdf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr12_pdf scalar', expected(i), scalar)
    end do
    call scifort_burr12_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr12_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr12_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr12_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr12_pdf elementwise')
    ! burr12_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr12_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr12_logpdf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr12_logpdf scalar', expected(i), scalar)
    end do
    call scifort_burr12_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr12_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr12_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr12_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr12_logpdf elementwise')
    ! burr12_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr12_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr12_cdf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr12_cdf scalar', expected(i), scalar)
    end do
    call scifort_burr12_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr12_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr12_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr12_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr12_cdf elementwise')
    ! burr12_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr12_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr12_sf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr12_sf scalar', expected(i), scalar)
    end do
    call scifort_burr12_sf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr12_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr12_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr12_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr12_sf elementwise')
    ! burr12_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr12_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr12_logcdf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr12_logcdf scalar', expected(i), scalar)
    end do
    call scifort_burr12_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr12_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr12_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr12_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr12_logcdf elementwise')
    ! burr12_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr12_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr12_logsf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr12_logsf scalar', expected(i), scalar)
    end do
    call scifort_burr12_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr12_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr12_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr12_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr12_logsf elementwise')
    ! burr12_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr12_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr12_ppf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr12_ppf scalar', expected(i), scalar)
    end do
    call scifort_burr12_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr12_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr12_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr12_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr12_ppf elementwise')
    ! burr12_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr12_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr12_isf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr12_isf scalar', expected(i), scalar)
    end do
    call scifort_burr12_isf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr12_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr12_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr12_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr12_isf elementwise')
    ! exponweib_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = exponweib_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_exponweib_pdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('exponweib_pdf scalar', expected(i), scalar)
    end do
    call scifort_exponweib_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('exponweib_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = exponweib_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_exponweib_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('exponweib_pdf elementwise')
    ! exponweib_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = exponweib_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_exponweib_logpdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('exponweib_logpdf scalar', expected(i), scalar)
    end do
    call scifort_exponweib_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('exponweib_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = exponweib_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_exponweib_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('exponweib_logpdf elementwise')
    ! exponweib_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = exponweib_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_exponweib_cdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('exponweib_cdf scalar', expected(i), scalar)
    end do
    call scifort_exponweib_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('exponweib_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = exponweib_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_exponweib_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('exponweib_cdf elementwise')
    ! exponweib_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = exponweib_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_exponweib_sf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('exponweib_sf scalar', expected(i), scalar)
    end do
    call scifort_exponweib_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('exponweib_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = exponweib_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_exponweib_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('exponweib_sf elementwise')
    ! exponweib_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = exponweib_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_exponweib_logcdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('exponweib_logcdf scalar', expected(i), scalar)
    end do
    call scifort_exponweib_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('exponweib_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = exponweib_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_exponweib_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('exponweib_logcdf elementwise')
    ! exponweib_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = exponweib_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_exponweib_logsf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('exponweib_logsf scalar', expected(i), scalar)
    end do
    call scifort_exponweib_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('exponweib_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = exponweib_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_exponweib_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('exponweib_logsf elementwise')
    ! exponweib_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = exponweib_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_exponweib_ppf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('exponweib_ppf scalar', expected(i), scalar)
    end do
    call scifort_exponweib_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('exponweib_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = exponweib_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_exponweib_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('exponweib_ppf elementwise')
    ! exponweib_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = exponweib_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_exponweib_isf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('exponweib_isf scalar', expected(i), scalar)
    end do
    call scifort_exponweib_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('exponweib_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = exponweib_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_exponweib_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('exponweib_isf elementwise')
    ! powerlognorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = powerlognorm_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_powerlognorm_pdf_f64( &
        x(i), 2.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('powerlognorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_powerlognorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('powerlognorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = powerlognorm_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_powerlognorm_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('powerlognorm_pdf elementwise')
    ! powerlognorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = powerlognorm_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_powerlognorm_logpdf_f64( &
        x(i), 2.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('powerlognorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_powerlognorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('powerlognorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = powerlognorm_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_powerlognorm_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('powerlognorm_logpdf elementwise')
    ! powerlognorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = powerlognorm_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_powerlognorm_cdf_f64( &
        x(i), 2.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('powerlognorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_powerlognorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('powerlognorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = powerlognorm_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_powerlognorm_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('powerlognorm_cdf elementwise')
    ! powerlognorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = powerlognorm_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_powerlognorm_sf_f64( &
        x(i), 2.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('powerlognorm_sf scalar', expected(i), scalar)
    end do
    call scifort_powerlognorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('powerlognorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = powerlognorm_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_powerlognorm_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('powerlognorm_sf elementwise')
    ! powerlognorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = powerlognorm_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_powerlognorm_logcdf_f64( &
        x(i), 2.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('powerlognorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_powerlognorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('powerlognorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = powerlognorm_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_powerlognorm_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('powerlognorm_logcdf elementwise')
    ! powerlognorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = powerlognorm_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_powerlognorm_logsf_f64( &
        x(i), 2.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('powerlognorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_powerlognorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('powerlognorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = powerlognorm_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_powerlognorm_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('powerlognorm_logsf elementwise')
    ! powerlognorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = powerlognorm_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_powerlognorm_ppf_f64( &
        x(i), 2.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('powerlognorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_powerlognorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('powerlognorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = powerlognorm_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_powerlognorm_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('powerlognorm_ppf elementwise')
    ! powerlognorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = powerlognorm_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_powerlognorm_isf_f64( &
        x(i), 2.0_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('powerlognorm_isf scalar', expected(i), scalar)
    end do
    call scifort_powerlognorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('powerlognorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = powerlognorm_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_powerlognorm_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('powerlognorm_isf elementwise')
    ! truncnorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = -1.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = truncnorm_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncnorm_pdf_f64( &
        x(i), -1.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncnorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_truncnorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), -1.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncnorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncnorm_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncnorm_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncnorm_pdf elementwise')
    ! truncnorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = -1.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = truncnorm_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncnorm_logpdf_f64( &
        x(i), -1.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncnorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_truncnorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), -1.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncnorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncnorm_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncnorm_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncnorm_logpdf elementwise')
    ! truncnorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = -1.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = truncnorm_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncnorm_cdf_f64( &
        x(i), -1.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncnorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_truncnorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), -1.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncnorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncnorm_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncnorm_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncnorm_cdf elementwise')
    ! truncnorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = -1.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = truncnorm_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncnorm_sf_f64( &
        x(i), -1.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncnorm_sf scalar', expected(i), scalar)
    end do
    call scifort_truncnorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), -1.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncnorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncnorm_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncnorm_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncnorm_sf elementwise')
    ! truncnorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = -1.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = truncnorm_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncnorm_logcdf_f64( &
        x(i), -1.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncnorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_truncnorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), -1.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncnorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncnorm_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncnorm_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncnorm_logcdf elementwise')
    ! truncnorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = -1.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = truncnorm_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncnorm_logsf_f64( &
        x(i), -1.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncnorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_truncnorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), -1.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncnorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncnorm_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncnorm_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncnorm_logsf elementwise')
    ! truncnorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = -1.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = truncnorm_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncnorm_ppf_f64( &
        x(i), -1.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncnorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_truncnorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), -1.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncnorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncnorm_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncnorm_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncnorm_ppf elementwise')
    ! truncnorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = -1.0_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = truncnorm_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncnorm_isf_f64( &
        x(i), -1.0_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncnorm_isf scalar', expected(i), scalar)
    end do
    call scifort_truncnorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), -1.0_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncnorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncnorm_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncnorm_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncnorm_isf elementwise')
    ! loguniform_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.05_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = loguniform_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_loguniform_pdf_f64( &
        x(i), 0.05_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('loguniform_pdf scalar', expected(i), scalar)
    end do
    call scifort_loguniform_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('loguniform_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = loguniform_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_loguniform_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('loguniform_pdf elementwise')
    ! loguniform_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.05_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = loguniform_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_loguniform_logpdf_f64( &
        x(i), 0.05_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('loguniform_logpdf scalar', expected(i), scalar)
    end do
    call scifort_loguniform_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('loguniform_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = loguniform_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_loguniform_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('loguniform_logpdf elementwise')
    ! loguniform_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.05_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = loguniform_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_loguniform_cdf_f64( &
        x(i), 0.05_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('loguniform_cdf scalar', expected(i), scalar)
    end do
    call scifort_loguniform_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('loguniform_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = loguniform_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_loguniform_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('loguniform_cdf elementwise')
    ! loguniform_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.05_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = loguniform_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_loguniform_sf_f64( &
        x(i), 0.05_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('loguniform_sf scalar', expected(i), scalar)
    end do
    call scifort_loguniform_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('loguniform_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = loguniform_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_loguniform_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('loguniform_sf elementwise')
    ! loguniform_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.05_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = loguniform_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_loguniform_logcdf_f64( &
        x(i), 0.05_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('loguniform_logcdf scalar', expected(i), scalar)
    end do
    call scifort_loguniform_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('loguniform_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = loguniform_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_loguniform_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('loguniform_logcdf elementwise')
    ! loguniform_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.05_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = loguniform_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_loguniform_logsf_f64( &
        x(i), 0.05_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('loguniform_logsf scalar', expected(i), scalar)
    end do
    call scifort_loguniform_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('loguniform_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = loguniform_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_loguniform_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('loguniform_logsf elementwise')
    ! loguniform_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.05_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = loguniform_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_loguniform_ppf_f64( &
        x(i), 0.05_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('loguniform_ppf scalar', expected(i), scalar)
    end do
    call scifort_loguniform_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('loguniform_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = loguniform_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_loguniform_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('loguniform_ppf elementwise')
    ! loguniform_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.05_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = loguniform_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_loguniform_isf_f64( &
        x(i), 0.05_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('loguniform_isf scalar', expected(i), scalar)
    end do
    call scifort_loguniform_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('loguniform_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = loguniform_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_loguniform_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('loguniform_isf elementwise')
    ! truncpareto_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 4.0_dp
    do i=1,8
        expected(i) = truncpareto_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncpareto_pdf_f64( &
        x(i), 2.0_dp, 4.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncpareto_pdf scalar', expected(i), scalar)
    end do
    call scifort_truncpareto_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        4.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncpareto_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncpareto_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncpareto_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncpareto_pdf elementwise')
    ! truncpareto_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 4.0_dp
    do i=1,8
        expected(i) = truncpareto_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncpareto_logpdf_f64( &
        x(i), 2.0_dp, 4.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncpareto_logpdf scalar', expected(i), scalar)
    end do
    call scifort_truncpareto_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        4.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncpareto_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncpareto_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncpareto_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncpareto_logpdf elementwise')
    ! truncpareto_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 4.0_dp
    do i=1,8
        expected(i) = truncpareto_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncpareto_cdf_f64( &
        x(i), 2.0_dp, 4.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncpareto_cdf scalar', expected(i), scalar)
    end do
    call scifort_truncpareto_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        4.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncpareto_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncpareto_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncpareto_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncpareto_cdf elementwise')
    ! truncpareto_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 4.0_dp
    do i=1,8
        expected(i) = truncpareto_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncpareto_sf_f64( &
        x(i), 2.0_dp, 4.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncpareto_sf scalar', expected(i), scalar)
    end do
    call scifort_truncpareto_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        4.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncpareto_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncpareto_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncpareto_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncpareto_sf elementwise')
    ! truncpareto_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 4.0_dp
    do i=1,8
        expected(i) = truncpareto_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncpareto_logcdf_f64( &
        x(i), 2.0_dp, 4.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncpareto_logcdf scalar', expected(i), scalar)
    end do
    call scifort_truncpareto_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        4.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncpareto_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncpareto_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncpareto_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncpareto_logcdf elementwise')
    ! truncpareto_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 4.0_dp
    do i=1,8
        expected(i) = truncpareto_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncpareto_logsf_f64( &
        x(i), 2.0_dp, 4.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncpareto_logsf scalar', expected(i), scalar)
    end do
    call scifort_truncpareto_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        4.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncpareto_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncpareto_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncpareto_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncpareto_logsf elementwise')
    ! truncpareto_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 4.0_dp
    do i=1,8
        expected(i) = truncpareto_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncpareto_ppf_f64( &
        x(i), 2.0_dp, 4.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncpareto_ppf scalar', expected(i), scalar)
    end do
    call scifort_truncpareto_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        4.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncpareto_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncpareto_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncpareto_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncpareto_ppf elementwise')
    ! truncpareto_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 4.0_dp
    do i=1,8
        expected(i) = truncpareto_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_truncpareto_isf_f64( &
        x(i), 2.0_dp, 4.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('truncpareto_isf scalar', expected(i), scalar)
    end do
    call scifort_truncpareto_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        4.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('truncpareto_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = truncpareto_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_truncpareto_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('truncpareto_isf elementwise')
    ! johnsonsb_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsb_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsb_pdf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsb_pdf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsb_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsb_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsb_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsb_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsb_pdf elementwise')
    ! johnsonsb_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsb_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsb_logpdf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsb_logpdf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsb_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsb_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsb_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsb_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsb_logpdf elementwise')
    ! johnsonsb_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsb_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsb_cdf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsb_cdf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsb_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsb_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsb_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsb_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsb_cdf elementwise')
    ! johnsonsb_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsb_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsb_sf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsb_sf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsb_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsb_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsb_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsb_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsb_sf elementwise')
    ! johnsonsb_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsb_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsb_logcdf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsb_logcdf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsb_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsb_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsb_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsb_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsb_logcdf elementwise')
    ! johnsonsb_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsb_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsb_logsf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsb_logsf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsb_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsb_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsb_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsb_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsb_logsf elementwise')
    ! johnsonsb_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsb_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsb_ppf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsb_ppf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsb_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsb_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsb_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsb_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsb_ppf elementwise')
    ! johnsonsb_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsb_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsb_isf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsb_isf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsb_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsb_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsb_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsb_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsb_isf elementwise')
    ! johnsonsu_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsu_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsu_pdf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsu_pdf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsu_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsu_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsu_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsu_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsu_pdf elementwise')
    ! johnsonsu_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsu_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsu_logpdf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsu_logpdf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsu_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsu_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsu_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsu_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsu_logpdf elementwise')
    ! johnsonsu_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsu_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsu_cdf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsu_cdf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsu_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsu_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsu_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsu_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsu_cdf elementwise')
    ! johnsonsu_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsu_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsu_sf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsu_sf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsu_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsu_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsu_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsu_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsu_sf elementwise')
    ! johnsonsu_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsu_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsu_logcdf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsu_logcdf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsu_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsu_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsu_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsu_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsu_logcdf elementwise')
    ! johnsonsu_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsu_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsu_logsf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsu_logsf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsu_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsu_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsu_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsu_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsu_logsf elementwise')
    ! johnsonsu_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsu_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsu_ppf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsu_ppf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsu_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsu_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsu_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsu_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsu_ppf elementwise')
    ! johnsonsu_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.3_dp
    shapes(:,2) = 1.0_dp
    do i=1,8
        expected(i) = johnsonsu_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_johnsonsu_isf_f64( &
        x(i), 0.3_dp, 1.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('johnsonsu_isf scalar', expected(i), scalar)
    end do
    call scifort_johnsonsu_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.3_dp, &
        1.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('johnsonsu_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = johnsonsu_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_johnsonsu_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('johnsonsu_isf elementwise')
    ! trapezoid_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.2_dp
    shapes(:,2) = 0.7_dp
    do i=1,8
        expected(i) = trapezoid_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_trapezoid_pdf_f64( &
        x(i), 0.2_dp, 0.7_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('trapezoid_pdf scalar', expected(i), scalar)
    end do
    call scifort_trapezoid_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, &
        0.7_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('trapezoid_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = trapezoid_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_trapezoid_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('trapezoid_pdf elementwise')
    ! trapezoid_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.2_dp
    shapes(:,2) = 0.7_dp
    do i=1,8
        expected(i) = trapezoid_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_trapezoid_logpdf_f64( &
        x(i), 0.2_dp, 0.7_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('trapezoid_logpdf scalar', expected(i), scalar)
    end do
    call scifort_trapezoid_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, &
        0.7_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('trapezoid_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = trapezoid_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_trapezoid_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('trapezoid_logpdf elementwise')
    ! trapezoid_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.2_dp
    shapes(:,2) = 0.7_dp
    do i=1,8
        expected(i) = trapezoid_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_trapezoid_cdf_f64( &
        x(i), 0.2_dp, 0.7_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('trapezoid_cdf scalar', expected(i), scalar)
    end do
    call scifort_trapezoid_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, &
        0.7_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('trapezoid_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = trapezoid_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_trapezoid_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('trapezoid_cdf elementwise')
    ! trapezoid_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.2_dp
    shapes(:,2) = 0.7_dp
    do i=1,8
        expected(i) = trapezoid_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_trapezoid_sf_f64( &
        x(i), 0.2_dp, 0.7_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('trapezoid_sf scalar', expected(i), scalar)
    end do
    call scifort_trapezoid_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, &
        0.7_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('trapezoid_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = trapezoid_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_trapezoid_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('trapezoid_sf elementwise')
    ! trapezoid_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.2_dp
    shapes(:,2) = 0.7_dp
    do i=1,8
        expected(i) = trapezoid_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_trapezoid_logcdf_f64( &
        x(i), 0.2_dp, 0.7_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('trapezoid_logcdf scalar', expected(i), scalar)
    end do
    call scifort_trapezoid_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, &
        0.7_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('trapezoid_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = trapezoid_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_trapezoid_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('trapezoid_logcdf elementwise')
    ! trapezoid_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.2_dp
    shapes(:,2) = 0.7_dp
    do i=1,8
        expected(i) = trapezoid_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_trapezoid_logsf_f64( &
        x(i), 0.2_dp, 0.7_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('trapezoid_logsf scalar', expected(i), scalar)
    end do
    call scifort_trapezoid_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, &
        0.7_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('trapezoid_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = trapezoid_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_trapezoid_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('trapezoid_logsf elementwise')
    ! trapezoid_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.2_dp
    shapes(:,2) = 0.7_dp
    do i=1,8
        expected(i) = trapezoid_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_trapezoid_ppf_f64( &
        x(i), 0.2_dp, 0.7_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('trapezoid_ppf scalar', expected(i), scalar)
    end do
    call scifort_trapezoid_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, &
        0.7_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('trapezoid_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = trapezoid_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_trapezoid_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('trapezoid_ppf elementwise')
    ! trapezoid_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.2_dp
    shapes(:,2) = 0.7_dp
    do i=1,8
        expected(i) = trapezoid_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_trapezoid_isf_f64( &
        x(i), 0.2_dp, 0.7_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('trapezoid_isf scalar', expected(i), scalar)
    end do
    call scifort_trapezoid_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.2_dp, &
        0.7_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('trapezoid_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = trapezoid_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_trapezoid_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('trapezoid_isf elementwise')
    ! burr_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr_pdf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr_pdf scalar', expected(i), scalar)
    end do
    call scifort_burr_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr_pdf elementwise')
    ! burr_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr_logpdf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr_logpdf scalar', expected(i), scalar)
    end do
    call scifort_burr_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr_logpdf elementwise')
    ! burr_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr_cdf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr_cdf scalar', expected(i), scalar)
    end do
    call scifort_burr_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr_cdf elementwise')
    ! burr_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr_sf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr_sf scalar', expected(i), scalar)
    end do
    call scifort_burr_sf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr_sf elementwise')
    ! burr_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr_logcdf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr_logcdf scalar', expected(i), scalar)
    end do
    call scifort_burr_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr_logcdf elementwise')
    ! burr_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr_logsf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr_logsf scalar', expected(i), scalar)
    end do
    call scifort_burr_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr_logsf elementwise')
    ! burr_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr_ppf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr_ppf scalar', expected(i), scalar)
    end do
    call scifort_burr_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr_ppf elementwise')
    ! burr_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.5_dp
    shapes(:,2) = 2.0_dp
    do i=1,8
        expected(i) = burr_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_burr_isf_f64( &
        x(i), 1.5_dp, 2.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('burr_isf scalar', expected(i), scalar)
    end do
    call scifort_burr_isf_vec_f64( &
        8_c_size_t, c_loc(x), 1.5_dp, &
        2.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('burr_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = burr_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_burr_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('burr_isf elementwise')
    ! mielke_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = mielke_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_mielke_pdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('mielke_pdf scalar', expected(i), scalar)
    end do
    call scifort_mielke_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('mielke_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = mielke_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_mielke_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('mielke_pdf elementwise')
    ! mielke_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = mielke_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_mielke_logpdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('mielke_logpdf scalar', expected(i), scalar)
    end do
    call scifort_mielke_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('mielke_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = mielke_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_mielke_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('mielke_logpdf elementwise')
    ! mielke_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = mielke_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_mielke_cdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('mielke_cdf scalar', expected(i), scalar)
    end do
    call scifort_mielke_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('mielke_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = mielke_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_mielke_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('mielke_cdf elementwise')
    ! mielke_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = mielke_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_mielke_sf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('mielke_sf scalar', expected(i), scalar)
    end do
    call scifort_mielke_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('mielke_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = mielke_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_mielke_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('mielke_sf elementwise')
    ! mielke_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = mielke_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_mielke_logcdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('mielke_logcdf scalar', expected(i), scalar)
    end do
    call scifort_mielke_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('mielke_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = mielke_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_mielke_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('mielke_logcdf elementwise')
    ! mielke_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = mielke_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_mielke_logsf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('mielke_logsf scalar', expected(i), scalar)
    end do
    call scifort_mielke_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('mielke_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = mielke_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_mielke_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('mielke_logsf elementwise')
    ! mielke_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = mielke_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_mielke_ppf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('mielke_ppf scalar', expected(i), scalar)
    end do
    call scifort_mielke_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('mielke_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = mielke_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_mielke_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('mielke_ppf elementwise')
    ! mielke_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = mielke_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_mielke_isf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('mielke_isf scalar', expected(i), scalar)
    end do
    call scifort_mielke_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('mielke_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = mielke_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_mielke_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('mielke_isf elementwise')
    ! kappa4_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 0.2_dp
    do i=1,8
        expected(i) = kappa4_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_kappa4_pdf_f64( &
        x(i), 0.5_dp, 0.2_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('kappa4_pdf scalar', expected(i), scalar)
    end do
    call scifort_kappa4_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        0.2_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('kappa4_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = kappa4_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_kappa4_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('kappa4_pdf elementwise')
    ! kappa4_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 0.2_dp
    do i=1,8
        expected(i) = kappa4_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_kappa4_logpdf_f64( &
        x(i), 0.5_dp, 0.2_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('kappa4_logpdf scalar', expected(i), scalar)
    end do
    call scifort_kappa4_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        0.2_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('kappa4_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = kappa4_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_kappa4_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('kappa4_logpdf elementwise')
    ! kappa4_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 0.2_dp
    do i=1,8
        expected(i) = kappa4_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_kappa4_cdf_f64( &
        x(i), 0.5_dp, 0.2_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('kappa4_cdf scalar', expected(i), scalar)
    end do
    call scifort_kappa4_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        0.2_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('kappa4_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = kappa4_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_kappa4_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('kappa4_cdf elementwise')
    ! kappa4_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 0.2_dp
    do i=1,8
        expected(i) = kappa4_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_kappa4_sf_f64( &
        x(i), 0.5_dp, 0.2_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('kappa4_sf scalar', expected(i), scalar)
    end do
    call scifort_kappa4_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        0.2_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('kappa4_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = kappa4_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_kappa4_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('kappa4_sf elementwise')
    ! kappa4_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 0.2_dp
    do i=1,8
        expected(i) = kappa4_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_kappa4_logcdf_f64( &
        x(i), 0.5_dp, 0.2_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('kappa4_logcdf scalar', expected(i), scalar)
    end do
    call scifort_kappa4_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        0.2_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('kappa4_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = kappa4_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_kappa4_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('kappa4_logcdf elementwise')
    ! kappa4_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 0.2_dp
    do i=1,8
        expected(i) = kappa4_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_kappa4_logsf_f64( &
        x(i), 0.5_dp, 0.2_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('kappa4_logsf scalar', expected(i), scalar)
    end do
    call scifort_kappa4_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        0.2_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('kappa4_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = kappa4_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_kappa4_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('kappa4_logsf elementwise')
    ! kappa4_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 0.2_dp
    do i=1,8
        expected(i) = kappa4_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_kappa4_ppf_f64( &
        x(i), 0.5_dp, 0.2_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('kappa4_ppf scalar', expected(i), scalar)
    end do
    call scifort_kappa4_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        0.2_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('kappa4_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = kappa4_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_kappa4_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('kappa4_ppf elementwise')
    ! kappa4_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.5_dp
    shapes(:,2) = 0.2_dp
    do i=1,8
        expected(i) = kappa4_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_kappa4_isf_f64( &
        x(i), 0.5_dp, 0.2_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('kappa4_isf scalar', expected(i), scalar)
    end do
    call scifort_kappa4_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.5_dp, &
        0.2_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('kappa4_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = kappa4_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_kappa4_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('kappa4_isf elementwise')
    ! truncweibull_min_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.05_dp
    shapes(:,3) = 2.0_dp
    do i=1,8
        expected(i) = truncweibull_min_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_truncweibull_min_pdf_f64( &
        x(i), 2.0_dp, 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncweibull_min_pdf scalar', expected(i), scalar)
    end do
    call scifort_truncweibull_min_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.05_dp, 2.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('truncweibull_min_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = truncweibull_min_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_truncweibull_min_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('truncweibull_min_pdf elementwise')
    ! truncweibull_min_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.05_dp
    shapes(:,3) = 2.0_dp
    do i=1,8
        expected(i) = truncweibull_min_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_truncweibull_min_logpdf_f64( &
        x(i), 2.0_dp, 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncweibull_min_logpdf scalar', expected(i), scalar)
    end do
    call scifort_truncweibull_min_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.05_dp, 2.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('truncweibull_min_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = truncweibull_min_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_truncweibull_min_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('truncweibull_min_logpdf elementwise')
    ! truncweibull_min_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.05_dp
    shapes(:,3) = 2.0_dp
    do i=1,8
        expected(i) = truncweibull_min_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_truncweibull_min_cdf_f64( &
        x(i), 2.0_dp, 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncweibull_min_cdf scalar', expected(i), scalar)
    end do
    call scifort_truncweibull_min_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.05_dp, 2.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('truncweibull_min_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = truncweibull_min_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_truncweibull_min_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('truncweibull_min_cdf elementwise')
    ! truncweibull_min_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.05_dp
    shapes(:,3) = 2.0_dp
    do i=1,8
        expected(i) = truncweibull_min_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_truncweibull_min_sf_f64( &
        x(i), 2.0_dp, 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncweibull_min_sf scalar', expected(i), scalar)
    end do
    call scifort_truncweibull_min_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.05_dp, 2.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('truncweibull_min_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = truncweibull_min_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_truncweibull_min_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('truncweibull_min_sf elementwise')
    ! truncweibull_min_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.05_dp
    shapes(:,3) = 2.0_dp
    do i=1,8
        expected(i) = truncweibull_min_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_truncweibull_min_logcdf_f64( &
        x(i), 2.0_dp, 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncweibull_min_logcdf scalar', expected(i), scalar)
    end do
    call scifort_truncweibull_min_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.05_dp, 2.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('truncweibull_min_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = truncweibull_min_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_truncweibull_min_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('truncweibull_min_logcdf elementwise')
    ! truncweibull_min_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.05_dp
    shapes(:,3) = 2.0_dp
    do i=1,8
        expected(i) = truncweibull_min_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_truncweibull_min_logsf_f64( &
        x(i), 2.0_dp, 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncweibull_min_logsf scalar', expected(i), scalar)
    end do
    call scifort_truncweibull_min_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.05_dp, 2.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('truncweibull_min_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = truncweibull_min_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_truncweibull_min_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('truncweibull_min_logsf elementwise')
    ! truncweibull_min_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.05_dp
    shapes(:,3) = 2.0_dp
    do i=1,8
        expected(i) = truncweibull_min_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_truncweibull_min_ppf_f64( &
        x(i), 2.0_dp, 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncweibull_min_ppf scalar', expected(i), scalar)
    end do
    call scifort_truncweibull_min_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.05_dp, 2.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('truncweibull_min_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = truncweibull_min_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_truncweibull_min_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('truncweibull_min_ppf elementwise')
    ! truncweibull_min_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 0.05_dp
    shapes(:,3) = 2.0_dp
    do i=1,8
        expected(i) = truncweibull_min_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_truncweibull_min_isf_f64( &
        x(i), 2.0_dp, 0.05_dp, &
        2.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('truncweibull_min_isf scalar', expected(i), scalar)
    end do
    call scifort_truncweibull_min_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        0.05_dp, 2.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('truncweibull_min_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = truncweibull_min_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_truncweibull_min_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('truncweibull_min_isf elementwise')
    ! gengamma_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = gengamma_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_gengamma_pdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('gengamma_pdf scalar', expected(i), scalar)
    end do
    call scifort_gengamma_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('gengamma_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = gengamma_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_gengamma_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('gengamma_pdf elementwise')
    ! gengamma_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = gengamma_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_gengamma_logpdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('gengamma_logpdf scalar', expected(i), scalar)
    end do
    call scifort_gengamma_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('gengamma_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = gengamma_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_gengamma_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('gengamma_logpdf elementwise')
    ! gengamma_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = gengamma_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_gengamma_cdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('gengamma_cdf scalar', expected(i), scalar)
    end do
    call scifort_gengamma_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('gengamma_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = gengamma_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_gengamma_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('gengamma_cdf elementwise')
    ! gengamma_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = gengamma_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_gengamma_sf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('gengamma_sf scalar', expected(i), scalar)
    end do
    call scifort_gengamma_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('gengamma_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = gengamma_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_gengamma_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('gengamma_sf elementwise')
    ! gengamma_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = gengamma_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_gengamma_logcdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('gengamma_logcdf scalar', expected(i), scalar)
    end do
    call scifort_gengamma_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('gengamma_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = gengamma_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_gengamma_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('gengamma_logcdf elementwise')
    ! gengamma_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = gengamma_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_gengamma_logsf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('gengamma_logsf scalar', expected(i), scalar)
    end do
    call scifort_gengamma_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('gengamma_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = gengamma_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_gengamma_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('gengamma_logsf elementwise')
    ! gengamma_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = gengamma_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_gengamma_ppf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('gengamma_ppf scalar', expected(i), scalar)
    end do
    call scifort_gengamma_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('gengamma_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = gengamma_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_gengamma_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('gengamma_ppf elementwise')
    ! gengamma_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = gengamma_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_gengamma_isf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('gengamma_isf scalar', expected(i), scalar)
    end do
    call scifort_gengamma_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('gengamma_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = gengamma_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_gengamma_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('gengamma_isf elementwise')
    ! crystalball_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = crystalball_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_crystalball_pdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('crystalball_pdf scalar', expected(i), scalar)
    end do
    call scifort_crystalball_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('crystalball_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = crystalball_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_crystalball_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('crystalball_pdf elementwise')
    ! crystalball_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = crystalball_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_crystalball_logpdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('crystalball_logpdf scalar', expected(i), scalar)
    end do
    call scifort_crystalball_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('crystalball_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = crystalball_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_crystalball_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('crystalball_logpdf elementwise')
    ! crystalball_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = crystalball_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_crystalball_cdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('crystalball_cdf scalar', expected(i), scalar)
    end do
    call scifort_crystalball_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('crystalball_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = crystalball_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_crystalball_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('crystalball_cdf elementwise')
    ! crystalball_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = crystalball_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_crystalball_sf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('crystalball_sf scalar', expected(i), scalar)
    end do
    call scifort_crystalball_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('crystalball_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = crystalball_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_crystalball_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('crystalball_sf elementwise')
    ! crystalball_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = crystalball_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_crystalball_logcdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('crystalball_logcdf scalar', expected(i), scalar)
    end do
    call scifort_crystalball_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('crystalball_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = crystalball_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_crystalball_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('crystalball_logcdf elementwise')
    ! crystalball_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = crystalball_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_crystalball_logsf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('crystalball_logsf scalar', expected(i), scalar)
    end do
    call scifort_crystalball_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('crystalball_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = crystalball_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_crystalball_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('crystalball_logsf elementwise')
    ! crystalball_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = crystalball_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_crystalball_ppf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('crystalball_ppf scalar', expected(i), scalar)
    end do
    call scifort_crystalball_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('crystalball_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = crystalball_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_crystalball_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('crystalball_ppf elementwise')
    ! crystalball_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = crystalball_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_crystalball_isf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('crystalball_isf scalar', expected(i), scalar)
    end do
    call scifort_crystalball_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('crystalball_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = crystalball_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_crystalball_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('crystalball_isf elementwise')
    ! jf_skew_t_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = jf_skew_t_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_jf_skew_t_pdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('jf_skew_t_pdf scalar', expected(i), scalar)
    end do
    call scifort_jf_skew_t_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('jf_skew_t_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = jf_skew_t_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_jf_skew_t_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('jf_skew_t_pdf elementwise')
    ! jf_skew_t_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = jf_skew_t_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_jf_skew_t_logpdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('jf_skew_t_logpdf scalar', expected(i), scalar)
    end do
    call scifort_jf_skew_t_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('jf_skew_t_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = jf_skew_t_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_jf_skew_t_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('jf_skew_t_logpdf elementwise')
    ! jf_skew_t_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = jf_skew_t_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_jf_skew_t_cdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('jf_skew_t_cdf scalar', expected(i), scalar)
    end do
    call scifort_jf_skew_t_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('jf_skew_t_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = jf_skew_t_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_jf_skew_t_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('jf_skew_t_cdf elementwise')
    ! jf_skew_t_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = jf_skew_t_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_jf_skew_t_sf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('jf_skew_t_sf scalar', expected(i), scalar)
    end do
    call scifort_jf_skew_t_sf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('jf_skew_t_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = jf_skew_t_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_jf_skew_t_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('jf_skew_t_sf elementwise')
    ! jf_skew_t_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = jf_skew_t_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_jf_skew_t_logcdf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('jf_skew_t_logcdf scalar', expected(i), scalar)
    end do
    call scifort_jf_skew_t_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('jf_skew_t_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = jf_skew_t_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_jf_skew_t_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('jf_skew_t_logcdf elementwise')
    ! jf_skew_t_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = jf_skew_t_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_jf_skew_t_logsf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('jf_skew_t_logsf scalar', expected(i), scalar)
    end do
    call scifort_jf_skew_t_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('jf_skew_t_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = jf_skew_t_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_jf_skew_t_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('jf_skew_t_logsf elementwise')
    ! jf_skew_t_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = jf_skew_t_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_jf_skew_t_ppf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('jf_skew_t_ppf scalar', expected(i), scalar)
    end do
    call scifort_jf_skew_t_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('jf_skew_t_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = jf_skew_t_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_jf_skew_t_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('jf_skew_t_ppf elementwise')
    ! jf_skew_t_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 2.0_dp
    shapes(:,2) = 3.0_dp
    do i=1,8
        expected(i) = jf_skew_t_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
        scalar = scifort_jf_skew_t_isf_f64( &
        x(i), 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp)
        call compare_one('jf_skew_t_isf scalar', expected(i), scalar)
    end do
    call scifort_jf_skew_t_isf_vec_f64( &
        8_c_size_t, c_loc(x), 2.0_dp, &
        3.0_dp, 0.25_dp, 1.5_dp, &
        c_loc(actual), status)
    call compare('jf_skew_t_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    do i=1,8
        expected(i) = jf_skew_t_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        locations(i), scales(i))
    end do
    call scifort_jf_skew_t_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), locations, scales, &
        actual, status)
    call compare('jf_skew_t_isf elementwise')
    ! genexpon_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.0_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = genexpon_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genexpon_pdf_f64( &
        x(i), 1.0_dp, 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genexpon_pdf scalar', expected(i), scalar)
    end do
    call scifort_genexpon_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.0_dp, &
        2.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genexpon_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genexpon_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genexpon_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genexpon_pdf elementwise')
    ! genexpon_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.0_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = genexpon_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genexpon_logpdf_f64( &
        x(i), 1.0_dp, 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genexpon_logpdf scalar', expected(i), scalar)
    end do
    call scifort_genexpon_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.0_dp, &
        2.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genexpon_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genexpon_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genexpon_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genexpon_logpdf elementwise')
    ! genexpon_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.0_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = genexpon_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genexpon_cdf_f64( &
        x(i), 1.0_dp, 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genexpon_cdf scalar', expected(i), scalar)
    end do
    call scifort_genexpon_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.0_dp, &
        2.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genexpon_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genexpon_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genexpon_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genexpon_cdf elementwise')
    ! genexpon_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.0_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = genexpon_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genexpon_sf_f64( &
        x(i), 1.0_dp, 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genexpon_sf scalar', expected(i), scalar)
    end do
    call scifort_genexpon_sf_vec_f64( &
        8_c_size_t, c_loc(x), 1.0_dp, &
        2.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genexpon_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genexpon_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genexpon_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genexpon_sf elementwise')
    ! genexpon_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.0_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = genexpon_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genexpon_logcdf_f64( &
        x(i), 1.0_dp, 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genexpon_logcdf scalar', expected(i), scalar)
    end do
    call scifort_genexpon_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 1.0_dp, &
        2.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genexpon_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genexpon_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genexpon_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genexpon_logcdf elementwise')
    ! genexpon_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.0_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = genexpon_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genexpon_logsf_f64( &
        x(i), 1.0_dp, 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genexpon_logsf scalar', expected(i), scalar)
    end do
    call scifort_genexpon_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 1.0_dp, &
        2.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genexpon_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genexpon_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genexpon_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genexpon_logsf elementwise')
    ! genexpon_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.0_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = genexpon_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genexpon_ppf_f64( &
        x(i), 1.0_dp, 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genexpon_ppf scalar', expected(i), scalar)
    end do
    call scifort_genexpon_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 1.0_dp, &
        2.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genexpon_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genexpon_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genexpon_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genexpon_ppf elementwise')
    ! genexpon_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 1.0_dp
    shapes(:,2) = 2.0_dp
    shapes(:,3) = 1.0_dp
    do i=1,8
        expected(i) = genexpon_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
        scalar = scifort_genexpon_isf_f64( &
        x(i), 1.0_dp, 2.0_dp, &
        1.0_dp, 0.25_dp, 1.5_dp)
        call compare_one('genexpon_isf scalar', expected(i), scalar)
    end do
    call scifort_genexpon_isf_vec_f64( &
        8_c_size_t, c_loc(x), 1.0_dp, &
        2.0_dp, 1.0_dp, 0.25_dp, &
        1.5_dp, c_loc(actual), status)
    call compare('genexpon_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    do i=1,8
        expected(i) = genexpon_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), locations(i), scales(i))
    end do
    call scifort_genexpon_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), locations, &
        scales, actual, status)
    call compare('genexpon_isf elementwise')
    ! dpareto_lognorm_pdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.0_dp
    shapes(:,2) = 1.0_dp
    shapes(:,3) = 2.0_dp
    shapes(:,4) = 3.0_dp
    do i=1,8
        expected(i) = dpareto_lognorm_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_dpareto_lognorm_pdf_f64( &
        x(i), 0.0_dp, 1.0_dp, &
        2.0_dp, 3.0_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('dpareto_lognorm_pdf scalar', expected(i), scalar)
    end do
    call scifort_dpareto_lognorm_pdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, &
        1.0_dp, 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('dpareto_lognorm_pdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = dpareto_lognorm_pdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_dpareto_lognorm_pdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('dpareto_lognorm_pdf elementwise')
    ! dpareto_lognorm_logpdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.0_dp
    shapes(:,2) = 1.0_dp
    shapes(:,3) = 2.0_dp
    shapes(:,4) = 3.0_dp
    do i=1,8
        expected(i) = dpareto_lognorm_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_dpareto_lognorm_logpdf_f64( &
        x(i), 0.0_dp, 1.0_dp, &
        2.0_dp, 3.0_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('dpareto_lognorm_logpdf scalar', expected(i), scalar)
    end do
    call scifort_dpareto_lognorm_logpdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, &
        1.0_dp, 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('dpareto_lognorm_logpdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = dpareto_lognorm_logpdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_dpareto_lognorm_logpdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('dpareto_lognorm_logpdf elementwise')
    ! dpareto_lognorm_cdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.0_dp
    shapes(:,2) = 1.0_dp
    shapes(:,3) = 2.0_dp
    shapes(:,4) = 3.0_dp
    do i=1,8
        expected(i) = dpareto_lognorm_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_dpareto_lognorm_cdf_f64( &
        x(i), 0.0_dp, 1.0_dp, &
        2.0_dp, 3.0_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('dpareto_lognorm_cdf scalar', expected(i), scalar)
    end do
    call scifort_dpareto_lognorm_cdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, &
        1.0_dp, 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('dpareto_lognorm_cdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = dpareto_lognorm_cdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_dpareto_lognorm_cdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('dpareto_lognorm_cdf elementwise')
    ! dpareto_lognorm_sf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.0_dp
    shapes(:,2) = 1.0_dp
    shapes(:,3) = 2.0_dp
    shapes(:,4) = 3.0_dp
    do i=1,8
        expected(i) = dpareto_lognorm_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_dpareto_lognorm_sf_f64( &
        x(i), 0.0_dp, 1.0_dp, &
        2.0_dp, 3.0_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('dpareto_lognorm_sf scalar', expected(i), scalar)
    end do
    call scifort_dpareto_lognorm_sf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, &
        1.0_dp, 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('dpareto_lognorm_sf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = dpareto_lognorm_sf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_dpareto_lognorm_sf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('dpareto_lognorm_sf elementwise')
    ! dpareto_lognorm_logcdf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.0_dp
    shapes(:,2) = 1.0_dp
    shapes(:,3) = 2.0_dp
    shapes(:,4) = 3.0_dp
    do i=1,8
        expected(i) = dpareto_lognorm_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_dpareto_lognorm_logcdf_f64( &
        x(i), 0.0_dp, 1.0_dp, &
        2.0_dp, 3.0_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('dpareto_lognorm_logcdf scalar', expected(i), scalar)
    end do
    call scifort_dpareto_lognorm_logcdf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, &
        1.0_dp, 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('dpareto_lognorm_logcdf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = dpareto_lognorm_logcdf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_dpareto_lognorm_logcdf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('dpareto_lognorm_logcdf elementwise')
    ! dpareto_lognorm_logsf
    x = [neginf, -1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, posinf, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.0_dp
    shapes(:,2) = 1.0_dp
    shapes(:,3) = 2.0_dp
    shapes(:,4) = 3.0_dp
    do i=1,8
        expected(i) = dpareto_lognorm_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_dpareto_lognorm_logsf_f64( &
        x(i), 0.0_dp, 1.0_dp, &
        2.0_dp, 3.0_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('dpareto_lognorm_logsf scalar', expected(i), scalar)
    end do
    call scifort_dpareto_lognorm_logsf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, &
        1.0_dp, 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('dpareto_lognorm_logsf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = dpareto_lognorm_logsf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_dpareto_lognorm_logsf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('dpareto_lognorm_logsf elementwise')
    ! dpareto_lognorm_ppf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.0_dp
    shapes(:,2) = 1.0_dp
    shapes(:,3) = 2.0_dp
    shapes(:,4) = 3.0_dp
    do i=1,8
        expected(i) = dpareto_lognorm_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_dpareto_lognorm_ppf_f64( &
        x(i), 0.0_dp, 1.0_dp, &
        2.0_dp, 3.0_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('dpareto_lognorm_ppf scalar', expected(i), scalar)
    end do
    call scifort_dpareto_lognorm_ppf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, &
        1.0_dp, 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('dpareto_lognorm_ppf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = dpareto_lognorm_ppf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_dpareto_lognorm_ppf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('dpareto_lognorm_ppf elementwise')
    ! dpareto_lognorm_isf
    x = [0.0_dp, 0.2_dp, 0.5_dp, 0.8_dp, 1.0_dp, -0.1_dp, 1.1_dp, nan]
    locations = 0.25_dp
    scales = 1.5_dp
    shapes(:,1) = 0.0_dp
    shapes(:,2) = 1.0_dp
    shapes(:,3) = 2.0_dp
    shapes(:,4) = 3.0_dp
    do i=1,8
        expected(i) = dpareto_lognorm_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
        scalar = scifort_dpareto_lognorm_isf_f64( &
        x(i), 0.0_dp, 1.0_dp, &
        2.0_dp, 3.0_dp, 0.25_dp, &
        1.5_dp)
        call compare_one('dpareto_lognorm_isf scalar', expected(i), scalar)
    end do
    call scifort_dpareto_lognorm_isf_vec_f64( &
        8_c_size_t, c_loc(x), 0.0_dp, &
        1.0_dp, 2.0_dp, 3.0_dp, &
        0.25_dp, 1.5_dp, c_loc(actual), &
        status)
    call compare('dpareto_lognorm_isf uniform')
    scales(2) = -1.0_dp
    locations(3) = nan
    shapes(4,1) = nan
    shapes(5,2) = nan
    shapes(6,3) = nan
    shapes(7,4) = nan
    do i=1,8
        expected(i) = dpareto_lognorm_isf( &
        x(i), shapes(i,1), shapes(i,2), &
        shapes(i,3), shapes(i,4), locations(i), &
        scales(i))
    end do
    call scifort_dpareto_lognorm_isf_elementwise_f64( &
        8_c_size_t, x, shapes(:,1), &
        shapes(:,2), shapes(:,3), shapes(:,4), &
        locations, scales, actual, &
        status)
    call compare('dpareto_lognorm_isf elementwise')
    print '(a,i0)', 'multi-shape probability native/C values: ', cases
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
end program test_multi_shape_probability_c_api
