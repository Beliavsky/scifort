! SPDX-License-Identifier: MIT
! Copyright (c) 2026 SciFort contributors
module scifort_censored_bridge
    !! Flat, copied-data adapters for the existing native censored likelihoods.
    use, intrinsic :: iso_fortran_env, only : int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_kinds, only : dp
    use scifort_math, only : quiet_nan, valid_loc_scale
    use scifort_censored, only : censored_data, make_censored_data, &
        native_normal_loglikelihood => normal_censored_loglikelihood, &
        native_normal_nnlf => normal_censored_nnlf, &
        native_exponential_loglikelihood => exponential_censored_loglikelihood, &
        native_exponential_nnlf => exponential_censored_nnlf, &
        native_weibull_loglikelihood => weibull_censored_loglikelihood, &
        native_weibull_nnlf => weibull_censored_nnlf, &
        native_lognormal_loglikelihood => lognormal_censored_loglikelihood, &
        native_lognormal_nnlf => lognormal_censored_nnlf, &
        native_gamma_loglikelihood => gamma_censored_loglikelihood, &
        native_gamma_nnlf => gamma_censored_nnlf, &
        native_beta_loglikelihood => beta_censored_loglikelihood, &
        native_beta_nnlf => beta_censored_nnlf, &
        native_logistic_loglikelihood => logistic_censored_loglikelihood, &
        native_logistic_nnlf => logistic_censored_nnlf, &
        native_laplace_loglikelihood => laplace_censored_loglikelihood, &
        native_laplace_nnlf => laplace_censored_nnlf, &
        native_cauchy_loglikelihood => cauchy_censored_loglikelihood, &
        native_cauchy_nnlf => cauchy_censored_nnlf, &
        native_rayleigh_loglikelihood => rayleigh_censored_loglikelihood, &
        native_rayleigh_nnlf => rayleigh_censored_nnlf, &
        native_halfnorm_loglikelihood => halfnorm_censored_loglikelihood, &
        native_halfnorm_nnlf => halfnorm_censored_nnlf, &
        native_halfcauchy_loglikelihood => halfcauchy_censored_loglikelihood, &
        native_halfcauchy_nnlf => halfcauchy_censored_nnlf, &
        native_halflogistic_loglikelihood => halflogistic_censored_loglikelihood, &
        native_halflogistic_nnlf => halflogistic_censored_nnlf, &
        native_gumbel_r_loglikelihood => gumbel_r_censored_loglikelihood, &
        native_gumbel_r_nnlf => gumbel_r_censored_nnlf, &
        native_gumbel_l_loglikelihood => gumbel_l_censored_loglikelihood, &
        native_gumbel_l_nnlf => gumbel_l_censored_nnlf, &
        native_levy_loglikelihood => levy_censored_loglikelihood, &
        native_levy_nnlf => levy_censored_nnlf, &
        native_levy_l_loglikelihood => levy_l_censored_loglikelihood, &
        native_levy_l_nnlf => levy_l_censored_nnlf, &
        native_landau_loglikelihood => landau_censored_loglikelihood, &
        native_landau_nnlf => landau_censored_nnlf, &
        native_uniform_loglikelihood => uniform_censored_loglikelihood, &
        native_uniform_nnlf => uniform_censored_nnlf, &
        native_arcsine_loglikelihood => arcsine_censored_loglikelihood, &
        native_arcsine_nnlf => arcsine_censored_nnlf, &
        native_cosine_loglikelihood => cosine_censored_loglikelihood, &
        native_cosine_nnlf => cosine_censored_nnlf, &
        native_anglit_loglikelihood => anglit_censored_loglikelihood, &
        native_anglit_nnlf => anglit_censored_nnlf, &
        native_semicircular_loglikelihood => semicircular_censored_loglikelihood, &
        native_semicircular_nnlf => semicircular_censored_nnlf, &
        native_maxwell_loglikelihood => maxwell_censored_loglikelihood, &
        native_maxwell_nnlf => maxwell_censored_nnlf, &
        native_moyal_loglikelihood => moyal_censored_loglikelihood, &
        native_moyal_nnlf => moyal_censored_nnlf, &
        native_hypsecant_loglikelihood => hypsecant_censored_loglikelihood, &
        native_hypsecant_nnlf => hypsecant_censored_nnlf, &
        native_gibrat_loglikelihood => gibrat_censored_loglikelihood, &
        native_gibrat_nnlf => gibrat_censored_nnlf, &
        native_wald_loglikelihood => wald_censored_loglikelihood, &
        native_wald_nnlf => wald_censored_nnlf, &
        native_kstwobign_loglikelihood => kstwobign_censored_loglikelihood, &
        native_kstwobign_nnlf => kstwobign_censored_nnlf, &
        native_erlang_loglikelihood => erlang_censored_loglikelihood, &
        native_erlang_nnlf => erlang_censored_nnlf, &
        native_invgamma_loglikelihood => invgamma_censored_loglikelihood, &
        native_invgamma_nnlf => invgamma_censored_nnlf, &
        native_invgauss_loglikelihood => invgauss_censored_loglikelihood, &
        native_invgauss_nnlf => invgauss_censored_nnlf, &
        native_recipinvgauss_loglikelihood => recipinvgauss_censored_loglikelihood, &
        native_recipinvgauss_nnlf => recipinvgauss_censored_nnlf, &
        native_dgamma_loglikelihood => dgamma_censored_loglikelihood, &
        native_dgamma_nnlf => dgamma_censored_nnlf, &
        native_dweibull_loglikelihood => dweibull_censored_loglikelihood, &
        native_dweibull_nnlf => dweibull_censored_nnlf, &
        native_loggamma_loglikelihood => loggamma_censored_loglikelihood, &
        native_loggamma_nnlf => loggamma_censored_nnlf, &
        native_gennorm_loglikelihood => gennorm_censored_loglikelihood, &
        native_gennorm_nnlf => gennorm_censored_nnlf, &
        native_halfgennorm_loglikelihood => halfgennorm_censored_loglikelihood, &
        native_halfgennorm_nnlf => halfgennorm_censored_nnlf, &
        native_laplace_asymmetric_loglikelihood => laplace_asymmetric_censored_loglikelihood, &
        native_laplace_asymmetric_nnlf => laplace_asymmetric_censored_nnlf, &
        native_genlogistic_loglikelihood => genlogistic_censored_loglikelihood, &
        native_genlogistic_nnlf => genlogistic_censored_nnlf, &
        native_gompertz_loglikelihood => gompertz_censored_loglikelihood, &
        native_gompertz_nnlf => gompertz_censored_nnlf, &
        native_invweibull_loglikelihood => invweibull_censored_loglikelihood, &
        native_invweibull_nnlf => invweibull_censored_nnlf, &
        native_weibull_max_loglikelihood => weibull_max_censored_loglikelihood, &
        native_weibull_max_nnlf => weibull_max_censored_nnlf, &
        native_fatiguelife_loglikelihood => fatiguelife_censored_loglikelihood, &
        native_fatiguelife_nnlf => fatiguelife_censored_nnlf, &
        native_powerlaw_loglikelihood => powerlaw_censored_loglikelihood, &
        native_powerlaw_nnlf => powerlaw_censored_nnlf, &
        native_fisk_loglikelihood => fisk_censored_loglikelihood, &
        native_fisk_nnlf => fisk_censored_nnlf, &
        native_lomax_loglikelihood => lomax_censored_loglikelihood, &
        native_lomax_nnlf => lomax_censored_nnlf, &
        native_pareto_loglikelihood => pareto_censored_loglikelihood, &
        native_pareto_nnlf => pareto_censored_nnlf, &
        native_loglaplace_loglikelihood => loglaplace_censored_loglikelihood, &
        native_loglaplace_nnlf => loglaplace_censored_nnlf, &
        native_kappa3_loglikelihood => kappa3_censored_loglikelihood, &
        native_kappa3_nnlf => kappa3_censored_nnlf, &
        native_exponpow_loglikelihood => exponpow_censored_loglikelihood, &
        native_exponpow_nnlf => exponpow_censored_nnlf, &
        native_powernorm_loglikelihood => powernorm_censored_loglikelihood, &
        native_powernorm_nnlf => powernorm_censored_nnlf, &
        native_genhalflogistic_loglikelihood => genhalflogistic_censored_loglikelihood, &
        native_genhalflogistic_nnlf => genhalflogistic_censored_nnlf, &
        native_truncexpon_loglikelihood => truncexpon_censored_loglikelihood, &
        native_truncexpon_nnlf => truncexpon_censored_nnlf, &
        native_bradford_loglikelihood => bradford_censored_loglikelihood, &
        native_bradford_nnlf => bradford_censored_nnlf, &
        native_t_loglikelihood => t_censored_loglikelihood, &
        native_t_nnlf => t_censored_nnlf, &
        native_chi2_loglikelihood => chi2_censored_loglikelihood, &
        native_chi2_nnlf => chi2_censored_nnlf, &
        native_chi_loglikelihood => chi_censored_loglikelihood, &
        native_chi_nnlf => chi_censored_nnlf, &
        native_nakagami_loglikelihood => nakagami_censored_loglikelihood, &
        native_nakagami_nnlf => nakagami_censored_nnlf, &
        native_rdist_loglikelihood => rdist_censored_loglikelihood, &
        native_rdist_nnlf => rdist_censored_nnlf, &
        native_skewnorm_loglikelihood => skewnorm_censored_loglikelihood, &
        native_skewnorm_nnlf => skewnorm_censored_nnlf, &
        native_pearson3_loglikelihood => pearson3_censored_loglikelihood, &
        native_pearson3_nnlf => pearson3_censored_nnlf, &
        native_genextreme_loglikelihood => genextreme_censored_loglikelihood, &
        native_genextreme_nnlf => genextreme_censored_nnlf, &
        native_genpareto_loglikelihood => genpareto_censored_loglikelihood, &
        native_genpareto_nnlf => genpareto_censored_nnlf, &
        native_skewcauchy_loglikelihood => skewcauchy_censored_loglikelihood, &
        native_skewcauchy_nnlf => skewcauchy_censored_nnlf, &
        native_foldnorm_loglikelihood => foldnorm_censored_loglikelihood, &
        native_foldnorm_nnlf => foldnorm_censored_nnlf, &
        native_foldcauchy_loglikelihood => foldcauchy_censored_loglikelihood, &
        native_foldcauchy_nnlf => foldcauchy_censored_nnlf, &
        native_tukeylambda_loglikelihood => tukeylambda_censored_loglikelihood, &
        native_tukeylambda_nnlf => tukeylambda_censored_nnlf, &
        native_kstwo_loglikelihood => kstwo_censored_loglikelihood, &
        native_kstwo_nnlf => kstwo_censored_nnlf, &
        native_ksone_loglikelihood => ksone_censored_loglikelihood, &
        native_ksone_nnlf => ksone_censored_nnlf, &
        native_irwinhall_loglikelihood => irwinhall_censored_loglikelihood, &
        native_irwinhall_nnlf => irwinhall_censored_nnlf, &
        native_triang_loglikelihood => triang_censored_loglikelihood, &
        native_triang_nnlf => triang_censored_nnlf, &
        native_vonmises_loglikelihood => vonmises_censored_loglikelihood, &
        native_vonmises_nnlf => vonmises_censored_nnlf, &
        native_vonmises_line_loglikelihood => vonmises_line_censored_loglikelihood, &
        native_vonmises_line_nnlf => vonmises_line_censored_nnlf, &
        native_wrapcauchy_loglikelihood => wrapcauchy_censored_loglikelihood, &
        native_wrapcauchy_nnlf => wrapcauchy_censored_nnlf, &
        native_rice_loglikelihood => rice_censored_loglikelihood, &
        native_rice_nnlf => rice_censored_nnlf, &
        native_exponnorm_loglikelihood => exponnorm_censored_loglikelihood, &
        native_exponnorm_nnlf => exponnorm_censored_nnlf, &
        native_rel_breitwigner_loglikelihood => rel_breitwigner_censored_loglikelihood, &
        native_rel_breitwigner_nnlf => rel_breitwigner_censored_nnlf, &
        native_argus_loglikelihood => argus_censored_loglikelihood, &
        native_argus_nnlf => argus_censored_nnlf, &
        native_alpha_loglikelihood => alpha_censored_loglikelihood, &
        native_alpha_nnlf => alpha_censored_nnlf, &
        native_levy_stable_loglikelihood => levy_stable_censored_loglikelihood, &
        native_levy_stable_nnlf => levy_stable_censored_nnlf, &
        native_studentized_range_loglikelihood => studentized_range_censored_loglikelihood, &
        native_studentized_range_nnlf => studentized_range_censored_nnlf, &
        native_nct_loglikelihood => nct_censored_loglikelihood, &
        native_nct_nnlf => nct_censored_nnlf, &
        native_geninvgauss_loglikelihood => geninvgauss_censored_loglikelihood, &
        native_geninvgauss_nnlf => geninvgauss_censored_nnlf, &
        native_norminvgauss_loglikelihood => norminvgauss_censored_loglikelihood, &
        native_norminvgauss_nnlf => norminvgauss_censored_nnlf, &
        native_genhyperbolic_loglikelihood => genhyperbolic_censored_loglikelihood, &
        native_genhyperbolic_nnlf => genhyperbolic_censored_nnlf, &
        native_ncx2_loglikelihood => ncx2_censored_loglikelihood, &
        native_ncx2_nnlf => ncx2_censored_nnlf, &
        native_ncf_loglikelihood => ncf_censored_loglikelihood, &
        native_ncf_nnlf => ncf_censored_nnlf, &
        native_dpareto_lognorm_loglikelihood => dpareto_lognorm_censored_loglikelihood, &
        native_dpareto_lognorm_nnlf => dpareto_lognorm_censored_nnlf, &
        native_gausshyper_loglikelihood => gausshyper_censored_loglikelihood, &
        native_gausshyper_nnlf => gausshyper_censored_nnlf, &
        native_kappa4_loglikelihood => kappa4_censored_loglikelihood, &
        native_kappa4_nnlf => kappa4_censored_nnlf, &
        native_crystalball_loglikelihood => crystalball_censored_loglikelihood, &
        native_crystalball_nnlf => crystalball_censored_nnlf, &
        native_gengamma_loglikelihood => gengamma_censored_loglikelihood, &
        native_gengamma_nnlf => gengamma_censored_nnlf, &
        native_truncnorm_loglikelihood => truncnorm_censored_loglikelihood, &
        native_truncnorm_nnlf => truncnorm_censored_nnlf, &
        native_truncweibull_min_loglikelihood => truncweibull_min_censored_loglikelihood, &
        native_truncweibull_min_nnlf => truncweibull_min_censored_nnlf, &
        native_f_loglikelihood => f_censored_loglikelihood, &
        native_f_nnlf => f_censored_nnlf, &
        native_jf_skew_t_loglikelihood => jf_skew_t_censored_loglikelihood, &
        native_jf_skew_t_nnlf => jf_skew_t_censored_nnlf, &
        native_loguniform_loglikelihood => loguniform_censored_loglikelihood, &
        native_loguniform_nnlf => loguniform_censored_nnlf, &
        native_truncpareto_loglikelihood => truncpareto_censored_loglikelihood, &
        native_truncpareto_nnlf => truncpareto_censored_nnlf, &
        native_johnsonsb_loglikelihood => johnsonsb_censored_loglikelihood, &
        native_johnsonsb_nnlf => johnsonsb_censored_nnlf, &
        native_johnsonsu_loglikelihood => johnsonsu_censored_loglikelihood, &
        native_johnsonsu_nnlf => johnsonsu_censored_nnlf, &
        native_genexpon_loglikelihood => genexpon_censored_loglikelihood, &
        native_genexpon_nnlf => genexpon_censored_nnlf, &
        native_exponweib_loglikelihood => exponweib_censored_loglikelihood, &
        native_exponweib_nnlf => exponweib_censored_nnlf, &
        native_mielke_loglikelihood => mielke_censored_loglikelihood, &
        native_mielke_nnlf => mielke_censored_nnlf, &
        native_powerlognorm_loglikelihood => powerlognorm_censored_loglikelihood, &
        native_powerlognorm_nnlf => powerlognorm_censored_nnlf, &
        native_betaprime_loglikelihood => betaprime_censored_loglikelihood, &
        native_betaprime_nnlf => betaprime_censored_nnlf, &
        native_trapezoid_loglikelihood => trapezoid_censored_loglikelihood, &
        native_trapezoid_nnlf => trapezoid_censored_nnlf, &
        native_burr_loglikelihood => burr_censored_loglikelihood, &
        native_burr_nnlf => burr_censored_nnlf, &
        native_burr12_loglikelihood => burr12_censored_loglikelihood, &
        native_burr12_nnlf => burr12_censored_nnlf
    implicit none
    private
    public :: censored_normal_loglikelihood
    public :: censored_normal_nnlf
    public :: censored_exponential_loglikelihood
    public :: censored_exponential_nnlf
    public :: censored_weibull_loglikelihood
    public :: censored_weibull_nnlf
    public :: censored_lognormal_loglikelihood
    public :: censored_lognormal_nnlf
    public :: censored_gamma_loglikelihood
    public :: censored_gamma_nnlf
    public :: censored_beta_loglikelihood
    public :: censored_beta_nnlf
    public :: censored_logistic_loglikelihood
    public :: censored_logistic_nnlf
    public :: censored_laplace_loglikelihood
    public :: censored_laplace_nnlf
    public :: censored_cauchy_loglikelihood
    public :: censored_cauchy_nnlf
    public :: censored_rayleigh_loglikelihood
    public :: censored_rayleigh_nnlf
    public :: censored_halfnorm_loglikelihood
    public :: censored_halfnorm_nnlf
    public :: censored_halfcauchy_loglikelihood
    public :: censored_halfcauchy_nnlf
    public :: censored_halflogistic_loglikelihood
    public :: censored_halflogistic_nnlf
    public :: censored_gumbel_r_loglikelihood
    public :: censored_gumbel_r_nnlf
    public :: censored_gumbel_l_loglikelihood
    public :: censored_gumbel_l_nnlf
    public :: censored_levy_loglikelihood
    public :: censored_levy_nnlf
    public :: censored_levy_l_loglikelihood
    public :: censored_levy_l_nnlf
    public :: censored_landau_loglikelihood
    public :: censored_landau_nnlf
    public :: censored_uniform_loglikelihood
    public :: censored_uniform_nnlf
    public :: censored_arcsine_loglikelihood
    public :: censored_arcsine_nnlf
    public :: censored_cosine_loglikelihood
    public :: censored_cosine_nnlf
    public :: censored_anglit_loglikelihood
    public :: censored_anglit_nnlf
    public :: censored_semicircular_loglikelihood
    public :: censored_semicircular_nnlf
    public :: censored_maxwell_loglikelihood
    public :: censored_maxwell_nnlf
    public :: censored_moyal_loglikelihood
    public :: censored_moyal_nnlf
    public :: censored_hypsecant_loglikelihood
    public :: censored_hypsecant_nnlf
    public :: censored_gibrat_loglikelihood
    public :: censored_gibrat_nnlf
    public :: censored_wald_loglikelihood
    public :: censored_wald_nnlf
    public :: censored_kstwobign_loglikelihood
    public :: censored_kstwobign_nnlf
    public :: censored_erlang_loglikelihood
    public :: censored_erlang_nnlf
    public :: censored_invgamma_loglikelihood
    public :: censored_invgamma_nnlf
    public :: censored_invgauss_loglikelihood
    public :: censored_invgauss_nnlf
    public :: censored_recipinvgauss_loglikelihood
    public :: censored_recipinvgauss_nnlf
    public :: censored_dgamma_loglikelihood
    public :: censored_dgamma_nnlf
    public :: censored_dweibull_loglikelihood
    public :: censored_dweibull_nnlf
    public :: censored_loggamma_loglikelihood
    public :: censored_loggamma_nnlf
    public :: censored_gennorm_loglikelihood
    public :: censored_gennorm_nnlf
    public :: censored_halfgennorm_loglikelihood
    public :: censored_halfgennorm_nnlf
    public :: censored_laplace_asymmetric_loglikelihood
    public :: censored_laplace_asymmetric_nnlf
    public :: censored_genlogistic_loglikelihood
    public :: censored_genlogistic_nnlf
    public :: censored_gompertz_loglikelihood
    public :: censored_gompertz_nnlf
    public :: censored_invweibull_loglikelihood
    public :: censored_invweibull_nnlf
    public :: censored_weibull_max_loglikelihood
    public :: censored_weibull_max_nnlf
    public :: censored_fatiguelife_loglikelihood
    public :: censored_fatiguelife_nnlf
    public :: censored_powerlaw_loglikelihood
    public :: censored_powerlaw_nnlf
    public :: censored_fisk_loglikelihood
    public :: censored_fisk_nnlf
    public :: censored_lomax_loglikelihood
    public :: censored_lomax_nnlf
    public :: censored_pareto_loglikelihood
    public :: censored_pareto_nnlf
    public :: censored_loglaplace_loglikelihood
    public :: censored_loglaplace_nnlf
    public :: censored_kappa3_loglikelihood
    public :: censored_kappa3_nnlf
    public :: censored_exponpow_loglikelihood
    public :: censored_exponpow_nnlf
    public :: censored_powernorm_loglikelihood
    public :: censored_powernorm_nnlf
    public :: censored_genhalflogistic_loglikelihood
    public :: censored_genhalflogistic_nnlf
    public :: censored_truncexpon_loglikelihood
    public :: censored_truncexpon_nnlf
    public :: censored_bradford_loglikelihood
    public :: censored_bradford_nnlf
    public :: censored_t_loglikelihood
    public :: censored_t_nnlf
    public :: censored_chi2_loglikelihood
    public :: censored_chi2_nnlf
    public :: censored_chi_loglikelihood
    public :: censored_chi_nnlf
    public :: censored_nakagami_loglikelihood
    public :: censored_nakagami_nnlf
    public :: censored_rdist_loglikelihood
    public :: censored_rdist_nnlf
    public :: censored_skewnorm_loglikelihood
    public :: censored_skewnorm_nnlf
    public :: censored_pearson3_loglikelihood
    public :: censored_pearson3_nnlf
    public :: censored_genextreme_loglikelihood
    public :: censored_genextreme_nnlf
    public :: censored_genpareto_loglikelihood
    public :: censored_genpareto_nnlf
    public :: censored_skewcauchy_loglikelihood
    public :: censored_skewcauchy_nnlf
    public :: censored_foldnorm_loglikelihood
    public :: censored_foldnorm_nnlf
    public :: censored_foldcauchy_loglikelihood
    public :: censored_foldcauchy_nnlf
    public :: censored_tukeylambda_loglikelihood
    public :: censored_tukeylambda_nnlf
    public :: censored_kstwo_loglikelihood
    public :: censored_kstwo_nnlf
    public :: censored_ksone_loglikelihood
    public :: censored_ksone_nnlf
    public :: censored_irwinhall_loglikelihood
    public :: censored_irwinhall_nnlf
    public :: censored_triang_loglikelihood
    public :: censored_triang_nnlf
    public :: censored_vonmises_loglikelihood
    public :: censored_vonmises_nnlf
    public :: censored_vonmises_line_loglikelihood
    public :: censored_vonmises_line_nnlf
    public :: censored_wrapcauchy_loglikelihood
    public :: censored_wrapcauchy_nnlf
    public :: censored_rice_loglikelihood
    public :: censored_rice_nnlf
    public :: censored_exponnorm_loglikelihood
    public :: censored_exponnorm_nnlf
    public :: censored_rel_breitwigner_loglikelihood
    public :: censored_rel_breitwigner_nnlf
    public :: censored_argus_loglikelihood
    public :: censored_argus_nnlf
    public :: censored_alpha_loglikelihood
    public :: censored_alpha_nnlf
    public :: censored_levy_stable_loglikelihood
    public :: censored_levy_stable_nnlf
    public :: censored_studentized_range_loglikelihood
    public :: censored_studentized_range_nnlf
    public :: censored_nct_loglikelihood
    public :: censored_nct_nnlf
    public :: censored_geninvgauss_loglikelihood
    public :: censored_geninvgauss_nnlf
    public :: censored_norminvgauss_loglikelihood
    public :: censored_norminvgauss_nnlf
    public :: censored_genhyperbolic_loglikelihood
    public :: censored_genhyperbolic_nnlf
    public :: censored_ncx2_loglikelihood
    public :: censored_ncx2_nnlf
    public :: censored_ncf_loglikelihood
    public :: censored_ncf_nnlf
    public :: censored_dpareto_lognorm_loglikelihood
    public :: censored_dpareto_lognorm_nnlf
    public :: censored_gausshyper_loglikelihood
    public :: censored_gausshyper_nnlf
    public :: censored_kappa4_loglikelihood
    public :: censored_kappa4_nnlf
    public :: censored_crystalball_loglikelihood
    public :: censored_crystalball_nnlf
    public :: censored_gengamma_loglikelihood
    public :: censored_gengamma_nnlf
    public :: censored_truncnorm_loglikelihood
    public :: censored_truncnorm_nnlf
    public :: censored_truncweibull_min_loglikelihood
    public :: censored_truncweibull_min_nnlf
    public :: censored_f_loglikelihood
    public :: censored_f_nnlf
    public :: censored_jf_skew_t_loglikelihood
    public :: censored_jf_skew_t_nnlf
    public :: censored_loguniform_loglikelihood
    public :: censored_loguniform_nnlf
    public :: censored_truncpareto_loglikelihood
    public :: censored_truncpareto_nnlf
    public :: censored_johnsonsb_loglikelihood
    public :: censored_johnsonsb_nnlf
    public :: censored_johnsonsu_loglikelihood
    public :: censored_johnsonsu_nnlf
    public :: censored_genexpon_loglikelihood
    public :: censored_genexpon_nnlf
    public :: censored_exponweib_loglikelihood
    public :: censored_exponweib_nnlf
    public :: censored_mielke_loglikelihood
    public :: censored_mielke_nnlf
    public :: censored_powerlognorm_loglikelihood
    public :: censored_powerlognorm_nnlf
    public :: censored_betaprime_loglikelihood
    public :: censored_betaprime_nnlf
    public :: censored_trapezoid_loglikelihood
    public :: censored_trapezoid_nnlf
    public :: censored_burr_loglikelihood
    public :: censored_burr_nnlf
    public :: censored_burr12_loglikelihood
    public :: censored_burr12_nnlf
contains
    subroutine censored_normal_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate normal log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite mean
        real(dp), intent(in) :: scale !! finite positive standard deviation
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_normal_loglikelihood(data,loc, scale)
    end subroutine censored_normal_loglikelihood

    subroutine censored_normal_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate normal negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite mean
        real(dp), intent(in) :: scale !! finite positive standard deviation
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_normal_nnlf(data,loc, scale)
    end subroutine censored_normal_nnlf

    subroutine censored_exponential_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate exponential log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponential_loglikelihood(data,loc, scale)
    end subroutine censored_exponential_loglikelihood

    subroutine censored_exponential_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate exponential negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponential_nnlf(data,loc, scale)
    end subroutine censored_exponential_nnlf

    subroutine censored_weibull_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate weibull log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_weibull_loglikelihood(data,c, loc, scale)
    end subroutine censored_weibull_loglikelihood

    subroutine censored_weibull_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate weibull negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_weibull_nnlf(data,c, loc, scale)
    end subroutine censored_weibull_nnlf

    subroutine censored_lognormal_loglikelihood(uncensored, left, right, lower, upper, &
            s, loc, scale, value, status)
        !! Evaluate lognormal log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: s !! finite positive standard deviation of log(x-loc)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(s)) return
        if (s <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_lognormal_loglikelihood(data,s, loc, scale)
    end subroutine censored_lognormal_loglikelihood

    subroutine censored_lognormal_nnlf(uncensored, left, right, lower, upper, &
            s, loc, scale, value, status)
        !! Evaluate lognormal negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: s !! finite positive standard deviation of log(x-loc)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(s)) return
        if (s <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_lognormal_nnlf(data,s, loc, scale)
    end subroutine censored_lognormal_nnlf

    subroutine censored_gamma_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate gamma log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive gamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive inverse rate
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gamma_loglikelihood(data,a, loc, scale)
    end subroutine censored_gamma_loglikelihood

    subroutine censored_gamma_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate gamma negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive gamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive inverse rate
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gamma_nnlf(data,a, loc, scale)
    end subroutine censored_gamma_nnlf

    subroutine censored_beta_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate beta log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive first beta shape
        real(dp), intent(in) :: b !! finite positive second beta shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve the native requirement for a finite rounded upper support edge.
        if (loc > 0.0_dp) then
            if (scale > huge(1.0_dp)-loc) return
        end if
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_beta_loglikelihood(data,a, b, loc, scale)
    end subroutine censored_beta_loglikelihood

    subroutine censored_beta_nnlf(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate beta negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive first beta shape
        real(dp), intent(in) :: b !! finite positive second beta shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve the native requirement for a finite rounded upper support edge.
        if (loc > 0.0_dp) then
            if (scale > huge(1.0_dp)-loc) return
        end if
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_beta_nnlf(data,a, b, loc, scale)
    end subroutine censored_beta_nnlf

    subroutine censored_logistic_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate logistic log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive logistic scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_logistic_loglikelihood(data,loc, scale)
    end subroutine censored_logistic_loglikelihood

    subroutine censored_logistic_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate logistic negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive logistic scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_logistic_nnlf(data,loc, scale)
    end subroutine censored_logistic_nnlf

    subroutine censored_laplace_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate laplace log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive mean absolute deviation
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_laplace_loglikelihood(data,loc, scale)
    end subroutine censored_laplace_loglikelihood

    subroutine censored_laplace_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate laplace negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite center
        real(dp), intent(in) :: scale !! finite positive mean absolute deviation
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_laplace_nnlf(data,loc, scale)
    end subroutine censored_laplace_nnlf

    subroutine censored_cauchy_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate cauchy log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite median
        real(dp), intent(in) :: scale !! finite positive half width at half maximum
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_cauchy_loglikelihood(data,loc, scale)
    end subroutine censored_cauchy_loglikelihood

    subroutine censored_cauchy_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate cauchy negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite median
        real(dp), intent(in) :: scale !! finite positive half width at half maximum
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_cauchy_nnlf(data,loc, scale)
    end subroutine censored_cauchy_nnlf

    subroutine censored_rayleigh_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate rayleigh log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive Rayleigh scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rayleigh_loglikelihood(data,loc, scale)
    end subroutine censored_rayleigh_loglikelihood

    subroutine censored_rayleigh_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate rayleigh negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive Rayleigh scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rayleigh_nnlf(data,loc, scale)
    end subroutine censored_rayleigh_nnlf

    subroutine censored_halfnorm_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halfnorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfnorm_loglikelihood(data,loc, scale)
    end subroutine censored_halfnorm_loglikelihood

    subroutine censored_halfnorm_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halfnorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfnorm_nnlf(data,loc, scale)
    end subroutine censored_halfnorm_nnlf

    subroutine censored_halfcauchy_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halfcauchy log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfcauchy_loglikelihood(data,loc, scale)
    end subroutine censored_halfcauchy_loglikelihood

    subroutine censored_halfcauchy_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halfcauchy negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfcauchy_nnlf(data,loc, scale)
    end subroutine censored_halfcauchy_nnlf

    subroutine censored_halflogistic_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halflogistic log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halflogistic_loglikelihood(data,loc, scale)
    end subroutine censored_halflogistic_loglikelihood

    subroutine censored_halflogistic_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate halflogistic negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halflogistic_nnlf(data,loc, scale)
    end subroutine censored_halflogistic_nnlf

    subroutine censored_gumbel_r_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gumbel_r log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gumbel_r_loglikelihood(data,loc, scale)
    end subroutine censored_gumbel_r_loglikelihood

    subroutine censored_gumbel_r_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gumbel_r negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gumbel_r_nnlf(data,loc, scale)
    end subroutine censored_gumbel_r_nnlf

    subroutine censored_gumbel_l_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gumbel_l log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gumbel_l_loglikelihood(data,loc, scale)
    end subroutine censored_gumbel_l_loglikelihood

    subroutine censored_gumbel_l_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gumbel_l negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gumbel_l_nnlf(data,loc, scale)
    end subroutine censored_gumbel_l_nnlf

    subroutine censored_levy_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate levy log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_loglikelihood(data,loc, scale)
    end subroutine censored_levy_loglikelihood

    subroutine censored_levy_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate levy negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_nnlf(data,loc, scale)
    end subroutine censored_levy_nnlf

    subroutine censored_levy_l_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate levy_l log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_l_loglikelihood(data,loc, scale)
    end subroutine censored_levy_l_loglikelihood

    subroutine censored_levy_l_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate levy_l negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_l_nnlf(data,loc, scale)
    end subroutine censored_levy_l_nnlf

    subroutine censored_landau_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate landau log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_landau_loglikelihood(data,loc, scale)
    end subroutine censored_landau_loglikelihood

    subroutine censored_landau_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate landau negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_landau_nnlf(data,loc, scale)
    end subroutine censored_landau_nnlf

    subroutine censored_uniform_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate uniform log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_uniform_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_uniform_loglikelihood(data,loc, scale)
    end subroutine censored_uniform_loglikelihood

    subroutine censored_uniform_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate uniform negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_uniform_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_uniform_nnlf(data,loc, scale)
    end subroutine censored_uniform_nnlf

    subroutine censored_arcsine_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate arcsine log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_arcsine_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_arcsine_loglikelihood(data,loc, scale)
    end subroutine censored_arcsine_loglikelihood

    subroutine censored_arcsine_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate arcsine negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive support width
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_arcsine_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_arcsine_nnlf(data,loc, scale)
    end subroutine censored_arcsine_nnlf

    subroutine censored_cosine_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate cosine log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_cosine_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_cosine_loglikelihood(data,loc, scale)
    end subroutine censored_cosine_loglikelihood

    subroutine censored_cosine_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate cosine negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_cosine_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_cosine_nnlf(data,loc, scale)
    end subroutine censored_cosine_nnlf

    subroutine censored_anglit_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate anglit log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_anglit_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_anglit_loglikelihood(data,loc, scale)
    end subroutine censored_anglit_loglikelihood

    subroutine censored_anglit_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate anglit negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_anglit_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_anglit_nnlf(data,loc, scale)
    end subroutine censored_anglit_nnlf

    subroutine censored_semicircular_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate semicircular log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_semicircular_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_semicircular_loglikelihood(data,loc, scale)
    end subroutine censored_semicircular_loglikelihood

    subroutine censored_semicircular_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate semicircular negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite support center
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Delegate finite/distinguishable support checks to the native family.
        if (.not. ieee_is_finite(native_semicircular_loglikelihood(empty,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_semicircular_nnlf(data,loc, scale)
    end subroutine censored_semicircular_nnlf

    subroutine censored_maxwell_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate maxwell log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_maxwell_loglikelihood(data,loc, scale)
    end subroutine censored_maxwell_loglikelihood

    subroutine censored_maxwell_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate maxwell negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_maxwell_nnlf(data,loc, scale)
    end subroutine censored_maxwell_nnlf

    subroutine censored_moyal_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate moyal log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_moyal_loglikelihood(data,loc, scale)
    end subroutine censored_moyal_loglikelihood

    subroutine censored_moyal_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate moyal negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_moyal_nnlf(data,loc, scale)
    end subroutine censored_moyal_nnlf

    subroutine censored_hypsecant_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate hypsecant log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_hypsecant_loglikelihood(data,loc, scale)
    end subroutine censored_hypsecant_loglikelihood

    subroutine censored_hypsecant_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate hypsecant negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_hypsecant_nnlf(data,loc, scale)
    end subroutine censored_hypsecant_nnlf

    subroutine censored_gibrat_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gibrat log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gibrat_loglikelihood(data,loc, scale)
    end subroutine censored_gibrat_loglikelihood

    subroutine censored_gibrat_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate gibrat negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive exp(mean(log(x-loc)))
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gibrat_nnlf(data,loc, scale)
    end subroutine censored_gibrat_nnlf

    subroutine censored_wald_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate wald log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_wald_loglikelihood(data,loc, scale)
    end subroutine censored_wald_loglikelihood

    subroutine censored_wald_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate wald negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_wald_nnlf(data,loc, scale)
    end subroutine censored_wald_nnlf

    subroutine censored_kstwobign_loglikelihood(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate kstwobign log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kstwobign_loglikelihood(data,loc, scale)
    end subroutine censored_kstwobign_loglikelihood

    subroutine censored_kstwobign_nnlf(uncensored, left, right, lower, upper, &
            loc, scale, value, status)
        !! Evaluate kstwobign negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kstwobign_nnlf(data,loc, scale)
    end subroutine censored_kstwobign_nnlf

    subroutine censored_erlang_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate erlang log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive erlang shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_erlang_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_erlang_loglikelihood(data,a, loc, scale)
    end subroutine censored_erlang_loglikelihood

    subroutine censored_erlang_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate erlang negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive erlang shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_erlang_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_erlang_nnlf(data,a, loc, scale)
    end subroutine censored_erlang_nnlf

    subroutine censored_invgamma_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate invgamma log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive invgamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_invgamma_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_invgamma_loglikelihood(data,a, loc, scale)
    end subroutine censored_invgamma_loglikelihood

    subroutine censored_invgamma_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate invgamma negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive invgamma shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_invgamma_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_invgamma_nnlf(data,a, loc, scale)
    end subroutine censored_invgamma_nnlf

    subroutine censored_invgauss_loglikelihood(uncensored, left, right, lower, upper, &
            mu_shape, loc, scale, value, status)
        !! Evaluate invgauss log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: mu_shape !! finite positive invgauss shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(mu_shape)) return
        if (mu_shape <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_invgauss_loglikelihood(empty,mu_shape,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_invgauss_loglikelihood(data,mu_shape, loc, scale)
    end subroutine censored_invgauss_loglikelihood

    subroutine censored_invgauss_nnlf(uncensored, left, right, lower, upper, &
            mu_shape, loc, scale, value, status)
        !! Evaluate invgauss negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: mu_shape !! finite positive invgauss shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(mu_shape)) return
        if (mu_shape <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_invgauss_loglikelihood(empty,mu_shape,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_invgauss_nnlf(data,mu_shape, loc, scale)
    end subroutine censored_invgauss_nnlf

    subroutine censored_recipinvgauss_loglikelihood(uncensored, left, right, lower, upper, &
            mu_shape, loc, scale, value, status)
        !! Evaluate recipinvgauss log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: mu_shape !! finite positive recipinvgauss shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(mu_shape)) return
        if (mu_shape <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_recipinvgauss_loglikelihood(empty,mu_shape,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_recipinvgauss_loglikelihood(data,mu_shape, loc, scale)
    end subroutine censored_recipinvgauss_loglikelihood

    subroutine censored_recipinvgauss_nnlf(uncensored, left, right, lower, upper, &
            mu_shape, loc, scale, value, status)
        !! Evaluate recipinvgauss negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: mu_shape !! finite positive recipinvgauss shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(mu_shape)) return
        if (mu_shape <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_recipinvgauss_loglikelihood(empty,mu_shape,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_recipinvgauss_nnlf(data,mu_shape, loc, scale)
    end subroutine censored_recipinvgauss_nnlf

    subroutine censored_dgamma_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate dgamma log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive dgamma shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_dgamma_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_dgamma_loglikelihood(data,a, loc, scale)
    end subroutine censored_dgamma_loglikelihood

    subroutine censored_dgamma_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate dgamma negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive dgamma shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_dgamma_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_dgamma_nnlf(data,a, loc, scale)
    end subroutine censored_dgamma_nnlf

    subroutine censored_dweibull_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate dweibull log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive dweibull shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_dweibull_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_dweibull_loglikelihood(data,c, loc, scale)
    end subroutine censored_dweibull_loglikelihood

    subroutine censored_dweibull_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate dweibull negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive dweibull shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_dweibull_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_dweibull_nnlf(data,c, loc, scale)
    end subroutine censored_dweibull_nnlf

    subroutine censored_loggamma_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate loggamma log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive loggamma shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_loggamma_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_loggamma_loglikelihood(data,c, loc, scale)
    end subroutine censored_loggamma_loglikelihood

    subroutine censored_loggamma_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate loggamma negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive loggamma shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_loggamma_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_loggamma_nnlf(data,c, loc, scale)
    end subroutine censored_loggamma_nnlf

    subroutine censored_gennorm_loglikelihood(uncensored, left, right, lower, upper, &
            beta, loc, scale, value, status)
        !! Evaluate gennorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: beta !! finite positive gennorm shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(beta)) return
        if (beta <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_gennorm_loglikelihood(empty,beta,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gennorm_loglikelihood(data,beta, loc, scale)
    end subroutine censored_gennorm_loglikelihood

    subroutine censored_gennorm_nnlf(uncensored, left, right, lower, upper, &
            beta, loc, scale, value, status)
        !! Evaluate gennorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: beta !! finite positive gennorm shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(beta)) return
        if (beta <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_gennorm_loglikelihood(empty,beta,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gennorm_nnlf(data,beta, loc, scale)
    end subroutine censored_gennorm_nnlf

    subroutine censored_halfgennorm_loglikelihood(uncensored, left, right, lower, upper, &
            beta, loc, scale, value, status)
        !! Evaluate halfgennorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: beta !! finite positive halfgennorm shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(beta)) return
        if (beta <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_halfgennorm_loglikelihood(empty,beta,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfgennorm_loglikelihood(data,beta, loc, scale)
    end subroutine censored_halfgennorm_loglikelihood

    subroutine censored_halfgennorm_nnlf(uncensored, left, right, lower, upper, &
            beta, loc, scale, value, status)
        !! Evaluate halfgennorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: beta !! finite positive halfgennorm shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(beta)) return
        if (beta <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_halfgennorm_loglikelihood(empty,beta,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_halfgennorm_nnlf(data,beta, loc, scale)
    end subroutine censored_halfgennorm_nnlf

    subroutine censored_laplace_asymmetric_loglikelihood(uncensored, left, right, lower, upper, &
            kappa, loc, scale, value, status)
        !! Evaluate laplace_asymmetric log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: kappa !! finite positive laplace_asymmetric shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(kappa)) return
        if (kappa <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_laplace_asymmetric_loglikelihood(empty,kappa,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_laplace_asymmetric_loglikelihood(data,kappa, loc, scale)
    end subroutine censored_laplace_asymmetric_loglikelihood

    subroutine censored_laplace_asymmetric_nnlf(uncensored, left, right, lower, upper, &
            kappa, loc, scale, value, status)
        !! Evaluate laplace_asymmetric negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: kappa !! finite positive laplace_asymmetric shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(kappa)) return
        if (kappa <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_laplace_asymmetric_loglikelihood(empty,kappa,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_laplace_asymmetric_nnlf(data,kappa, loc, scale)
    end subroutine censored_laplace_asymmetric_nnlf

    subroutine censored_genlogistic_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate genlogistic log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive genlogistic shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genlogistic_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genlogistic_loglikelihood(data,c, loc, scale)
    end subroutine censored_genlogistic_loglikelihood

    subroutine censored_genlogistic_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate genlogistic negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive genlogistic shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genlogistic_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genlogistic_nnlf(data,c, loc, scale)
    end subroutine censored_genlogistic_nnlf

    subroutine censored_gompertz_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate gompertz log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive gompertz shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_gompertz_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gompertz_loglikelihood(data,c, loc, scale)
    end subroutine censored_gompertz_loglikelihood

    subroutine censored_gompertz_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate gompertz negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive gompertz shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_gompertz_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gompertz_nnlf(data,c, loc, scale)
    end subroutine censored_gompertz_nnlf

    subroutine censored_invweibull_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate invweibull log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive invweibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_invweibull_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_invweibull_loglikelihood(data,c, loc, scale)
    end subroutine censored_invweibull_loglikelihood

    subroutine censored_invweibull_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate invweibull negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive invweibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_invweibull_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_invweibull_nnlf(data,c, loc, scale)
    end subroutine censored_invweibull_nnlf

    subroutine censored_weibull_max_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate weibull_max log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive weibull_max shape
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_weibull_max_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_weibull_max_loglikelihood(data,c, loc, scale)
    end subroutine censored_weibull_max_loglikelihood

    subroutine censored_weibull_max_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate weibull_max negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive weibull_max shape
        real(dp), intent(in) :: loc !! finite upper support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_weibull_max_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_weibull_max_nnlf(data,c, loc, scale)
    end subroutine censored_weibull_max_nnlf

    subroutine censored_fatiguelife_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate fatiguelife log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive fatiguelife shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_fatiguelife_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_fatiguelife_loglikelihood(data,c, loc, scale)
    end subroutine censored_fatiguelife_loglikelihood

    subroutine censored_fatiguelife_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate fatiguelife negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive fatiguelife shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_fatiguelife_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_fatiguelife_nnlf(data,c, loc, scale)
    end subroutine censored_fatiguelife_nnlf

    subroutine censored_powerlaw_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate powerlaw log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive powerlaw shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_powerlaw_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_powerlaw_loglikelihood(data,a, loc, scale)
    end subroutine censored_powerlaw_loglikelihood

    subroutine censored_powerlaw_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate powerlaw negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive powerlaw shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_powerlaw_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_powerlaw_nnlf(data,a, loc, scale)
    end subroutine censored_powerlaw_nnlf

    subroutine censored_fisk_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate fisk log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive fisk shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_fisk_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_fisk_loglikelihood(data,c, loc, scale)
    end subroutine censored_fisk_loglikelihood

    subroutine censored_fisk_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate fisk negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive fisk shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_fisk_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_fisk_nnlf(data,c, loc, scale)
    end subroutine censored_fisk_nnlf

    subroutine censored_lomax_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate lomax log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive lomax shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_lomax_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_lomax_loglikelihood(data,c, loc, scale)
    end subroutine censored_lomax_loglikelihood

    subroutine censored_lomax_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate lomax negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive lomax shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_lomax_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_lomax_nnlf(data,c, loc, scale)
    end subroutine censored_lomax_nnlf

    subroutine censored_pareto_loglikelihood(uncensored, left, right, lower, upper, &
            b, loc, scale, value, status)
        !! Evaluate pareto log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! finite positive pareto shape
        real(dp), intent(in) :: loc !! finite support shift; lower support edge is loc+scale
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_pareto_loglikelihood(empty,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_pareto_loglikelihood(data,b, loc, scale)
    end subroutine censored_pareto_loglikelihood

    subroutine censored_pareto_nnlf(uncensored, left, right, lower, upper, &
            b, loc, scale, value, status)
        !! Evaluate pareto negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! finite positive pareto shape
        real(dp), intent(in) :: loc !! finite support shift; lower support edge is loc+scale
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_pareto_loglikelihood(empty,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_pareto_nnlf(data,b, loc, scale)
    end subroutine censored_pareto_nnlf

    subroutine censored_loglaplace_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate loglaplace log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive loglaplace shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_loglaplace_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_loglaplace_loglikelihood(data,c, loc, scale)
    end subroutine censored_loglaplace_loglikelihood

    subroutine censored_loglaplace_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate loglaplace negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive loglaplace shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_loglaplace_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_loglaplace_nnlf(data,c, loc, scale)
    end subroutine censored_loglaplace_nnlf

    subroutine censored_kappa3_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate kappa3 log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive kappa3 shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_kappa3_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kappa3_loglikelihood(data,a, loc, scale)
    end subroutine censored_kappa3_loglikelihood

    subroutine censored_kappa3_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate kappa3 negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive kappa3 shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(a)) return
        if (a <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_kappa3_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kappa3_nnlf(data,a, loc, scale)
    end subroutine censored_kappa3_nnlf

    subroutine censored_exponpow_loglikelihood(uncensored, left, right, lower, upper, &
            b, loc, scale, value, status)
        !! Evaluate exponpow log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! finite positive exponpow shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_exponpow_loglikelihood(empty,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponpow_loglikelihood(data,b, loc, scale)
    end subroutine censored_exponpow_loglikelihood

    subroutine censored_exponpow_nnlf(uncensored, left, right, lower, upper, &
            b, loc, scale, value, status)
        !! Evaluate exponpow negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! finite positive exponpow shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_exponpow_loglikelihood(empty,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponpow_nnlf(data,b, loc, scale)
    end subroutine censored_exponpow_nnlf

    subroutine censored_powernorm_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate powernorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive powernorm shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_powernorm_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_powernorm_loglikelihood(data,c, loc, scale)
    end subroutine censored_powernorm_loglikelihood

    subroutine censored_powernorm_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate powernorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive powernorm shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_powernorm_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_powernorm_nnlf(data,c, loc, scale)
    end subroutine censored_powernorm_nnlf

    subroutine censored_genhalflogistic_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate genhalflogistic log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive genhalflogistic shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genhalflogistic_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genhalflogistic_loglikelihood(data,c, loc, scale)
    end subroutine censored_genhalflogistic_loglikelihood

    subroutine censored_genhalflogistic_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate genhalflogistic negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive genhalflogistic shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genhalflogistic_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genhalflogistic_nnlf(data,c, loc, scale)
    end subroutine censored_genhalflogistic_nnlf

    subroutine censored_truncexpon_loglikelihood(uncensored, left, right, lower, upper, &
            b, loc, scale, value, status)
        !! Evaluate truncexpon log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! finite positive truncexpon shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_truncexpon_loglikelihood(empty,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_truncexpon_loglikelihood(data,b, loc, scale)
    end subroutine censored_truncexpon_loglikelihood

    subroutine censored_truncexpon_nnlf(uncensored, left, right, lower, upper, &
            b, loc, scale, value, status)
        !! Evaluate truncexpon negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! finite positive truncexpon shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(b)) return
        if (b <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_truncexpon_loglikelihood(empty,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_truncexpon_nnlf(data,b, loc, scale)
    end subroutine censored_truncexpon_nnlf

    subroutine censored_bradford_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate bradford log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive bradford shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_bradford_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_bradford_loglikelihood(data,c, loc, scale)
    end subroutine censored_bradford_loglikelihood

    subroutine censored_bradford_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate bradford negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive bradford shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        if (.not. ieee_is_finite(c)) return
        if (c <= 0.0_dp) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_bradford_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_bradford_nnlf(data,c, loc, scale)
    end subroutine censored_bradford_nnlf

    subroutine censored_t_loglikelihood(uncensored, left, right, lower, upper, &
            df, loc, scale, value, status)
        !! Evaluate t log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in [2*tiny,1e6], or +infinity
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_t_loglikelihood(empty,df,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_t_loglikelihood(data,df, loc, scale)
    end subroutine censored_t_loglikelihood

    subroutine censored_t_nnlf(uncensored, left, right, lower, upper, &
            df, loc, scale, value, status)
        !! Evaluate t negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in [2*tiny,1e6], or +infinity
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_t_loglikelihood(empty,df,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_t_nnlf(data,df, loc, scale)
    end subroutine censored_t_nnlf

    subroutine censored_chi2_loglikelihood(uncensored, left, right, lower, upper, &
            df, loc, scale, value, status)
        !! Evaluate chi2 log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in (0,2e6], with positive fl(df/2)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_chi2_loglikelihood(empty,df,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_chi2_loglikelihood(data,df, loc, scale)
    end subroutine censored_chi2_loglikelihood

    subroutine censored_chi2_nnlf(uncensored, left, right, lower, upper, &
            df, loc, scale, value, status)
        !! Evaluate chi2 negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in (0,2e6], with positive fl(df/2)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_chi2_loglikelihood(empty,df,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_chi2_nnlf(data,df, loc, scale)
    end subroutine censored_chi2_nnlf

    subroutine censored_chi_loglikelihood(uncensored, left, right, lower, upper, &
            df, loc, scale, value, status)
        !! Evaluate chi log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in (0,2e6], with positive fl(df/2)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_chi_loglikelihood(empty,df,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_chi_loglikelihood(data,df, loc, scale)
    end subroutine censored_chi_loglikelihood

    subroutine censored_chi_nnlf(uncensored, left, right, lower, upper, &
            df, loc, scale, value, status)
        !! Evaluate chi negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in (0,2e6], with positive fl(df/2)
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_chi_loglikelihood(empty,df,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_chi_nnlf(data,df, loc, scale)
    end subroutine censored_chi_nnlf

    subroutine censored_nakagami_loglikelihood(uncensored, left, right, lower, upper, &
            nu_shape, loc, scale, value, status)
        !! Evaluate nakagami log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: nu_shape !! Nakagami shape in (0,1e6]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_nakagami_loglikelihood(empty,nu_shape,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_nakagami_loglikelihood(data,nu_shape, loc, scale)
    end subroutine censored_nakagami_loglikelihood

    subroutine censored_nakagami_nnlf(uncensored, left, right, lower, upper, &
            nu_shape, loc, scale, value, status)
        !! Evaluate nakagami negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: nu_shape !! Nakagami shape in (0,1e6]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_nakagami_loglikelihood(empty,nu_shape,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_nakagami_nnlf(data,nu_shape, loc, scale)
    end subroutine censored_nakagami_nnlf

    subroutine censored_rdist_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate rdist log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! positive finite symmetric-beta shape, at most 1e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_rdist_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rdist_loglikelihood(data,c, loc, scale)
    end subroutine censored_rdist_loglikelihood

    subroutine censored_rdist_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate rdist negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! positive finite symmetric-beta shape, at most 1e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_rdist_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rdist_nnlf(data,c, loc, scale)
    end subroutine censored_rdist_nnlf

    subroutine censored_skewnorm_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate skewnorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! skewness in [-10,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_skewnorm_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_skewnorm_loglikelihood(data,a, loc, scale)
    end subroutine censored_skewnorm_loglikelihood

    subroutine censored_skewnorm_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate skewnorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! skewness in [-10,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_skewnorm_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_skewnorm_nnlf(data,a, loc, scale)
    end subroutine censored_skewnorm_nnlf

    subroutine censored_pearson3_loglikelihood(uncensored, left, right, lower, upper, &
            skew, loc, scale, value, status)
        !! Evaluate pearson3 log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: skew !! skewness; normal if abs(skew)<1.6e-5, otherwise 0.002<=abs(skew)<=2000
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_pearson3_loglikelihood(empty,skew,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_pearson3_loglikelihood(data,skew, loc, scale)
    end subroutine censored_pearson3_loglikelihood

    subroutine censored_pearson3_nnlf(uncensored, left, right, lower, upper, &
            skew, loc, scale, value, status)
        !! Evaluate pearson3 negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: skew !! skewness; normal if abs(skew)<1.6e-5, otherwise 0.002<=abs(skew)<=2000
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_pearson3_loglikelihood(empty,skew,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_pearson3_nnlf(data,skew, loc, scale)
    end subroutine censored_pearson3_nnlf

    subroutine censored_genextreme_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate genextreme log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! GEV shape in [-100,100], zero or absolute value at least 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genextreme_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genextreme_loglikelihood(data,c, loc, scale)
    end subroutine censored_genextreme_loglikelihood

    subroutine censored_genextreme_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate genextreme negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! GEV shape in [-100,100], zero or absolute value at least 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genextreme_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genextreme_nnlf(data,c, loc, scale)
    end subroutine censored_genextreme_nnlf

    subroutine censored_genpareto_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate genpareto log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite generalized Pareto shape, including zero
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genpareto_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genpareto_loglikelihood(data,c, loc, scale)
    end subroutine censored_genpareto_loglikelihood

    subroutine censored_genpareto_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate genpareto negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite generalized Pareto shape, including zero
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genpareto_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genpareto_nnlf(data,c, loc, scale)
    end subroutine censored_genpareto_nnlf

    subroutine censored_skewcauchy_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate skewcauchy log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! skewness, strictly between -1 and 1
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_skewcauchy_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_skewcauchy_loglikelihood(data,a, loc, scale)
    end subroutine censored_skewcauchy_loglikelihood

    subroutine censored_skewcauchy_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate skewcauchy negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! skewness, strictly between -1 and 1
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_skewcauchy_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_skewcauchy_nnlf(data,a, loc, scale)
    end subroutine censored_skewcauchy_nnlf

    subroutine censored_foldnorm_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate foldnorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_foldnorm_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_foldnorm_loglikelihood(data,c, loc, scale)
    end subroutine censored_foldnorm_loglikelihood

    subroutine censored_foldnorm_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate foldnorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_foldnorm_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_foldnorm_nnlf(data,c, loc, scale)
    end subroutine censored_foldnorm_nnlf

    subroutine censored_foldcauchy_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate foldcauchy log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_foldcauchy_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_foldcauchy_loglikelihood(data,c, loc, scale)
    end subroutine censored_foldcauchy_loglikelihood

    subroutine censored_foldcauchy_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate foldcauchy negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! nonnegative finite folding offset
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_foldcauchy_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_foldcauchy_nnlf(data,c, loc, scale)
    end subroutine censored_foldcauchy_nnlf

    subroutine censored_tukeylambda_loglikelihood(uncensored, left, right, lower, upper, &
            lam, loc, scale, value, status)
        !! Evaluate tukeylambda log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: lam !! shape in [-5,5], zero or abs(lam) >= 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_tukeylambda_loglikelihood(empty,lam,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_tukeylambda_loglikelihood(data,lam, loc, scale)
    end subroutine censored_tukeylambda_loglikelihood

    subroutine censored_tukeylambda_nnlf(uncensored, left, right, lower, upper, &
            lam, loc, scale, value, status)
        !! Evaluate tukeylambda negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: lam !! shape in [-5,5], zero or abs(lam) >= 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_tukeylambda_loglikelihood(empty,lam,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_tukeylambda_nnlf(data,lam, loc, scale)
    end subroutine censored_tukeylambda_nnlf

    subroutine censored_kstwo_loglikelihood(uncensored, left, right, lower, upper, &
            n, loc, scale, value, status)
        !! Evaluate kstwo log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: n !! integer sample size in [1,32]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_kstwo_loglikelihood(empty,n,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kstwo_loglikelihood(data,n, loc, scale)
    end subroutine censored_kstwo_loglikelihood

    subroutine censored_kstwo_nnlf(uncensored, left, right, lower, upper, &
            n, loc, scale, value, status)
        !! Evaluate kstwo negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: n !! integer sample size in [1,32]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_kstwo_loglikelihood(empty,n,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kstwo_nnlf(data,n, loc, scale)
    end subroutine censored_kstwo_nnlf

    subroutine censored_ksone_loglikelihood(uncensored, left, right, lower, upper, &
            n, loc, scale, value, status)
        !! Evaluate ksone log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: n !! integer sample size in [1,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_ksone_loglikelihood(empty,n,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_ksone_loglikelihood(data,n, loc, scale)
    end subroutine censored_ksone_loglikelihood

    subroutine censored_ksone_nnlf(uncensored, left, right, lower, upper, &
            n, loc, scale, value, status)
        !! Evaluate ksone negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: n !! integer sample size in [1,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_ksone_loglikelihood(empty,n,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_ksone_nnlf(data,n, loc, scale)
    end subroutine censored_ksone_nnlf

    subroutine censored_irwinhall_loglikelihood(uncensored, left, right, lower, upper, &
            n, loc, scale, value, status)
        !! Evaluate irwinhall log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: n !! integer number of uniforms in [1,32]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_irwinhall_loglikelihood(empty,n,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_irwinhall_loglikelihood(data,n, loc, scale)
    end subroutine censored_irwinhall_loglikelihood

    subroutine censored_irwinhall_nnlf(uncensored, left, right, lower, upper, &
            n, loc, scale, value, status)
        !! Evaluate irwinhall negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: n !! integer number of uniforms in [1,32]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_irwinhall_loglikelihood(empty,n,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_irwinhall_nnlf(data,n, loc, scale)
    end subroutine censored_irwinhall_nnlf

    subroutine censored_triang_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate triang log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite standardized mode in [0,1]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_triang_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_triang_loglikelihood(data,c, loc, scale)
    end subroutine censored_triang_loglikelihood

    subroutine censored_triang_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate triang negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite standardized mode in [0,1]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_triang_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_triang_nnlf(data,c, loc, scale)
    end subroutine censored_triang_nnlf

    subroutine censored_vonmises_loglikelihood(uncensored, left, right, lower, upper, &
            kappa, loc, scale, value, status)
        !! Evaluate vonmises log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: kappa !! concentration in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_vonmises_loglikelihood(empty,kappa,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_vonmises_loglikelihood(data,kappa, loc, scale)
    end subroutine censored_vonmises_loglikelihood

    subroutine censored_vonmises_nnlf(uncensored, left, right, lower, upper, &
            kappa, loc, scale, value, status)
        !! Evaluate vonmises negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: kappa !! concentration in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_vonmises_loglikelihood(empty,kappa,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_vonmises_nnlf(data,kappa, loc, scale)
    end subroutine censored_vonmises_nnlf

    subroutine censored_vonmises_line_loglikelihood(uncensored, left, right, lower, upper, &
            kappa, loc, scale, value, status)
        !! Evaluate vonmises_line log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: kappa !! concentration in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_vonmises_line_loglikelihood(empty,kappa,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_vonmises_line_loglikelihood(data,kappa, loc, scale)
    end subroutine censored_vonmises_line_loglikelihood

    subroutine censored_vonmises_line_nnlf(uncensored, left, right, lower, upper, &
            kappa, loc, scale, value, status)
        !! Evaluate vonmises_line negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: kappa !! concentration in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_vonmises_line_loglikelihood(empty,kappa,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_vonmises_line_nnlf(data,kappa, loc, scale)
    end subroutine censored_vonmises_line_nnlf

    subroutine censored_wrapcauchy_loglikelihood(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate wrapcauchy log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! concentration in (0,0.99]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_wrapcauchy_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_wrapcauchy_loglikelihood(data,c, loc, scale)
    end subroutine censored_wrapcauchy_loglikelihood

    subroutine censored_wrapcauchy_nnlf(uncensored, left, right, lower, upper, &
            c, loc, scale, value, status)
        !! Evaluate wrapcauchy negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! concentration in (0,0.99]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_wrapcauchy_loglikelihood(empty,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_wrapcauchy_nnlf(data,c, loc, scale)
    end subroutine censored_wrapcauchy_nnlf

    subroutine censored_rice_loglikelihood(uncensored, left, right, lower, upper, &
            b, loc, scale, value, status)
        !! Evaluate rice log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! Rice shape in [0,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_rice_loglikelihood(empty,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rice_loglikelihood(data,b, loc, scale)
    end subroutine censored_rice_loglikelihood

    subroutine censored_rice_nnlf(uncensored, left, right, lower, upper, &
            b, loc, scale, value, status)
        !! Evaluate rice negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! Rice shape in [0,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_rice_loglikelihood(empty,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rice_nnlf(data,b, loc, scale)
    end subroutine censored_rice_nnlf

    subroutine censored_exponnorm_loglikelihood(uncensored, left, right, lower, upper, &
            k, loc, scale, value, status)
        !! Evaluate exponnorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: k !! normal-exponential scale ratio in [0.01,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_exponnorm_loglikelihood(empty,k,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponnorm_loglikelihood(data,k, loc, scale)
    end subroutine censored_exponnorm_loglikelihood

    subroutine censored_exponnorm_nnlf(uncensored, left, right, lower, upper, &
            k, loc, scale, value, status)
        !! Evaluate exponnorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: k !! normal-exponential scale ratio in [0.01,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_exponnorm_loglikelihood(empty,k,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponnorm_nnlf(data,k, loc, scale)
    end subroutine censored_exponnorm_nnlf

    subroutine censored_rel_breitwigner_loglikelihood(uncensored, left, right, lower, upper, &
            rho, loc, scale, value, status)
        !! Evaluate rel_breitwigner log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: rho !! resonance-to-width ratio in [0.1,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_rel_breitwigner_loglikelihood(empty,rho,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rel_breitwigner_loglikelihood(data,rho, loc, scale)
    end subroutine censored_rel_breitwigner_loglikelihood

    subroutine censored_rel_breitwigner_nnlf(uncensored, left, right, lower, upper, &
            rho, loc, scale, value, status)
        !! Evaluate rel_breitwigner negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: rho !! resonance-to-width ratio in [0.1,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_rel_breitwigner_loglikelihood(empty,rho,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_rel_breitwigner_nnlf(data,rho, loc, scale)
    end subroutine censored_rel_breitwigner_nnlf

    subroutine censored_argus_loglikelihood(uncensored, left, right, lower, upper, &
            chi, loc, scale, value, status)
        !! Evaluate argus log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: chi !! positive ARGUS shape in [1e-6,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_argus_loglikelihood(empty,chi,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_argus_loglikelihood(data,chi, loc, scale)
    end subroutine censored_argus_loglikelihood

    subroutine censored_argus_nnlf(uncensored, left, right, lower, upper, &
            chi, loc, scale, value, status)
        !! Evaluate argus negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: chi !! positive ARGUS shape in [1e-6,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_argus_loglikelihood(empty,chi,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_argus_nnlf(data,chi, loc, scale)
    end subroutine censored_argus_nnlf

    subroutine censored_alpha_loglikelihood(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate alpha log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! positive alpha shape in [1e-6,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_alpha_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_alpha_loglikelihood(data,a, loc, scale)
    end subroutine censored_alpha_loglikelihood

    subroutine censored_alpha_nnlf(uncensored, left, right, lower, upper, &
            a, loc, scale, value, status)
        !! Evaluate alpha negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! positive alpha shape in [1e-6,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_alpha_loglikelihood(empty,a,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_alpha_nnlf(data,a, loc, scale)
    end subroutine censored_alpha_nnlf

    subroutine censored_levy_stable_loglikelihood(uncensored, left, right, lower, upper, &
            alpha, beta, loc, scale, value, status)
        !! Evaluate levy_stable log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: alpha !! stability shape; see documented supported subsets
        real(dp), intent(in) :: beta !! S1 skewness in [-1,1], subject to subset limits
        real(dp), intent(in) :: loc !! finite S1 location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_levy_stable_loglikelihood(empty,alpha,beta,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_stable_loglikelihood(data,alpha,beta,loc,scale)
    end subroutine censored_levy_stable_loglikelihood

    subroutine censored_levy_stable_nnlf(uncensored, left, right, lower, upper, &
            alpha, beta, loc, scale, value, status)
        !! Evaluate levy_stable negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: alpha !! stability shape; see documented supported subsets
        real(dp), intent(in) :: beta !! S1 skewness in [-1,1], subject to subset limits
        real(dp), intent(in) :: loc !! finite S1 location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_levy_stable_loglikelihood(empty,alpha,beta,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_levy_stable_nnlf(data,alpha,beta,loc,scale)
    end subroutine censored_levy_stable_nnlf

    subroutine censored_studentized_range_loglikelihood(uncensored, left, right, lower, upper, &
            k, df, loc, scale, value, status)
        !! Evaluate studentized_range log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: k !! number of means in [2,100]
        real(dp), intent(in) :: df !! degrees of freedom: [1,100] or >=100000 (asymptotic)
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_studentized_range_loglikelihood(empty,k,df,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_studentized_range_loglikelihood(data,k,df,loc,scale)
    end subroutine censored_studentized_range_loglikelihood

    subroutine censored_studentized_range_nnlf(uncensored, left, right, lower, upper, &
            k, df, loc, scale, value, status)
        !! Evaluate studentized_range negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: k !! number of means in [2,100]
        real(dp), intent(in) :: df !! degrees of freedom: [1,100] or >=100000 (asymptotic)
        real(dp), intent(in) :: loc !! lower support location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_studentized_range_loglikelihood(empty,k,df,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_studentized_range_nnlf(data,k,df,loc,scale)
    end subroutine censored_studentized_range_nnlf

    subroutine censored_nct_loglikelihood(uncensored, left, right, lower, upper, &
            df, nc, loc, scale, value, status)
        !! Evaluate nct log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in [0.5,100]
        real(dp), intent(in) :: nc !! noncentrality in [-10,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_nct_loglikelihood(empty,df,nc,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_nct_loglikelihood(data,df,nc,loc,scale)
    end subroutine censored_nct_loglikelihood

    subroutine censored_nct_nnlf(uncensored, left, right, lower, upper, &
            df, nc, loc, scale, value, status)
        !! Evaluate nct negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in [0.5,100]
        real(dp), intent(in) :: nc !! noncentrality in [-10,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_nct_loglikelihood(empty,df,nc,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_nct_nnlf(data,df,nc,loc,scale)
    end subroutine censored_nct_nnlf

    subroutine censored_geninvgauss_loglikelihood(uncensored, left, right, lower, upper, &
            p, b, loc, scale, value, status)
        !! Evaluate geninvgauss log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: p !! order shape in [-5,5]
        real(dp), intent(in) :: b !! positive shape in [0.5,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_geninvgauss_loglikelihood(empty,p,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_geninvgauss_loglikelihood(data,p,b,loc,scale)
    end subroutine censored_geninvgauss_loglikelihood

    subroutine censored_geninvgauss_nnlf(uncensored, left, right, lower, upper, &
            p, b, loc, scale, value, status)
        !! Evaluate geninvgauss negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: p !! order shape in [-5,5]
        real(dp), intent(in) :: b !! positive shape in [0.5,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_geninvgauss_loglikelihood(empty,p,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_geninvgauss_nnlf(data,p,b,loc,scale)
    end subroutine censored_geninvgauss_nnlf

    subroutine censored_norminvgauss_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate norminvgauss log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! tail shape in [0.5,10]
        real(dp), intent(in) :: b !! skew shape with abs(b) <= 0.8*a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_norminvgauss_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_norminvgauss_loglikelihood(data,a,b,loc,scale)
    end subroutine censored_norminvgauss_loglikelihood

    subroutine censored_norminvgauss_nnlf(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate norminvgauss negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! tail shape in [0.5,10]
        real(dp), intent(in) :: b !! skew shape with abs(b) <= 0.8*a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_norminvgauss_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_norminvgauss_nnlf(data,a,b,loc,scale)
    end subroutine censored_norminvgauss_nnlf

    subroutine censored_genhyperbolic_loglikelihood(uncensored, left, right, lower, upper, &
            p, a, b, loc, scale, value, status)
        !! Evaluate genhyperbolic log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: p !! order shape in [-5,5]
        real(dp), intent(in) :: a !! tail shape in [0.5,10]
        real(dp), intent(in) :: b !! skew shape with abs(b) <= 0.8*a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genhyperbolic_loglikelihood(empty,p,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genhyperbolic_loglikelihood(data,p,a,b,loc,scale)
    end subroutine censored_genhyperbolic_loglikelihood

    subroutine censored_genhyperbolic_nnlf(uncensored, left, right, lower, upper, &
            p, a, b, loc, scale, value, status)
        !! Evaluate genhyperbolic negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: p !! order shape in [-5,5]
        real(dp), intent(in) :: a !! tail shape in [0.5,10]
        real(dp), intent(in) :: b !! skew shape with abs(b) <= 0.8*a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genhyperbolic_loglikelihood(empty,p,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genhyperbolic_nnlf(data,p,a,b,loc,scale)
    end subroutine censored_genhyperbolic_nnlf

    subroutine censored_ncx2_loglikelihood(uncensored, left, right, lower, upper, &
            df, nc, loc, scale, value, status)
        !! Evaluate ncx2 log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: nc !! noncentrality in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_ncx2_loglikelihood(empty,df,nc,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_ncx2_loglikelihood(data,df,nc,loc,scale)
    end subroutine censored_ncx2_loglikelihood

    subroutine censored_ncx2_nnlf(uncensored, left, right, lower, upper, &
            df, nc, loc, scale, value, status)
        !! Evaluate ncx2 negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: df !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: nc !! noncentrality in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_ncx2_loglikelihood(empty,df,nc,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_ncx2_nnlf(data,df,nc,loc,scale)
    end subroutine censored_ncx2_nnlf

    subroutine censored_ncf_loglikelihood(uncensored, left, right, lower, upper, &
            dfn, dfd, nc, loc, scale, value, status)
        !! Evaluate ncf log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: dfn !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: dfd !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: nc !! noncentrality in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_ncf_loglikelihood(empty,dfn,dfd,nc,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_ncf_loglikelihood(data,dfn,dfd,nc,loc,scale)
    end subroutine censored_ncf_loglikelihood

    subroutine censored_ncf_nnlf(uncensored, left, right, lower, upper, &
            dfn, dfd, nc, loc, scale, value, status)
        !! Evaluate ncf negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: dfn !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: dfd !! degrees of freedom in [0.1,2000]
        real(dp), intent(in) :: nc !! noncentrality in [0,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_ncf_loglikelihood(empty,dfn,dfd,nc,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_ncf_nnlf(data,dfn,dfd,nc,loc,scale)
    end subroutine censored_ncf_nnlf

    subroutine censored_dpareto_lognorm_loglikelihood(uncensored, left, right, lower, upper, &
            u, s, a, b, loc, scale, value, status)
        !! Evaluate dpareto_lognorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: u !! lognormal location shape in [-100,100]
        real(dp), intent(in) :: s !! lognormal scale shape in [0.01,10]
        real(dp), intent(in) :: a !! upper-Pareto shape in [0.01,100]
        real(dp), intent(in) :: b !! lower-Pareto shape in [0.01,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_dpareto_lognorm_loglikelihood(empty,u,s,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_dpareto_lognorm_loglikelihood(data,u,s,a,b,loc,scale)
    end subroutine censored_dpareto_lognorm_loglikelihood

    subroutine censored_dpareto_lognorm_nnlf(uncensored, left, right, lower, upper, &
            u, s, a, b, loc, scale, value, status)
        !! Evaluate dpareto_lognorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: u !! lognormal location shape in [-100,100]
        real(dp), intent(in) :: s !! lognormal scale shape in [0.01,10]
        real(dp), intent(in) :: a !! upper-Pareto shape in [0.01,100]
        real(dp), intent(in) :: b !! lower-Pareto shape in [0.01,100]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_dpareto_lognorm_loglikelihood(empty,u,s,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_dpareto_lognorm_nnlf(data,u,s,a,b,loc,scale)
    end subroutine censored_dpareto_lognorm_nnlf

    subroutine censored_gausshyper_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, c, z, loc, scale, value, status)
        !! Evaluate gausshyper log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! first beta shape in [0.1,20]
        real(dp), intent(in) :: b !! second beta shape in [0.1,20]
        real(dp), intent(in) :: c !! tilt exponent in [-10,10]
        real(dp), intent(in) :: z !! tilt parameter in [-0.5,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_gausshyper_loglikelihood(empty,a,b,c,z,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gausshyper_loglikelihood(data,a,b,c,z,loc,scale)
    end subroutine censored_gausshyper_loglikelihood

    subroutine censored_gausshyper_nnlf(uncensored, left, right, lower, upper, &
            a, b, c, z, loc, scale, value, status)
        !! Evaluate gausshyper negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! first beta shape in [0.1,20]
        real(dp), intent(in) :: b !! second beta shape in [0.1,20]
        real(dp), intent(in) :: c !! tilt exponent in [-10,10]
        real(dp), intent(in) :: z !! tilt parameter in [-0.5,10]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_gausshyper_loglikelihood(empty,a,b,c,z,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gausshyper_nnlf(data,a,b,c,z,loc,scale)
    end subroutine censored_gausshyper_nnlf

    subroutine censored_kappa4_loglikelihood(uncensored, left, right, lower, upper, &
            h, k, loc, scale, value, status)
        !! Evaluate kappa4 log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: h !! first kappa shape in [-10,10], zero or absolute value at least 1e-6
        real(dp), intent(in) :: k !! second kappa shape in [-10,10], zero or absolute value at least 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_kappa4_loglikelihood(empty,h,k,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kappa4_loglikelihood(data,h,k,loc,scale)
    end subroutine censored_kappa4_loglikelihood

    subroutine censored_kappa4_nnlf(uncensored, left, right, lower, upper, &
            h, k, loc, scale, value, status)
        !! Evaluate kappa4 negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: h !! first kappa shape in [-10,10], zero or absolute value at least 1e-6
        real(dp), intent(in) :: k !! second kappa shape in [-10,10], zero or absolute value at least 1e-6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_kappa4_loglikelihood(empty,h,k,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_kappa4_nnlf(data,h,k,loc,scale)
    end subroutine censored_kappa4_nnlf

    subroutine censored_crystalball_loglikelihood(uncensored, left, right, lower, upper, &
            beta, m, loc, scale, value, status)
        !! Evaluate crystalball log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: beta !! positive transition magnitude in [1e-6,100]
        real(dp), intent(in) :: m !! power-law exponent in (1,1e6]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_crystalball_loglikelihood(empty,beta,m,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_crystalball_loglikelihood(data,beta,m,loc,scale)
    end subroutine censored_crystalball_loglikelihood

    subroutine censored_crystalball_nnlf(uncensored, left, right, lower, upper, &
            beta, m, loc, scale, value, status)
        !! Evaluate crystalball negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: beta !! positive transition magnitude in [1e-6,100]
        real(dp), intent(in) :: m !! power-law exponent in (1,1e6]
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_crystalball_loglikelihood(empty,beta,m,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_crystalball_nnlf(data,beta,m,loc,scale)
    end subroutine censored_crystalball_nnlf

    subroutine censored_gengamma_loglikelihood(uncensored, left, right, lower, upper, &
            a, c, loc, scale, value, status)
        !! Evaluate gengamma log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! gamma shape in [tiny,1e6]
        real(dp), intent(in) :: c !! signed power with 1e-6 <= abs(c) <= 1e6
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_gengamma_loglikelihood(empty,a,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gengamma_loglikelihood(data,a,c,loc,scale)
    end subroutine censored_gengamma_loglikelihood

    subroutine censored_gengamma_nnlf(uncensored, left, right, lower, upper, &
            a, c, loc, scale, value, status)
        !! Evaluate gengamma negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! gamma shape in [tiny,1e6]
        real(dp), intent(in) :: c !! signed power with 1e-6 <= abs(c) <= 1e6
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_gengamma_loglikelihood(empty,a,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_gengamma_nnlf(data,a,c,loc,scale)
    end subroutine censored_gengamma_nnlf

    subroutine censored_truncnorm_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate truncnorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite standardized lower bound in [-100,100], less than b
        real(dp), intent(in) :: b !! finite standardized upper bound in [-100,100], greater than a
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_truncnorm_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_truncnorm_loglikelihood(data,a,b,loc,scale)
    end subroutine censored_truncnorm_loglikelihood

    subroutine censored_truncnorm_nnlf(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate truncnorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite standardized lower bound in [-100,100], less than b
        real(dp), intent(in) :: b !! finite standardized upper bound in [-100,100], greater than a
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_truncnorm_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_truncnorm_nnlf(data,a,b,loc,scale)
    end subroutine censored_truncnorm_nnlf

    subroutine censored_truncweibull_min_loglikelihood(uncensored, left, right, lower, upper, &
            c, a, b, loc, scale, value, status)
        !! Evaluate truncweibull_min log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! Weibull shape in [1e-6,1e6]
        real(dp), intent(in) :: a !! finite nonnegative standardized lower bound, less than b
        real(dp), intent(in) :: b !! finite standardized upper bound greater than a
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_truncweibull_min_loglikelihood(empty,c,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_truncweibull_min_loglikelihood(data,c,a,b,loc,scale)
    end subroutine censored_truncweibull_min_loglikelihood

    subroutine censored_truncweibull_min_nnlf(uncensored, left, right, lower, upper, &
            c, a, b, loc, scale, value, status)
        !! Evaluate truncweibull_min negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! Weibull shape in [1e-6,1e6]
        real(dp), intent(in) :: a !! finite nonnegative standardized lower bound, less than b
        real(dp), intent(in) :: b !! finite standardized upper bound greater than a
        real(dp), intent(in) :: loc !! finite parent location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_truncweibull_min_loglikelihood(empty,c,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_truncweibull_min_nnlf(data,c,a,b,loc,scale)
    end subroutine censored_truncweibull_min_nnlf

    subroutine censored_f_loglikelihood(uncensored, left, right, lower, upper, &
            dfn, dfd, loc, scale, value, status)
        !! Evaluate f log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: dfn !! numerator degrees >=2*tiny; dfn+dfd <=2e6
        real(dp), intent(in) :: dfd !! denominator degrees >=2*tiny; dfn+dfd <=2e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_f_loglikelihood(empty,dfn,dfd,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_f_loglikelihood(data,dfn,dfd,loc,scale)
    end subroutine censored_f_loglikelihood

    subroutine censored_f_nnlf(uncensored, left, right, lower, upper, &
            dfn, dfd, loc, scale, value, status)
        !! Evaluate f negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: dfn !! numerator degrees >=2*tiny; dfn+dfd <=2e6
        real(dp), intent(in) :: dfd !! denominator degrees >=2*tiny; dfn+dfd <=2e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_f_loglikelihood(empty,dfn,dfd,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_f_nnlf(data,dfn,dfd,loc,scale)
    end subroutine censored_f_nnlf

    subroutine censored_jf_skew_t_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate jf_skew_t log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! first beta shape >=tiny; a+b <=1e6
        real(dp), intent(in) :: b !! second beta shape >=tiny; a+b <=1e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_jf_skew_t_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_jf_skew_t_loglikelihood(data,a,b,loc,scale)
    end subroutine censored_jf_skew_t_loglikelihood

    subroutine censored_jf_skew_t_nnlf(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate jf_skew_t negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! first beta shape >=tiny; a+b <=1e6
        real(dp), intent(in) :: b !! second beta shape >=tiny; a+b <=1e6
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_jf_skew_t_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_jf_skew_t_nnlf(data,a,b,loc,scale)
    end subroutine censored_jf_skew_t_nnlf

    subroutine censored_loguniform_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate loguniform log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! positive finite lower shape, less than b
        real(dp), intent(in) :: b !! finite upper shape, greater than a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_loguniform_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_loguniform_loglikelihood(data,a,b,loc,scale)
    end subroutine censored_loguniform_loglikelihood

    subroutine censored_loguniform_nnlf(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate loguniform negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! positive finite lower shape, less than b
        real(dp), intent(in) :: b !! finite upper shape, greater than a
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_loguniform_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_loguniform_nnlf(data,a,b,loc,scale)
    end subroutine censored_loguniform_nnlf

    subroutine censored_truncpareto_loglikelihood(uncensored, left, right, lower, upper, &
            b, c, loc, scale, value, status)
        !! Evaluate truncpareto log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! finite nonzero power, either sign
        real(dp), intent(in) :: c !! finite upper cutoff, greater than one
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_truncpareto_loglikelihood(empty,b,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_truncpareto_loglikelihood(data,b,c,loc,scale)
    end subroutine censored_truncpareto_loglikelihood

    subroutine censored_truncpareto_nnlf(uncensored, left, right, lower, upper, &
            b, c, loc, scale, value, status)
        !! Evaluate truncpareto negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: b !! finite nonzero power, either sign
        real(dp), intent(in) :: c !! finite upper cutoff, greater than one
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_truncpareto_loglikelihood(empty,b,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_truncpareto_nnlf(data,b,c,loc,scale)
    end subroutine censored_truncpareto_nnlf

    subroutine censored_johnsonsb_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate johnsonsb log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite normal-logit shift
        real(dp), intent(in) :: b !! positive finite normal-logit scale
        real(dp), intent(in) :: loc !! finite lower support edge
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_johnsonsb_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_johnsonsb_loglikelihood(data,a,b,loc,scale)
    end subroutine censored_johnsonsb_loglikelihood

    subroutine censored_johnsonsb_nnlf(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate johnsonsb negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite normal-logit shift
        real(dp), intent(in) :: b !! positive finite normal-logit scale
        real(dp), intent(in) :: loc !! finite lower support edge
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_johnsonsb_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_johnsonsb_nnlf(data,a,b,loc,scale)
    end subroutine censored_johnsonsb_nnlf

    subroutine censored_johnsonsu_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate johnsonsu log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite first Johnson shape
        real(dp), intent(in) :: b !! positive finite Johnson scale shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_johnsonsu_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_johnsonsu_loglikelihood(data,a,b,loc,scale)
    end subroutine censored_johnsonsu_loglikelihood

    subroutine censored_johnsonsu_nnlf(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate johnsonsu negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite first Johnson shape
        real(dp), intent(in) :: b !! positive finite Johnson scale shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_johnsonsu_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_johnsonsu_nnlf(data,a,b,loc,scale)
    end subroutine censored_johnsonsu_nnlf

    subroutine censored_genexpon_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, c, loc, scale, value, status)
        !! Evaluate genexpon log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! positive finite baseline rate
        real(dp), intent(in) :: b !! positive finite additional rate
        real(dp), intent(in) :: c !! positive finite rate-transition parameter
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genexpon_loglikelihood(empty,a,b,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genexpon_loglikelihood(data,a,b,c,loc,scale)
    end subroutine censored_genexpon_loglikelihood

    subroutine censored_genexpon_nnlf(uncensored, left, right, lower, upper, &
            a, b, c, loc, scale, value, status)
        !! Evaluate genexpon negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! positive finite baseline rate
        real(dp), intent(in) :: b !! positive finite additional rate
        real(dp), intent(in) :: c !! positive finite rate-transition parameter
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_genexpon_loglikelihood(empty,a,b,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_genexpon_nnlf(data,a,b,c,loc,scale)
    end subroutine censored_genexpon_nnlf

    subroutine censored_exponweib_loglikelihood(uncensored, left, right, lower, upper, &
            a, c, loc, scale, value, status)
        !! Evaluate exponweib log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! positive finite exponentiation shape
        real(dp), intent(in) :: c !! positive finite Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_exponweib_loglikelihood(empty,a,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponweib_loglikelihood(data,a,c,loc,scale)
    end subroutine censored_exponweib_loglikelihood

    subroutine censored_exponweib_nnlf(uncensored, left, right, lower, upper, &
            a, c, loc, scale, value, status)
        !! Evaluate exponweib negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! positive finite exponentiation shape
        real(dp), intent(in) :: c !! positive finite Weibull shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_exponweib_loglikelihood(empty,a,c,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_exponweib_nnlf(data,a,c,loc,scale)
    end subroutine censored_exponweib_nnlf

    subroutine censored_mielke_loglikelihood(uncensored, left, right, lower, upper, &
            k, s, loc, scale, value, status)
        !! Evaluate mielke log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: k !! positive finite first shape
        real(dp), intent(in) :: s !! positive finite second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_mielke_loglikelihood(empty,k,s,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_mielke_loglikelihood(data,k,s,loc,scale)
    end subroutine censored_mielke_loglikelihood

    subroutine censored_mielke_nnlf(uncensored, left, right, lower, upper, &
            k, s, loc, scale, value, status)
        !! Evaluate mielke negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: k !! positive finite first shape
        real(dp), intent(in) :: s !! positive finite second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_mielke_loglikelihood(empty,k,s,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_mielke_nnlf(data,k,s,loc,scale)
    end subroutine censored_mielke_nnlf

    subroutine censored_powerlognorm_loglikelihood(uncensored, left, right, lower, upper, &
            c, s, loc, scale, value, status)
        !! Evaluate powerlognorm log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! positive finite normal power
        real(dp), intent(in) :: s !! positive finite lognormal shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_powerlognorm_loglikelihood(empty,c,s,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_powerlognorm_loglikelihood(data,c,s,loc,scale)
    end subroutine censored_powerlognorm_loglikelihood

    subroutine censored_powerlognorm_nnlf(uncensored, left, right, lower, upper, &
            c, s, loc, scale, value, status)
        !! Evaluate powerlognorm negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! positive finite normal power
        real(dp), intent(in) :: s !! positive finite lognormal shape
        real(dp), intent(in) :: loc !! finite location
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_powerlognorm_loglikelihood(empty,c,s,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_powerlognorm_nnlf(data,c,s,loc,scale)
    end subroutine censored_powerlognorm_nnlf

    subroutine censored_betaprime_loglikelihood(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate betaprime log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive first shape
        real(dp), intent(in) :: b !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_betaprime_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_betaprime_loglikelihood(data,a,b,loc,scale)
    end subroutine censored_betaprime_loglikelihood

    subroutine censored_betaprime_nnlf(uncensored, left, right, lower, upper, &
            a, b, loc, scale, value, status)
        !! Evaluate betaprime negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: a !! finite positive first shape
        real(dp), intent(in) :: b !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_betaprime_loglikelihood(empty,a,b,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_betaprime_nnlf(data,a,b,loc,scale)
    end subroutine censored_betaprime_nnlf

    subroutine censored_trapezoid_loglikelihood(uncensored, left, right, lower, upper, &
            c, d, loc, scale, value, status)
        !! Evaluate trapezoid log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite plateau start in [0,1]
        real(dp), intent(in) :: d !! finite plateau end in [c,1]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_trapezoid_loglikelihood(empty,c,d,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_trapezoid_loglikelihood(data,c,d,loc,scale)
    end subroutine censored_trapezoid_loglikelihood

    subroutine censored_trapezoid_nnlf(uncensored, left, right, lower, upper, &
            c, d, loc, scale, value, status)
        !! Evaluate trapezoid negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite plateau start in [0,1]
        real(dp), intent(in) :: d !! finite plateau end in [c,1]
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_trapezoid_loglikelihood(empty,c,d,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_trapezoid_nnlf(data,c,d,loc,scale)
    end subroutine censored_trapezoid_nnlf

    subroutine censored_burr_loglikelihood(uncensored, left, right, lower, upper, &
            c, d, loc, scale, value, status)
        !! Evaluate burr log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive first shape
        real(dp), intent(in) :: d !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_burr_loglikelihood(empty,c,d,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_burr_loglikelihood(data,c,d,loc,scale)
    end subroutine censored_burr_loglikelihood

    subroutine censored_burr_nnlf(uncensored, left, right, lower, upper, &
            c, d, loc, scale, value, status)
        !! Evaluate burr negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive first shape
        real(dp), intent(in) :: d !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_burr_loglikelihood(empty,c,d,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_burr_nnlf(data,c,d,loc,scale)
    end subroutine censored_burr_nnlf

    subroutine censored_burr12_loglikelihood(uncensored, left, right, lower, upper, &
            c, d, loc, scale, value, status)
        !! Evaluate burr12 log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive first shape
        real(dp), intent(in) :: d !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_burr12_loglikelihood(empty,c,d,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_burr12_loglikelihood(data,c,d,loc,scale)
    end subroutine censored_burr12_loglikelihood

    subroutine censored_burr12_nnlf(uncensored, left, right, lower, upper, &
            c, d, loc, scale, value, status)
        !! Evaluate burr12 negative log likelihood using native endpoint/tail conventions.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        real(dp), intent(in) :: c !! finite positive first shape
        real(dp), intent(in) :: d !! finite positive second shape
        real(dp), intent(in) :: loc !! finite lower support endpoint
        real(dp), intent(in) :: scale !! finite positive scale
        real(dp), intent(out) :: value !! negative log likelihood; NaN for invalid input
        integer, intent(out) :: status !! 0 evaluated; 1 count/shape; 2 data/parameters
        type(censored_data) :: data, empty

        value = quiet_nan(0.0_dp)
        status = 2
        if (.not. valid_loc_scale(loc,scale)) return
        ! Preserve all native shape/support/representability limits before data entry.
        if (.not. ieee_is_finite(native_burr12_loglikelihood(empty,c,d,loc,scale))) return
        call pack_censored_samples(uncensored,left,right,lower,upper,data,status)
        if (status /= 0) return
        value = native_burr12_nnlf(data,c,d,loc,scale)
    end subroutine censored_burr12_nnlf

    subroutine pack_censored_samples(uncensored, left, right, lower, upper, data, status)
        !! Copy validated groups into a local native object; no storage is retained.
        !! @dimension nu = size(uncensored)
        !! @dimension nl = size(left)
        !! @dimension nr = size(right)
        !! @dimension ni = size(lower)
        !! size(upper) = ni; corresponding endpoints must be paired.
        !! @require nu >= 0
        !! @require nl >= 0
        !! @require nr >= 0
        !! @require ni >= 0
        !! All group lengths are independent; empty groups are permitted.
        !! Their sum must fit the native default integer kind.
        real(dp), intent(in) :: uncensored(:) !! shape (nu); finite exact observations
        real(dp), intent(in) :: left(:) !! shape (nl); finite upper censoring limits
        real(dp), intent(in) :: right(:) !! shape (nr); finite lower censoring limits
        real(dp), intent(in) :: lower(:) !! shape (ni); interval lower endpoints
        real(dp), intent(in) :: upper(:) !! shape (ni); interval upper endpoints
        type(censored_data), intent(out) :: data !! independent native observation storage
        integer, intent(out) :: status !! 0 valid; 1 count/shape; 2 invalid data
        integer(int64) :: total
        integer :: native_status
        real(dp), allocatable :: interval(:,:)

        status = 1
        if (size(upper) /= size(lower)) return
        total = size(uncensored,kind=int64) + size(left,kind=int64) + &
            size(right,kind=int64) + size(lower,kind=int64)
        if (total > int(huge(0),int64)) return
        allocate(interval(size(lower),2))
        interval(:,1) = lower
        interval(:,2) = upper
        data = make_censored_data(uncensored,left,right,interval,native_status)
        status = 2
        if (native_status == 0) status = 0
    end subroutine pack_censored_samples
end module scifort_censored_bridge
